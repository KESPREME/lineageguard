"""Study G mutation routing and the WHO v2 ethionamide call.

This is a post-hoc-informed internal validation after Study F. Nothing here
makes a causal or clinical claim. The sealed INH and RIF labels are not read.

Stage 1 calls an isolate resistant only from the WHO v2 group 1 or 2 rule
plus the ethA loss-of-function rule, as the Gate 0 checks specify. Gene
deletions, upstream indels, in-frame indels, and stops with a group 3, 4, or
5 row do not set that call. A minor allele can match a catalogue token. It
does not fire the loss-of-function rule.
"""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from features.consequence import coding_codon, consequence, is_confident_call

_AA = "ACDEFGHIKLMNPQRSTVWY"
_PROTEIN = re.compile(rf"^([{_AA}])(\d+)([{_AA}])$")
_STOP = re.compile(rf"^([{_AA}])(\d+)\*$")
_BANG = re.compile(rf"^([{_AA}])(\d+)!$")
_PROMOTER = re.compile(r"^([acgt])(-?\d+)([acgt])$")
_INDEL = re.compile(r"^(-?\d+)_(ins|del)_([acgt]+)$")
_DELETION = re.compile(r"^del_([0-9]*\.?[0-9]+)$")
_SUFFIX = re.compile(r":\d+$")
_AMBIGUOUS = re.compile(r"[XZxz]")

GENE_ALIASES = {"etaA": "ethA", "mabA": "fabG1", "ethA": "ethA", "fabG1": "fabG1", "inhA": "inhA"}
ETH_LENGTH = 489
FROZEN_FEATURE_HASHES = {
    "eval/studyf.py": "573a6123aeeca8b1c5fc22b3b0857e761976e462fb90ff8c44abbbf71b0f4e61",
    "features/blosum62.py": "b04c28ae15ddc17d4740de24a5c73bcd7361f1582b76c7b8abb0e484a5329f0c",
    "features/consequence.py": "dc2c754eb3ca0081c792d28d1c12a1128fbcce8985bb76ee25beb724041058ee",
    "features/cryptic_key.py": "713896edf865464ae863f474d73fe64bfdda057915ad4496076c6516cf9460a3",
    "scripts/studyf_run.py": "14a4f5ba7388a93aa92e9cbc8a088e1ea732bc91384e125314c4b58867f12160",
}


@dataclass(frozen=True)
class Route:
    gene: str
    mutation: str
    base: str
    kind: str
    codon: int | None
    position: int | None
    position_unknown: bool
    minor_suffix: bool
    b1: bool
    b2: bool
    promoter_class: bool


def canonical_gene(gene: str) -> str:
    return GENE_ALIASES.get(str(gene), str(gene))


def parse_route(gene: str, mutation: str) -> Route:
    """Route one mutation string. Every input returns a route."""
    text = str(mutation)
    minor_suffix = bool(_SUFFIX.search(text))
    base = _SUFFIX.sub("", text)
    gene = canonical_gene(gene)
    kind = "other"
    codon: int | None = None
    position: int | None = None
    if _DELETION.match(base):
        kind = "gene_deletion"
    elif _AMBIGUOUS.search(base):
        protein = _PROTEIN.match(base) or _BANG.match(base) or _STOP.match(base)
        if protein:
            position = int(protein.group(2))
        kind = "other"
    elif _BANG.match(base) or _STOP.match(base):
        match = _BANG.match(base) or _STOP.match(base)
        assert match is not None
        kind = "nonsense"
        codon = int(match.group(2))
        position = codon
    elif _PROTEIN.match(base):
        kind = consequence(base)
        codon = coding_codon(base)
        position = codon
    elif _PROMOTER.match(base):
        kind = "promoter"
        position = int(_PROMOTER.match(base).group(2))  # type: ignore[union-attr]
    elif _INDEL.match(base):
        match = _INDEL.match(base)
        assert match is not None
        position = int(match.group(1))
        if position <= 0:
            kind = "upstream_indel"
        else:
            kind = "frameshift" if len(match.group(3)) % 3 else "inframe_indel"
            codon = coding_codon(base)
    elif is_confident_call(base):
        kind = consequence(base)
        codon = coding_codon(base)
        position = codon
    b1 = kind in {"nonsense", "frameshift", "start_loss", "gene_deletion"}
    b2 = kind in {"missense", "inframe_indel"}
    promoter_class = kind in {"promoter", "upstream_indel"}
    return Route(
        gene=gene,
        mutation=text,
        base=base,
        kind=kind,
        codon=codon,
        position=position,
        position_unknown=position is None,
        minor_suffix=minor_suffix,
        b1=b1,
        b2=b2,
        promoter_class=promoter_class,
    )


class EthCatalogue:
    """WHO v2 ethionamide group 1+2 tokens and the ethA loss-of-function rule."""

    def __init__(self, frame: pd.DataFrame, tokens: set[tuple[str, str]], ter: dict[tuple[str, int], str], token_variant: dict[tuple[str, str], str]):
        self.frame = frame
        self.tokens = tokens
        self.ter = ter
        self.token_variant = token_variant

    @classmethod
    def load(cls, path: Path) -> "EthCatalogue":
        from core.paths import RAW, assert_development_path
        from features.catalogue import load_graded_list_named
        from features.cryptic_key import classify_who_variant
        from features.who_map import load_genome
        from scripts.studyf_run import _study_loci

        frame = load_graded_list_named(assert_development_path(path), {"Ethionamide": "ETH"})
        frame = frame.copy()
        frame["gene"] = frame["gene"].map(canonical_gene)
        frame["who_variant"] = frame["who_variant"].astype(str).map(_alias_variant)
        loci = _study_loci(["ethA", "inhA", "fabG1"])
        genome = load_genome(assert_development_path(RAW / "cryptic" / "NC_000962.3.fasta"))
        tokens: set[tuple[str, str]] = set()
        ter: dict[tuple[str, int], str] = {}
        token_variant: dict[tuple[str, str], str] = {}
        for record in frame.itertuples(index=False):
            grade = str(record.grade_2nd_reconstructed)
            classified = classify_who_variant(str(record.who_variant), loci, genome)
            if classified["ter_codon"] is not None:
                gene, codon = classified["ter_codon"]
                ter.setdefault((canonical_gene(gene), int(codon)), grade)
            if grade in {"1", "2"} and classified["token"] is not None:
                gene, mutation = classified["token"]
                key = (canonical_gene(gene), str(mutation))
                tokens.add(key)
                token_variant.setdefault(key, str(record.who_variant))
        return cls(frame, tokens, ter, token_variant)

    def group12(self) -> pd.DataFrame:
        grades = self.frame["grade_2nd_reconstructed"].astype(str)
        return self.frame.loc[grades.isin(["1", "2"])].copy()

    def stage1(self, route: Route, *, minor: bool) -> bool:
        """Stage-1 R call. Deletions, upstream indels, and in-frame indels never qualify."""
        if route.kind in {"gene_deletion", "upstream_indel", "inframe_indel", "other"}:
            return False
        if route.kind == "frameshift" and route.codon is None:
            return False
        if route.kind == "nonsense" and route.codon is not None:
            grade = self.ter.get((route.gene, route.codon))
            if grade in {"3", "4", "5"}:
                return False
        if (route.gene, route.base) in self.tokens:
            return True
        if minor or route.minor_suffix:
            return False
        return route.gene == "ethA" and route.kind in {"nonsense", "frameshift", "start_loss"}

    def entry_for(self, route: Route) -> str | None:
        """Catalogue entry this mutation carries, when the grammar identifies one."""
        if route.kind == "gene_deletion" and route.gene == "ethA":
            return "ethA_deletion"
        if (route.gene, route.base) in self.token_variant:
            return self.token_variant[(route.gene, route.base)]
        if route.kind == "nonsense" and route.codon is not None:
            grade = self.ter.get((route.gene, route.codon))
            if grade in {"1", "2"}:
                return _stop_name(route.gene, route.base, route.codon)
        if route.gene == "ethA" and route.kind == "start_loss":
            return "ethA_LoF"
        if route.gene == "ethA" and route.kind in {"nonsense", "frameshift"} and route.codon is not None:
            return "ethA_LoF"
        return None


def _alias_variant(variant: str) -> str:
    gene, _, rest = str(variant).partition("_")
    mapped = GENE_ALIASES.get(gene, gene)
    if not rest:
        return mapped
    return f"{mapped}_{rest}"


_AA3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly",
    "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser",
    "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
}


def _stop_name(gene: str, base: str, codon: int) -> str:
    match = _BANG.match(base) or _STOP.match(base)
    if match is None:
        return f"{gene}_p.X{codon}*"
    amino = _AA3.get(match.group(1), "X")
    return f"{gene}_p.{amino}{codon}*"


def frozen_feature_hashes(root: Path) -> dict[str, str]:
    found = {}
    for name in FROZEN_FEATURE_HASHES:
        digest = hashlib.sha256((root / name).read_bytes()).hexdigest()
        found[name] = digest
    return found


def load_eth_mutations(path: Path) -> pd.DataFrame:
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    columns = [
        "UNIQUEID", "GENE", "MUTATION", "IS_NULL", "IS_MINOR", "FRS",
        "INDEL_LENGTH", "AMINO_ACID_NUMBER", "MINOR_MUTATION", "MINOR_READS",
    ]
    genes = ["ethA", "inhA", "fabG1", "ethR", "mshA", "etaA", "mabA"]
    parquet = pq.ParquetFile(path)
    tables = []
    for index in range(parquet.num_row_groups):
        table = parquet.read_row_group(index, columns=columns)
        mask = pc.is_in(table.column("GENE"), value_set=pa.array(genes))
        tables.append(table.filter(mask))
    frame = pa.concat_tables(tables).to_pandas(ignore_metadata=True)
    frame["UNIQUEID"] = frame["UNIQUEID"].astype(str)
    frame["GENE"] = frame["GENE"].map(canonical_gene)
    frame["MUTATION"] = frame["MUTATION"].astype(str)
    return frame


def route_table(mutations: pd.DataFrame) -> pd.DataFrame:
    """One row per input mutation. Nothing is dropped."""
    rows = []
    for record in mutations.itertuples(index=False):
        text = record.MUTATION
        minor = bool(record.IS_MINOR) if pd.notna(record.IS_MINOR) else False
        if minor and isinstance(record.MINOR_MUTATION, str) and record.MINOR_MUTATION:
            text = record.MINOR_MUTATION
        route = parse_route(record.GENE, text)
        rows.append(
            {
                "UNIQUEID": record.UNIQUEID,
                "GENE": route.gene,
                "MUTATION": record.MUTATION,
                "base": route.base,
                "kind": route.kind,
                "codon": route.codon,
                "position": route.position,
                "position_unknown": route.position_unknown,
                "minor_suffix": route.minor_suffix or minor,
                "is_null": bool(record.IS_NULL) if pd.notna(record.IS_NULL) else False,
                "is_minor": minor,
                "minor_reads": float(record.MINOR_READS) if pd.notna(record.MINOR_READS) else np.nan,
                "frs": float(record.FRS) if pd.notna(record.FRS) else np.nan,
                "b1": route.b1,
                "b2": route.b2,
                "promoter_class": route.promoter_class,
            }
        )
    routed = pd.DataFrame(rows)
    if len(routed) != len(mutations):
        raise RuntimeError(f"Routed {len(routed)} rows from {len(mutations)} inputs.")
    missing = ~routed["position"].notna() & ~routed["position_unknown"]
    if bool(missing.any()):
        raise RuntimeError("A routed row has neither a position nor position_unknown.")
    return routed


def stage1_calls(routed: pd.DataFrame, catalogue: EthCatalogue) -> set[str]:
    called: set[str] = set()
    for record in routed.itertuples(index=False):
        if record.is_null:
            continue
        if record.is_minor and not (record.minor_reads == record.minor_reads and record.minor_reads >= 1):
            continue
        route = parse_route(record.GENE, record.base if record.is_minor else record.MUTATION)
        if catalogue.stage1(route, minor=bool(record.is_minor)):
            called.add(str(record.UNIQUEID))
    return called


def load_structure(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path)
    frame["residue"] = frame["residue"].astype(int)
    return frame.set_index("residue")
