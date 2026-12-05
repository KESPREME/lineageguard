"""Score a genotype table with the locked Study H models.

The input is genotypes only. A phenotype, MIC, DST result, or sealed label
is refused. The locked coefficients and tau are not refit.

Stage 1 is the frozen WHO v2 group 1+2 rule plus the ethA loss-of-function
rule in ``features.studyg.EthCatalogue.stage1``. An ethA gene deletion,
including the pipeline's ``large_deletion`` call, sets the locked LoF
feature and does not set a Stage-1 resistant call.

The locked promoter term is the ethA upstream-indel indicator from
``scripts/studyh_freeze.py``. An uncatalogued promoter SNP does not enter
that term. It is counted in ``n_promoter_snp`` and is not treated as a
neutral finding.

Stage-2 flags use score >= tau, which is the comparison that produced the
locked in-sample spend. An exact tie (absolute difference at most 1e-12)
is marked, and ``tie_uniform`` is the seed-20261114 draw for that isolate.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

from core.audit import assert_columns_allowed, assert_table_allowed
from core.errors import BannedInputError, SealedPathError
from core.paths import ROOT, assert_development_path
from eval.studyf import truncation_weight
from eval.studyg_fit import tie_uniforms
from features.blosum62 import blosum62
from features.matrix import passes_allele_frequency
from features.studyg import EthCatalogue, load_structure, parse_route

LOCKED = ROOT / "outputs" / "studyH" / "locked"
MASK = ROOT / "outputs" / "studyH" / "O0" / "mask_cryptic.csv"
STRUCTURE = ROOT / "prereg" / "g_structure" / "AF-P9WNF9-F1_v6_residues.csv"
CATALOGUE = ROOT / "data" / "raw" / "who" / "web_annex_b.bin"
SEED = 20261114
ETH_LENGTH = 489
TIE_ATOL = 1e-12
FRS_MIN = 0.75

SPLIT = [
    "lof",
    "promoter",
    "conv_nonsyn",
    "clade_nonsyn",
    "conv_blosum",
    "clade_blosum",
    "conv_dosage",
    "clade_dosage",
    "conv_min_rsa",
    "clade_min_rsa",
    "conv_min_dist",
    "clade_min_dist",
    "inh_fab",
]
UNSPLIT = ["lof", "promoter", "nonsyn", "blosum", "dosage", "min_rsa", "min_dist", "inh_fab"]

ID_COLUMNS = {"isolate_id", "run", "genome_id"}
CALL_COLUMNS = {"calls", "target_calls"}
LONG_COLUMNS = {"gene", "mutation", "frs", "is_null", "is_minor", "minor_reads"}
OPTIONAL = {"source"}
PHENOTYPE_COLUMNS = {
    "phenotype",
    "binary_phenotype",
    "eth",
    "ethionamide",
    "eth_phenotype",
    "y",
    "y_eth",
    "label",
    "mic",
    "dst",
    "resistant",
    "resistance",
    "outcome",
    "growth",
    "who_phenotype",
}
PHENOTYPE_NAME_PARTS = ("phenotype", "ukmyc", "mic")

SCHEMA = """\
Wide table, one row per isolate (the pilot call list):
  isolate_id,calls
  isolate_id may instead be named run or genome_id. It is read as text.
  calls is a comma-separated list of "gene mutation" tokens, or none.
  Pilot tokens: ethA S266R; fabG1 c-15t; ethA a-11g; ethA 837_ins_ga;
  ethA 1292_del_tc; ethA large_deletion; mshA A187V; none.
  Case is normalized to the CRyPTIC grammar. large_deletion is stored as
  del_1.0. A missing FRS is a consensus call.

Long table, one row per variant. An isolate with no call has one row with
gene and mutation left blank:
  isolate_id,gene,mutation[,frs,is_null,is_minor,minor_reads]
  frs blank: consensus call, kept when not null and not minor.
  numeric frs: the locked features keep the row only when frs >= 0.75.
  Stage 1 does not apply that filter.

Optional column on either table: source (reads or assembly). It is copied
through and is not a feature. No other column is accepted. A phenotype,
MIC, DST, or label column is refused. Genome-wide variants may be included;
genes other than ethA, inhA, fabG1, ethR, and mshA (aliases etaA, mabA)
do not enter the locked score or Stage 1.

Output columns: isolate_id, source, stage1 (R or rule_negative),
stage1_variants, score_fitch, score_unsplit, score_knn, stage2_fitch,
stage2_unsplit, stage2_knn, tie_fitch, tie_unsplit, tie_knn, tie_uniform,
tau, n_input_calls, n_feature_rows, n_promoter_snp, and the locked Fitch
feature columns. stage2 is 1 when score >= tau.
"""


class GenotypeRejected(ValueError):
    """The genotype table is not safe to score."""


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _header(name: str) -> str:
    return "".join(ch.lower() if ch.isalnum() else "_" for ch in name.strip()).strip("_")


def _blank(value: object) -> bool:
    text = str(value).strip()
    return text == "" or text.lower() in {"none", "nan", "na", "."}


def _bool(value: object) -> bool:
    if _blank(value):
        return False
    text = str(value).strip().lower()
    if text in {"false", "0", "no", "f"}:
        return False
    if text in {"true", "1", "yes", "t"}:
        return True
    raise GenotypeRejected(f"Expected a boolean, got {value!r}.")


def _float(value: object) -> float:
    if _blank(value):
        return float("nan")
    try:
        return float(str(value).strip())
    except ValueError as exc:
        raise GenotypeRejected(f"Expected a number, got {value!r}.") from exc


def normalize_mutation(mutation: str) -> str:
    """Map a pilot token onto the CRyPTIC grammar. Unknown tokens are kept."""
    text = str(mutation).strip()
    suffix = ""
    if ":" in text:
        head, tail = text.rsplit(":", 1)
        if tail.isdigit():
            text, suffix = head, f":{tail}"
    if text.lower() == "large_deletion":
        return "del_1.0" + suffix
    parts = text.split("_")
    if len(parts) == 3 and parts[1].lower() in {"ins", "del"} and parts[2].isalpha():
        return f"{parts[0]}_{parts[1].lower()}_{parts[2].lower()}" + suffix
    if len(text) >= 2 and text[0].isalpha() and text[-1].isalpha() and text[1:-1].isdigit():
        return text[0].upper() + text[1:-1] + text[-1].upper() + suffix
    if len(text) >= 2 and text[0].isalpha() and text[-1] == "*" and text[1:-1].isdigit():
        return text[0].upper() + text[1:] + suffix
    if len(parts) == 2 and parts[0].lower() == "del":
        return "del_" + parts[1] + suffix
    letters = [ch for ch in text if ch.isalpha()]
    digits = [ch for ch in text if ch.isdigit() or ch == "-"]
    if len(letters) == 2 and digits and all(ch in "acgtACGT" for ch in letters):
        return text.lower() + suffix
    return text + suffix


def _refuse_name(path: Path) -> None:
    assert_development_path(path)
    assert_table_allowed(path)
    lowered = path.name.lower()
    if any(part in lowered for part in PHENOTYPE_NAME_PARTS):
        raise GenotypeRejected(f"{path.name} looks like a phenotype file and was not read.")


def _split_calls(cell: object) -> list[tuple[str, str]]:
    if _blank(cell):
        return []
    found = []
    for piece in str(cell).split(","):
        piece = piece.strip()
        if _blank(piece):
            continue
        bits = piece.split()
        if len(bits) != 2:
            raise GenotypeRejected(f"Call {piece!r} is not 'gene mutation'.")
        found.append((bits[0], normalize_mutation(bits[1])))
    return found


def read_genotypes(path: Path) -> pd.DataFrame:
    """Return one row per variant. Blank gene and mutation mark an isolate with no call."""
    _refuse_name(path)
    sample = path.read_bytes()[:4096]
    first = sample.splitlines()[0] if sample else b""
    separator = "\t" if b"\t" in first and b"," not in first else ","
    raw = pd.read_csv(path, dtype=str, sep=separator, keep_default_na=False)
    if raw.shape[1] == 0:
        raise GenotypeRejected("The genotype table has no columns.")
    rename = {}
    seen = {}
    for column in raw.columns:
        key = _header(str(column))
        if key in seen:
            raise GenotypeRejected(f"Repeated column {column!r}.")
        seen[key] = column
        rename[column] = key
    frame = raw.rename(columns=rename)
    assert_columns_allowed(list(frame.columns), purpose="external scoring")
    blocked = sorted(
        column
        for column in frame.columns
        if column in PHENOTYPE_COLUMNS or "phenotype" in column
    )
    if blocked:
        raise GenotypeRejected(f"Refusing phenotype columns: {blocked}.")
    unknown = sorted(set(frame.columns) - ID_COLUMNS - CALL_COLUMNS - LONG_COLUMNS - OPTIONAL)
    if unknown:
        raise GenotypeRejected(f"Columns are not in the genotype schema: {unknown}.")
    ids = [column for column in frame.columns if column in ID_COLUMNS]
    if len(ids) != 1:
        raise GenotypeRejected("The table needs exactly one of isolate_id, run, or genome_id.")
    frame = frame.rename(columns={ids[0]: "isolate_id"})
    if frame["isolate_id"].map(_blank).any():
        raise GenotypeRejected("An isolate id is blank. Genome ids are read as text and are not filled in.")
    wide = [column for column in frame.columns if column in CALL_COLUMNS]
    long = "gene" in frame.columns or "mutation" in frame.columns
    if wide and long:
        raise GenotypeRejected("Use either the calls column or gene and mutation, not both.")
    if not wide and not {"gene", "mutation"} <= set(frame.columns):
        raise GenotypeRejected("Expected a calls column, or gene and mutation columns.")
    rows = []
    if wide:
        call_column = wide[0]
        if frame["isolate_id"].duplicated().any():
            raise GenotypeRejected("A wide table has one row per isolate.")
        for record in frame.itertuples(index=False):
            calls = _split_calls(getattr(record, call_column))
            source = getattr(record, "source", "")
            if not calls:
                rows.append(_row(record.isolate_id, "", "", source))
            for gene, mutation in calls:
                rows.append(_row(record.isolate_id, gene, mutation, source))
    else:
        occupied: dict[str, bool] = {}
        for record in frame.itertuples(index=False):
            gene = "" if _blank(record.gene) else str(record.gene).strip()
            mutation = "" if _blank(record.mutation) else normalize_mutation(str(record.mutation).strip())
            if (gene == "") != (mutation == ""):
                raise GenotypeRejected(f"{record.isolate_id} has a gene without a mutation, or the reverse.")
            present = gene != ""
            if record.isolate_id in occupied and occupied[record.isolate_id] != present:
                raise GenotypeRejected(f"{record.isolate_id} mixes a no-call row with a variant row.")
            occupied[record.isolate_id] = present or occupied.get(record.isolate_id, False)
            frs = _float(getattr(record, "frs", ""))
            is_null = _bool(getattr(record, "is_null", ""))
            is_minor = _bool(getattr(record, "is_minor", ""))
            minor_reads = _float(getattr(record, "minor_reads", ""))
            source = getattr(record, "source", "")
            rows.append(_row(record.isolate_id, gene, mutation, source, frs, is_null, is_minor, minor_reads))
    if not rows:
        raise GenotypeRejected("The genotype table has no isolates.")
    return pd.DataFrame(rows)


def _row(isolate: str, gene: str, mutation: str, source: str, frs: float = float("nan"), is_null: bool = False, is_minor: bool = False, minor_reads: float = float("nan")) -> dict:
    return {
        "isolate_id": str(isolate).strip(),
        "gene": gene,
        "mutation": mutation,
        "frs": frs,
        "is_null": is_null,
        "is_minor": is_minor,
        "minor_reads": minor_reads,
        "source": "" if _blank(source) else str(source).strip(),
    }


def load_mask(path: Path) -> tuple[set[str], set[str], str]:
    _refuse_name(path)
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    needed = {"allele", "clade_restricted_fitch", "clade_restricted_knn"}
    missing = needed - set(frame.columns)
    if missing:
        raise GenotypeRejected(f"The mask is missing columns: {sorted(missing)}.")
    def alleles(column: str) -> set[str]:
        flags = frame[column].str.strip().str.lower().isin({"1", "true", "t", "yes"})
        return set(frame.loc[flags, "allele"].astype(str))
    return alleles("clade_restricted_fitch"), alleles("clade_restricted_knn"), _sha256(path)


def load_models(directory: Path) -> tuple[dict, dict]:
    _refuse_name(directory / "lock.json")
    lock = json.loads((directory / "lock.json").read_text())
    payloads = {}
    digests = {}
    for name in ("model_fitch.joblib", "model_unsplit.joblib", "model_knn.joblib"):
        path = directory / name
        _refuse_name(path)
        digest = _sha256(path)
        expected = lock.get("sha256", {}).get(name)
        if digest != expected:
            raise GenotypeRejected(f"{name} sha256 {digest} does not match the locked hash.")
        payload = joblib.load(path)
        payloads[name.split(".")[0].replace("model_", "")] = payload
        digests[name] = digest
    tau = float(payloads["fitch"]["tau"])
    if any(float(payload["tau"]) != tau for payload in payloads.values()):
        raise GenotypeRejected("The locked model files do not carry the same tau.")
    if float(lock["tau"]) != tau:
        raise GenotypeRejected("lock.json tau does not match the model files.")
    if list(payloads["fitch"]["columns"]) != SPLIT or list(payloads["knn"]["columns"]) != SPLIT:
        raise GenotypeRejected("The locked split columns changed.")
    if list(payloads["unsplit"]["columns"]) != UNSPLIT:
        raise GenotypeRejected("The locked unsplit columns changed.")
    return payloads, {"tau": tau, "sha256": digests, "label": str(payloads["fitch"]["label"])}


def feature_frame(genotypes: pd.DataFrame, restricted: set[str], structure: pd.DataFrame, tokens: set[tuple[str, str]]) -> pd.DataFrame:
    """Locked design matrix. The arithmetic matches scripts/studyh_freeze.py."""
    isolates = list(dict.fromkeys(genotypes["isolate_id"].tolist()))
    index = {sample: i for i, sample in enumerate(isolates)}
    n = len(isolates)
    rows = {name: np.zeros(n) for name in SPLIT}
    rsa_conv = np.full(n, np.inf)
    rsa_clade = np.full(n, np.inf)
    dist_conv = np.full(n, np.inf)
    dist_clade = np.full(n, np.inf)
    used = np.zeros(n, dtype=int)
    promoter_snps = np.zeros(n, dtype=int)
    inputs = np.zeros(n, dtype=int)
    for record in genotypes.itertuples(index=False):
        slot = index[str(record.isolate_id)]
        if record.gene == "" and record.mutation == "":
            continue
        inputs[slot] += 1
        route = parse_route(str(record.gene), str(record.mutation))
        if record.is_null or record.is_minor:
            continue
        frs = float(record.frs) if record.frs == record.frs else float("nan")
        if not passes_allele_frequency(frs, False, False, FRS_MIN):
            continue
        if route.kind == "promoter" and route.gene in {"ethA", "inhA", "fabG1"}:
            promoter_snps[slot] += 1
        contributed = False
        if route.gene == "ethA" and route.kind in {"nonsense", "frameshift", "start_loss", "gene_deletion"}:
            rows["lof"][slot] += truncation_weight(
                route.codon, ETH_LENGTH, start_loss=route.kind == "start_loss" or route.codon is None
            )
            contributed = True
        if route.gene == "ethA" and route.kind == "upstream_indel":
            rows["promoter"][slot] = 1.0
            contributed = True
        if route.gene in {"inhA", "fabG1"} and route.kind in {"missense", "inframe_indel"} and (route.gene, route.base) not in tokens:
            rows["inh_fab"][slot] += 1.0
            contributed = True
        if route.gene == "ethA" and route.kind in {"missense", "inframe_indel"} and (route.gene, route.base) not in tokens:
            clade = route.base in restricted
            prefix = "clade" if clade else "conv"
            rows[f"{prefix}_nonsyn"][slot] += 1.0
            contributed = True
            if route.kind == "missense" and len(route.base) >= 2:
                amino = blosum62(route.base[0], route.base[-1])
                rows[f"{prefix}_blosum"][slot] += 0.0 if amino is None else float(amino)
                rows[f"{prefix}_dosage"][slot] += 1.0 if frs != frs else frs
            if route.codon is not None and int(route.codon) in structure.index:
                rsa = float(structure.loc[int(route.codon), "rsa"])
                dist = float(structure.loc[int(route.codon), "ca_distance_to_binding_site_A"])
                target_rsa = rsa_clade if clade else rsa_conv
                target_dist = dist_clade if clade else dist_conv
                target_rsa[slot] = min(target_rsa[slot], rsa)
                target_dist[slot] = min(target_dist[slot], dist)
        if contributed:
            used[slot] += 1
    for target, source in (
        ("conv_min_rsa", rsa_conv),
        ("clade_min_rsa", rsa_clade),
        ("conv_min_dist", dist_conv),
        ("clade_min_dist", dist_clade),
    ):
        present = np.isfinite(source)
        rows[target][present] = source[present]
    frame = pd.DataFrame(rows)
    frame.insert(0, "isolate_id", isolates)
    frame["nonsyn"] = frame["conv_nonsyn"] + frame["clade_nonsyn"]
    frame["blosum"] = frame["conv_blosum"] + frame["clade_blosum"]
    frame["dosage"] = frame["conv_dosage"] + frame["clade_dosage"]
    both_rsa = np.minimum(np.where(np.isfinite(rsa_conv), rsa_conv, np.inf), np.where(np.isfinite(rsa_clade), rsa_clade, np.inf))
    both_dist = np.minimum(np.where(np.isfinite(dist_conv), dist_conv, np.inf), np.where(np.isfinite(dist_clade), dist_clade, np.inf))
    frame["min_rsa"] = np.where(np.isfinite(both_rsa), both_rsa, 0.0)
    frame["min_dist"] = np.where(np.isfinite(both_dist), both_dist, 0.0)
    frame["n_input_calls"] = inputs
    frame["n_feature_rows"] = used
    frame["n_promoter_snp"] = promoter_snps
    return frame


def decision_scores(payload: dict, frame: pd.DataFrame) -> np.ndarray:
    columns = list(payload["columns"])
    values = frame[columns].to_numpy(dtype=float)
    center = np.asarray(payload["center"], dtype=float)
    scale = np.asarray(payload["scale"], dtype=float)
    return np.asarray(payload["model"].decision_function((values - center) / scale), dtype=float)


def stage1_hits(genotypes: pd.DataFrame, catalogue: EthCatalogue) -> dict[str, list[str]]:
    hits: dict[str, list[str]] = {sample: [] for sample in dict.fromkeys(genotypes["isolate_id"].tolist())}
    for record in genotypes.itertuples(index=False):
        if record.gene == "" or record.is_null:
            continue
        if record.is_minor and not (record.minor_reads == record.minor_reads and float(record.minor_reads) >= 1):
            continue
        route = parse_route(str(record.gene), str(record.mutation))
        if catalogue.stage1(route, minor=bool(record.is_minor)):
            hits[str(record.isolate_id)].append(f"{route.gene} {route.base}")
    return hits


def score_table(genotypes: pd.DataFrame, mask: Path, model_dir: Path) -> tuple[pd.DataFrame, dict]:
    fitch_alleles, knn_alleles, mask_hash = load_mask(mask)
    payloads, meta = load_models(model_dir)
    catalogue = EthCatalogue.load(assert_development_path(CATALOGUE))
    structure = load_structure(assert_development_path(STRUCTURE))
    fitch = feature_frame(genotypes, fitch_alleles, structure, catalogue.tokens)
    knn = feature_frame(genotypes, knn_alleles, structure, catalogue.tokens)
    tau = float(meta["tau"])
    scores = {
        "fitch": decision_scores(payloads["fitch"], fitch),
        "unsplit": decision_scores(payloads["unsplit"], fitch),
        "knn": decision_scores(payloads["knn"], knn),
    }
    hits = stage1_hits(genotypes, catalogue)
    uniforms = tie_uniforms(fitch["isolate_id"].to_numpy(), SEED)
    sources = genotypes.groupby("isolate_id", sort=False)["source"].agg(lambda values: next((item for item in values if item), ""))
    out = fitch.copy()
    out["source"] = out["isolate_id"].map(sources).fillna("")
    out["stage1_variants"] = out["isolate_id"].map(lambda sample: ";".join(hits[sample]))
    out["stage1"] = np.where(out["stage1_variants"].ne(""), "R", "rule_negative")
    for name, values in scores.items():
        out[f"score_{name}"] = values
        out[f"tie_{name}"] = np.abs(values - tau) <= TIE_ATOL
        out[f"stage2_{name}"] = (values >= tau).astype(int)
    out["tie_uniform"] = uniforms
    out["tau"] = tau
    front = [
        "isolate_id",
        "source",
        "stage1",
        "stage1_variants",
        "score_fitch",
        "score_unsplit",
        "score_knn",
        "stage2_fitch",
        "stage2_unsplit",
        "stage2_knn",
        "tie_fitch",
        "tie_unsplit",
        "tie_knn",
        "tie_uniform",
        "tau",
        "n_input_calls",
        "n_feature_rows",
        "n_promoter_snp",
    ]
    ordered = front + [column for column in out.columns if column not in front]
    meta = {
        **meta,
        "mask_sha256": mask_hash,
        "n_isolates": int(len(out)),
        "stage1_r": int((out["stage1"] == "R").sum()),
        "phenotype": "not read",
        "fitch_restricted_alleles": sorted(fitch_alleles),
        "knn_restricted_alleles": sorted(knn_alleles),
    }
    return out[ordered], meta


def write_scores(frame: pd.DataFrame, destination: str) -> None:
    kwargs = {"index": False, "float_format": "%.17g", "quoting": csv.QUOTE_NONNUMERIC}
    if destination == "-":
        frame.to_csv(sys.stdout, **kwargs)
    else:
        path = Path(destination)
        _refuse_name(path)
        frame.to_csv(path, **kwargs)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Score external genotypes with the locked Study H models. No phenotype is read.")
    parser.add_argument("genotypes", nargs="?", help="Per-isolate genotype CSV or TSV.")
    parser.add_argument("--out", default="-", help="Output CSV path, or - for stdout.")
    parser.add_argument("--mask", default=str(MASK), help="Clade-restriction mask CSV.")
    parser.add_argument("--model-dir", default=str(LOCKED), help="Directory with the locked joblibs and lock.json.")
    parser.add_argument("--schema", action="store_true", help="Print the input schema and exit.")
    args = parser.parse_args(argv)
    if args.schema:
        print(SCHEMA, end="")
        return 0
    if not args.genotypes:
        parser.error("a genotype table is required")
    try:
        genotypes = read_genotypes(Path(args.genotypes))
        scored, meta = score_table(genotypes, Path(args.mask), Path(args.model_dir))
    except (GenotypeRejected, SealedPathError, BannedInputError) as exc:
        print(f"score_external: {exc}", file=sys.stderr)
        return 2
    write_scores(scored, args.out)
    print(json.dumps(meta), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
