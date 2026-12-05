"""Study F dev runner. Refuses to fit unless the tag studyF-plan exists.

Hyperparameters and the B4/B5 choice use source rows only. Target labels are
used for scoring. No sealed path is read. ESM-2 is attempted only when torch
is already importable; otherwise B4 is skipped and the claim is dropped.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import yaml
from scipy.special import expit

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.paths import RAW, assert_development_path  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from data_build.dedup import deduplicate  # noqa: E402
from data_build.io_tables import read_table  # noqa: E402
from data_build.labels import build_labels  # noqa: E402
from eval.metrics import brier  # noqa: E402
from eval.studyd import cv_folds  # noqa: E402
from eval.studye import (  # noqa: E402
    category_table,
    essential_agreement,
    fit_source_ordinal,
    median_category,
    observation_span,
    predict_probs,
)
from eval.studyf import (  # noqa: E402
    CLADE_MIN_GROUP,
    clade_marker,
    fisher_catalogued,
    operating_point,
    rule_specificity,
    safe_auprc,
    safe_auroc,
    site_resample_delta,
    site_resample_value,
    truncation_weight,
    wild_sensitivity_delta,
)
from features.blosum62 import blosum62  # noqa: E402
from features.catalogue import load_graded_list_named  # noqa: E402
from features.consequence import coding_codon, consequence, is_confident_call, parse_protein  # noqa: E402
from features.matrix import passes_allele_frequency  # noqa: E402
from models.logistic import fit_logistic  # noqa: E402
from scripts.stage2_pilot import _mutations  # noqa: E402
from scripts.studye_run import _log_bounds, _wells  # noqa: E402

OUT = ROOT / "outputs" / "stage11"
DRUGS = ("ETH", "CFZ", "BDQ")
RUNGS_NO_ESM = ("B0", "B1", "B2", "B3", "B5")
RUNGS_WITH_ESM = ("B0", "B1", "B2", "B3", "B4", "B5")
FAMILIES = ("logistic", "lightgbm")
ESM_CHECKPOINT = "facebook/esm2_t12_35M_UR50D"
CODE11 = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def _require_plan_tag() -> None:
    try:
        subprocess.check_output(["git", "rev-parse", "studyF-plan"], cwd=ROOT, stderr=subprocess.DEVNULL)
    except subprocess.CalledProcessError as exc:
        raise SystemExit("Refusing: tag studyF-plan is missing.") from exc


def _translate(dna: str) -> str:
    protein = []
    for index in range(0, len(dna) - 2, 3):
        amino = CODE11.get(dna[index : index + 3], "X")
        if amino == "*":
            break
        protein.append(amino)
    return "".join(protein)


def _proteins(genes: list[str]) -> dict[str, str]:
    from features.who_map import load_genome

    genome = load_genome(assert_development_path(RAW / "cryptic" / "NC_000962.3.fasta"))
    inventory = json.loads((ROOT / "outputs" / "stage6" / "inventory.json").read_text(encoding="utf-8"))
    coordinates = {}
    for drug in ("ETH", "CFZ", "BDQ"):
        for gene, spec in inventory["drugs"][drug]["gene_coordinates"].items():
            coord = spec.get("coordinates")
            if isinstance(coord, dict):
                coordinates[gene] = coord
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    for group in study.get("loci", {}).values():
        for entry in group:
            coordinates.setdefault(entry["gene"], entry)
    proteins = {}
    complement = str.maketrans("ACGT", "TGCA")
    for gene in genes:
        coord = coordinates.get(gene)
        if not isinstance(coord, dict):
            continue
        seq = genome[int(coord["start"]) - 1 : int(coord["end"])]
        if str(coord["strand"]) == "-":
            seq = seq.translate(complement)[::-1]
        protein = _translate(seq)
        # GTG and TTG are valid bacterial starts. CRyPTIC annotates the encoded
        # residue, so a GTG start stays V rather than being rewritten as M.
        if protein and "X" not in protein:
            proteins[gene] = protein
    return proteins


def _esm_llr(frame: pd.DataFrame, proteins: dict[str, str]) -> dict[str, float]:
    """Masked-marginal log-likelihood ratio, alt minus reference. Label-free."""
    import torch
    from transformers import AutoTokenizer, EsmForMaskedLM

    tokenizer = AutoTokenizer.from_pretrained(ESM_CHECKPOINT)
    model = EsmForMaskedLM.from_pretrained(ESM_CHECKPOINT)
    model.eval()
    wanted = {}
    for record in frame.itertuples(index=False):
        if record.kind != "missense" or record.gene not in proteins:
            continue
        parsed_codon = record.codon
        if parsed_codon is None or (isinstance(parsed_codon, float) and np.isnan(parsed_codon)):
            continue
        codon = int(parsed_codon)
        protein = proteins[record.gene]
        if codon < 1 or codon > len(protein):
            continue
        reference = protein[codon - 1]
        mutation = str(record.mutation)
        if len(mutation) < 3 or mutation[0] != reference:
            continue
        alternate = mutation[-1]
        wanted[record.variant] = (record.gene, codon, reference, alternate)
    by_gene: dict[str, list[tuple[str, int, str, str]]] = {}
    for variant, payload in wanted.items():
        by_gene.setdefault(payload[0], []).append((variant, payload[1], payload[2], payload[3]))
    scores = {}
    for gene, rows in by_gene.items():
        protein = proteins[gene]
        text = " ".join(protein)
        base = tokenizer(text, return_tensors="pt")
        for start in range(0, len(rows), 8):
            batch_rows = rows[start : start + 8]
            input_ids = base["input_ids"].repeat(len(batch_rows), 1)
            attention = base["attention_mask"].repeat(len(batch_rows), 1)
            positions = []
            for index, (_variant, codon, _reference, _alternate) in enumerate(batch_rows):
                input_ids[index, codon] = tokenizer.mask_token_id
                positions.append(codon)
            with torch.no_grad():
                logits = model(input_ids=input_ids, attention_mask=attention).logits
            log_probs = torch.log_softmax(logits, dim=-1)
            for index, (variant, codon, reference, alternate) in enumerate(batch_rows):
                ref_id = tokenizer.convert_tokens_to_ids(reference)
                alt_id = tokenizer.convert_tokens_to_ids(alternate)
                if ref_id is None or alt_id is None:
                    continue
                scores[variant] = float(log_probs[index, codon, alt_id] - log_probs[index, codon, ref_id])
        print("esm", gene, len(rows), flush=True)
    return scores


def _lengths(plan: dict) -> dict[str, int]:
    inventory = json.loads((ROOT / "outputs" / "stage6" / "inventory.json").read_text(encoding="utf-8"))
    found = {}
    for drug in ("ETH", "CFZ", "BDQ"):
        for gene, spec in inventory["drugs"][drug]["gene_coordinates"].items():
            coord = spec.get("coordinates")
            if isinstance(coord, dict):
                found[gene] = (int(coord["end"]) - int(coord["start"]) + 1) // 3
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    for group in study.get("loci", {}).values():
        for entry in group:
            if entry["gene"] == "fabG1" and "fabG1" not in found:
                found["fabG1"] = (int(entry["end"]) - int(entry["start"]) + 1) // 3
    for genes in plan["genes"].values():
        if isinstance(genes, list):
            for gene in genes:
                found.setdefault(gene, 0)
    return found


def _cohort(drug: str, ecoff: float):
    phenotypes = read_table(assert_development_path(RAW / "cryptic" / "UKMYC_PHENOTYPES.parquet"))
    plates = read_table(assert_development_path(RAW / "cryptic" / "UKMYC_PLATES.parquet"))
    genomes = read_table(assert_development_path(RAW / "cryptic" / "GENOMES.parquet"))
    wgs = read_table(assert_development_path(RAW / "cryptic" / "WGS_SAMPLES.parquet"))
    labels, counts = build_labels(phenotypes, plates, genomes, drug, ecoff)
    cohort, dedup_counts = deduplicate(labels, wgs)
    counts.update(dedup_counts)
    return cohort.reset_index(drop=True), counts


def _calls(cohort: pd.DataFrame, genes: list[str]):
    mutations = _mutations(genes, set(cohort["UNIQUEID"].astype(str)))
    index = {sample: i for i, sample in enumerate(cohort["UNIQUEID"].astype(str))}
    rows = []
    for record in mutations.itertuples(index=False):
        row = index.get(str(record.UNIQUEID))
        if row is None:
            continue
        mutation = str(record.MUTATION)
        if not is_confident_call(mutation):
            continue
        frs = float(record.FRS) if pd.notna(record.FRS) else float("nan")
        if not passes_allele_frequency(frs, bool(record.IS_NULL), bool(record.IS_MINOR), 0.75):
            continue
        indel = float(record.INDEL_LENGTH) if pd.notna(record.INDEL_LENGTH) else None
        kind = consequence(mutation, indel_length=indel)
        if kind == "other":
            continue
        parsed = parse_protein(mutation)
        amino = record.AMINO_ACID_NUMBER if pd.notna(record.AMINO_ACID_NUMBER) else None
        codon = coding_codon(mutation, amino)
        if kind == "synonymous":
            # Kept only for the leaky reference. Not a model feature.
            rows.append(
                {
                    "row": row,
                    "gene": str(record.GENE),
                    "mutation": mutation,
                    "kind": kind,
                    "codon": codon,
                    "blosum": None,
                    "dosage": 1.0 if frs != frs else frs,
                    "reference_only": True,
                }
            )
            continue
        score = None
        if kind == "missense" and parsed is not None:
            score = blosum62(parsed[0], parsed[2])
        rows.append(
            {
                "row": row,
                "gene": str(record.GENE),
                "mutation": mutation,
                "kind": kind,
                "codon": codon,
                "blosum": score,
                "dosage": 1.0 if frs != frs else frs,
                "reference_only": False,
            }
        )
    frame = pd.DataFrame(rows)
    if frame.empty:
        return frame, frame
    frame["variant"] = frame["gene"] + ":" + frame["mutation"]
    frame = frame.sort_values("dosage").drop_duplicates(["row", "variant"], keep="last")
    frame = frame.reset_index(drop=True)
    model = frame.loc[~frame["reference_only"]].reset_index(drop=True)
    return model, frame


def _study_loci(genes: list[str]):
    from features.alleles import Locus

    inventory = json.loads((ROOT / "outputs" / "stage6" / "inventory.json").read_text(encoding="utf-8"))
    coordinates = {}
    for drug in ("ETH", "CFZ", "BDQ"):
        for gene, spec in inventory["drugs"][drug]["gene_coordinates"].items():
            coord = spec.get("coordinates")
            if isinstance(coord, dict):
                coordinates[gene] = coord
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text(encoding="utf-8"))
    for group in study.get("loci", {}).values():
        for entry in group:
            coordinates.setdefault(entry["gene"], entry)
    loci = {}
    for gene in genes:
        coord = coordinates.get(gene)
        if isinstance(coord, dict):
            loci[gene] = Locus(gene, int(coord["start"]), int(coord["end"]), str(coord["strand"]))
    return loci


def _leaky_mask(frame: pd.DataFrame, drug: str, who_name: str, genes: list[str], n_rows: int) -> tuple[np.ndarray, dict]:
    """Isolates carrying a reconstructed WHO v2 grade 1 or 2 allele.

    The mask is a reference. It is not a model feature. Ambiguous ``X`` codon
    rows are not treated as stops.
    """
    from features.cryptic_key import call_matches_classified, classify_who_variant
    from features.who_map import load_genome

    catalogue = load_graded_list_named(
        assert_development_path(RAW / "who" / "web_annex_b.bin"),
        {who_name: drug},
    )
    grades = catalogue["grade_2nd_reconstructed"].astype(str)
    keep = catalogue[grades.isin(["1", "2"])]
    loci = _study_loci(genes)
    genome = load_genome(assert_development_path(RAW / "cryptic" / "NC_000962.3.fasta"))
    tokens = set()
    ter = set()
    lof = set()
    starts = set()
    for variant in keep["who_variant"].astype(str):
        classified = classify_who_variant(variant, loci, genome)
        if classified["token"] is not None:
            tokens.add(classified["token"])
        if classified["ter_codon"] is not None:
            ter.add(classified["ter_codon"])
        if classified["lof"] is not None:
            lof.add(classified["lof"])
        if classified["start"] is not None:
            starts.add(classified["start"])
    call = np.zeros(n_rows, dtype=bool)
    matched_keys = set()
    present = []
    if not frame.empty:
        for record in frame.itertuples(index=False):
            pair = (str(record.gene), str(record.mutation))
            raw_codon = record.codon
            if raw_codon is None or (isinstance(raw_codon, float) and raw_codon != raw_codon):
                codon = None
            else:
                codon = int(raw_codon)
            present.append((str(record.gene), str(record.mutation), str(record.kind), codon))
            hit = pair in tokens
            if (str(record.gene), codon) in ter and record.kind in {"frameshift", "inframe_indel"}:
                hit = True
            if str(record.gene) in lof and record.kind in {"nonsense", "frameshift", "start_loss"}:
                hit = True
            if str(record.gene) in starts and record.kind == "start_loss":
                hit = True
            if hit:
                call[int(record.row)] = True
                matched_keys.add(pair)
    present = list(dict.fromkeys(present))
    matched_by = {"token": 0, "ter_codon": 0, "lof": 0, "start": 0}
    unparsed = []
    absent = []
    matched_variants = []
    for variant in keep["who_variant"].astype(str):
        classified = classify_who_variant(variant, loci, genome)
        if classified["token"] is None and classified["ter_codon"] is None and classified["lof"] is None and classified["start"] is None:
            unparsed.append(variant)
            continue
        hit_class = None
        for gene, mutation, kind, codon in present:
            if not call_matches_classified(gene, mutation, kind, codon, classified):
                continue
            if classified["token"] is not None and (gene, mutation) == classified["token"]:
                hit_class = "token"
            elif classified["ter_codon"] is not None and codon is not None and (gene, codon) == classified["ter_codon"]:
                hit_class = "ter_codon"
            elif classified["lof"] is not None and gene == classified["lof"]:
                hit_class = "lof"
            elif classified["start"] is not None and gene == classified["start"]:
                hit_class = "start"
            break
        if hit_class is None:
            absent.append(variant)
            continue
        matched_by[hit_class] += 1
        matched_variants.append(variant)
    audit = {
        "grade12_rows": int(len(keep)),
        "exact_tokens": len(tokens),
        "ter_codons": len(ter),
        "lof_genes": sorted(lof),
        "start_genes": sorted(starts),
        "matched_cryptic_tokens": len(matched_keys),
        "catalogue_keys_matched": len(matched_variants),
        "catalogue_keys_absent": len(absent),
        "catalogue_keys_unparsed": len(unparsed),
        "matched_by": matched_by,
        "matched_variants": sorted(matched_variants),
        "absent_variants": sorted(absent),
        "unparsed_variants": sorted(unparsed),
    }
    return call, audit


def _clade_and_catalogue(frame: pd.DataFrame, source: np.ndarray, y: np.ndarray, lineage: np.ndarray, sublineage: np.ndarray):
    is_source = np.zeros(len(y), dtype=bool)
    is_source[source] = True
    source_n = int(len(source))
    source_resistant = int(y[source].sum())
    catalogued = set()
    clade = set()
    carrier_count = {}
    grouped = {variant: np.asarray(part["row"].to_numpy(), dtype=int) for variant, part in frame.groupby("variant")}
    lineage_levels = [level for level in sorted(set(lineage[source])) if level]
    sub_levels = [level for level in sorted(set(sublineage[source].astype(str))) if level and level != "nan"]
    for variant, carriers in grouped.items():
        carriers = np.unique(carriers)
        src = carriers[is_source[carriers]]
        carrier_count[variant] = int(len(src))
        marker = False
        for level in lineage_levels:
            group = source[lineage[source] == level]
            outside = source[lineage[source] != level]
            inside_n = int(np.isin(src, group).sum()) if len(group) else 0
            outside_n = int(np.isin(src, outside).sum()) if len(outside) else 0
            if clade_marker(inside_n, len(group), outside_n, len(outside), min_group=CLADE_MIN_GROUP):
                marker = True
                break
        if not marker:
            for level in sub_levels:
                group = source[sublineage[source].astype(str) == level]
                outside = source[sublineage[source].astype(str) != level]
                inside_n = int(np.isin(src, group).sum()) if len(group) else 0
                outside_n = int(np.isin(src, outside).sum()) if len(outside) else 0
                if clade_marker(inside_n, len(group), outside_n, len(outside), min_group=CLADE_MIN_GROUP):
                    marker = True
                    break
        if marker:
            clade.add(variant)
            continue
        resistant = int(y[src].sum()) if len(src) else 0
        if fisher_catalogued(len(src), resistant, source_n, source_resistant):
            catalogued.add(variant)
    return catalogued, clade, carrier_count


def _matrix(frame, n, genes, lengths, expert, catalogued, clade, carrier_count, drug, llr):
    catalogue_names = sorted(catalogued)
    name_index = {name: i for i, name in enumerate(catalogue_names)}
    gene_index = {gene: i for i, gene in enumerate(genes)}
    cat = np.zeros((n, max(len(catalogue_names), 1)), dtype=float)
    lof = np.zeros((n, len(genes)), dtype=float)
    miss = np.zeros((n, len(genes)), dtype=float)
    blosum = np.zeros((n, len(genes)), dtype=float)
    dosage = np.zeros((n, len(genes)), dtype=float)
    promoter = np.zeros((n, 2), dtype=float)
    esm = np.zeros((n, len(genes)), dtype=float)
    promoter_genes = {"inhA": 0, "fabG1": 1}
    missing_codon = 0
    for record in frame.itertuples(index=False):
        if record.variant in clade:
            continue
        row = int(record.row)
        gene_i = gene_index.get(record.gene)
        if gene_i is None:
            continue
        if record.variant in name_index:
            cat[row, name_index[record.variant]] = 1.0
        truncating = record.kind in {"nonsense", "frameshift", "start_loss"}
        if truncating and record.gene in expert:
            weight = truncation_weight(
                None if record.codon is None or (isinstance(record.codon, float) and np.isnan(record.codon)) else int(record.codon),
                int(lengths.get(record.gene, 0)),
                start_loss=record.kind == "start_loss" or record.codon is None or (isinstance(record.codon, float) and np.isnan(record.codon)),
            )
            if record.codon is None or (isinstance(record.codon, float) and np.isnan(record.codon)):
                missing_codon += 1
            lof[row, gene_i] += weight
        rare = carrier_count.get(record.variant, 0) < 5 and record.variant not in catalogued
        if rare and record.kind == "missense":
            miss[row, gene_i] += 1.0
            if record.blosum is not None and record.blosum == record.blosum:
                blosum[row, gene_i] += float(record.blosum)
            dosage[row, gene_i] += float(record.dosage)
            if record.variant in llr:
                esm[row, gene_i] += float(llr[record.variant])
        if rare and record.kind == "promoter" and record.gene in promoter_genes:
            promoter[row, promoter_genes[record.gene]] += 1.0
    expert_indicator = (lof.sum(axis=1) > 0).astype(float).reshape(-1, 1)
    blocks = {
        "catalogue": cat[:, : len(catalogue_names)] if catalogue_names else np.zeros((n, 0)),
        "expert": expert_indicator,
        "lof": lof,
        "miss": miss,
        "blosum": blosum,
        "dosage": dosage,
        "promoter": promoter if drug == "ETH" else np.zeros((n, 0)),
        "esm": esm if llr else np.zeros((n, 0)),
    }
    if drug in {"CFZ", "BDQ"}:
        rv = lof[:, gene_index["Rv0678"]] + miss[:, gene_index["Rv0678"]]
        pump = ((lof[:, gene_index["mmpL5"]] + lof[:, gene_index["mmpS5"]]) > 0).astype(float)
        blocks["gate"] = (rv * (1.0 - pump)).reshape(-1, 1)
    else:
        blocks["gate"] = np.zeros((n, 0))
    return blocks, missing_codon, catalogue_names


def _rung_matrix(blocks: dict, rung: str, with_gate: bool = False) -> np.ndarray:
    parts = [blocks["catalogue"], blocks["expert"]]
    if rung in {"B1", "B2", "B3", "B4", "B5"}:
        parts.append(blocks["lof"])
    if rung in {"B2", "B3", "B4", "B5"}:
        parts.extend([blocks["miss"], blocks["promoter"]])
    if rung in {"B3", "B4", "B5"}:
        parts.append(blocks["blosum"])
    if rung in {"B4", "B5"} and blocks["esm"].size:
        parts.append(blocks["esm"])
    if rung == "B5":
        parts.append(blocks["dosage"])
    if with_gate:
        parts.append(blocks["gate"])
    usable = [part for part in parts if part.size]
    if not usable:
        return np.zeros((len(blocks["expert"]), 1))
    return np.column_stack(usable)


def _scale(X: np.ndarray, continuous_from: int, source: np.ndarray) -> np.ndarray:
    scaled = X.copy()
    if continuous_from >= X.shape[1]:
        return scaled
    deviation = X[source, continuous_from:].std(axis=0)
    deviation[deviation < 1e-8] = 1.0
    scaled[:, continuous_from:] = X[:, continuous_from:] / deviation
    return scaled


def _continuous_start(blocks: dict, rung: str) -> int:
    """Catalogue one-hots and the expert indicator stay unscaled."""
    return int(blocks["catalogue"].shape[1] + blocks["expert"].shape[1])


def _choose_logistic(X, y, source) -> tuple[float, str]:
    folds = cv_folds(y[source], cap=3, seed=20261114)
    if not folds:
        return 1.0, "fallback"
    scored = []
    for C in (0.1, 1.0, 10.0):
        values = []
        for train, test in folds:
            tr, te = source[train], source[test]
            if len(np.unique(y[tr])) < 2 or len(np.unique(y[te])) < 2:
                continue
            beta, intercept = fit_logistic(X[tr], y[tr], C=C, l1_ratio=0.0, max_iter=200, seed=20261114)
            values.append(safe_auroc(y[te], expit(intercept + X[te] @ beta)))
        finite = [value for value in values if np.isfinite(value)]
        if finite:
            scored.append((float(np.mean(finite)), C))
    if not scored:
        return 1.0, "fallback"
    scored.sort(key=lambda item: (-item[0], item[1]))
    return float(scored[0][1]), "inner_cv", scored[0][0]


def _choose_tree(X, y, source) -> tuple[dict, str, float]:
    import lightgbm as lgb

    folds = cv_folds(y[source], cap=3, seed=20261114)
    grid = [(15, 20), (15, 50), (31, 20), (31, 50)]
    if not folds:
        return {"num_leaves": 31, "min_child_samples": 50}, "fallback", float("nan")
    scored = []
    for leaves, child in grid:
        values = []
        for train, test in folds:
            tr, te = source[train], source[test]
            if len(np.unique(y[tr])) < 2 or len(np.unique(y[te])) < 2:
                continue
            model = lgb.LGBMClassifier(
                objective="binary", learning_rate=0.05, n_estimators=200,
                num_leaves=leaves, min_child_samples=child, subsample=1.0,
                colsample_bytree=1.0, random_state=20261114, n_jobs=1, verbose=-1,
            )
            model.fit(X[tr], y[tr])
            values.append(safe_auroc(y[te], model.predict_proba(X[te])[:, 1]))
        finite = [value for value in values if np.isfinite(value)]
        if finite:
            scored.append((float(np.mean(finite)), leaves, child))
    if not scored:
        return {"num_leaves": 31, "min_child_samples": 50}, "fallback", float("nan")
    scored.sort(key=lambda item: (-item[0], item[1], -item[2]))
    return {"num_leaves": scored[0][1], "min_child_samples": scored[0][2]}, "inner_cv", scored[0][0]


def _fit_predict_logistic(X, y, source, target, C):
    beta, intercept = fit_logistic(X[source], y[source], C=C, l1_ratio=0.0, max_iter=200, seed=20261114)
    return expit(intercept + X[target] @ beta), expit(intercept + X[source] @ beta)


def _fit_predict_tree(X, y, source, target, params):
    import lightgbm as lgb

    model = lgb.LGBMClassifier(
        objective="binary", learning_rate=0.05, n_estimators=200,
        num_leaves=params["num_leaves"], min_child_samples=params["min_child_samples"],
        subsample=1.0, colsample_bytree=1.0, random_state=20261114, n_jobs=1, verbose=-1,
    )
    model.fit(X[source], y[source])
    return model.predict_proba(X[target])[:, 1], model.predict_proba(X[source])[:, 1]


def _stratum_masks(frame, target, catalogued, carrier_count, expert_genes):
    present = {int(row): set() for row in target}
    for record in frame.itertuples(index=False):
        if int(record.row) in present:
            present[int(record.row)].add(record.variant)
    expert_lof_variants = set()
    for record in frame.itertuples(index=False):
        if record.gene in expert_genes and record.kind in {"nonsense", "frameshift", "start_loss"}:
            expert_lof_variants.add(record.variant)
    rare_missense = set()
    low_count = set()
    unseen = set()
    for record in frame.itertuples(index=False):
        count = carrier_count.get(record.variant, 0)
        if record.variant in catalogued:
            continue
        if count == 0:
            unseen.add(record.variant)
        elif count < 5:
            low_count.add(record.variant)
        if record.kind == "missense" and count < 5 and record.variant not in catalogued:
            rare_missense.add(record.variant)
    inha = {record.variant for record in frame.itertuples(index=False) if record.gene in {"inhA", "fabG1"}}
    masks = {"uncatalogued_non_truncating": [], "low_count_shared": [], "strictly_unseen": [], "inha_fabg1_wild_type": []}
    for row in target:
        variants = present.get(int(row), set())
        catalogued_hit = any(variant in catalogued for variant in variants)
        lof_hit = any(variant in expert_lof_variants for variant in variants)
        masks["uncatalogued_non_truncating"].append(
            (not catalogued_hit) and (not lof_hit) and any(variant in rare_missense for variant in variants)
        )
        masks["low_count_shared"].append((not catalogued_hit) and any(variant in low_count for variant in variants))
        masks["strictly_unseen"].append((not catalogued_hit) and any(variant in unseen for variant in variants))
        masks["inha_fabg1_wild_type"].append(not any(variant in inha for variant in variants))
    return {name: np.asarray(values, dtype=bool) for name, values in masks.items()}


def _metrics_block(y, scores, rule_spec):
    point = operating_point(y, scores, rule_spec)
    return {
        "auroc": safe_auroc(y, scores),
        "auprc": safe_auprc(y, scores),
        "sensitivity": point["sensitivity"],
        "specificity": point["specificity"],
        "ppv": point["ppv"],
        "very_major_error": point["very_major_error"],
        "major_error": point["major_error"],
        "brier": float(brier(y.astype(int), np.clip(scores, 0, 1))) if np.all((scores >= 0) & (scores <= 1)) else None,
    }


def _pack_public(record: dict) -> dict:
    return {
        "target": record["target"],
        "n": int(len(record["y"])),
        "resistant": int(record["y"].sum()),
        "rule_specificity": record["rule_specificity"],
        "strata": {name: int(mask.sum()) for name, mask in record["strata"].items()},
        "scores": {
            family: {rung: metrics for rung, metrics in rungs.items()}
            for family, rungs in record["metrics"].items()
        },
    }


def _run_drug(plan: dict, drug: str, lengths: dict) -> dict:
    ecoff = float(plan["drugs"]["ecoff_mg_l"][drug])
    print("cohort", drug, flush=True)
    cohort, counts = _cohort(drug, ecoff)
    genes = list(plan["genes"][drug])
    forbidden = set(plan["genes"]["forbidden"])
    if forbidden.intersection(genes):
        raise SystemExit(f"Refusing: {drug} gene list contains a forbidden gene.")
    y = (cohort["BINARY_PHENOTYPE"].to_numpy() == "R").astype(int)
    lineage = cohort["LINEAGE_CODE"].astype(str).to_numpy()
    sublineage = cohort["SUBLINEAGE"].astype(str).to_numpy()
    site = cohort["SITEID"].astype(str).to_numpy()
    frame, observed = _calls(cohort, genes)
    print("calls", drug, len(frame), flush=True)
    proteins = _proteins(genes)
    try:
        llr = _esm_llr(frame, proteins) if proteins else {}
        esm_status = f"fit:{ESM_CHECKPOINT}:{len(llr)}"
    except Exception as exc:
        llr = {}
        esm_status = f"not_fit:{exc}"
    print("esm status", esm_status, flush=True)
    rungs = RUNGS_WITH_ESM if llr else RUNGS_NO_ESM
    who = {"ETH": "Ethionamide", "CFZ": "Clofazimine", "BDQ": "Bedaquiline"}
    try:
        leaky_call, leaky_audit = _leaky_mask(observed, drug, who[drug], genes, len(cohort))
        leaky_error = None
    except Exception as exc:
        leaky_call = np.zeros(len(cohort), dtype=bool)
        leaky_audit = {}
        leaky_error = str(exc)
    expert = plan["catalogue"]["expert_lof"][drug]
    from core.audit import assert_table_allowed
    import pandas as pd

    layout_path = assert_development_path(RAW / "cryptic" / "PLATE_LAYOUT.parquet")
    assert_table_allowed(layout_path)
    layout = pd.read_parquet(layout_path)
    wells = _wells(layout, drug)
    cuts = [float(value) for value in wells["points"]]
    low = np.asarray([_pair(value)[0] for value in cohort["MIC"]], dtype=float)
    high = np.asarray([_pair(value)[1] for value in cohort["MIC"]], dtype=float)
    spans = []
    for left, right in zip(low, high, strict=True):
        span = observation_span(float(left), float(right), cuts)
        spans.append(span if span is not None else (0, len(cuts) + 1))
    n_categories = category_table(cuts)["n_categories"]
    fold_records = []
    for target in ("L2", "L3", "L4", "L1"):
        print("fold", drug, target, flush=True)
        source = np.flatnonzero(lineage != target)
        target_rows = np.flatnonzero(lineage == target)
        catalogued, clade, carrier_count = _clade_and_catalogue(frame, source, y, lineage, sublineage)
        blocks, missing_codon, catalogue_names = _matrix(
            frame, len(cohort), genes, lengths, expert, catalogued, clade, carrier_count, drug, llr
        )
        strata = _stratum_masks(frame, target_rows, catalogued, carrier_count, set(expert))
        rule = np.zeros(len(target_rows), dtype=bool)
        if catalogue_names:
            rule = blocks["catalogue"][target_rows].sum(axis=1) > 0
        rule = rule | (blocks["expert"][target_rows, 0] > 0)
        rule_spec = rule_specificity(y[target_rows], rule)
        metrics = {family: {} for family in FAMILIES}
        raw_scores = {family: {} for family in FAMILIES}
        choices = {}
        inner_scores = {}
        for rung in rungs:
            matrix = _rung_matrix(blocks, rung)
            matrix = _scale(matrix, _continuous_start(blocks, rung), source)
            C, status, *rest = _choose_logistic(matrix, y, source)
            inner_logistic = rest[0] if rest else None
            scores, _source_scores = _fit_predict_logistic(matrix, y, source, target_rows, C)
            metrics["logistic"][rung] = _metrics_block(y[target_rows], scores, rule_spec if np.isfinite(rule_spec) else 1.0)
            metrics["logistic"][rung]["C"] = C
            metrics["logistic"][rung]["hyperparameter_status"] = status
            raw_scores["logistic"][rung] = scores
            params, tree_status, tree_inner = _choose_tree(matrix, y, source)
            tree_scores, _ = _fit_predict_tree(matrix, y, source, target_rows, params)
            metrics["lightgbm"][rung] = _metrics_block(y[target_rows], tree_scores, rule_spec if np.isfinite(rule_spec) else 1.0)
            metrics["lightgbm"][rung]["hyperparameters"] = params
            metrics["lightgbm"][rung]["hyperparameter_status"] = tree_status
            raw_scores["lightgbm"][rung] = tree_scores
            inner_scores[rung] = {"logistic": inner_logistic, "lightgbm": tree_inner}
            print(" ", drug, target, rung, "auroc", metrics["logistic"][rung]["auroc"], flush=True)
        for family in FAMILIES:
            b4_score = inner_scores.get("B4", {}).get(family)
            b5_score = inner_scores.get("B5", {}).get(family)
            chosen = "B4" if b4_score is not None and (b5_score is None or b4_score > b5_score) else "B5"
            raw_scores[family]["full"] = raw_scores[family][chosen]
            choices[family] = chosen
        full_rung = choices["logistic"]
        if drug in {"CFZ", "BDQ"}:
            gated = _scale(_rung_matrix(blocks, "B5", with_gate=True), _continuous_start(blocks, "B5"), source)
            C, status, *_rest = _choose_logistic(gated, y, source)
            gate_scores, _ = _fit_predict_logistic(gated, y, source, target_rows, C)
            metrics["logistic"]["gate"] = _metrics_block(y[target_rows], gate_scores, rule_spec if np.isfinite(rule_spec) else 1.0)
            raw_scores["logistic"]["gate"] = gate_scores
        ordinal = {}
        for rung in ("B0", full_rung):
            matrix = _scale(_rung_matrix(blocks, rung), _continuous_start(blocks, rung), source)
            try:
                fitted = fit_source_ordinal(
                    matrix[source], [spans[int(i)] for i in source], n_categories, maxiter=20
                )
                eta = matrix @ fitted["beta"]
                ordinal[rung] = {
                    "auroc": safe_auroc(y[target_rows], eta[target_rows]),
                    "auprc": safe_auprc(y[target_rows], eta[target_rows]),
                    "essential_agreement": essential_agreement(
                        median_category(predict_probs(matrix[target_rows], fitted["beta"], fitted["alpha"])),
                        [spans[int(i)] for i in target_rows],
                    ),
                }
                raw_scores["ordinal"] = raw_scores.get("ordinal", {})
                raw_scores["ordinal"][rung] = eta[target_rows]
                if rung == full_rung:
                    raw_scores["ordinal"]["full"] = eta[target_rows]
                    ordinal["full"] = ordinal[rung]
            except Exception as exc:
                ordinal[rung] = {"status": "failed", "error": str(exc)}
        fold_records.append(
            {
                "target": target,
                "y": y[target_rows],
                "lineage": lineage[target_rows],
                "site": site[target_rows],
                "strata": strata,
                "rule": rule.astype(float),
                "rule_specificity": None if rule_spec != rule_spec else float(rule_spec),
                "metrics": metrics,
                "raw_scores": raw_scores,
                "ordinal": ordinal,
                "n_catalogued": len(catalogued),
                "n_alleles": len(carrier_count),
                "n_alleles_at_least_5": int(sum(1 for count in carrier_count.values() if count >= 5)),
                "n_clade": len(clade),
                "missing_codon_weights": missing_codon,
                "leaky_rows": leaky_call[target_rows],
                "choices": choices,
                "inner_scores": inner_scores,
                "leaky_rate": float(leaky_call[target_rows].mean()) if len(target_rows) else None,
            }
        )
    pooled = _pool(fold_records, ("L2", "L3", "L4"))
    primary = _compare(pooled, "logistic", "full", "B0")
    tier2 = {
        "B5_vs_B1": _compare(pooled, "logistic", "B5", "B1", stratum="uncatalogued_non_truncating", mode="tier2"),
    }
    if "B4" in pooled["scores"]["logistic"]:
        tier2["B4_vs_B2"] = _compare(pooled, "logistic", "B4", "B2", stratum="uncatalogued_non_truncating", mode="tier2")
        plm = "kept" if tier2["B4_vs_B2"].get("passes") else "dropped"
    else:
        tier2["B4_vs_B2"] = {"status": "B4_not_fit", "plm_claim": "dropped"}
        plm = "dropped"
    inha = _compare(pooled, "logistic", "full", "B0", stratum="inha_fabg1_wild_type") if drug == "ETH" else None
    lightgbm_primary = _compare(pooled, "lightgbm", "full", "B0")
    forest = {record["target"]: _forest_row(record) for record in fold_records}
    mic = _mic_comparison(fold_records)
    return {
        "drug": drug,
        "sealed_files_opened": False,
        "stamps": now_stamps(),
        "cohort_rows": int(len(cohort)),
        "cohort_counts": _jsonable(counts),
        "by_lineage": _lineage_table(cohort),
        "stratum_counts": {
            record["target"]: {name: int(mask.sum()) for name, mask in record["strata"].items()}
            for record in fold_records
        },
        "leaky_error": leaky_error,
        "leaky_audit": leaky_audit,
        "not_preregistered_operating_points": _not_preregistered(fold_records),
        "B4": esm_status,
        "esm_genes": sorted(proteins),
        "plm_claim": plm,
        "full_model": "per_fold_source_cv",
        "primary_logistic_B5_vs_B0": primary,
        "lightgbm_B5_vs_B0": lightgbm_primary,
        "tier2": tier2,
        "inha_fabg1_wild_type": inha,
        "mic_comparison": mic,
        "forest": forest,
        "folds": [_public_fold(record) for record in fold_records],
        "ladder_pooled": _ladder(pooled),
    }


def _pair(value):
    from data_build.mic import parse_mic_interval

    parsed = parse_mic_interval(value)
    if parsed is None:
        return (float("nan"), float("nan"))
    return parsed


def _pool(records, targets):
    chosen = [record for record in records if record["target"] in targets]
    y = np.concatenate([record["y"] for record in chosen])
    lineage = np.concatenate([record["lineage"] for record in chosen])
    site = np.concatenate([record["site"] for record in chosen])
    rule = np.concatenate([record["rule"] for record in chosen])
    strata = {
        name: np.concatenate([record["strata"][name] for record in chosen])
        for name in chosen[0]["strata"]
    }
    scores = {}
    for family in FAMILIES:
        scores[family] = {}
        rungs = chosen[0]["raw_scores"][family]
        for rung in rungs:
            if all(rung in record["raw_scores"][family] for record in chosen):
                scores[family][rung] = np.concatenate([record["raw_scores"][family][rung] for record in chosen])
    if "ordinal" in chosen[0]["raw_scores"]:
        scores["ordinal"] = {}
        for rung in chosen[0]["raw_scores"]["ordinal"]:
            if all("ordinal" in record["raw_scores"] and rung in record["raw_scores"]["ordinal"] for record in chosen):
                scores["ordinal"][rung] = np.concatenate([record["raw_scores"]["ordinal"][rung] for record in chosen])
    return {"y": y, "lineage": lineage, "site": site, "rule": rule, "strata": strata, "scores": scores}


def _passes(block: dict, metric: str) -> bool:
    point = block.get("point")
    low = block.get("ci95", [None, None])[0]
    if point is None or low is None:
        return False
    margin = {"auroc": 0.02, "auprc": 0.02, "fixed_sensitivity": 0.03}[metric]
    return bool(point >= margin and low > 0.0)


def _compare(pooled, family, candidate, baseline, stratum=None, mode="primary"):
    mask = np.ones(len(pooled["y"]), dtype=bool) if stratum is None else pooled["strata"][stratum]
    if int(mask.sum()) < 20 or len(np.unique(pooled["y"][mask])) < 2:
        return {"status": "too_few_rows", "n": int(mask.sum())}
    y = pooled["y"][mask]
    base = pooled["scores"][family][baseline][mask]
    cand = pooled["scores"][family][candidate][mask]
    lineage = pooled["lineage"][mask]
    site = pooled["site"][mask]
    rule_spec = rule_specificity(y, pooled["rule"][mask].astype(bool))
    base_point = operating_point(y, base, rule_spec)
    cand_point = operating_point(y, cand, rule_spec)
    if base_point["threshold"] is None or cand_point["threshold"] is None:
        return {"status": "specificity_not_reached", "rule_specificity": rule_spec}
    base_call = (base >= base_point["threshold"]).astype(float)
    cand_call = (cand >= cand_point["threshold"]).astype(float)
    sens = site_resample_delta(lineage, site, y, base_call, cand_call, "fixed_sensitivity")
    wild = wild_sensitivity_delta(lineage, site, y, base_call, cand_call)
    auroc = site_resample_delta(lineage, site, y, base, cand, "auroc")
    auprc = site_resample_delta(lineage, site, y, base, cand, "auprc")
    sens_pass = _passes(sens, "fixed_sensitivity") and wild.get("ci95", [None])[0] is not None and wild["ci95"][0] > 0 and (sens.get("point") or -1) >= 0.03
    passes = sens_pass and _passes(auroc, "auroc") and _passes(auprc, "auprc")
    if mode == "tier2":
        passes = _passes(auroc, "auroc")
    return {
        "family": family,
        "candidate": candidate,
        "baseline": baseline,
        "stratum": stratum or "pooled",
        "n": int(mask.sum()),
        "resistant": int(y.sum()),
        "rule_specificity": rule_spec,
        "baseline_metrics": _metrics_block(y, base, rule_spec),
        "candidate_metrics": _metrics_block(y, cand, rule_spec),
        "delta_sensitivity_site": sens,
        "delta_sensitivity_wild": {key: wild.get(key) for key in ("point", "ci95", "interval", "n_sites", "point_mean")},
        "delta_auroc": auroc,
        "delta_auprc": auprc,
        "passes": bool(passes),
        "success_test": mode == "primary" and family == "logistic",
    }


def _forest_row(record):
    y = record["y"]
    out = {"n": int(len(y)), "resistant": int(y.sum())}
    rule_spec = record["rule_specificity"] if record["rule_specificity"] is not None else 1.0
    for family in FAMILIES:
        out[family] = {}
        for rung in ("B0", "full"):
            scores = record["raw_scores"][family][rung]
            out[family][rung] = {
                "auroc": safe_auroc(y, scores),
                "auprc": safe_auprc(y, scores),
                "sensitivity": operating_point(y, scores, rule_spec)["sensitivity"],
            }
            if family == "logistic" and len(np.unique(y)) > 1 and len(set(record["site"])) >= 5:
                out[family][rung]["auroc_ci"] = site_resample_value(
                    record["lineage"], record["site"], y, scores, "auroc"
                )
    return out


def _mic_comparison(records):
    rows = []
    for record in records:
        if record["target"] not in {"L2", "L3", "L4"}:
            continue
        rows.append(record)
    out = {}
    for rung in ("B0", "full"):
        if "ordinal" not in rows[0]["raw_scores"] or rung not in rows[0]["raw_scores"]["ordinal"]:
            out[rung] = {"status": "not_fit"}
            continue
        y = np.concatenate([record["y"] for record in rows])
        scores = np.concatenate([record["raw_scores"]["ordinal"][rung] for record in rows])
        binary = np.concatenate([record["raw_scores"]["logistic"][rung] for record in rows])
        out[rung] = {
            "ordinal_auroc": safe_auroc(y, scores),
            "binary_auroc": safe_auroc(y, binary),
            "ordinal_minus_binary_auroc": safe_auroc(y, scores) - safe_auroc(y, binary),
            "essential_agreement": float(np.mean([record["ordinal"][rung].get("essential_agreement", np.nan) for record in rows])),
        }
    return out


def _ladder(pooled):
    rule_spec = rule_specificity(pooled["y"], pooled["rule"].astype(bool))
    table = {}
    for family, rungs in pooled["scores"].items():
        if family == "ordinal":
            continue
        table[family] = {}
        for rung, scores in rungs.items():
            block = _metrics_block(pooled["y"], scores, rule_spec if np.isfinite(rule_spec) else 1.0)
            table[family][rung] = block
            for stratum, mask in pooled["strata"].items():
                if int(mask.sum()) < 10 or len(np.unique(pooled["y"][mask])) < 2:
                    table[family][rung][stratum] = {"n": int(mask.sum())}
                    continue
                spec = rule_specificity(pooled["y"][mask], pooled["rule"][mask].astype(bool))
                sub = _metrics_block(pooled["y"][mask], scores[mask], spec if np.isfinite(spec) else 1.0)
                sub["n"] = int(mask.sum())
                sub["resistant"] = int(pooled["y"][mask].sum())
                table[family][rung][stratum] = sub
    return table


def _lineage_table(cohort):
    table = {}
    for code, part in cohort.groupby("LINEAGE_CODE"):
        table[str(code)] = {
            "n": int(len(part)),
            "R": int((part["BINARY_PHENOTYPE"] == "R").sum()),
            "S": int((part["BINARY_PHENOTYPE"] == "S").sum()),
        }
    return table


def _not_preregistered(records) -> dict:
    """Sensitivity at a less extreme specificity. Not a success metric."""
    chosen = [record for record in records if record["target"] in {"L2", "L3", "L4"}]
    y = np.concatenate([record["y"] for record in chosen])
    leaky = np.concatenate([record["leaky_rows"] for record in chosen]).astype(bool)
    tp = int(((y == 1) & leaky).sum())
    fn = int(((y == 1) & ~leaky).sum())
    tn = int(((y == 0) & ~leaky).sum())
    fp = int(((y == 0) & leaky).sum())
    spec = tn / (tn + fp) if tn + fp else 1.0
    out = {
        "label": "not_preregistered",
        "leaky_reference": {
            "n": int(len(y)),
            "resistant": int(y.sum()),
            "sensitivity": None if tp + fn == 0 else tp / (tp + fn),
            "specificity": spec,
            "ppv": None if tp + fp == 0 else tp / (tp + fp),
            "called_resistant": int(leaky.sum()),
        },
        "logistic": {},
    }
    for rung in ("B0", "full"):
        scores = np.concatenate([record["raw_scores"]["logistic"][rung] for record in chosen])
        out["logistic"][rung] = {
            "sensitivity_at_specificity_0.90": operating_point(y, scores, 0.90),
            "sensitivity_at_leaky_reference_specificity": operating_point(y, scores, spec),
        }
    return out


def _public_fold(record):
    return {
        "target": record["target"],
        "n": int(len(record["y"])),
        "resistant": int(record["y"].sum()),
        "rule_specificity": record["rule_specificity"],
        "n_catalogued": record["n_catalogued"],
        "n_alleles": record["n_alleles"],
        "n_alleles_at_least_5": record["n_alleles_at_least_5"],
        "n_clade": record["n_clade"],
        "missing_codon_weights": record["missing_codon_weights"],
        "strata": {name: int(mask.sum()) for name, mask in record["strata"].items()},
        "metrics": record["metrics"],
        "ordinal": record["ordinal"],
        "choices": record["choices"],
        "inner_scores": record["inner_scores"],
        "leaky_positive_rate": record["leaky_rate"],
    }


def _jsonable(value):
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, (np.floating, float)):
        number = float(value)
        return number if np.isfinite(number) else None
    if isinstance(value, (np.integer, int)):
        return int(value)
    return value


def _forest_plot(payload: dict, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    lineages = ["L1", "L2", "L3", "L4"]
    values = []
    for lineage in lineages:
        block = payload["forest"][lineage]["logistic"]["full"]
        values.append(block["auroc"])
    figure, axis = plt.subplots(figsize=(6, 3))
    axis.scatter(values, lineages)
    axis.set_xlabel("Logistic B5 AUROC")
    axis.set_title(f"{payload['drug']} per-lineage AUROC")
    axis.set_xlim(0, 1)
    figure.tight_layout()
    figure.savefig(path, dpi=120)
    plt.close(figure)


def main() -> None:
    _require_plan_tag()
    plan = yaml.safe_load((ROOT / "config" / "studyf.yaml").read_text(encoding="utf-8"))
    drug = sys.argv[2] if len(sys.argv) > 2 else "ETH"
    if drug not in DRUGS:
        raise SystemExit("Refusing: Study F drugs are ETH, CFZ and BDQ.")
    lengths = _lengths(plan)
    payload = _run_drug(plan, drug, lengths)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{drug}.json").write_text(json.dumps(_jsonable(payload), indent=2, sort_keys=True) + "\n", encoding="utf-8")
    try:
        _forest_plot(payload, OUT / f"{drug}_forest.png")
    except Exception as exc:
        print("forest plot failed", exc, flush=True)
    print("passes", drug, payload["primary_logistic_B5_vs_B0"].get("passes"), "plm", payload["plm_claim"], flush=True)


if __name__ == "__main__":
    main()
