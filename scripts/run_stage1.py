"""Stage 1 runner.

Builds labels, de-duplicates on accessions and subject, seals held-out
lineage labels, and scores tier-1 arms on one source fold. It does not call
unseal and it does not score a sealed lineage.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.dataset as ds
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from core.config import bundle_hash, config_hashes  # noqa: E402
from core.errors import UnsealRequired  # noqa: E402
from core.hashing import sha256_json  # noqa: E402
from core.paths import DERIVED, OUTPUTS, RAW, SEALED, ensure_dirs  # noqa: E402
from core.sealing import clear_token, load_key, read_sealed  # noqa: E402
from core.timeutil import now_stamps  # noqa: E402
from data_build.dedup import deduplicate  # noqa: E402
from data_build.folds import load_source, write_folds  # noqa: E402
from data_build.io_tables import read_table  # noqa: E402
from data_build.labels import build_labels, role1_pre_dedup_counts  # noqa: E402
from features.catalogue import grade_lookup, load_graded_list  # noqa: E402
from features.matrix import build_matrix  # noqa: E402
from features.pack import editor_pack, pack_hash, source_statistics, stratum_codes  # noqa: E402
from features.structure import rpoB_ligand_distances  # noqa: E402
from models.arms import development_inner_scores  # noqa: E402
from models.logistic import fit_logistic  # noqa: E402

DRUGS = ("RIF", "INH")
# Development pilot uses the source side of the L4-held-out fold.
# L4 labels stay in the sealed store and are not loaded here.
PILOT_HELD_OUT = "L4"


def _jsonable(value):
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, float) and not np.isfinite(value):
        return None
    if isinstance(value, (np.floating,)):
        number = float(value)
        return number if np.isfinite(number) else None
    if isinstance(value, (np.integer,)):
        return int(value)
    return value


def _counts_table(frame: pd.DataFrame) -> list[dict]:
    rows = []
    for (lineage, phenotype), part in frame.groupby(["LINEAGE_CODE", "BINARY_PHENOTYPE"], dropna=False):
        rows.append(
            {
                "lineage": lineage,
                "phenotype": phenotype,
                "isolates": int(len(part)),
                "sites": int(part["SITEID"].nunique()),
            }
        )
    return rows


def _site_counts(frame: pd.DataFrame) -> list[dict]:
    rows = []
    grouped = frame.groupby(["LINEAGE_CODE", "SITEID", "BINARY_PHENOTYPE"], dropna=False).size()
    for (lineage, site, phenotype), count in grouped.items():
        rows.append(
            {
                "lineage": lineage,
                "site": str(site),
                "phenotype": phenotype,
                "isolates": int(count),
            }
        )
    return rows


def _load_mutations(genes: list[str], sample_ids: set[str]) -> pd.DataFrame:
    dataset = ds.dataset(RAW / "cryptic" / "MUTATIONS.parquet", format="parquet")
    table = dataset.to_table(
        columns=[
            "UNIQUEID",
            "GENE",
            "MUTATION",
            "FRS",
            "IS_NULL",
            "IS_MINOR",
            "AMINO_ACID_NUMBER",
            "INDEL_LENGTH",
        ],
        filter=ds.field("GENE").isin(genes),
    )
    frame = table.to_pandas()
    if "UNIQUEID" not in frame.columns:
        frame = frame.reset_index()
    return frame[frame["UNIQUEID"].astype(str).isin(sample_ids)].copy()


def _role1(phenotypes, plates, genomes) -> dict:
    expected = pd.read_csv(ROOT / "checks" / "role1_current_filtered_endpoint_counts.csv")
    report = {}
    for drug in DRUGS:
        part = expected[expected["DRUG"] == drug]
        observed = role1_pre_dedup_counts(phenotypes, plates, genomes, drug)
        comparisons = []
        matched = True
        for _, row in part.iterrows():
            code = {"lineage1": "L1", "lineage2": "L2", "lineage3": "L3", "lineage4": "L4"}[row["LINEAGE"]]
            got_r = observed[code]["R"]
            got_s = observed[code]["S"]
            ok = got_r == int(row["R"]) and got_s == int(row["S"])
            matched = matched and ok
            comparisons.append(
                {
                    "lineage": code,
                    "expected_R": int(row["R"]),
                    "expected_S": int(row["S"]),
                    "observed_R": got_r,
                    "observed_S": got_s,
                    "match": ok,
                }
            )
        report[drug] = {"match": matched, "lineages": comparisons}
    return report


def _refused_read(drug: str, key: bytes) -> dict:
    path = SEALED / f"fold_{PILOT_HELD_OUT}" / f"{drug}_labels.lgseal"
    clear_token()
    try:
        read_sealed(path, fold_id=PILOT_HELD_OUT, key=key)
    except UnsealRequired as exc:
        return {"path": str(path), "refused": True, "exception": type(exc).__name__}
    return {"path": str(path), "refused": False, "exception": None}


def main() -> None:
    ensure_dirs()
    stamps = now_stamps()
    study = yaml.safe_load((ROOT / "config" / "study.yaml").read_text())
    genes_yaml = yaml.safe_load((ROOT / "config" / "gene_classes.yaml").read_text())
    gene_classes = {name: spec["gene_class"] for name, spec in genes_yaml["classes"].items()}
    phenotypes = read_table(RAW / "cryptic" / "UKMYC_PHENOTYPES.parquet")
    plates = read_table(RAW / "cryptic" / "UKMYC_PLATES.parquet")
    genomes = read_table(RAW / "cryptic" / "GENOMES.parquet")
    wgs = read_table(RAW / "cryptic" / "WGS_SAMPLES.parquet")
    dropped = {
        "phenotypes": phenotypes.attrs.get("dropped_banned_columns", []),
        "plates": plates.attrs.get("dropped_banned_columns", []),
        "genomes": genomes.attrs.get("dropped_banned_columns", []),
        "wgs": wgs.attrs.get("dropped_banned_columns", []),
    }
    role1 = _role1(phenotypes, plates, genomes)
    catalogue = load_graded_list(RAW / "who" / "web_annex_b.bin")
    lookups = {drug: grade_lookup(catalogue[catalogue["drug"] == drug]) for drug in DRUGS}
    distance_error = None
    try:
        distances = rpoB_ligand_distances(
            RAW / "cryptic" / "NC_000962.3.fasta",
            RAW / "pdb" / "5uhc.cif",
        )
    except Exception as exc:  # noqa: BLE001 — a failed alignment is a recorded gap, not a guessed distance.
        distances = {}
        distance_error = f"{type(exc).__name__}: {exc}"
    prompt = (ROOT / "config" / "prompts" / "task_template.txt").read_text()
    cohort_report = {}
    sealing_report = {}
    key = None
    for drug in DRUGS:
        labels, exclusions = build_labels(
            phenotypes,
            plates,
            genomes,
            drug,
            float(study["drugs"][drug]["ecoff_mg_l"]),
            plate_designs=tuple(study["drugs"][drug]["plate_designs"]),
        )
        deduped, dedup_counts = deduplicate(labels, wgs)
        out_dir = DERIVED / "cohort"
        out_dir.mkdir(parents=True, exist_ok=True)
        deduped.to_parquet(out_dir / f"{drug}_dedup.parquet", index=False)
        resistant = (
            deduped[deduped["BINARY_PHENOTYPE"] == "R"].groupby("LINEAGE_CODE").size().astype(int).to_dict()
        )
        cohort_report[drug] = {
            "exclusions": exclusions,
            "dedup": dedup_counts,
            "after_dedup_by_lineage_phenotype": _counts_table(deduped),
            "resistant_isolates_after_dedup": resistant,
            "confirmatory_block_count": "UNKNOWN",
            "confirmatory_block_reason": (
                "Near-clone blocks were not computed. Per-isolate VCFs are not in data/raw, "
                "and MUTATIONS is not a whole-genome call set. Resistant-isolate counts are an "
                "upper bound on the number of resistant blocks only if every isolate is its own block."
            ),
            "site_counts_after_dedup": _site_counts(deduped),
        }
        folds = write_folds(deduped, drug=drug, run_l1=True)
        sealing_report[drug] = folds
        if key is None:
            from core.paths import CUSTODIAN

            key = load_key(CUSTODIAN / "seal.key")
        print(f"cohort {drug} labelled {exclusions.get('labelled_rows')} dedup {dedup_counts.get('rows_after_subject_dedup')}", flush=True)

    # Development matrix: source of the L4-held-out fold, RIF then INH.
    pilot = {}
    for drug in DRUGS:
        source = load_source(drug, PILOT_HELD_OUT)
        if (source["LINEAGE_CODE"] == PILOT_HELD_OUT).any():
            raise RuntimeError("Pilot source contains the held-out lineage.")
        genes = [item["gene"] for item in study["loci"][drug]]
        mutations = _load_mutations(genes, set(source["UNIQUEID"].astype(str)))
        built = build_matrix(
            mutations,
            source,
            drug=drug,
            grades=lookups[drug],
            gene_classes=gene_classes,
            pocket_distance=distances if drug == "RIF" else None,
            af_threshold=float(study["features"]["allele_frequency_primary"]),
            min_carriers=int(study["features"]["min_carriers"]),
            linkage_r=float(study["features"]["linkage_abs_r"]),
            genes=genes,
        )
        features = built["features"]
        beta, _intercept = fit_logistic(
            built["X"],
            built["y"],
            C=1.0,
            l1_ratio=0.5,
            max_iter=int(study["model"]["max_iter"]),
            tol=float(study["model"]["tol"]),
            seed=int(study["model"]["seed"]),
        )
        stats = source_statistics(built["X"], built["y"], built["lineage"], beta, features)
        pack = editor_pack(features, stats)
        pack_text = json.dumps(pack, sort_keys=True)
        for forbidden in ('"lineage1"', '"lineage2"', '"lineage3"', '"lineage4"', '"L1"', '"L2"', '"L3"', '"L4"'):
            if forbidden in pack_text:
                raise RuntimeError(f"Knowledge pack contains a lineage name ({forbidden}).")
        grid = []
        for threshold in study["editor"]["stage1_execution_grid"]["threshold"]:
            for multiplier in study["editor"]["stage1_execution_grid"]["multiplier"]:
                grid.append({"threshold": threshold, "multiplier": multiplier})
        scores = development_inner_scores(
            built["X"],
            built["y"],
            built["lineage"],
            built["sample_block"],
            features,
            e3_config=study["editor"]["e3"],
            grid=grid,
            common_b=int(study["editor"]["common_pair"]["B"]),
            common_kappa=float(study["editor"]["common_pair"]["kappa"]),
            e1_difference=float(study["editor"]["e1_lineage_difference_min"]),
            e1_multiplier=float(study["editor"]["e1_multiplier"]),
            fit_kwargs={
                "C": 1.0,
                "l1_ratio": 0.5,
                "max_iter": int(study["model"]["max_iter"]),
                "tol": float(study["model"]["tol"]),
                "seed": int(study["model"]["seed"]),
            },
            prompt_template=prompt,
            drug=drug,
            cache_dir=OUTPUTS / "llm_cache" / drug,
            random_seed=int(study["model"]["seed"]),
            llm_pack=pack,
        )
        feature_path = DERIVED / "features" / f"fold_{PILOT_HELD_OUT}" / drug
        feature_path.mkdir(parents=True, exist_ok=True)
        features.to_parquet(feature_path / "feature_table.parquet", index=False)
        pilot[drug] = {
            "label": "DEV-ONLY",
            "not_a_study_result": True,
            "held_out_lineage_not_loaded": PILOT_HELD_OUT,
            "source_rows": int(len(source)),
            "source_lineages": sorted(source["LINEAGE_CODE"].unique().tolist()),
            "stratum_codes": stratum_codes(built["lineage"]),
            "n_features": int(features.shape[0]),
            "n_protected_features": int(features["protected"].sum()),
            "n_blocks": int(features["block_id"].nunique()),
            "pack_hash": pack_hash(pack),
            "pack_rows": len(pack),
            "catalogue_keys": len(lookups[drug]),
            "rpoB_pocket_codons": None if drug != "RIF" else len(distances),
            "rpoB_alignment_offset": None
            if drug != "RIF"
            else getattr(rpoB_ligand_distances, "last_offset", None),
            "rpoB_distance_error": distance_error,
            "inner": scores,
        }
        print(f"pilot {drug} features {features.shape[0]}", flush=True)

    refused = {drug: _refused_read(drug, key) for drug in DRUGS}
    document = {
        "label": "DEV-ONLY",
        "stage": 1,
        "not_a_study_result": True,
        "stamps": stamps,
        "config_hashes": config_hashes(),
        "config_bundle_hash": bundle_hash(),
        "banned_columns_dropped_on_read": dropped,
        "role1_pre_dedup_check": role1,
        "cohort": cohort_report,
        "sealing": {
            "folds": sealing_report,
            "unseal_not_called": True,
            "read_without_unseal": refused,
        },
        "pilot": pilot,
        "genomic_blocking": {
            "status": "NOT_RUN_ON_COHORT",
            "reason": (
                "distance.py implements single-linkage SNP blocks and is unit-tested on synthetic VCFs. "
                "The cohort run did not compute them: per-isolate VCFs are absent, and an 80-million-row "
                "gene-limited mutation table is not a masked whole-genome distance."
            ),
            "primary_threshold_snps": 12,
            "mask_list": "UNSET",
        },
        "llm": {
            "backend_used": "stub",
            "external_api_called": False,
            "needed_to_run_a_real_backend": [
                "Section 18 provider and dated snapshot id (currently null)",
                "API credential outside the repository",
                "token cap and budget (currently null)",
                "stated training cut-off",
                "no network call is implemented in editors/llm_backend",
            ],
        },
    }
    destination = OUTPUTS / "stage1_summary.json"
    destination.write_text(json.dumps(_jsonable(document), indent=2), encoding="utf-8")
    print(f"wrote {destination}")
    print("summary_hash", sha256_json(_jsonable(document)))


if __name__ == "__main__":
    main()
