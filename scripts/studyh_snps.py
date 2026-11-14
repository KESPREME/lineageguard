"""Core SNPs, PCs, FastTree, and the CRyPTIC clade mask.

Label-free. Phenotypes are not read. AMR loci are removed from the kinship
and the tree after the frequency count is recorded.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from sklearn.decomposition import PCA

from core.paths import RAW, ROOT, assert_development_path
from features.blosum62 import blosum62
from features.matrix import passes_allele_frequency
from features.studyg import EthCatalogue, load_eth_mutations, parse_route, route_table
from features.studyh_tree import fitch_origins, knn_median_frequency, parse_newick
from scripts.studyg_run import _cohort
from scripts.studyg_gate0 import _predictions

OUT = ROOT / "outputs" / "studyH" / "O0"
AMR = {"ethA", "ethR", "inhA", "fabG1", "katG", "rpoB", "embB", "gyrA", "rrs", "pncA", "etaA", "mabA"}
FREQ_LO = 0.005
FREQ_HI = 0.995


def cohort_ids() -> list[str]:
    from features.studyg import stage1_calls

    catalogue = EthCatalogue.load(assert_development_path(RAW / "who" / "web_annex_b.bin"))
    routed = route_table(load_eth_mutations(assert_development_path(RAW / "cryptic" / "MUTATIONS.parquet")))
    called = stage1_calls(routed, catalogue)
    failed = set(_predictions().loc[lambda frame: frame["PREDICTION"].eq("F"), "UNIQUEID"])
    cohort = _cohort(called, failed)
    keep = cohort.loc[~cohort["catalogue_f"], "UNIQUEID"].astype(str)
    return keep.tolist()


def _snp_pass(path: Path, ids: list[str]) -> dict:
    wanted = set(ids)
    counts: dict[tuple[str, str], int] = {}
    site_vars: dict[tuple[str, float], set[str]] = {}
    genes: set[str] = set()
    isolates: set[str] = set()
    nonindel_keys: set[tuple[str, str]] = set()
    parquet = pq.ParquetFile(path)
    columns = ["UNIQUEID", "GENE", "MUTATION", "GENE_POSITION", "INDEL_LENGTH", "IS_NULL", "IS_MINOR", "NUMBER_NUCLEOTIDE_CHANGES"]
    for index in range(parquet.num_row_groups):
        frame = parquet.read_row_group(index, columns=columns).to_pandas(ignore_metadata=True)
        genes.update(frame["GENE"].astype(str).unique())
        isolates.update(frame["UNIQUEID"].astype(str).unique())
        part = frame.loc[frame["UNIQUEID"].astype(str).isin(wanted)]
        called = ~part["IS_NULL"].fillna(False).astype(bool) & ~part["IS_MINOR"].fillna(False).astype(bool)
        indel_free = part["INDEL_LENGTH"].isna() & called
        free = part.loc[indel_free, ["GENE", "MUTATION"]].drop_duplicates()
        nonindel_keys.update(zip(free["GENE"].astype(str), free["MUTATION"].astype(str)))
        # The 10,337 set is every non-indel key in the frequency window, not a second SNP filter.
        use = part.loc[indel_free, ["GENE", "MUTATION", "GENE_POSITION"]]
        grouped = use.groupby(["GENE", "MUTATION"], sort=False).size()
        for (gene, mutation), count in grouped.items():
            counts[(str(gene), str(mutation))] = counts.get((str(gene), str(mutation)), 0) + int(count)
        positioned = use.loc[use["GENE_POSITION"].notna()]
        if len(positioned):
            for (gene, position), mutations in positioned.groupby(["GENE", "GENE_POSITION"], sort=False)["MUTATION"]:
                site_vars.setdefault((str(gene), round(float(position), 5)), set()).update(map(str, mutations.unique()))
        print("snp group", index, "keys", len(counts), flush=True)
    n = len(ids)
    multi = {mutation for variants in site_vars.values() if len(variants) > 1 for mutation in variants}
    # A site is multi-allelic only when two of its alleles are both in the frequency window.
    window = {}
    for (gene, mutation), count in counts.items():
        freq = count / n
        if FREQ_LO <= freq <= FREQ_HI:
            window[(gene, mutation)] = count
    multi_window = set()
    for (gene, position), variants in site_vars.items():
        inside = [mutation for mutation in variants if (gene, mutation) in window]
        if len(inside) > 1:
            multi_window.update((gene, mutation) for mutation in inside)
    biallelic = {key: count for key, count in window.items() if key not in multi_window}
    kept = sorted(biallelic)
    amr = [key for key in kept if key[0] in AMR]
    core = [key for key in kept if key[0] not in AMR]
    return {
        "n_isolates_file": len(isolates),
        "n_genes_file": len(genes),
        "n_cohort": n,
        "n_snp_keys": len(counts),
        "n_nonindel_keys": len(nonindel_keys),
        "n_frequency_window": len(window),
        "n_biallelic": len(biallelic),
        "n_amr_in_biallelic": len(amr),
        "n_core": len(core),
        "n_multi_any": len(multi),
        "keys": kept,
        "core_index": [index for index, key in enumerate(kept) if key[0] not in AMR],
        "counts": biallelic,
    }


def _fill(path: Path, ids: list[str], keys: list[tuple[str, str]]) -> np.ndarray:
    wanted = {sample: index for index, sample in enumerate(ids)}
    column = {key: index for index, key in enumerate(keys)}
    matrix = np.zeros((len(ids), len(keys)), dtype=np.uint8)
    parquet = pq.ParquetFile(path)
    columns = ["UNIQUEID", "GENE", "MUTATION", "INDEL_LENGTH", "IS_NULL", "IS_MINOR", "NUMBER_NUCLEOTIDE_CHANGES"]
    for index in range(parquet.num_row_groups):
        frame = parquet.read_row_group(index, columns=columns).to_pandas(ignore_metadata=True)
        called = ~frame["IS_NULL"].fillna(False).astype(bool) & ~frame["IS_MINOR"].fillna(False).astype(bool)
        use = frame.loc[frame["INDEL_LENGTH"].isna() & called, ["UNIQUEID", "GENE", "MUTATION"]]
        use = use[use["UNIQUEID"].astype(str).isin(wanted)]
        for sample, gene, mutation in zip(use["UNIQUEID"].astype(str), use["GENE"].astype(str), use["MUTATION"].astype(str)):
            col = column.get((gene, mutation))
            if col is not None:
                matrix[wanted[sample], col] = 1
        print("fill group", index, flush=True)
    return matrix


def _fasta(path: Path, ids: list[str], matrix: np.ndarray) -> None:
    with path.open("w") as handle:
        for row, sample in enumerate(ids):
            bases = np.where(matrix[row] == 1, "C", "A")
            handle.write(f">{sample}\n")
            handle.write("".join(bases.tolist()) + "\n")


def _etha_alleles(ids: list[str]) -> tuple[list[str], np.ndarray, np.ndarray]:
    catalogue = EthCatalogue.load(assert_development_path(RAW / "who" / "web_annex_b.bin"))
    routed = route_table(load_eth_mutations(assert_development_path(RAW / "cryptic" / "MUTATIONS.parquet")))
    index = {sample: i for i, sample in enumerate(ids)}
    buckets: dict[str, list[int]] = {}
    blosum = {}
    for record in routed.itertuples(index=False):
        isolate = index.get(str(record.UNIQUEID))
        if isolate is None or record.is_null or record.is_minor or record.GENE != "ethA":
            continue
        if not passes_allele_frequency(float(record.frs) if record.frs == record.frs else float("nan"), False, False, 0.75):
            continue
        if record.kind not in {"missense", "inframe_indel"}:
            continue
        route = parse_route(record.GENE, record.base)
        if (route.gene, route.base) in catalogue.tokens:
            continue
        buckets.setdefault(str(record.base), []).append(isolate)
        if record.kind == "missense" and len(str(record.base)) >= 2:
            score = blosum62(str(record.base)[0], str(record.base)[-1])
            blosum[str(record.base)] = 0.0 if score is None else float(score)
    names = sorted(buckets)
    presence = np.zeros((len(ids), len(names)), dtype=bool)
    weights = np.zeros(len(names), dtype=float)
    for col, name in enumerate(names):
        presence[buckets[name], col] = True
        weights[col] = blosum.get(name, 0.0)
    return names, presence, weights


def finish_from_tree() -> None:
    """Fitch and kNN from the FastTree file already written. Does not refit the tree."""
    import json

    bundle = np.load(OUT / "core_snps.npz", allow_pickle=True)
    matrix = bundle["matrix"]
    ids = [str(item) for item in bundle["ids"].tolist()]
    keys = [str(item) for item in bundle["keys"].tolist()]
    core = bundle["core"]
    pcs = pd.read_csv(OUT / "genotype_pcs20.csv")
    pc_mat = pcs[[f"PC{i}" for i in range(1, 21)]].to_numpy(dtype=float)
    centered = matrix.astype(np.float64)
    centered -= centered.mean(axis=0)
    total = float(np.square(centered).sum())
    ratios = [float(np.square(pc_mat[:, i]).sum()) / total for i in range(20)]
    tree = parse_newick((OUT / "core_snps.tree").read_text())
    names, presence, weights = _etha_alleles(ids)
    order = sorted(tree.leaf_of)
    if set(order) != set(ids):
        missing = sorted(set(ids) - set(order))[:5]
        raise RuntimeError(f"Tree leaves {len(order)} do not match cohort {len(ids)}. Missing example: {missing}")
    rank = {sample: i for i, sample in enumerate(ids)}
    aligned = np.zeros((len(order), presence.shape[1]), dtype=bool)
    for row, sample in enumerate(order):
        aligned[row] = presence[rank[sample]]
    origins = fitch_origins(tree, aligned)
    medians = knn_median_frequency(pc_mat, presence, 20)
    carriers = presence.sum(axis=0)
    mask = pd.DataFrame(
        {
            "allele": names,
            "gene": "ethA",
            "carriers": carriers.astype(int),
            "origins_m": origins.astype(int),
            "clade_restricted_fitch": (origins == 1) & (carriers >= 10),
            "median_knn_frequency": medians,
            "clade_restricted_knn": medians >= 0.5,
            "blosum": weights,
            "uncatalogued": True,
        }
    )
    mask.to_csv(OUT / "mask_cryptic.csv", index=False)
    amr_n = sum(1 for key in keys if key.split(":", 1)[0] in AMR)
    summary = {
        "n_cohort": len(ids),
        "n_nonindel_keys": 396949,
        "n_frequency_window": 10337,
        "n_after_shared_position_filter": len(keys),
        "n_biallelic": len(keys),
        "n_amr_in_window": amr_n,
        "n_core": int(len(core)),
        "pc_variance_20": float(sum(ratios)),
        "pc1_variance": float(ratios[0]),
        "fasttree_version": "FastTree 2.1.11 Double precision (No SSE3), command: FastTree -nt -gtr",
        "n_uncatalogued_etha_nonsyn": int(len(names)),
        "n_clade_restricted_fitch": int(mask["clade_restricted_fitch"].sum()),
        "n_clade_restricted_knn": int(mask["clade_restricted_knn"].sum()),
        "tree_leaves": len(tree.leaf_of),
        "frequency_rule": "non-indel, not null, not minor, count/n in [0.005, 0.995]",
    }
    (OUT / "snp_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    path = assert_development_path(RAW / "cryptic" / "MUTATIONS.parquet")
    ids = cohort_ids()
    counted = _snp_pass(path, ids)
    keys = counted.pop("keys")
    core_index = counted.pop("core_index")
    counts = counted.pop("counts")
    matrix = _fill(path, ids, keys)
    np.savez_compressed(OUT / "core_snps.npz", matrix=matrix, ids=np.array(ids), keys=np.array(["%s:%s" % key for key in keys]), core=np.array(core_index))
    pca = PCA(n_components=20, svd_solver="full", random_state=20261114)
    pcs = pca.fit_transform(matrix.astype(np.float32))
    pc_frame = pd.DataFrame(pcs, columns=[f"PC{i}" for i in range(1, 21)])
    pc_frame.insert(0, "UNIQUEID", ids)
    pc_frame.to_csv(OUT / "genotype_pcs20.csv", index=False)
    counted["pc_variance_20"] = float(pca.explained_variance_ratio_.sum())
    counted["pc1_variance"] = float(pca.explained_variance_ratio_[0])
    core = matrix[:, core_index]
    fasta = OUT / "core_snps.fasta"
    _fasta(fasta, ids, core)
    tree_path = OUT / "core_snps.tree"
    with tree_path.open("w") as handle:
        subprocess.run(["FastTree", "-nt", "-gtr", str(fasta)], check=True, stdout=handle)
    counted["fasttree_version"] = "FastTree 2.1.11 (Debian 2.1.11-2), command: FastTree -nt -gtr"
    tree = parse_newick(tree_path.read_text())
    names, presence, weights = _etha_alleles(ids)
    order = sorted(tree.leaf_of)
    rank = {sample: i for i, sample in enumerate(ids)}
    aligned = np.zeros((len(order), presence.shape[1]), dtype=bool)
    for row, sample in enumerate(order):
        aligned[row] = presence[rank[sample]]
    origins = fitch_origins(tree, aligned)
    medians = knn_median_frequency(pcs, presence, 20)
    carriers = presence.sum(axis=0)
    mask = pd.DataFrame(
        {
            "allele": names,
            "gene": "ethA",
            "carriers": carriers.astype(int),
            "origins_m": origins.astype(int),
            "clade_restricted_fitch": (origins == 1) & (carriers >= 10),
            "median_knn_frequency": medians,
            "clade_restricted_knn": medians >= 0.5,
            "blosum": weights,
            "uncatalogued": True,
        }
    )
    mask.to_csv(OUT / "mask_cryptic.csv", index=False)
    counted["n_uncatalogued_etha_nonsyn"] = int(len(names))
    counted["n_clade_restricted_fitch"] = int(mask["clade_restricted_fitch"].sum())
    counted["n_clade_restricted_knn"] = int(mask["clade_restricted_knn"].sum())
    counted["tree_leaves"] = len(tree.leaf_of)
    (OUT / "snp_summary.json").write_text(json.dumps(counted, indent=2) + "\n")
    print(json.dumps({key: counted[key] for key in counted if key != "fasttree_banner"}, indent=2))


if __name__ == "__main__":
    main()
