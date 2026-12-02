"""Species-level AMRFinderPlus feature matrix and catalogue counts (PLAN_v6.0 §3–§4).
No phenotype join."""
from __future__ import annotations
from collections import defaultdict
from pathlib import Path
import numpy as np
from .amrfinder_parse import (TSVDIR, FNADIR, LOGDIR, annotation_status, parse_kept_rows,
                              feature_units_from_rows, PCE_METHODS)
from .catalogue_lists import (CANDIDATE_PAIRS, N_ELIGIBLE_V6, row_matches, triggers_guard,
                              q_from_c, family_lists_for)

def _ids_from_dir(species):
    ids = []
    for p in TSVDIR.glob(f"{species}_*.tsv"):
        ids.append(p.name[len(species) + 1:-4])
    return ids


def build_species_amr(species: str, genome_ids=None, status_cache=None):
    """Return a dict with feature matrix, names, c/K/q per drug, unmapped log, PCE coverages.
    genome_ids: optional explicit order; default is sorted valid ids among those with a TSV
    or the provided list (including invalid, which get no row and should be filtered later).
    """
    if genome_ids is None:
        genome_ids = sorted(_ids_from_dir(species))
    statuses = {}
    for g in genome_ids:
        statuses[g] = (status_cache[g] if status_cache and g in status_cache
                       else annotation_status(species, g))
    valid_ids = [g for g in genome_ids if statuses[g]["valid"]]
    # vocabulary from all valid annotated genomes of this species that we parse
    # (PLAN: every feature unit in at least one annotated genome of the species)
    per = {}
    unmapped = []
    pce_cov = []
    vocab = set()
    for g in valid_ids:
        rows = list(parse_kept_rows(statuses[g]["path"]))
        per[g] = rows
        vocab |= feature_units_from_rows(rows)
        for r in rows:
            fam, how = family_lists_for(r["symbol"])
            if how == "unmapped":
                unmapped.append((g, r["symbol"]))
            if r["method"] in PCE_METHODS and r["coverage"] is not None:
                pce_cov.append(r["coverage"])
    names = sorted(vocab)
    index = {n: i for i, n in enumerate(names)}
    n_f = len(names)
    # matrices aligned to genome_ids (invalid / missing -> NaN mask later; we use a validity vector)
    X = np.zeros((len(genome_ids), n_f), dtype=np.uint8)
    valid = np.array([statuses[g]["valid"] for g in genome_ids], dtype=bool)
    c = {drug: np.zeros(len(genome_ids), dtype=np.int16) for _, drug in CANDIDATE_PAIRS if _ == species}
    guard = {drug: np.zeros(len(genome_ids), dtype=bool) for drug in c}
    pos = {g: i for i, g in enumerate(genome_ids)}
    for g in valid_ids:
        i = pos[g]
        units_by_drug = {d: set() for d in c}
        gflag = {d: False for d in c}
        for r in per[g]:
            if r["subtype"] == "POINT_DISRUPT":
                from .amrfinder_parse import disrupt_gene
                unit = disrupt_gene(r["symbol"]) + "_DISRUPT"
            else:
                unit = r["symbol"]
            if unit in index:
                X[i, index[unit]] = 1
            for drug in c:
                if row_matches(species, drug, r["symbol"], r["subclass"]):
                    units_by_drug[drug].add(unit)
                if triggers_guard(species, drug, r["symbol"], r["subclass"]):
                    gflag[drug] = True
        for drug in c:
            c[drug][i] = len(units_by_drug[drug])
            guard[drug][i] = gflag[drug]
    K, q = {}, {}
    for drug in c:
        Kd = np.empty(len(genome_ids), dtype=object)
        Kd[:] = None
        qd = np.full(len(genome_ids), np.nan)
        n_ok = (species, drug) in N_ELIGIBLE_V6
        cipro_u = (species, drug) == ("sa", "ciprofloxacin")
        for i, g in enumerate(genome_ids):
            if not valid[i]:
                continue
            ci = int(c[drug][i])
            qd[i] = q_from_c(ci)
            if ci >= 1:
                Kd[i] = "R+"
            elif n_ok and not guard[drug][i] and not cipro_u:
                Kd[i] = "N"
            else:
                Kd[i] = "U?"
            # Sa cipro c=0 is U? ; n_ok is False so already U?
        K[drug] = Kd
        q[drug] = qd
    return dict(species=species, genome_ids=list(genome_ids), names=names, X=X, valid=valid,
                status=statuses, c=c, K=K, q=q, guard=guard, unmapped=unmapped, pce_cov=pce_cov)
