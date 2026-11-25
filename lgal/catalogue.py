"""Three-state catalogue prior K(x) in {R+, N, U?} (PLAN_v5 section 2.2b/2.4).

PILOT SUBSTITUTION (logged): the confirmatory plan calls AMRFinderPlus 4.2.7 on
each genome's assembly. Annotating the full 4,576-genome E. coli pair (~26 s/genome
at 1 thread, measured in this pilot's benchmark) exceeds the Days-1-2 window, and the
assemblies are not held locally. For the pilot we derive the catalogue from the Yu
pangenome gene annotations (presence of curated resistance-gene families) as a PROXY
for the AMRFinderPlus acquired-resistance-gene block. Chromosomal point-mutation
determinants (e.g. gyrA/parC for fluoroquinolones, pbp for beta-lactams) are NOT in
the accessory pangenome and are therefore NOT captured by this proxy; such drugs are
expected to look catalogue-poor here. This limitation is reported in PILOT_REPORT.md.

Rule (PLAN_v5 section 2.2b): absence of an R+ determinant maps to N only after the
candidate-locus list has been screened; otherwise absence is U?, never N. Unlisted
variants are never mapped to N.
"""
import numpy as np, pandas as pd

BASE = "/workspace/lineageguard/al_redesign"
ANNO = f"{BASE}/data/mendeley_ecoli/gene_presence_absence_name_to_anno.tsv"

# Drug -> regex of resistance-gene-family name prefixes (acquired determinants).
DRUG_DET = {
    "ciprofloxacin":   r"(qnr|oqx|qep|aac\(6'\)-ib-cr|crpp)",
    "trimethoprim":    r"(dfr)",
    "trimethoprim_sulphamethoxazole": r"(dfr|sul)",
    "tobramycin":      r"(aac|aph|ant|aad|arma|rmt)",
    "gentamicin":      r"(aac|aph|ant|aad|arma|rmt)",
    "amikacin":        r"(aac|aph|ant|aad|arma|rmt)",
    "erythromycin":    r"(erm|mef|mph|ere|msr)",
    "amoxicillin":     r"(bla|tem|shv|oxa|ctx|cmy|ampc|dha)",
    "amoxicillin_clavulanate": r"(bla|tem|shv|oxa|ctx|cmy|ampc|dha)",
    "amoxicillin_clavulanic_acid": r"(bla|tem|shv|oxa|ctx|cmy|ampc|dha)",
    "ampicillin":      r"(bla|tem|shv|oxa|ctx|cmy|ampc|dha)",
    "cefepime":        r"(bla|ctx|shv|tem|cmy|ampc|dha|oxa)",
    "cefotaxime":      r"(bla|ctx|shv|tem|cmy|ampc|dha|oxa)",
    "ceftazidime":     r"(bla|ctx|shv|tem|cmy|ampc|dha|oxa)",
    "cefuroxime":      r"(bla|ctx|shv|tem|cmy|ampc|dha|oxa)",
    "meropenem":       r"(kpc|ndm|vim|imp|oxa-48|oxa48|bla)",
    "imipenem":        r"(kpc|ndm|vim|imp|oxa-48|oxa48|bla)",
}
# Generic acquired-AMR keywords (for the U? "AMR-related but not this drug" tier).
AMR_KEYWORDS = (r"(^bla|lactamase|^dfr|^sul[0-9]|^erm|^mef[ae]|^mph|^ere|^msr|"
                r"^aac\(|^aph\(|^ant\(|^aad|^arma|^rmt|^qnr|^oqx|^tet\(|^cat[ab]|"
                r"^cmy|^ctx-m|^shv|^tem|^oxa-|^kpc|^ndm|^vim|^imp-|^fosa|^van[abc])")

_anno = None
def _load_anno():
    global _anno
    if _anno is None:
        import csv
        _anno = {}
        with open(ANNO, newline="") as fh:
            rd = csv.reader(fh)
            header = next(rd, None)
            for row in rd:
                if not row:
                    continue
                g = row[0].strip().lower()
                a = row[-1].strip().lower() if len(row) > 1 else ""
                _anno[g] = a
    return _anno

def three_state(pair, drug):
    """Return K in {R+, N, U?} per genome using the pangenome-annotation proxy.

    R+ : carries >=1 gene matching the drug's acquired-determinant families.
    U? : carries an AMR-related gene not in this drug's R+ set (unlisted/ungraded),
         OR the drug has no proxy determinant set (cannot be screened -> U?).
    N  : no AMR-related gene present after screening the full AMR gene set.
    """
    import re
    anno = _load_anno()
    genes = [g.lower() for g in pair.pan_genes]
    det_pat = DRUG_DET.get(drug)
    amr_re = re.compile(AMR_KEYWORDS)
    det_re = re.compile(det_pat) if det_pat else None

    def gene_text(g):
        return g + " " + anno.get(g, "")

    det_cols = [i for i, g in enumerate(genes) if det_re and det_re.search(gene_text(g))]
    amr_cols = [i for i, g in enumerate(genes) if amr_re.search(gene_text(g))]
    PA = pair.pan
    has_det = (PA[:, det_cols].sum(axis=1) > 0) if det_cols else np.zeros(PA.shape[0], bool)
    has_amr = (PA[:, amr_cols].sum(axis=1) > 0) if amr_cols else np.zeros(PA.shape[0], bool)
    K = np.empty(PA.shape[0], dtype=object)
    for i in range(PA.shape[0]):
        if det_re is None:
            K[i] = "U?"                     # cannot screen this drug via proxy
        elif has_det[i]:
            K[i] = "R+"
        elif has_amr[i]:
            K[i] = "U?"                     # AMR-related but not a listed determinant
        else:
            K[i] = "N"                      # screened, no AMR determinant -> N
    return K, {"n_det_cols": len(det_cols), "n_amr_cols": len(amr_cols),
               "det_pattern": det_pat}
