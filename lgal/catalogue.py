"""Three-state catalogue prior K(x) in {R+, N, U?} (PLAN_v5 2.2b/2.4; PLAN_v5.1 C2).

PLAN_v5.1 requires real AMRFinderPlus 4.2.7 (--organism) calls for a QUALIFIED pilot. The Mendeley
deposit has no per-genome assemblies, so for K. pneumoniae / S. aureus this module implements the
pre-specified FALLBACK PROXY (PLAN_v5.1 C2): regex on Yu pangenome gene name + annotation text.
Runs that use it are UNQUALIFIED (advisory). Logged in v51/DEVIATIONS.md.

Absence of a listed determinant maps to N only for gene-acquisition-dominated drugs (N_ELIGIBLE);
otherwise absence is U?. Unlisted variants are never N.
"""
import re, csv, numpy as np
from .data import SPECIES

_AG = r"(aac|aph|ant|aad|arma|rmt|npma)"
DRUG_DET = {
    "ecoli": {
        "ciprofloxacin": r"(qnr|oqx|qep|aac\(6'\)-ib-cr|crpp)", "trimethoprim": r"(dfr)",
        "trimethoprim_sulphamethoxazole": r"(dfr|sul)", "tobramycin": _AG, "gentamicin": _AG,
        "amikacin": _AG, "ampicillin": r"(bla|tem|shv|oxa|ctx|cmy|ampc|dha)",
        "amoxicillin_clavulanic_acid": r"(bla|tem|shv|oxa|ctx|cmy|ampc|dha)",
        "cefotaxime": r"(bla|ctx|shv|tem|cmy|ampc|dha|oxa)", "ceftazidime": r"(bla|ctx|shv|tem|cmy|ampc|dha|oxa)"},
    "kp": {
        "amikacin": _AG, "gentamicin": _AG, "tobramycin": _AG,
        "cefepime": r"(ctx-m|ctxm|kpc|ndm|vim|imp-|oxa-48|oxa48|cmy|dha)",
        "cefoxitin": r"(cmy|dha|fox|acc|mox|act-|kpc|ndm|vim|imp-|oxa-48|oxa48)",
        "imipenem": r"(kpc|ndm|vim|imp-|oxa-48|oxa48|oxa-181|oxa-232|carbapenem)",
        "meropenem": r"(kpc|ndm|vim|imp-|oxa-48|oxa48|oxa-181|oxa-232|carbapenem)",
        "piperacillin_tazobactam": r"(ctx-m|ctxm|kpc|ndm|vim|imp-|oxa-|tem|cmy|dha)",
        "tetracycline": r"(tet)", "nitrofurantoin": r"(oqx)"},
    "sa": {
        "cefoxitin": r"(meca|mecc)", "methicillin": r"(meca|mecc)",
        "erythromycin": r"(erm|msr|mph|mef|ere)", "clindamycin": r"(erm|lnu|lin[ab]|vga|lsa|cfr)",
        "ciprofloxacin": r"(qnr)"},
}
N_ELIGIBLE = {
    "ecoli": {"tobramycin", "gentamicin", "amikacin", "trimethoprim", "trimethoprim_sulphamethoxazole"},
    "kp": {"amikacin", "gentamicin", "tobramycin", "tetracycline"},
    "sa": {"cefoxitin", "methicillin", "erythromycin", "clindamycin"},
}
AMR_KEYWORDS = (r"(^bla|lactamase|^dfr|^sul[0-9]|^erm|^mef[ae]|^mph|^ere|^msr|"
                r"^aac\(|^aph\(|^ant\(|^aad|^arma|^rmt|^npma|^qnr|^oqx|^tet|^cat[ab]|"
                r"^cmy|^ctx-m|^shv|^tem|^oxa-|^kpc|^ndm|^vim|^imp-|^fosa|^van[abc]|"
                r"^mec[ac]|^lnu|^vga|^lsa|^cfr)")

_anno = {}
def _load_anno(species="ecoli"):
    if species not in _anno:
        d = {}
        with open(SPECIES[species]["anno"], newline="") as fh:
            rd = csv.reader(fh); next(rd, None)
            for row in rd:
                if row:
                    d[row[0].strip().lower()] = row[-1].strip().lower() if len(row) > 1 else ""
        _anno[species] = d
    return _anno[species]

def three_state(pair, drug):
    sp = getattr(pair, "species", "ecoli")
    anno = _load_anno(sp)
    genes = [g.lower() for g in pair.pan_genes]
    det_pat = DRUG_DET[sp].get(drug)
    amr_re = re.compile(AMR_KEYWORDS); det_re = re.compile(det_pat) if det_pat else None
    text = lambda g: g + " " + anno.get(g, "")
    # Determinant regex is matched at the START of the gene name (same anchoring as AMR_KEYWORDS).
    # v5 matched it anywhere in name+annotation free text, which hit common words (logged deviation D3).
    det_cols = [i for i, g in enumerate(genes) if det_re and det_re.match(g)]
    amr_cols = [i for i, g in enumerate(genes) if amr_re.search(text(g))]
    PA = pair.pan
    has_det = PA[:, det_cols].sum(1) > 0 if det_cols else np.zeros(PA.shape[0], bool)
    has_amr = PA[:, amr_cols].sum(1) > 0 if amr_cols else np.zeros(PA.shape[0], bool)
    n_ok = drug in N_ELIGIBLE.get(sp, set())
    K = np.empty(PA.shape[0], dtype=object)
    for i in range(PA.shape[0]):
        if det_re is None: K[i] = "U?"
        elif has_det[i]: K[i] = "R+"
        elif has_amr[i] or not n_ok: K[i] = "U?"
        else: K[i] = "N"
    return K, {"n_det_cols": len(det_cols), "n_amr_cols": len(amr_cols), "det_pattern": det_pat,
               "n_eligible_drug": n_ok, "source": "pangenome-annotation proxy (UNQUALIFIED)",
               "det_genes": [pair.pan_genes[i] for i in det_cols][:50],
               "counts": {k: int((K == k).sum()) for k in ("R+", "N", "U?")}}
