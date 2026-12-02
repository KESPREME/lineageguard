"""Catalogue family lists from AMRFinderPlus DB 2026-10-29.1 only (PLAN_v6.0 §4.3.1).
Zero phenotype join."""
from __future__ import annotations
import csv, hashlib
from pathlib import Path
from .amrfinder_parse import DB, BASE

def _load_fam():
    par, nodes = {}, {}
    with open(DB / "fam.tsv", newline="") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row or row[0].startswith("#"):
                continue
            par[row[0]] = row[1]
            nodes[row[0]] = row
    return par, nodes

def ancestors(par, n):
    out, s, seen = [], n, set()
    while s in par and par[s] and par[s] != s and s not in seen and len(out) < 30:
        seen.add(s)
        s = par[s]
        out.append(s)
    return out

def chain(par, n):
    return [n] + ancestors(par, n)

def subtree(par, root):
    return {n for n in par if root in chain(par, n)}

def _load_alleles():
    rows = []
    with open(DB / "AMRProt.fa") as f:
        for line in f:
            if line.startswith(">"):
                rows.append(line[1:].strip().split("|"))
    return rows

def build_lists():
    par, nodes = _load_fam()
    alleles = _load_alleles()
    fam_of = {a[3]: a[4] for a in alleles if len(a) >= 10}
    product_of = {a[3]: a[9] for a in alleles if len(a) >= 10}
    F_AmpC = frozenset(subtree(par, "bla-C"))
    F_OXA1 = frozenset(subtree(par, "blaOXA-1_fam"))
    F_OXA2 = frozenset(subtree(par, "blaOXA-2_fam"))
    F_OXA10 = frozenset(subtree(par, "blaOXA-10_fam"))
    G_rmt = frozenset(subtree(par, "rmt") | subtree(par, "npmA_gen"))
    ir = set()
    for a in alleles:
        if len(a) < 10:
            continue
        if "inhibitor-resistant" not in a[9].lower():
            continue
        fam = a[4]
        ch = set(chain(par, fam)) if fam in par or True else set()
        if ch & {"blaTEM", "blaSHV"} or fam in {"blaTEM", "blaSHV"}:
            ir.add(a[3])
    IR = frozenset(ir)
    return dict(par=par, nodes=nodes, fam_of=fam_of, product_of=product_of,
                F_AmpC=F_AmpC, F_OXA1=F_OXA1, F_OXA2=F_OXA2, F_OXA10=F_OXA10,
                G_rmt=G_rmt, IR_TEM_SHV=IR)

_LISTS = None

def lists():
    global _LISTS
    if _LISTS is None:
        _LISTS = build_lists()
    return _LISTS

def resolve_family(symbol: str):
    L = lists()
    if symbol in L["fam_of"]:
        return L["fam_of"][symbol], "allele"
    if symbol in L["nodes"]:
        return symbol, "node_id"
    prefix = symbol.split("_", 1)[0]
    if prefix in L["nodes"]:
        return prefix, "prefix"
    return None, "unmapped"

def family_lists_for(symbol: str):
    fam, how = resolve_family(symbol)
    if fam is None:
        return [], how
    L = lists()
    ch = set(chain(L["par"], fam)) if fam in L["par"] or fam else {fam}
    ch.add(fam)
    hits = []
    for name, rootset in (("F_AmpC", L["F_AmpC"]), ("F_OXA1", L["F_OXA1"]),
                          ("F_OXA2", L["F_OXA2"]), ("F_OXA10", L["F_OXA10"]),
                          ("G_rmt", L["G_rmt"])):
        if ch & rootset or fam in rootset:
            hits.append(name)
    if symbol in L["IR_TEM_SHV"]:
        hits.append("IR_TEM/SHV")
    return hits, how

def write_catalogue_lists(path=None):
    path = Path(path or (BASE / "v6" / "catalogue_lists.tsv"))
    path.parent.mkdir(parents=True, exist_ok=True)
    L = lists()
    rows = [("list", "kind", "value")]
    for name, kind in (("F_AmpC", "node"), ("F_OXA1", "node"), ("F_OXA2", "node"),
                       ("F_OXA10", "node"), ("G_rmt", "node")):
        key = name.replace("/", "_")
        for v in sorted(L[key if key != "F_OXA10" else "F_OXA10"] if name != "F_OXA10" else L["F_OXA10"]):
            rows.append((name, kind, v))
    # fix OXA keys already correct
    # rewrite cleanly
    rows = [("list", "kind", "value")]
    mapping = [("F_AmpC", "node", L["F_AmpC"]), ("F_OXA1", "node", L["F_OXA1"]),
               ("F_OXA2", "node", L["F_OXA2"]), ("F_OXA10", "node", L["F_OXA10"]),
               ("G_rmt", "node", L["G_rmt"]), ("IR_TEM/SHV", "allele", L["IR_TEM_SHV"])]
    for name, kind, vals in mapping:
        for v in sorted(vals):
            rows.append((name, kind, v))
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerows(rows)
    h = hashlib.sha256(path.read_bytes()).hexdigest()
    (path.with_suffix(".sha256")).write_text(h + "  " + path.name + "\n")
    return path, h, {n: len(v) for n, _, v in mapping}

# Drug token / family matching (PLAN_v6.0 §4.3)
# drug keys match PairData.drug (underscores)
N_ELIGIBLE_V6 = {
    ("kp", "amikacin"), ("kp", "gentamicin"), ("kp", "tobramycin"),
    ("kp", "tetracycline"), ("sa", "erythromycin"),
}
GENERIC_TOKENS = frozenset({
    "BETA-LACTAM", "AMINOGLYCOSIDE", "MACROLIDE", "LINCOSAMIDE", "PHENICOL", "EFFLUX",
})
CLASS_GENERIC = {
    ("kp", "amikacin"): "AMINOGLYCOSIDE",
    ("kp", "gentamicin"): "AMINOGLYCOSIDE",
    ("kp", "tobramycin"): "AMINOGLYCOSIDE",
    ("sa", "erythromycin"): "MACROLIDE",
}
TOKEN_SETS = {
    ("kp", "amikacin"): frozenset({"AMIKACIN"}),
    ("kp", "gentamicin"): frozenset({"GENTAMICIN"}),
    ("kp", "tobramycin"): frozenset({"TOBRAMYCIN"}),
    ("kp", "imipenem"): frozenset({"CARBAPENEM"}),
    ("kp", "meropenem"): frozenset({"CARBAPENEM"}),
    ("kp", "tetracycline"): frozenset({"TETRACYCLINE"}),
    ("sa", "ciprofloxacin"): frozenset({"QUINOLONE", "FLUOROQUINOLONE"}),
    ("sa", "erythromycin"): frozenset({"ERYTHROMYCIN"}),
}
# beta-lactams with extra family rules are handled in row_matches()
CANDIDATE_PAIRS = [
    ("kp", "amikacin"), ("kp", "cefepime"), ("kp", "cefoxitin"), ("kp", "gentamicin"),
    ("kp", "imipenem"), ("kp", "meropenem"), ("kp", "piperacillin_tazobactam"),
    ("kp", "tetracycline"), ("kp", "tobramycin"),
    ("sa", "ciprofloxacin"), ("sa", "erythromycin"),
]

def row_matches(species, drug, symbol, subclass) -> bool:
    """Does this kept row count toward c_d? Tokens are exact, whole, case-sensitive."""
    from .amrfinder_parse import tokens
    toks = set(tokens(subclass))
    key = (species, drug)
    L = lists()
    flists, _ = family_lists_for(symbol)
    fl = set(flists)
    if key == ("kp", "cefepime"):
        if "CARBAPENEM" in toks:
            return True
        if "CEPHALOSPORIN" in toks and not (fl & {"F_AmpC", "F_OXA1"}):
            return True
        return False
    if key == ("kp", "cefoxitin"):
        return "CARBAPENEM" in toks or "F_AmpC" in fl
    if key == ("kp", "piperacillin_tazobactam"):
        return ("CARBAPENEM" in toks or bool(fl & {"F_AmpC", "F_OXA1", "F_OXA2", "F_OXA10", "IR_TEM/SHV"}))
    T = TOKEN_SETS.get(key)
    if T is None:
        return False
    # generic class tokens are never counted in c_d
    return bool(toks & T)

def triggers_guard(species, drug, symbol, subclass) -> bool:
    """§4.4 class-generic / G_rmt guard: c stays 0 but K becomes U? not N."""
    from .amrfinder_parse import tokens
    toks = set(tokens(subclass))
    key = (species, drug)
    gen = CLASS_GENERIC.get(key)
    if gen and gen in toks:
        return True
    if key in (("kp", "amikacin"), ("kp", "tobramycin")):
        flists, _ = family_lists_for(symbol)
        if "G_rmt" in flists:
            return True
    return False

def q_from_c(c: int) -> float:
    return 1.0 - 2.0 ** (-int(c))
