#!/usr/bin/env python3
"""Schema-only dry-run parse of finished AMRFinderPlus TSVs.
Columns and row counts only. No phenotype join. No sealed labels."""
from __future__ import annotations
import csv, collections, glob, os, sys
from pathlib import Path

ROOT = Path("/workspace/lineageguard/al_redesign")
DB = ROOT / "amrfinder_db" / "2026-10-29.1"
TSVDIR = ROOT / "pilot_v51" / "amrfinder" / "tsv"
LOGDIR = ROOT / "pilot_v51" / "amrfinder" / "log"
ASM = ROOT / "pilot_v51" / "assemblies"

HEADER = [
    "Name", "Protein id", "Contig id", "Start", "Stop", "Strand",
    "Element symbol", "Element name", "Scope", "Type", "Subtype",
    "Class", "Subclass", "Method", "Target length",
    "Reference sequence length", "% Coverage of reference",
    "% Identity to reference", "Alignment length",
    "Closest reference accession", "Closest reference name",
    "HMM accession", "HMM description",
]
assert len(HEADER) == 23

# ---- catalogue (DB only) ----
par, nodes = {}, {}
with open(DB / "fam.tsv") as f:
    for r in csv.reader(f, delimiter="\t"):
        if not r or r[0].startswith("#"):
            continue
        par[r[0]] = r[1]
        nodes[r[0]] = r

def ancestors(n):
    out, s, seen = [], n, set()
    while s in par and par[s] and par[s] != s and s not in seen and len(out) < 30:
        seen.add(s)
        s = par[s]
        out.append(s)
    return out

def chain(n):
    return [n] + ancestors(n)

def subtree(root):
    return {n for n in par if root in chain(n)}

F_AmpC = subtree("bla-C")
F_OXA1 = subtree("blaOXA-1_fam")
F_OXA2 = subtree("blaOXA-2_fam")
F_OXA10 = subtree("blaOXA-10_fam")
G_rmt = subtree("rmt") | subtree("npmA_gen")

alleles = []
with open(DB / "AMRProt.fa") as f:
    for line in f:
        if line.startswith(">"):
            alleles.append(line[1:].strip().split("|"))
fam_of = {a[3]: a[4] for a in alleles if len(a) >= 10}
subclass_of = {a[3]: a[7] for a in alleles if len(a) >= 10}
product_of = {a[3]: a[9] for a in alleles if len(a) >= 10}
IR_TEM_SHV = {a[3] for a in alleles if len(a) >= 10
              and "inhibitor-resistant" in a[9].lower()
              and (set(chain(a[4])) & {"blaTEM", "blaSHV"} or a[4] in {"blaTEM", "blaSHV"})}

# gene prefixes for Kp/Sa POINT_DISRUPT
gene_prefixes = set()
with open(DB / "AMRProt-mutation.tsv") as f:
    for r in csv.reader(f, delimiter="\t"):
        if not r or r[0].startswith("#"):
            continue
        if r[0] in ("Klebsiella_pneumoniae", "Staphylococcus_aureus"):
            gene_prefixes.add(r[3].split("_", 1)[0])

def resolve_family(symbol):
    if symbol in fam_of:
        return fam_of[symbol], "allele"
    if symbol in nodes:
        return symbol, "node_id"
    prefix = symbol.split("_", 1)[0]
    if prefix in nodes:
        return prefix, "prefix"
    return None, "unmapped"

def in_list(fam):
    if fam is None:
        return []
    ch = set(chain(fam))
    hits = []
    if ch & F_AmpC or fam in F_AmpC:
        hits.append("F_AmpC")
    if ch & F_OXA1 or fam in F_OXA1:
        hits.append("F_OXA1")
    if ch & F_OXA2 or fam in F_OXA2:
        hits.append("F_OXA2")
    if ch & F_OXA10 or fam in F_OXA10:
        hits.append("F_OXA10")
    if ch & G_rmt or fam in G_rmt:
        hits.append("G_rmt")
    return hits

# ids expected (id lists, not phenotypes)
kp_ids = [l.strip() for l in open(ASM / "kp_ids.txt") if l.strip()]
sa_ids = [l.strip() for l in open(ASM / "sa_ids.txt") if l.strip()]

def parse_one(path: Path):
    rec = {
        "name": path.name,
        "species": "kp" if path.name.startswith("kp_") else "sa",
        "ok_header": False,
        "n_fields": None,
        "header": None,
        "n_data": 0,
        "errors": [],
        "methods": collections.Counter(),
        "type_scope_subtype": collections.Counter(),
        "pce_cov": [],
        "pd_fail": [],
        "unmapped": [],
        "core_amr": 0,
    }
    try:
        with open(path, newline="") as f:
            first = f.readline()
            if not first:
                rec["errors"].append("empty_file")
                return rec
            hdr = first.rstrip("\n").split("\t")
            rec["n_fields"] = len(hdr)
            rec["header"] = hdr
            rec["ok_header"] = hdr == HEADER
            if not rec["ok_header"]:
                rec["errors"].append("bad_header")
            for i, line in enumerate(f, start=2):
                if not line.strip():
                    continue
                cols = line.rstrip("\n").split("\t")
                rec["n_data"] += 1
                if len(cols) != 23:
                    rec["errors"].append(f"row_{i}_nf_{len(cols)}")
                    continue
                # indices: 6 symbol, 8 scope, 9 type, 10 subtype, 13 method, 16 coverage
                symbol, scope, typ, subtype, method = cols[6], cols[8], cols[9], cols[10], cols[13]
                rec["methods"][method] += 1
                rec["type_scope_subtype"][(typ, scope, subtype)] += 1
                if typ == "AMR" and scope == "core":
                    rec["core_amr"] += 1
                    if method.startswith("PARTIAL_CONTIG_END"):
                        try:
                            rec["pce_cov"].append(float(cols[16]))
                        except ValueError:
                            rec["pce_cov"].append(None)
                    if subtype == "POINT_DISRUPT":
                        gene = symbol.split("_", 1)[0]
                        if gene not in gene_prefixes:
                            rec["pd_fail"].append(symbol)
                    fam, how = resolve_family(symbol)
                    if how == "unmapped":
                        rec["unmapped"].append(symbol)
    except Exception as e:
        rec["errors"].append(f"exception:{type(e).__name__}")
    return rec

def main():
    files = sorted(TSVDIR.glob("*.tsv"))
    by = {"kp": [], "sa": []}
    bad_header = []
    header_only = collections.Counter()
    pd_fail = []
    unmapped = collections.Counter()
    methods = collections.Counter()
    tss = collections.Counter()
    pce = []
    row_nf = 0
    exceptions = []
    core_amr = 0
    n_data = 0
    for p in files:
        r = parse_one(p)
        sp = r["species"]
        by[sp].append(r)
        if not r["ok_header"]:
            bad_header.append((r["name"], r["n_fields"], r["header"][:3] if r["header"] else None))
        if r["n_data"] == 0 and r["ok_header"]:
            header_only[sp] += 1
        pd_fail.extend((r["name"], s) for s in r["pd_fail"])
        for s in r["unmapped"]:
            unmapped[s] += 1
        methods.update(r["methods"])
        tss.update(r["type_scope_subtype"])
        pce.extend(r["pce_cov"])
        row_nf += sum(1 for e in r["errors"] if e.startswith("row_"))
        if any(e.startswith("exception") for e in r["errors"]):
            exceptions.append((r["name"], r["errors"]))
        core_amr += r["core_amr"]
        n_data += r["n_data"]

    kp_tsv = {p.name[3:-4] for p in files if p.name.startswith("kp_")}
    sa_tsv = {p.name[3:-4] for p in files if p.name.startswith("sa_")}
    kp_fna = {p.name[3:-4] for p in (ASM / "fna").glob("kp_*.fna")}
    sa_fna = {p.name[3:-4] for p in (ASM / "fna").glob("sa_*.fna")}
    kp_log = {p.name[3:-4] for p in LOGDIR.glob("kp_*.log")}
    sa_log = {p.name[3:-4] for p in LOGDIR.glob("sa_*.log")}

    out = []
    def pr(*a):
        out.append(" ".join(map(str, a)))

    pr("SCHEMA-ONLY DRY-RUN (no phenotype join, no sealed labels)")
    pr("Time: box-local 1 Dec 2026 ~23:40 IST (Asia/Calcutta)")
    pr("Input:", TSVDIR)
    pr("DB:", DB)
    pr("Gene prefixes (Kp/Sa AMRProt-mutation.tsv):", len(gene_prefixes))
    pr("Family list sizes: F_AmpC", len(F_AmpC), "F_OXA1", len(F_OXA1),
       "F_OXA2", len(F_OXA2), "F_OXA10", len(F_OXA10),
       "G_rmt", len(G_rmt), "IR_TEM/SHV alleles", len(IR_TEM_SHV))
    pr()
    pr("== Completeness (id lists vs fna vs log vs tsv; annotation still running) ==")
    pr("Kp ids", len(kp_ids), "fna", len(kp_fna), "log", len(kp_log), "tsv", len(kp_tsv),
       "tsv missing vs ids", len(set(kp_ids) - kp_tsv),
       "tsv not in ids", len(kp_tsv - set(kp_ids)))
    pr("Sa ids", len(sa_ids), "fna", len(sa_fna), "log", len(sa_log), "tsv", len(sa_tsv),
       "tsv missing vs ids", len(set(sa_ids) - sa_tsv),
       "tsv not in ids", len(sa_tsv - set(sa_ids)))
    pr("TSVs parsed:", len(files), "(kp", len(by["kp"]), "sa", len(by["sa"]), ")")
    pr()
    pr("== (i) 23-column header ==")
    pr("Expected:", " | ".join(HEADER))
    pr("Bad headers:", len(bad_header))
    for x in bad_header[:10]:
        pr(" ", x)
    pr("Rows with !=23 fields:", row_nf)
    pr("Parse exceptions:", len(exceptions))
    pr("Header-only valid TSVs: kp", header_only["kp"], "sa", header_only["sa"])
    pr("Total data rows:", n_data, "core-AMR rows:", core_amr)
    pr()
    pr("== Methods (all rows) ==")
    for k, v in methods.most_common():
        pr(f"  {k}\t{v}")
    pr("== Type, Scope, Subtype ==")
    for k, v in sorted(tss.items(), key=lambda x: (-x[1], x[0])):
        pr(f"  {k}\t{v}")
    pce_ok = [c for c in pce if c is not None]
    pr("PARTIAL_CONTIG_END* core-AMR coverage: n", len(pce),
       "min", min(pce_ok) if pce_ok else None,
       "max", max(pce_ok) if pce_ok else None,
       "n_lt_50", sum(1 for c in pce_ok if c < 50),
       "n_lt_40", sum(1 for c in pce_ok if c < 40))
    pr()
    pr("== (ii) POINT_DISRUPT prefix assertion failures ==")
    pr("Failures:", len(pd_fail))
    for x in pd_fail[:20]:
        pr(" ", x)
    pr()
    pr("== (iii) Unmapped core-AMR Element symbols (§4.3.1) ==")
    pr("Distinct unmapped symbols:", len(unmapped), "row count:", sum(unmapped.values()))
    # inspect whether any unmapped could belong to locked lists
    maybe = []
    keywords = ("blaCMY", "blaDHA", "blaFOX", "blaACT", "blaMIR", "blaMOX", "blaACC",
                "blaLAT", "blaBIL", "blaOXA-1", "blaOXA-2", "blaOXA-10", "blaTEM",
                "blaSHV", "rmt", "npm", "armA")
    for s, c in unmapped.most_common():
        hint = [k for k in keywords if s.startswith(k) or k in s]
        # also try looser: strip punctuation
        fam, how = resolve_family(s)
        maybe.append((s, c, hint, how, in_list(fam)))
    belong = [m for m in maybe if m[2] or m[4]]
    pr("Unmapped symbols that look like F_AmpC/F_OXA/IR_TEM-SHV/G_rmt:", len(belong))
    for m in belong:
        pr(" ", m)
    pr("All unmapped symbols (symbol, count):")
    for s, c in unmapped.most_common():
        pr(f"  {s}\t{c}")
    pr()
    pr("RESULT: header_ok", len(bad_header) == 0 and row_nf == 0,
       "pd_fail", len(pd_fail),
       "unmapped_in_locked_lists", len(belong),
       "partial_snapshot", "YES (fetch_annotate.sh still running; Kp incomplete)")
    text = "\n".join(out) + "\n"
    dest = ROOT / "r3_work" / "dryrun_schema_report.txt"
    dest.write_text(text)
    sys.stdout.write(text)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
