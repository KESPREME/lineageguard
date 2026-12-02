"""PLAN_v6.0 §10 item 6: schema-only dry-run parse of every finished Kp and Sa TSV.
Zero phenotype join. No sealed labels."""
import json, sys, os, hashlib, time
from collections import Counter
from datetime import datetime
from pathlib import Path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lgal.amrfinder_parse import (AMRFINDER_TSV_HEADER, TSVDIR, annotation_status,
                                  parse_kept_rows, disrupt_gene)
from lgal.catalogue_lists import family_lists_for

ASM = Path("/workspace/lineageguard/al_redesign/pilot_v51/assemblies")
OUT = Path("/workspace/lineageguard/al_redesign/v6/dryrun_schema_report.txt")
OUTJ = Path("/workspace/lineageguard/al_redesign/v6/dryrun_schema_report.json")
LOCKED = ("F_AmpC", "F_OXA1", "F_OXA2", "F_OXA10", "IR_TEM/SHV", "G_rmt")

def load_ids(sp):
    return [l.strip() for l in open(ASM / f"{sp}_ids.txt") if l.strip()]

def main():
    t0 = time.time()
    lines = []
    def pr(*a):
        lines.append(" ".join(map(str, a)))
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S IST")
    pr("SCHEMA-ONLY DRY-RUN (PLAN_v6.0 §10 item 6). No phenotype join, no sealed labels.")
    pr("Time:", now, "(Asia/Calcutta)")
    pr("Header constant fields:", len(AMRFINDER_TSV_HEADER))
    summary = {}
    unmapped = Counter()
    belong = []
    pd_fail = []
    bad_header = 0
    row_nf = 0
    header_only = Counter()
    n_data = 0
    core = 0
    pce = []
    methods = Counter()
    statuses = {"kp": {}, "sa": {}}
    for sp, expect in (("kp", load_ids("kp")), ("sa", load_ids("sa"))):
        tsvs = {p.name[len(sp)+1:-4] for p in TSVDIR.glob(f"{sp}_*.tsv")}
        pr(f"== {sp}: ids {len(expect)} tsv {len(tsvs)} missing {len(set(expect)-tsvs)} extra {len(tsvs-set(expect))}")
        summary[sp] = dict(n_ids=len(expect), n_tsv=len(tsvs),
                           missing=sorted(set(expect)-tsvs), extra=sorted(tsvs-set(expect)))
        for g in sorted(tsvs):
            st = annotation_status(sp, g)
            statuses[sp][g] = st
            if st["tsv_exists"] and not st["header_ok"]:
                bad_header += 1
            if st["header_ok"] and st["n_data"] == 0:
                header_only[sp] += 1
            if not st["header_ok"]:
                continue
            try:
                for r in parse_kept_rows(st["path"]):
                    n_data += 1
                    core += 1
                    methods[r["method"]] += 1
                    if r["subtype"] == "POINT_DISRUPT":
                        try:
                            disrupt_gene(r["symbol"])
                        except AssertionError:
                            pd_fail.append((sp, g, r["symbol"]))
                    fl, how = family_lists_for(r["symbol"])
                    if how == "unmapped":
                        unmapped[r["symbol"]] += 1
                        if any(x in fl for x in LOCKED):
                            belong.append((sp, g, r["symbol"], fl))
                    if r["method"].startswith("PARTIAL_CONTIG_END") and r["coverage"] is not None:
                        pce.append(r["coverage"])
            except ValueError as e:
                if "fields" in str(e):
                    row_nf += 1
                else:
                    raise
    valid_kp = sum(1 for s in statuses["kp"].values() if s["valid"])
    valid_sa = sum(1 for s in statuses["sa"].values() if s["valid"])
    pr("Valid annotations: kp", valid_kp, "of", len(statuses["kp"]), "sa", valid_sa, "of", len(statuses["sa"]))
    pr("Bad headers:", bad_header, "rows with !=23 fields:", row_nf)
    pr("Header-only valid TSVs: kp", header_only["kp"], "sa", header_only["sa"])
    pr("Kept core-AMR rows parsed:", core, "methods:", dict(methods))
    pr("POINT_DISRUPT prefix failures:", len(pd_fail))
    pr("Unmapped core-AMR symbols:", len(unmapped), "rows", int(sum(unmapped.values())))
    pr("Unmapped symbols in locked lists:", len(belong))
    if pce:
        pr("PCE coverage n", len(pce), "min", min(pce), "max", max(pce),
           "n_lt_50", sum(1 for c in pce if c < 50))
    ok = (bad_header == 0 and row_nf == 0 and len(pd_fail) == 0 and len(belong) == 0
          and len(summary["kp"]["missing"]) == 0 and len(summary["sa"]["missing"]) == 0)
    # missing TSV is completeness, not a parser failure; item 6 is about finished TSVs
    parse_ok = bad_header == 0 and row_nf == 0 and len(pd_fail) == 0 and len(belong) == 0
    complete = len(summary["kp"]["missing"]) == 0 and len(summary["sa"]["missing"]) == 0
    pr("PARSE_OK", parse_ok, "COMPLETE", complete, "wall_s", round(time.time()-t0, 1))
    text = "\n".join(lines) + "\n"
    # unmapped list (symbols only)
    text += "Unmapped symbols (symbol\\tcount):\n"
    for s, c in unmapped.most_common():
        text += f"  {s}\t{c}\n"
    OUT.write_text(text)
    rec = dict(parse_ok=parse_ok, complete=complete, bad_header=bad_header, row_nf=row_nf,
               pd_fail=pd_fail, belong=belong, header_only=dict(header_only),
               n_unmapped=len(unmapped), n_unmapped_rows=int(sum(unmapped.values())),
               n_tsv=dict(kp=len(statuses["kp"]), sa=len(statuses["sa"])),
               n_valid=dict(kp=valid_kp, sa=valid_sa),
               n_ids=dict(kp=summary["kp"]["n_ids"], sa=summary["sa"]["n_ids"]),
               n_missing=dict(kp=len(summary["kp"]["missing"]), sa=len(summary["sa"]["missing"])),
               missing=dict(kp=summary["kp"]["missing"], sa=summary["sa"]["missing"]),
               time=now)
    OUTJ.write_text(json.dumps(rec, indent=1))
    h = hashlib.sha256(OUT.read_bytes()).hexdigest()
    (OUT.with_suffix(".sha256")).write_text(h + "  " + OUT.name + "\n")
    print(text)
    print("REPORT", OUT, "sha256", h)
    return 0 if parse_ok and complete else 1

if __name__ == "__main__":
    raise SystemExit(main())
