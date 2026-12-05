"""After fetch_annotate.sh finishes: retry still-invalid genomes once with the same command
and versions (PLAN_v6.0 §3.1). Does not edit fetch_annotate.sh."""
import subprocess, sys, os, time
from pathlib import Path

B = Path("/workspace/lineageguard/al_redesign")
A = B / "pilot_v51" / "assemblies"
R = B / "pilot_v51" / "amrfinder"
AMR = B / "amrfinder_env" / "bin" / "amrfinder"
DB = B / "amrfinder_db" / "latest"
ORG = dict(kp="Klebsiella_pneumoniae", sa="Staphylococcus_aureus")

sys.path.insert(0, str(B / "lgal"))
from lgal.amrfinder_parse import annotation_status, fasta_nonempty

def ids(sp):
    return [l.strip() for l in open(A / f"{sp}_ids.txt") if l.strip()]

def retry_one(sp, g):
    org = ORG[sp]
    fna = A / "fna" / f"{sp}_{g}.fna"
    tsv = R / "tsv" / f"{sp}_{g}.tsv"
    log = R / "log" / f"{sp}_{g}.log"
    if not fasta_nonempty(fna):
        return "NOFASTA"
    tmp = Path(str(tsv) + ".retry-tmp")
    env = os.environ.copy()
    env["PATH"] = str(B / "amrfinder_env" / "bin") + ":" + env.get("PATH", "")
    with open(log, "a") as lf:
        lf.write(f"\n# retry {time.strftime('%Y-%m-%d %H:%M:%S IST')}\n")
        p = subprocess.run(
            [str(AMR), "-n", str(fna), "--organism", org, "--plus", "-d", str(DB),
             "--threads", "2", "--name", g, "-o", str(tmp)],
            stdout=lf, stderr=subprocess.STDOUT, env=env)
        lf.write(f"\nexit={p.returncode}\n")
    if p.returncode == 0 and tmp.is_file():
        tmp.replace(tsv)
        return "OK"
    return f"FAIL:{p.returncode}"

def main():
    todo = []
    for sp in ("sa", "kp"):
        for g in ids(sp):
            st = annotation_status(sp, g)
            if not st["valid"]:
                todo.append((sp, g, st))
    print(f"RETRY_CANDIDATES {len(todo)}", flush=True)
    results = {}
    for sp, g, st in todo:
        r = retry_one(sp, g)
        st2 = annotation_status(sp, g)
        print(f"RETRY {sp} {g} {r} valid={st2['valid']}", flush=True)
        results[f"{sp}:{g}"] = dict(result=r, valid_after=st2["valid"])
    out = B / "v6" / "retry_annotate.json"
    import json
    json.dump(dict(n=len(todo), results=results), open(out, "w"), indent=1)
    still = sum(1 for v in results.values() if not v["valid_after"])
    print(f"RETRY_DONE still_invalid={still}", flush=True)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
