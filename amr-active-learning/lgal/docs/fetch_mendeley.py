"""Fetch Yu et al. K. pneumoniae + S. aureus files from Mendeley zs2mbjv7dn v3 (public, no login).
Only the feature/label files are fetched (not the large result tarballs). Each file is sha256-checked
against the Mendeley file listing saved earlier in data/files_<folder>.json."""
import json, subprocess, hashlib, os, sys
D = "/workspace/lineageguard/al_redesign/data"
JOBS = {"mendeley_kp": ["566c930b-cfbb-49b1-9859-933584e10ced", "d3a2578d-f4eb-4371-bce4-67e5e245961a"],
        "mendeley_sa": ["09c266bb-3953-497d-ba1d-017ae5cb0ed2", "6fd7a425-f43b-459b-9089-555db7319721"]}
SKIP = ("_result.tar.gz",)
log = []
for out, folders in JOBS.items():
    os.makedirs(f"{D}/{out}", exist_ok=True)
    for fo in folders:
        for x in json.load(open(f"{D}/files_{fo}.json")):
            fn = x["filename"]
            if fn.endswith(SKIP): continue
            url = x["content_details"]["download_url"]; exp = x["content_details"]["sha256_hash"]
            dest = f"{D}/{out}/{fn}"
            if not (os.path.exists(dest) and hashlib.sha256(open(dest,'rb').read()).hexdigest() == exp):
                r = subprocess.run(["curl", "-sSL", "--retry", "3", "-o", dest, url])
                if r.returncode: print("FAIL", fn, r.returncode, flush=True)
            got = hashlib.sha256(open(dest,'rb').read()).hexdigest() if os.path.exists(dest) else None
            ok = got == exp
            log.append(dict(dir=out, file=fn, bytes=os.path.getsize(dest) if got else None,
                            expected_size=x.get("size"), sha256=got, sha_ok=ok, url=url))
            print(out, fn, os.path.getsize(dest) if got else None, "OK" if ok else "SHA MISMATCH", flush=True)
json.dump(log, open(f"{D}/mendeley_kp_sa_fetch_log.json", "w"), indent=1)
print("FETCH_DONE", sum(l["sha_ok"] for l in log), "/", len(log))
