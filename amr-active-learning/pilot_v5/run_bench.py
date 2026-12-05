import subprocess, time, os, resource, glob, sys
BASE="/workspace/lineageguard/al_redesign"
os.environ["PATH"]=f"{BASE}/amrfinder_env/bin:"+os.environ["PATH"]
os.environ["LD_LIBRARY_PATH"]=f"{BASE}/amrfinder_env/lib:"+os.environ.get("LD_LIBRARY_PATH","")
DB=f"{BASE}/amrfinder_db/2026-10-29.1"
OUT=f"{BASE}/pilot_v5/bench_amrfinder"; os.makedirs(OUT,exist_ok=True)
ORG={"ec":"Escherichia","kp":"Klebsiella_pneumoniae","sa":"Staphylococcus_aureus"}
res=open(f"{OUT}/timing_results.tsv","w")
res.write("species\tgenome\torganism\tthreads\twall_s\tpeak_rss_kb\thits\n")
def peak_rss_kb(pid_stat_before):  # use ru_maxrss of children
    return resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
for sp in ["ec","kp","sa"]:
    org=ORG[sp]
    for f in sorted(glob.glob(f"{BASE}/pilot_v5/bench_assemblies/{sp}_*.fna")):
        g=os.path.basename(f)[:-4]
        otsv=f"{OUT}/{g}.tsv"
        before=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        t0=time.time()
        p=subprocess.run(["amrfinder","-n",f,"--organism",org,"-d",DB,"--threads","1","-o",otsv],
                         capture_output=True,text=True)
        wall=time.time()-t0
        after=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        rss=after  # ru_maxrss is max over all children so far; record delta too
        hits=(sum(1 for _ in open(otsv))-1) if os.path.exists(otsv) else -1
        res.write(f"{sp}\t{g}\t{org}\t1\t{wall:.2f}\t{after}\t{hits}\n"); res.flush()
        print(f"done {sp} {g} wall={wall:.2f}s peak_children_rss_kb={after} hits={hits}",flush=True)
res.close()
print("BENCH_DONE")
