#!/usr/bin/env python3
"""Production low-storage genotyping batch runner (Study H).
Usage: run_batch.py --manifest M.csv --out DIR [--parallel 3] [--depth 60] [--max-attempts 3]
Manifest columns used: sample_id, kind (reads|assembly), runs (';' or ',' separated ENA/SRA run or sample accessions), genome_id.
Any other column is ignored and never read. Resumable: samples with status 'done' are skipped.
Per sample keeps: regions.bam(+bai), regions_all.vcf.gz, genome_sites.vcf.gz, regions_depth.tsv.gz, genome_cov.txt,
flagstat.txt, depth_summary.txt, metrics.json, genotype.json, status.json. Temp FASTQ/FASTA/full BAM deleted immediately."""
import argparse,csv,json,os,sys,time,subprocess,shutil,math,fcntl,threading,gzip,traceback
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,'/workspace/tg/prod'); import geno as G
BIN='/workspace/tg/mamba/envs/tg/bin'; os.environ['PATH']=BIN+':'+os.environ['PATH']
REF='/workspace/tg/ref/H37Rv.fa'; BED='/workspace/tg/ref/regions.bed'; GSIZE=4411532
LOGLOCK=threading.Lock()
def sh(cmd,timeout=None,check=True):
    r=subprocess.run(['bash','-o','pipefail','-c',cmd],capture_output=True,text=True,timeout=timeout)
    if check and r.returncode!=0: raise RuntimeError(f'cmd failed ({r.returncode}): {cmd[:200]} :: {r.stderr[-500:]}')
    return r.stdout
def now(): return time.strftime('%Y-%m-%dT%H:%M:%S%z')
class Sample:
    def __init__(s,row,out): s.row=row; s.id=row['sample_id']; s.dir=os.path.join(out,s.id); s.tmp=os.path.join(out,'_tmp',s.id); s.out=out
    def status(s,state,**kw):
        os.makedirs(s.dir,exist_ok=True); p=os.path.join(s.dir,'status.json')
        st=json.load(open(p)) if os.path.exists(p) else {'sample_id':s.id,'attempts':0}
        st.update(kw); st['state']=state; st['updated']=now()
        json.dump(st,open(p+'.tmp','w'),indent=1); os.replace(p+'.tmp',p); return st
    def state(s):
        p=os.path.join(s.dir,'status.json'); return json.load(open(p)) if os.path.exists(p) else {'state':'pending','attempts':0}
def bwlog(out,sample,url,nbytes,secs):
    with LOGLOCK:
        with open(os.path.join(out,'throughput.tsv'),'a') as f: f.write(f'{time.time():.1f}\t{sample}\t{url.split("/")[-1]}\t{nbytes}\t{secs:.2f}\n')
def fetch_range(out,sample,url,dest,need,max_tries=10):
    """Resumable ranged download of bytes [0,need) with stall abort and retries. Returns bytes."""
    if not os.path.exists(dest): open(dest,'wb').close()
    for t in range(max_tries):
        have=os.path.getsize(dest)
        if have>=need: return have
        t0=time.time()
        r=subprocess.run(['curl','-sfL','--connect-timeout','30','--max-time','1200','--speed-limit','100000','--speed-time','20','-r',f'{have}-{need-1}',url,'-o','-'],stdout=open(dest,'ab'),stderr=subprocess.PIPE)
        got=os.path.getsize(dest)-have; bwlog(out,sample,url,got,time.time()-t0)
        if r.returncode not in (0,18,28,56) and got==0: time.sleep(min(60,5*2**t))
    if os.path.getsize(dest)<need: raise RuntimeError(f'download incomplete {url} {os.path.getsize(dest)}/{need}')
    return os.path.getsize(dest)
def count_reads(fq):
    o=sh(f"gzip -dc {fq} 2>/dev/null | awk 'NR%4==2{{n++;s+=length($0)}} END{{print n+0, s+0}}'",check=False).split()
    return int(o[0]),int(o[1])
def ena_meta(acc):
    for t in range(5):
        try:
            o=sh(f"curl -sf --max-time 60 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run&fields=run_accession,fastq_ftp,fastq_bytes,read_count,base_count,library_layout,instrument_platform,library_strategy&format=tsv'")
            rows=[dict(zip(o.split('\n')[0].split('\t'),l.split('\t'))) for l in o.strip().split('\n')[1:]]
            return [r for r in rows if r.get('fastq_ftp') and r.get('instrument_platform')=='ILLUMINA']
        except Exception: time.sleep(5*(t+1))
    raise RuntimeError('ENA metadata failed '+acc)
def do_reads(S,depth,threads):
    os.makedirs(S.tmp,exist_ok=True); m={'kind':'reads','downloads':[]}
    runs=[]
    for acc in S.row['runs'].replace(',',';').split(';'):
        if acc.strip(): runs+=ena_meta(acc.strip())
    seen=set(); runs=[r for r in runs if not (r['run_accession'] in seen or seen.add(r['run_accession']))]
    if not runs: raise RuntimeError('no Illumina FASTQ in ENA')
    m['runs']=runs; remaining=depth*GSIZE; parts=[]; t0=time.time()
    for ri,r in enumerate(runs):
        if remaining<=0: break
        urls=['https://'+u for u in r['fastq_ftp'].split(';')]; fbytes=[int(b) for b in r['fastq_bytes'].split(';')]
        if len(urls)>2: idx=[i for i,u in enumerate(urls) if u.endswith('_1.fastq.gz') or u.endswith('_2.fastq.gz')]; urls=[urls[i] for i in idx]; fbytes=[fbytes[i] for i in idx]
        bc=max(1,int(r['base_count'] or 1)); frac=min(1.0,remaining/bc)
        need=[min(b,int(b*frac*1.06)+2_000_000) for b in fbytes]
        while True:
            files=[]
            for k,(u,b) in enumerate(zip(urls,need)):
                f=os.path.join(S.tmp,f'r{ri}_{k}.fq.gz'); fetch_range(S.out,S.id,u,f,b); files.append(f)
            cnt=[count_reads(f) for f in files]
            avail=min(c[0] for c in cnt)-(0 if all(n>=fb for n,fb in zip(need,fbytes)) else 1)
            unit=sum(c[1]/max(1,c[0]) for c in cnt)  # bases per pair (or per read if single)
            want=math.ceil(remaining/unit) if unit>0 else 0
            whole=all(n>=fb for n,fb in zip(need,fbytes))
            if avail>=want or whole: break
            need=[min(fb,int(n*1.3)+2_000_000) for n,fb in zip(need,fbytes)]
        take=min(avail,want); remaining-=take*unit
        parts.append(dict(files=files,pairs=take,paired=len(files)==2,whole_file=whole,bytes=sum(os.path.getsize(f) for f in files)))
    m['t_download_s']=round(time.time()-t0,1); m['bytes_downloaded']=sum(p['bytes'] for p in parts); m['units_taken']=sum(p['pairs'] for p in parts)
    paired=all(p['paired'] for p in parts)
    def stream(k): return 'cat '+' '.join(f"<(gzip -dc {p['files'][k]} 2>/dev/null | head -n {4*p['pairs']})" for p in parts)
    t1=time.time(); bam=os.path.join(S.tmp,'full.bam')
    rg=f"@RG\\tID:{S.id}\\tSM:{S.id}"
    if paired:
        try: sh(f"bwa mem -t {threads} -v 1 -R '{rg}' {REF} <({stream(0)}) <({stream(1)}) 2>{S.dir}/bwa.log | samtools sort -@1 -m 500M -T {S.tmp}/srt -o {bam} - 2>/dev/null")
        except RuntimeError:
            if 'different names' not in open(f'{S.dir}/bwa.log').read(): raise
            # ENA R1/R2 files out of lockstep: map all reads unpaired (pre-specified fallback, recorded)
            m['pairing_fallback']=True
            if os.path.exists(bam): os.remove(bam)
            sh(f"bwa mem -t {threads} -v 1 -R '{rg}' {REF} <(cat <({stream(0)}) <({stream(1)})) 2>{S.dir}/bwa.log | samtools sort -@1 -m 500M -T {S.tmp}/srt -o {bam} - 2>/dev/null")
    else: sh(f"bwa mem -t {threads} -v 1 -R '{rg}' {REF} <({stream(0)}) 2>{S.dir}/bwa.log | samtools sort -@1 -m 500M -T {S.tmp}/srt -o {bam} - 2>/dev/null")
    for p in parts:
        for f in p['files']: os.remove(f)
    m['t_map_s']=round(time.time()-t1,1)
    sh(f"samtools index {bam} && samtools flagstat {bam} > {S.dir}/flagstat.txt && samtools coverage {bam} > {S.dir}/genome_cov.txt")
    prim=int([l for l in open(f'{S.dir}/flagstat.txt') if l.strip().endswith('primary')][0].split()[0])
    exp=m['units_taken']*(2 if paired else 1)
    m['primary_reads']=prim; m['expected_reads']=exp
    if prim!=exp: raise RuntimeError(f'read count check failed: primary {prim} != expected {exp}')
    t2=time.time()
    sh(f"samtools depth -a {bam} | awk '{{print $3}}' | sort -n | awk '{{a[NR]=$1}} END{{print \"median_depth\",a[int(NR/2)+1]; c=0; for(i in a) if(a[i]>=5)c++; print \"frac_ge5x\",c/NR}}' > {S.dir}/depth_summary.txt")
    sh(f"samtools view -b -L {BED} {bam} > {S.dir}/regions.bam && samtools index {S.dir}/regions.bam && samtools depth -a -b {BED} {bam} | gzip > {S.dir}/regions_depth.tsv.gz")
    sh(f"bcftools mpileup -f {REF} -a AD,DP -q 20 -Q 20 -d 1000 {bam} 2>/dev/null | bcftools call -m --ploidy 1 -v -Ou 2>/dev/null | bcftools norm -f {REF} -Oz -o {S.dir}/genome_sites.vcf.gz 2>/dev/null")
    sh(f"bcftools mpileup -f {REF} -a AD,DP -q 20 -Q 20 -d 1000 -R {BED} {S.dir}/regions.bam 2>/dev/null | bcftools call -m --ploidy 1 -Ou 2>/dev/null | bcftools norm -f {REF} -Oz -o {S.dir}/regions_all.vcf.gz 2>/dev/null")
    m['t_post_s']=round(time.time()-t2,1)
    shutil.rmtree(S.tmp,ignore_errors=True)
    return m
def do_assembly(S):
    os.makedirs(S.tmp,exist_ok=True); m={'kind':'assembly'}; gid=S.row['genome_id']; t0=time.time(); fa=os.path.join(S.tmp,'asm.fna')
    for t in range(6):
        r=subprocess.run(['curl','-sf','--max-time','300','-H','Accept: application/dna+fasta',f'https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,{gid})&limit(100000)','-o',fa])
        if r.returncode==0 and os.path.getsize(fa)>1_000_000 and open(fa).read(1)=='>': break
        time.sleep(5*(t+1))
    else: raise RuntimeError('assembly download failed '+gid)
    m['bytes_downloaded']=os.path.getsize(fa); m['t_download_s']=round(time.time()-t0,1); bwlog(S.out,S.id,'bvbrc:'+gid,m['bytes_downloaded'],m['t_download_s'])
    m['contigs']=int(sh(f"grep -c '>' {fa}")); m['assembly_length']=int(sh(f"grep -v '>' {fa} | tr -d '\\n' | wc -c"))
    paf=os.path.join(S.dir,'asm.paf.gz')
    sh(f"minimap2 -t 2 -cx asm5 --cs {REF} {fa} 2>/dev/null | sort -k6,6 -k8,8n | gzip > {paf}")
    sh(f"zcat {paf} | paftools.js call -l 1000 -L 1000 -f {REF} -s {S.id} - 2>/dev/null | bgzip > {S.dir}/genome_sites.vcf.gz")
    os.remove(fa)
    # assembly 'depth' = number of qualifying alignments covering each target base (1 = callable)
    regs=[(int(l.split()[1]),int(l.split()[2])) for l in open(BED)]; cov={}
    for l in gzip.open(paf,'rt'):
        f=l.split('\t')
        if int(f[11])<5 or int(f[10])<1000: continue
        for a,b in regs:
            lo,hi=max(a,int(f[7])),min(b,int(f[8]))
            for p in range(lo+1,hi+1): cov[p]=cov.get(p,0)+1
    with gzip.open(f'{S.dir}/regions_depth.tsv.gz','wt') as o:
        for a,b in regs:
            for p in range(a+1,b+1): o.write(f'NC_000962.3\t{p}\t{cov.get(p,0)}\n')
    sh(f"cp {S.dir}/genome_sites.vcf.gz {S.dir}/regions_all.vcf.gz")
    shutil.rmtree(S.tmp,ignore_errors=True); return m
def genotype(S,kind):
    asm=kind=='assembly'
    s,i,mx=G.read_vcf(f'{S.dir}/regions_all.vcf.gz',assembly=asm)
    gs,gi,gmx=G.read_vcf(f'{S.dir}/genome_sites.vcf.gz',assembly=asm)
    dep=G.read_depth(f'{S.dir}/regions_depth.tsv.gz')
    if asm: gmed=None
    else: gmed=int(dict(l.split() for l in open(f'{S.dir}/depth_summary.txt'))['median_depth'])
    if asm: ld=[dict(x,name=x['name']) for x in G.large_deletions(dep,99,maxdepth=0)]
    else: ld=G.large_deletions(dep,gmed)
    tmut=sorted('%s@%s'%x for x in G.gene_mutations(s,i,G.TARGET))
    pmut=sorted('%s@%s'%x for x in G.gene_mutations(gs,gi,G.PANEL,promoters=False))
    lin,hits=G.coll_lineage(gs if asm else s)
    # deletion-aware target coverage: exempt positions inside called deletions
    exempt=set()
    for pos,r,a in i:
        if len(r)>len(a): exempt.update(range(pos+1,pos+len(r)))
    for x in ld: exempt.update(range(x['start'],x['end']+1))
    qc_genes={}
    for g in G.TARGET:
        st,en,sd=G.GENES[g]; pw=G.PROM.get(g,0); a,b=(st-pw,en) if sd=='+' else (st,en+pw)
        ps=[p for p in range(a,b+1) if p not in exempt]; thr=1 if asm else 5
        if not ps: qc_genes[g]=dict(frac_ge_thr=1.0,min_depth=None,thr=thr,all_positions_in_called_deletion=True); continue
        qc_genes[g]=dict(frac_ge_thr=round(sum(dep.get(p,0)>=thr for p in ps)/len(ps),5),min_depth=min(dep.get(p,0) for p in ps),thr=thr)
    gv=[l for l in gzip.open(f'{S.dir}/genome_sites.vcf.gz','rt') if l[0]!='#']
    out=dict(sample_id=S.id,kind=kind,target_mutations=tmut,large_deletions=ld,panel_mutations=pmut,coll_lineage=lin,coll_hits=hits,
             mixed_target_sites=len(mx),genome_variant_sites=len(gv),mixed_genome_variant_sites=len(gmx),target_gene_coverage=qc_genes)
    if not asm:
        gc=open(f'{S.dir}/genome_cov.txt').read().split('\n')[1].split('\t'); ds=dict(l.split() for l in open(f'{S.dir}/depth_summary.txt'))
        fl=open(f'{S.dir}/flagstat.txt').read(); pm=[l for l in fl.split('\n') if 'primary mapped' in l][0].split('(')[1].split('%')[0]
        out.update(genome_median_depth=gmed,genome_breadth_pct=float(gc[5]),genome_frac_ge5x=float(ds['frac_ge5x']),pct_primary_mapped=float(pm))
    json.dump(out,open(f'{S.dir}/genotype.json','w'),indent=1)
def process(row,args):
    S=Sample(row,args.out); st=S.state()
    if st.get('state')=='done': return 'skip'
    if st.get('attempts',0)>=args.max_attempts and st.get('state')=='failed' and not args.retry_failed: return 'failed-skip'
    shutil.rmtree(S.tmp,ignore_errors=True)
    att=st.get('attempts',0)+1; S.status('running',attempts=att,started=now())
    t0=time.time(); ru0=os.times()
    try:
        m=do_reads(S,args.depth,args.threads) if row['kind']=='reads' else do_assembly(S)
        genotype(S,row['kind'])
        ru1=os.times(); m['wall_s']=round(time.time()-t0,1)
        m['stored_bytes']=sum(os.path.getsize(os.path.join(S.dir,f)) for f in os.listdir(S.dir))
        json.dump(m,open(f'{S.dir}/metrics.json','w'),indent=1)
        S.status('done',wall_s=m['wall_s'],bytes_downloaded=m.get('bytes_downloaded'),last_error=None); return 'done'
    except Exception as e:
        shutil.rmtree(S.tmp,ignore_errors=True)
        for f in ('full.bam',): 
            if os.path.exists(os.path.join(S.dir,f)): os.remove(os.path.join(S.dir,f))
        S.status('failed',last_error=str(e)[-800:]); return 'failed'
def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--manifest',required=True); ap.add_argument('--out',required=True)
    ap.add_argument('--parallel',type=int,default=3); ap.add_argument('--depth',type=float,default=60); ap.add_argument('--max-attempts',type=int,default=3)
    ap.add_argument('--passes',type=int,default=3); ap.add_argument('--retry-failed',action='store_true')
    args=ap.parse_args(); args.threads=max(1,(os.cpu_count() or 4)//args.parallel)
    os.makedirs(args.out,exist_ok=True)
    lock=open(os.path.join(args.out,'.lock'),'w')
    try: fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError: sys.exit('another run_batch.py holds the lock on '+args.out)
    rows=[]
    with open(args.manifest) as f:
        for r in csv.DictReader(f): rows.append({k:r.get(k,'') or '' for k in ('sample_id','kind','runs','genome_id')})  # only these columns are read
    t0=time.time(); log=open(os.path.join(args.out,'batch.log'),'a'); log.write(f'{now()} start n={len(rows)} parallel={args.parallel} threads={args.threads} depth={args.depth}\n'); log.flush()
    for ps in range(args.passes):
        with ThreadPoolExecutor(args.parallel) as ex:
            res=list(ex.map(lambda r:(r['sample_id'],process(r,args)),rows))
        n={k:sum(1 for _,v in res if v==k) for k in set(v for _,v in res)}
        log.write(f'{now()} pass {ps+1} {n}\n'); log.flush()
        states=[Sample(r,args.out).state().get('state') for r in rows]
        if all(s=='done' for s in states): break
    states=[Sample(r,args.out).state() for r in rows]
    # throughput summary
    tb=[x for x in (l.split('\t') for l in open(os.path.join(args.out,'throughput.tsv'))) if float(x[0])>=t0] if os.path.exists(os.path.join(args.out,'throughput.tsv')) else []
    tot=sum(int(x[3]) for x in tb); el=time.time()-t0
    summ=dict(finished=now(),n=len(rows),done=sum(s.get('state')=='done' for s in states),failed=[s.get('sample_id') for s in states if s.get('state')!='done'],
              wall_s=round(el,1),bytes_total=tot,aggregate_MBps=round(tot/1e6/el,3) if el else None,
              per_stream_MBps_median=(sorted(int(x[3])/1e6/max(0.01,float(x[4])) for x in tb if int(x[3])>1e6) or [None])[len([x for x in tb if int(x[3])>1e6])//2] if tb else None,
              parallel=args.parallel)
    json.dump(summ,open(os.path.join(args.out,'batch_summary.json'),'w'),indent=1); log.write(f'{now()} end {json.dumps(summ)}\n'); log.close()
    print(json.dumps(summ))
if __name__=='__main__': main()
