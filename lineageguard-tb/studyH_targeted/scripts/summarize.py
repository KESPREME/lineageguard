import os,glob,gzip,json,sys
sys.path.insert(0,'/workspace/tg/work'); import annotate as A
regs=[(int(l.split()[1]),int(l.split()[2]),l.split()[3].strip()) for l in open('/workspace/tg/ref/regions.bed')]
G={g:v for g,v in A.GENES.items()}
out=[]
for d in sorted(glob.glob(sys.argv[1]+'/*/metrics.tsv')):
    s=os.path.dirname(d); m=dict(zip(*[l.rstrip('\n').split('\t') for l in open(d)]))
    c=dict(l.rstrip('\n').split('\t') for l in open(s+'/cpu.txt'))
    dep={}
    for l in gzip.open(s+'/regions_depth.tsv.gz','rt'):
        _,p,x=l.split(); dep[int(p)]=int(x)
    def stat(a,b):
        v=[dep.get(p,0) for p in range(a,b+1)]; return min(v),sorted(v)[len(v)//2],sum(x>=5 for x in v)/len(v)
    gs={g:stat(st,en) for g,(st,en,sd) in G.items()}
    allv=[dep.get(p,0) for a,b,_ in regs for p in range(a+1,b+1)]
    gc=[l.split('\t') for l in open(s+'/genome_cov.txt')][1]
    ds=dict(l.split() for l in open(s+'/depth_summary.txt'))
    fl=open(s+'/flagstat.txt').read().split('\n'); mapped=[l for l in fl if 'primary mapped' in l][0].split('(')[1].split('%')[0]
    sn,ind,mx=A.read_vcf(s+'/regions_all.vcf.gz')
    gv=sum(1 for l in gzip.open(s+'/genome_sites.vcf.gz','rt') if l[0]!='#')
    size=sum(os.path.getsize(f) for f in glob.glob(s+'/*'))
    out.append(dict(sample=os.path.basename(s),**{k:m[k] for k in m if k!='sample'},wall_s=c['wall_s'],cpu_s=round(float(c['cpu_user_s'])+float(c['cpu_sys_s']),1),
        maxrss_MB=round(int(c['maxrss_kb'])/1024),full_fastq_bytes=c['full_fastq_bytes'],frac_downloaded=round(int(m['bytes_downloaded'])/int(c['full_fastq_bytes']),3),
        pct_primary_mapped=mapped,genome_median_depth=ds['median_depth'],genome_frac_ge5x=ds['frac_ge5x'],genome_cov_pct=gc[5],
        target_min_depth=min(allv),target_frac_ge10x=round(sum(x>=10 for x in allv)/len(allv),4),
        gene_min_median_fracge5={g:v for g,v in gs.items()},genome_variant_sites=gv,region_mixed_sites=len(mx),
        stored_bytes=size,calls=sorted('%s@%s'%x for x in A.gene_mutations(sn,ind)),coll=A.lineage(sn)))
json.dump(out,open(sys.argv[2],'w'),indent=1)
for o in out: print(json.dumps(o))
