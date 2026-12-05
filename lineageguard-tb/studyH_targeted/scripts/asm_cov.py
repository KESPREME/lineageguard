import sys
# fraction of target bp covered by exactly 1 alignment (mapq>=5, aln>=1000) and by >=1; ethA/ethR block coverage
reg=[(int(l.split()[1]),int(l.split()[2]),l.split()[3].strip()) for l in open('/workspace/tg/ref/regions.bed')]
for g in sys.argv[1:]:
    cov={}
    for l in open(f'{g}.paf'):
        f=l.split('\t')
        if int(f[11])<5 or int(f[10])<1000 or f[5]!='NC_000962.3': continue
        for p in range(int(f[7]),int(f[8])): cov[p]=cov.get(p,0)+1
    tot=one=ge1=0; per={}
    for s,e,n in reg:
        for p in range(s,e):
            tot+=1; c=cov.get(p,0); one+=c==1; ge1+=c>=1
            k=n if not n.startswith('coll') else 'coll'
            per.setdefault(k,[0,0]); per[k][0]+=1; per[k][1]+=c==1
    print(g, f"target_bp={tot} covered_once={one/tot:.4f} covered>=1={ge1/tot:.4f}", {k:round(v[1]/v[0],4) for k,v in per.items()})
