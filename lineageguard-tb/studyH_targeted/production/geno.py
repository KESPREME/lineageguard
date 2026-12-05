"""Genotype annotation library (production). H37Rv NC_000962.3; CRyPTIC/gumpy-style mutation names.
Target genes (Study H model): ethA ethR fabG1 inhA mshA (coding + promoter).
Panel genes (bridge validation only, coding only): see PANEL."""
import gzip,re,json
REFFA='/workspace/tg/ref/H37Rv.fa'; GFF='/workspace/tg/ref/H37Rv.gff3'; COLL='/workspace/tg/ref/coll.tsv'
TARGET=['ethA','ethR','fabG1','inhA','mshA']
PANEL=['katG','rpoB','rpoC','embB','embA','embC','gyrA','gyrB','pncA','rpsL','ahpC','Rv0678','eis','tlyA','ubiA','atpE','rplC','pepQ','ddn','fbiA','fgd1','Rv2983','gid']
PROM={'ethA':38,'ethR':38,'fabG1':100,'inhA':18,'mshA':100}
seq=''.join(l.strip() for l in open(REFFA) if not l.startswith('>'))
GENES={}
for l in open(GFF):
    f=l.split('\t')
    if len(f)>8 and f[2]=='gene':
        m=re.search(r'Name=([^;]+)',f[8])
        if m and m.group(1) in TARGET+PANEL: GENES[m.group(1)]=(int(f[3]),int(f[4]),f[6])
COMP=str.maketrans('acgtACGT','tgcaTGCA')
def rc(s): return s.translate(COMP)[::-1]
CODON={};_b='TCAG';_aa='FFLLSSSSYY!!CC!WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';_i=0
for x in _b:
    for y in _b:
        for z in _b: CODON[x+y+z]=_aa[_i]; _i+=1
def gene_seq(g):
    st,en,sd=GENES[g]; return seq[st-1:en] if sd=='+' else rc(seq[st-1:en])
_GS={g:gene_seq(g) for g in GENES}
def locate(pos,genes):
    out=[]
    for g in genes:
        st,en,sd=GENES[g]; pw=PROM.get(g,0)
        if sd=='+':
            if st<=pos<=en: out.append((g,pos-st+1))
            elif st-pw<=pos<st: out.append((g,pos-st))
        else:
            if st<=pos<=en: out.append((g,en-pos+1))
            elif en<pos<=en+pw: out.append((g,-(pos-en)))
    return out
def read_vcf(fn,min_frs=0.9,min_dp=3,min_qual=20,assembly=False):
    """returns snps{pos:alt}, indels[(pos,ref,alt)], mixed[pos] (AF 0.1-0.9 at DP>=5)"""
    op=gzip.open if fn.endswith('.gz') else open
    snps={};indels=[];mixed=[]
    for l in op(fn,'rt'):
        if l[0]=='#': continue
        f=l.rstrip('\n').split('\t'); pos=int(f[1]); r=f[3].upper(); alts=f[4].split(',')
        fmt=dict(zip(f[8].split(':'),f[9].split(':'))) if len(f)>9 else {}
        ad=None
        if 'AD' in fmt:
            ad=[int(x) if x!='.' else 0 for x in fmt['AD'].split(',')]; dp=sum(ad)
            if dp>=5 and len(ad)>1 and 0.1<=max(ad[1:])/dp<=0.9: mixed.append(pos)
        gt=fmt.get('GT','1')
        if alts==['.'] or gt in ('0','.','0/0'): continue
        if f[6] not in ('PASS','.'): continue
        ai=int(re.split('[/|]',gt)[0])-1 if gt[0].isdigit() else 0
        if ai<0: continue
        a=alts[ai].upper()
        if not assembly:
            if f[5]!='.' and float(f[5])<min_qual: continue
            if ad is not None:
                dp=sum(ad)
                if dp<min_dp or ad[ai+1]/dp<min_frs: continue
        if len(r)==1 and len(a)==1: snps[pos]=a
        elif len(r)==len(a):
            for k,(x,y) in enumerate(zip(r,a)):
                if x!=y: snps[pos+k]=y
        else: indels.append((pos,r,a))
    return snps,indels,mixed
def gene_mutations(snps,indels,genes,promoters=True):
    muts=set(); codons={}
    for pos,a in snps.items():
        for g,n in locate(pos,genes):
            if n<0:
                if not promoters: continue
                rb=seq[pos-1]; ab=a
                if GENES[g][2]=='-': rb,ab=rb.translate(COMP),ab.translate(COMP)
                muts.add((g,f"{rb.lower()}{n}{ab.lower()}"))
            else: codons.setdefault((g,(n-1)//3+1),{})[(n-1)%3]=a
    for (g,c),ch in codons.items():
        rcod=_GS[g][3*(c-1):3*c]
        if len(rcod)<3: continue
        ac=list(rcod)
        for k,a in ch.items(): ac[k]=a if GENES[g][2]=='+' else a.translate(COMP)
        muts.add((g,f"{CODON[rcod]}{c}{CODON[''.join(ac)]}"))
    for pos,r,a in indels:
        L=len(a)-len(r)
        for g,n in locate(pos+1,genes):
            if n<0 and not promoters: continue
            if GENES[g][2]=='+': gn=n; s=(a[1:] if L>0 else r[1:]).lower()
            else:
                last=pos+abs(L) if L<0 else pos+1
                gl=[x for gg,x in locate(last,[g])]; gn=gl[0] if gl else n; s=rc(a[1:] if L>0 else r[1:]).lower()
            muts.add((g,f"{gn}_{'ins' if L>0 else 'del'}_{s}"))
    return muts
def coll_lineage(snps):
    hits=[]
    for l in open(COLL):
        if l[0]=='#': continue
        lin,p,ch,_=l.rstrip('\n').split('\t'); r,a=ch.split('/')
        if snps.get(int(p))==a: hits.append(lin)
    pos=[h for h in hits if not h.endswith('**')]
    if pos: lin=max(pos,key=len)
    elif 'lineage4**' not in hits: lin='lineage4' + ('' if 'lineage4.9**' in hits else '.9')
    else: lin='unassigned'
    return lin,hits
def read_depth(fn):
    d={}
    for l in gzip.open(fn,'rt'):
        _,p,x=l.split(); d[int(p)]=int(x)
    return d
def large_deletions(depth,genome_median,genes=('ethA','ethR','fabG1','inhA','mshA'),minlen=50,maxdepth=1,min_med=15):
    """Pre-specified rule: >=50 contiguous bases at depth<=1 inside gene+promoter, with genome median depth>=15.
    Name: GENE@del_<fraction of coding bases deleted, 2 dp> (CRyPTIC-style)."""
    out=[]
    if genome_median<min_med: return out
    for g in genes:
        st,en,sd=GENES[g]; pw=PROM.get(g,0)
        a,b=(st-pw,en) if sd=='+' else (st,en+pw)
        run=[];runs=[]
        for p in range(a,b+1):
            if depth.get(p,0)<=maxdepth: run.append(p)
            else:
                if len(run)>=minlen: runs.append(run)
                run=[]
        if len(run)>=minlen: runs.append(run)
        for r in runs:
            cod=sum(1 for p in r if st<=p<=en)
            out.append(dict(gene=g,start=r[0],end=r[-1],length=len(r),name=f"{g}@del_{round(cod/(en-st+1),2)}"))
    return out
