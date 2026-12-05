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
def read_vcf(fn,min_frs=0.9,min_dp=3,min_qual=20,assembly=False,min_alt=0):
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
                if dp<min_dp or ad[ai+1]/dp<min_frs or ad[ai+1]<min_alt: continue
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
    Name: GENE@del_<fraction of coding bases deleted, 2 dp> (CRyPTIC-style, internal/bridge); scorer_token: see scorer_deletion_token."""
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
            out.append(dict(gene=g,start=r[0],end=r[-1],length=len(r),coding_fraction=round(cod/(en-st+1),4),
                            name=f"{g}@del_{round(cod/(en-st+1),2)}"))
    return out
def scorer_deletion_token(g,a,b):
    """A47 deletion grammar for score_external.py (fractional del_x support unverified):
    whole coding sequence inside the deleted run -> 'del_1.0'; otherwise an explicit gumpy indel token
    '<gene-relative first deleted base>_del_<gene-strand deleted sequence>' (negative position if it starts in the promoter).
    Breakpoints are depth-derived (approximate) and clipped to the gene+promoter window."""
    st,en,sd=GENES[g]
    if a<=st and b>=en: return 'del_1.0'
    first=a if sd=='+' else b
    n=[x for gg,x in locate(first,[g])][0]
    s=seq[a-1:b]; s=(s if sd=='+' else rc(s)).lower()
    return f"{n}_del_{s}"
def count_mixed(fn,lo=0.15,hi=0.85,min_dp=10):
    """A47(f) REPORT-ONLY: genome-wide count of sites with lo<=FRS<=hi (FRS = top non-ref allele AD / total AD) at DP>=min_dp.
    Input: mpileup candidate VCF (all sites with >=3 non-ref reads). Not used for any exclusion."""
    n=0
    for l in gzip.open(fn,'rt'):
        if l[0]=='#': continue
        f=l.rstrip('\n').split('\t'); fm=dict(zip(f[8].split(':'),f[9].split(':')))
        if 'AD' not in fm: continue
        alts=f[4].split(','); ad=[int(x) if x!='.' else 0 for x in fm['AD'].split(',')]; dp=sum(ad)
        nr=[ad[i+1] for i,a in enumerate(alts) if a!='<*>' and i+1<len(ad)]
        if dp>=min_dp and nr and lo<=max(nr)/dp<=hi: n+=1
    return n
_CIG=re.compile(r'(\d+)([MIDNSHP=X])')
def _aln(pos,cig):
    """ref start, ref end (1-based incl), query start, query end (0-based, alignment orientation, incl clips)"""
    ops=[(int(n),o) for n,o in _CIG.findall(cig)]; rl=sum(n for n,o in ops if o in 'MDN=X'); ql=sum(n for n,o in ops if o in 'MI=X')
    lead=ops[0][0] if ops and ops[0][1] in 'SH' else 0
    return pos,pos+rl-1,lead,lead+ql-1,ops
def _leftnorm(d1,d2):
    """left-align a deletion of ref bases d1..d2 (1-based) the way bcftools norm / gumpy do"""
    while d1>1 and seq[d1-2].upper()==seq[d2-1].upper(): d1-=1; d2-=1
    return d1,d2
def resolve_deletion(bam,run,min_support=3,slop=60,samtools='samtools'):
    """A47 breakpoint resolution for a depth-called large deletion (run = dict start,end).
    Evidence: reads whose alignment spans the gap with a CIGAR D>=50, or split reads (SA tag, same strand) whose two pieces flank it.
    Returns (d1,d2,support) of the most supported left-normalised deletion overlapping the depth run, or None if support < min_support."""
    import subprocess,collections
    a,b=run['start'],run['end']; reg=f'NC_000962.3:{max(1,a-slop-300)}-{b+slop+300}'
    o=subprocess.run([samtools,'view','-F','0x904',bam,reg],capture_output=True,text=True).stdout
    votes=collections.Counter()
    for l in o.splitlines():
        f=l.split('\t'); pos=int(f[3]); cig=f[5]; flag=int(f[1]); strand='-' if flag&16 else '+'
        rs,re_,qs,qe,ops=_aln(pos,cig)
        r=pos
        for n,op in ops:
            if op=='D' and n>=50: votes[_leftnorm(r,r+n-1)]+=1
            if op in 'MDN=X': r+=n
        sa=[x[5:] for x in f[11:] if x.startswith('SA:Z:')]
        if not sa: continue
        for s in sa[0].rstrip(';').split(';'):
            c,p2,st2,cg2,mq,nm=s.split(',')
            if c!=f[2] or st2!=strand or int(mq)<20: continue
            r2s,r2e,q2s,q2e,_=_aln(int(p2),cg2)
            (L,R)=((rs,re_,qs,qe),(r2s,r2e,q2s,q2e)) if rs<r2s else ((r2s,r2e,q2s,q2e),(rs,re_,qs,qe))
            if L[3]>=R[3] or L[2]>=R[2]: continue          # pieces must be ordered the same way on read and reference
            ov=L[3]-R[2]+1                                    # >0 microhomology; <0 untemplated bases at the junction
            if ov<-5: continue
            d1=L[1]+1; d2=R[0]+max(ov,0)-1
            if d2-d1+1>=50: votes[_leftnorm(d1,d2) if ov>=0 else (d1,d2)]+=1
    cand=[(v,k) for k,v in votes.items() if k[0]<=b+slop and k[1]>=a-slop]
    if not cand: return None
    v,(d1,d2)=max(cand)
    return (d1,d2,v) if v>=min_support else None
def deletion_token(g,d1,d2):
    """gumpy-style explicit token for an exactly resolved deletion d1..d2 (genome 1-based), clipped to nothing: the full deleted sequence is written."""
    st,en,sd=GENES[g]
    first=d1 if sd=='+' else d2
    loc=[x for gg,x in locate(first,[g])]
    if not loc: return None
    s=seq[d1-1:d2]; s=(s if sd=='+' else rc(s)).lower()
    return f"{loc[0]}_del_{s}"

def window(g):
    st,en,sd=GENES[g]; pw=PROM.get(g,0); return (st-pw,en) if sd=='+' else (st,en+pw)
DELX_MIN_CODING_FRACTION=0.5   # CRyPTIC v3.4.1 encoding: del_x only seen at coding fraction >= 0.527, always alongside an explicit token
def encode_large_deletions(lds,bam=None,genes=TARGET):
    """A47 scorer encoding of depth-called large deletions.
    Resolved (>=3 split/CIGAR reads give exact breakpoints): per target gene overlapped, an explicit gumpy-style token clipped to the
    gene+promoter window (as in CRyPTIC MUTATIONS), plus del_<coding fraction> when that fraction >= 0.5 (CRyPTIC convention).
    Unresolved: del_<coding fraction> only (no synthetic explicit token, so no frameshift is inferred from approximate breakpoints);
    an unresolved run with no coding overlap is reported, not emitted."""
    out=[]; done=set()
    res_=[(x,resolve_deletion(bam,x) if bam else None) for x in lds]
    res_=[t for t in res_ if t[1]]+[t for t in res_ if not t[1]]   # resolved first, so depth runs inside a resolved deletion are not double-encoded
    for x,r in res_:
        if r:
            d1,d2,sup=r
            if (d1,d2) in done: continue
            done.add((d1,d2))
            for g in genes:
                a,b=window(g); c1,c2=max(a,d1),min(b,d2)
                if c1>c2: continue
                st,en,sd=GENES[g]; cf=max(0,min(en,c2)-max(st,c1)+1)/(en-st+1)
                tok=deletion_token(g,c1,c2)
                if tok: out.append(dict(gene=g,token=tok,kind='resolved_explicit',d1=d1,d2=d2,support=sup,coding_fraction=round(cf,4)))
                if cf>=DELX_MIN_CODING_FRACTION: out.append(dict(gene=g,token=f'del_{round(cf,2)}',kind='resolved_fraction',d1=d1,d2=d2,support=sup,coding_fraction=round(cf,4)))
        else:
            if any(d1<=x['start'] and x['end']<=d2 for d1,d2 in done): continue
            cf=x['coding_fraction'] if 'coding_fraction' in x else float(x['name'].split('del_')[-1])
            if cf>0: out.append(dict(gene=x['gene'],token=f'del_{round(cf,2)}',kind='depth_fraction',d1=x['start'],d2=x['end'],support=0,coding_fraction=cf))
            else: out.append(dict(gene=x['gene'],token=None,kind='unresolved_promoter_only_not_emitted',d1=x['start'],d2=x['end'],support=0,coding_fraction=0))
    seen=set(); res=[]
    for e in out:
        k=(e['gene'],e['token'])
        if k in seen: continue
        seen.add(k); res.append(e)
    return res
