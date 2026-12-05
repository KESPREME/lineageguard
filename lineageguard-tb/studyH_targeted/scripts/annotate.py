"""VCF -> CRyPTIC-style gene mutations for target genes; Coll 2014 lineage; mixed-site count.
Usage: annotate.py VCF [--paf] -> JSON to stdout"""
import sys,gzip,json,re
REF={}
seq=''.join(l.strip() for l in open('/workspace/tg/ref/H37Rv.fa') if not l.startswith('>'))
GENES={}
for l in open('/workspace/tg/ref/H37Rv.gff3'):
    f=l.split('\t')
    if len(f)>8 and f[2]=='gene':
        m=re.search(r'Name=([^;]+)',f[8])
        if m and m.group(1) in ('ethA','ethR','fabG1','inhA','mshA'): GENES[m.group(1)]=(int(f[3]),int(f[4]),f[6])
PROM={'ethA':38,'ethR':38,'fabG1':100,'inhA':18,'mshA':100}
COMP=str.maketrans('acgtACGT','tgcaTGCA')
def rc(s): return s.translate(COMP)[::-1]
CODON={}
b='TCAG';aa='FFLLSSSSYY!!CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'.replace('*','!')
i=0
for x in b:
    for y in b:
        for z in b: CODON[x+y+z]=aa[i]; i+=1
def gene_seq(g,s):
    st,en,sd=GENES[g]; return s[st-1:en] if sd=='+' else rc(s[st-1:en])
def locate(pos):
    """return list of (gene, gene_nt) where gene_nt>0 coding nt index, <0 promoter"""
    out=[]
    for g,(st,en,sd) in GENES.items():
        if sd=='+':
            if st<=pos<=en: out.append((g,pos-st+1))
            elif st-PROM[g]<=pos<st: out.append((g,pos-st))
        else:
            if st<=pos<=en: out.append((g,en-pos+1))
            elif en<pos<=en+PROM[g]: out.append((g,-(pos-en)))
    return out
def read_vcf(fn,mixed_thr=(0.1,0.9),mindp=5):
    op=gzip.open if fn.endswith('.gz') else open
    snps={};indels=[];mixed=[];lowcov=0;nsites=0
    for l in op(fn,'rt'):
        if l[0]=='#': continue
        f=l.rstrip('\n').split('\t'); pos=int(f[1]); r=f[3]; alts=f[4].split(',')
        fmt=dict(zip(f[8].split(':'),f[9].split(':'))) if len(f)>9 else {}
        gt=fmt.get('GT','1'); 
        if 'AD' in fmt:
            ad=[int(x) if x!='.' else 0 for x in fmt['AD'].split(',')]; dp=sum(ad)
            if dp>=mindp and len(ad)>1:
                af=max(ad[1:])/dp if dp else 0
                if mixed_thr[0]<=af<=mixed_thr[1]: mixed.append(pos)
        if alts==['.'] or gt in ('0','.','0/0'): continue
        if f[6] not in ('PASS','.'): continue
        ai=int(gt.split('/')[0])-1 if gt[0].isdigit() and gt!='0' else 0
        a=alts[ai]
        if 'AD' in fmt and len(ad)>ai+1 and sum(ad)>0 and ad[ai+1]/sum(ad)<0.9 and not fn.endswith('paf.vcf'): continue  # require >=90% support (CRyPTIC FRS-like)
        if len(r)==1 and len(a)==1: snps[pos]=a.upper()
        elif len(r)==len(a):
            for k,(x,y) in enumerate(zip(r,a)):
                if x!=y: snps[pos+k]=y.upper()
        else: indels.append((pos,r.upper(),a.upper()))
    return snps,indels,mixed
def gene_mutations(snps,indels):
    muts=set()
    codons={}
    for pos,a in snps.items():
        for g,n in locate(pos):
            if n<0:
                rb=seq[pos-1]; ab=a
                if GENES[g][2]=='-': rb,ab=rb.translate(COMP),ab.translate(COMP)
                muts.add((g,f"{rb.lower()}{n}{ab.lower()}"))
            else: codons.setdefault((g,(n-1)//3+1),{})[(n-1)%3]=(pos,a)
    for (g,c),ch in codons.items():
        gs=gene_seq(g,seq); rcod=gs[3*(c-1):3*c]; ac=list(rcod)
        for k,(pos,a) in ch.items(): ac[k]=a if GENES[g][2]=='+' else a.translate(COMP)
        muts.add((g,f"{CODON[rcod]}{c}{CODON[''.join(ac)]}"))
    for pos,r,a in indels:
        # VCF anchor base at pos; changed bases start pos+1
        L=len(a)-len(r); first=pos+1
        for g,n in locate(first):
            if GENES[g][2]=='+':
                gn=n; s=(a[1:] if L>0 else r[1:]).lower()
            else:
                # on minus strand, report the gene position of the 5'-most (in gene orientation) affected base
                last=pos+abs(L) if L<0 else pos+1
                gn=[x for gg,x in locate(last) if gg==g]; gn=gn[0] if gn else n; s=rc(a[1:] if L>0 else r[1:]).lower()
            muts.add((g,f"{gn}_{'ins' if L>0 else 'del'}_{s}"))
    return muts
def lineage(snps):
    hits=[]
    for l in open('/workspace/tg/ref/coll.tsv'):
        if l[0]=='#': continue
        lin,p,ch,_=l.split('\t'); r,a=ch.split('/')
        if snps.get(int(p))==a: hits.append(lin)
    return hits
if __name__=='__main__':
    fn=sys.argv[1]
    s,i,m=read_vcf(fn)
    print(json.dumps({'mutations':sorted('%s@%s'%x for x in gene_mutations(s,i)),'coll_hits':lineage(s),'mixed_sites':len(m)}))
