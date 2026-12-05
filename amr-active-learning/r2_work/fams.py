import csv,collections,glob
D='amrfinder_db/2026-10-29.1/'
par={};rows={}
for r in csv.reader(open(D+'fam.tsv'),delimiter='\t'):
    if r[0].startswith('#'):continue
    par[r[0]]=r[1];rows[r[0]]=r
def anc(n):
    o=[];s=n
    while s in par and par[s] and par[s]!=s and len(o)<25:
        s=par[s];o.append(s)
    return o
desc=lambda root:[n for n in par if root in anc(n)]
ampc=sorted(desc('bla-C'))
print("bla-C descendants (%d):"%len(ampc), ' '.join(ampc))
alle=[l[1:].strip().split('|') for l in open(D+'AMRProt.fa') if l.startswith('>')]
fam_of={f[3]:f[4] for f in alle if len(f)>=10}
sub={f[3]:f[7] for f in alle if len(f)>=10}
def famchain(sym):
    n=fam_of.get(sym, sym if sym in par else None)
    return [] if n is None else [n]+anc(n)
obs=collections.Counter()
for fn in glob.glob('pilot_v51/amrfinder/tsv/kp_*.tsv'):
    for l in open(fn):
        p=l.rstrip('\n').split('\t')
        if len(p)>13 and p[9]=='AMR' and p[8]=='core': obs[p[6]]+=1
def obs_in(root): return sorted(s for s in obs if root in famchain(s))
print("\nObs Kp in bla-C:",obs_in('bla-C'))
for r in ['blaOXA-1_fam','blaOXA-2_fam','blaOXA-10_fam','blaCTX-M']:
    print("Obs Kp in",r,":",len(obs_in(r)),obs_in(r)[:12])
irt={f[3] for f in alle if len(f)>=10 and 'inhibitor-resistant' in f[9].lower()}
irt_ts={s for s in irt if set(famchain(s))&{'blaTEM','blaSHV'}}
print("DB inhibitor-resistant TEM/SHV alleles:",len(irt_ts))
print("Obs Kp inhibitor-resistant TEM/SHV:",sorted(s for s in obs if s in irt_ts))
unmapped=sorted(s for s in obs if s.startswith('bla') and not famchain(s))
print("Obs Kp bla symbols with no fam chain:",unmapped)
