# Bridge-2 (A47) selection by GENOTYPE ONLY (no phenotype read). Seed 20261115.
# Same eligibility and strata as bridge 1 (select_bridge.py); excludes the 5 pilot isolates and all 100 seed-20261114 bridge-1 isolates.
# Adds 10 pre-ordered stratum-matched replacement draws (A2 B2 C4 D2), used only for isolates that fail QC on the full file.
import pandas as pd,numpy as np,pyarrow.parquet as pq,pyarrow.compute as pc,pyarrow as pa,sys
sys.path.insert(0,'/workspace/tg/prod'); import geno as G
rng=np.random.default_rng(20261115)
co=pd.read_csv('/workspace/lineageguard/postg_sources/cohort_ids.csv')
w=pd.read_parquet('/workspace/lineageguard/data_g/WGS_SAMPLES.parquet'); w=w.reset_index() if 'UNIQUEID' not in w else w
w=w[w.fastq_ftp.notna()&w.fastq_ftp.str.contains(';')&(w.has_multiple_ena_run_accessions==False)&w.UNIQUEID.isin(co.UNIQUEID)&w.has_mutations.astype(bool)&w.has_predictions.astype(bool)]
pilot=set(pd.read_csv('/workspace/tg/work/bridge_pick.csv').UNIQUEID)|set(pd.read_csv('/workspace/tg/prod/bridge_manifest.csv').UNIQUEID)
assert len(pilot)==105, len(pilot)
w=w[~w.UNIQUEID.isin(pilot)].drop_duplicates('UNIQUEID').sort_values('UNIQUEID')
t=pd.read_parquet('/workspace/tg/work/cryptic_target_mut.parquet'); t=t[t.UNIQUEID.isin(w.UNIQUEID)&~t.IS_NULL&~t.IS_MINOR]
e=t[t.GENE=='ethA']
large=e[e.MUTATION.str.startswith('del_')|(e.INDEL_LENGTH<=-50)]
small=e[e.INDEL_LENGTH.notna()&(e.INDEL_LENGTH>-50)]
syn=t.MUTATION.str.match(r'^([A-Z!])\d+\1$')
carr=t[t.GENE.isin(['ethA','fabG1','inhA'])&~syn&~t.MUTATION.str.startswith('del_')]
chosen=[];strata={}
def take(ids,k,tag):
    ids=sorted(set(ids)-set(chosen)); k=min(k,len(ids))
    for u in rng.choice(ids,k,replace=False): chosen.append(u); strata[u]=tag
# A: 8 large deletions spread over deletion types (round-robin over types)
lt=large.assign(typ=large.MUTATION.str.replace(r'_del_.*','_del_long',regex=True)).groupby('typ').UNIQUEID.apply(lambda s:sorted(set(s)))
order=list(lt.index); rng.shuffle(order); i=0
while sum(1 for v in strata.values() if v=='A_large_del')<8 and any(set(lt[o])-set(chosen) for o in order):
    o=order[i%len(order)]; rest=sorted(set(lt[o])-set(chosen))
    if rest: u=rest[rng.integers(len(rest))]; chosen.append(u); strata[u]='A_large_del'
    i+=1
take(set(small.UNIQUEID)-set(large.UNIQUEID),12,'B_ethA_small_indel')
take(set(carr.UNIQUEID),80-len(chosen),'C_carrier')
take(set(w.UNIQUEID),20,'D_random')
primary=list(chosen)
# 10 pre-ordered replacement draws, stratum-matched; drawn after the primary set, never overlapping it
rep_rank={}
def take_rep(ids,k,tag):
    ids=sorted(set(ids)-set(chosen)); k=min(k,len(ids))
    for j,u in enumerate(rng.choice(ids,k,replace=False)): chosen.append(u); strata[u]=tag; rep_rank[u]=j+1
take_rep(set(large.UNIQUEID),2,'A_large_del')
take_rep(set(small.UNIQUEID)-set(large.UNIQUEID),2,'B_ethA_small_indel')
take_rep(set(carr.UNIQUEID),4,'C_carrier')
take_rep(set(w.UNIQUEID),2,'D_random')
sel=w[w.UNIQUEID.isin(chosen)].copy(); sel['stratum']=sel.UNIQUEID.map(strata)
sel=sel.merge(co[['UNIQUEID','L','SUBLINEAGE']],on='UNIQUEID')
allm=pd.DataFrame({'sample_id':sel.run_accession,'kind':'reads','runs':sel.run_accession,'genome_id':'','UNIQUEID':sel.UNIQUEID,'stratum':sel.stratum,'lineage':sel.L})
allm['replacement_rank']=allm.UNIQUEID.map(rep_rank).astype('Int64')
man=allm[allm.replacement_rank.isna()].drop(columns='replacement_rank').sort_values('sample_id')
reps=allm[allm.replacement_rank.notna()].sort_values(['stratum','replacement_rank'])
assert len(man)==100 and len(reps)==10 and not set(man.UNIQUEID)&set(reps.UNIQUEID) and not (set(allm.UNIQUEID)&pilot)
man.to_csv('/workspace/tg/prod/bridge2_manifest.csv',index=False); reps.to_csv('/workspace/tg/prod/bridge2_replacements.csv',index=False)
# CRyPTIC truth rows for TARGET+PANEL genes, selected isolates only
ids=pa.array(list(sel.UNIQUEID)); genes=pa.array(G.TARGET+G.PANEL); p=pq.ParquetFile('/workspace/lineageguard/data_g/MUTATIONS.parquet'); parts=[]
for k in range(p.num_row_groups):
    x=p.read_row_group(k); x=x.filter(pc.and_(pc.is_in(x['UNIQUEID'].cast(pa.string()),value_set=ids),pc.is_in(x['GENE'].cast(pa.string()),value_set=genes))); parts.append(x)
truth=pa.concat_tables(parts).to_pandas(); truth=truth.reset_index() if 'UNIQUEID' not in truth else truth
truth.to_parquet('/workspace/tg/prod/bridge2_truth_mutations.parquet')
pr=pd.read_parquet('/workspace/lineageguard/data_g/PREDICTIONS.parquet'); pr=pr.reset_index() if 'UNIQUEID' not in pr else pr
pr[(pr.DRUG=='ETH')&pr.UNIQUEID.isin(sel.UNIQUEID)][['UNIQUEID','PREDICTION']].to_csv('/workspace/tg/prod/bridge2_truth_eth_pred.csv',index=False)
tt=truth[~truth.IS_NULL&~truth.IS_MINOR&~truth.MUTATION.str.startswith('del_')]
tt=tt[tt.UNIQUEID.isin(man.UNIQUEID)]
tgt=tt[tt.GENE.isin(G.TARGET)]; pan=tt[tt.GENE.isin(G.PANEL)&(tt.GENE_POSITION>0)]
print('selected',len(man),man.stratum.value_counts().to_dict(),'lineages',man.lineage.value_counts().to_dict())
print('expected CRyPTIC variants: target',len(tgt),'panel coding',len(pan),'large-del isolates',man.stratum.eq('A_large_del').sum())
print('large del types (primary)',large[large.UNIQUEID.isin(primary)].MUTATION.str[:25].tolist())
print('replacements',reps[['sample_id','stratum','replacement_rank']].values.tolist())
