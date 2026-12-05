# Aggregates per-sample genotype.json into scorer-ready tables. Reads no labels.
# Usage: build_genotype_table.py OUTDIR MANIFEST  -> OUTDIR/genotypes_isolates.tsv, OUTDIR/genotypes_variants.tsv, OUTDIR/genotypes.sha256
import sys,json,os,csv,hashlib
sys.path.insert(0,'/workspace/tg/prod'); import geno as G
out,manifest=sys.argv[1],sys.argv[2]
rows=[{k:r.get(k,'') for k in ('sample_id','kind','runs','genome_id','cohort')} for r in csv.DictReader(open(manifest))]
iso=open(f'{out}/genotypes_isolates.tsv','w'); var=open(f'{out}/genotypes_variants.tsv','w')
IH=['sample_id','cohort','kind','status','coll_lineage','genome_median_depth','genome_breadth_pct','genome_frac_ge5x','pct_primary_mapped',
    'ethA_cov','ethR_cov','fabG1_cov','inhA_cov','mshA_cov','ethA_min_depth','mixed_target_sites','genome_variant_sites','mixed_genome_variant_sites',
    'n_target_mutations','n_large_deletions','bytes_downloaded','pipeline_version',
    'qc_pass','qc_reasons','target_median_depth','full_file_retry','whole_mode_genome_ordered','pairing_fallback','genome_mixed_sites_015_085']
iso.write('\t'.join(IH)+'\n'); var.write('sample_id\tgene\tmutation\tclass\tsource\n')
def cls(m):
    if m.startswith('del_'): return 'large_deletion'
    if '_ins_' in m or '_del_' in m: return 'indel_promoter' if m.split('_')[0].startswith('-') else 'indel_coding'
    if m[0].islower(): return 'promoter_snv'
    return 'synonymous' if m[0]==m[-1] else ('stop' if m.endswith('!') else 'missense')
for r in rows:
    d=f"{out}/{r['sample_id']}"; st=json.load(open(d+'/status.json')).get('state') if os.path.exists(d+'/status.json') else 'missing'
    g=json.load(open(d+'/genotype.json')) if st=='done' else {}
    m=json.load(open(d+'/metrics.json')) if st=='done' else {}
    cov=g.get('target_gene_coverage',{})
    vals=dict(sample_id=r['sample_id'],cohort=r['cohort'],kind=r['kind'],status=st,coll_lineage=g.get('coll_lineage',''),
        genome_median_depth=g.get('genome_median_depth',''),genome_breadth_pct=g.get('genome_breadth_pct',''),genome_frac_ge5x=g.get('genome_frac_ge5x',''),
        pct_primary_mapped=g.get('pct_primary_mapped',''),**{f'{x}_cov':cov.get(x,{}).get('frac_ge_thr','') for x in ('ethA','ethR','fabG1','inhA','mshA')},
        ethA_min_depth=cov.get('ethA',{}).get('min_depth',''),mixed_target_sites=g.get('mixed_target_sites',''),genome_variant_sites=g.get('genome_variant_sites',''),
        mixed_genome_variant_sites=g.get('mixed_genome_variant_sites',''),n_target_mutations=len(g.get('target_mutations',[])),
        n_large_deletions=len(g.get('large_deletions',[])),bytes_downloaded=m.get('bytes_downloaded_total',m.get('bytes_downloaded','')),pipeline_version=g.get('pipeline_version','tg-v2.0'),
        qc_pass=g.get('qc_pass',''),qc_reasons=';'.join(g.get('qc_reasons',[])),target_median_depth=g.get('target_median_depth',''),
        full_file_retry=bool(g.get('full_file_retry')) if g else '',whole_mode_genome_ordered=bool(g.get('whole_mode')) and not g.get('full_file_retry') if g else '',
        pairing_fallback=g.get('pairing_fallback','') ,genome_mixed_sites_015_085=g.get('genome_mixed_sites_015_085',''))
    iso.write('\t'.join(str(vals[k]) for k in IH)+'\n')
    for x in g.get('target_mutations',[]):
        gn,mu=x.split('@',1); var.write(f"{r['sample_id']}\t{gn}\t{mu}\t{cls(mu)}\tsmall_variant\n")
    for x in g.get('large_deletions',[]):
        var.write(f"{r['sample_id']}\t{x['gene']}\t{x['name'].split('@',1)[1]}\tlarge_deletion_depth_call\tdepth_rule:{x['start']}-{x['end']}\n")
    for e in g.get('large_deletion_tokens',[]):
        if e['token']: var.write(f"{r['sample_id']}\t{e['gene']}\t{e['token']}\tlarge_deletion_scorer_token\t{e['kind']}:{e['d1']}-{e['d2']};support={e['support']}\n")
iso.close(); var.close()
with open(f'{out}/genotypes.sha256','w') as f:
    for fn in ('genotypes_isolates.tsv','genotypes_variants.tsv'): f.write(hashlib.sha256(open(f'{out}/{fn}','rb').read()).hexdigest()+'  '+fn+'\n')
print(open(f'{out}/genotypes.sha256').read())

# ---- Scorer input (repo scripts/score_external.py, amendments A46/A47): LONG layout ----
# Columns: isolate_id, gene, mutation, frs, is_null, is_minor, source. No other column; no phenotype.
import gzip,sys as _s
_s.path.insert(0,'/workspace/tg/prod'); import geno as G
def frs_map(vcf):
    """mutation -> FRS for single-record calls (reads only)."""
    out={}
    for l in gzip.open(vcf,'rt'):
        if l[0]=='#': continue
        f=l.rstrip('\n').split('\t')
        if f[4]=='.' or len(f)<10: continue
        fm=dict(zip(f[8].split(':'),f[9].split(':')))
        if 'AD' not in fm or fm.get('GT','0') in ('0','.'): continue
        ad=[int(x) if x!='.' else 0 for x in fm['AD'].split(',')]; ai=int(fm['GT'].split('/')[0])
        if sum(ad)==0 or ai<1: continue
        a=f[4].split(',')[ai-1].upper(); r=f[3].upper(); pos=int(f[1])
        sn,ind=({},[(pos,r,a)]) if len(r)!=len(a) else ({pos+k:y for k,(x,y) in enumerate(zip(r,a)) if x!=y},[])
        for g,m in G.gene_mutations(sn,ind,G.TARGET): out[f'{g}@{m}']=round(ad[ai]/sum(ad),3)
    return out
with open(f'{out}/scorer_input_long.tsv','w') as f:
    f.write('isolate_id\tgene\tmutation\tfrs\tis_null\tis_minor\tsource\n')
    for r in rows:
        d=f"{out}/{r['sample_id']}"
        if not os.path.exists(d+'/status.json') or json.load(open(d+'/status.json')).get('state')!='done': continue   # not genotyped: omitted, listed in genotypes_isolates.tsv
        g=json.load(open(d+'/genotype.json')); src='assembly' if g['kind']=='assembly' else 'reads'
        if g.get('qc_pass') is False: continue   # A47(c): QC failure after the full file -> excluded, listed in genotypes_isolates.tsv
        fm=frs_map(d+'/regions_all.vcf.gz') if src=='reads' else {}
        calls=[(x.split('@',1)[0],x.split('@',1)[1],fm.get(x,'')) for x in g['target_mutations']]
        if 'large_deletion_tokens' in g: calls+=[(e['gene'],e['token'],'') for e in g['large_deletion_tokens'] if e['token']]   # A47 encoding (blank FRS = consensus)
        else: calls+=[(x['gene'],x['name'].split('@',1)[1],'') for x in g['large_deletions']]
        seen=set(); calls=[c for c in calls if not ((c[0],c[1]) in seen or seen.add((c[0],c[1])))]
        calls=[c for c in calls if c[0] in ('ethA','inhA','fabG1','ethR','mshA')]
        if not calls: f.write(f"{r['sample_id']}\t\t\t\t\t\t{src}\n")
        for gn,mu,fr in calls: f.write(f"{r['sample_id']}\t{gn}\t{mu}\t{fr}\tFalse\tFalse\t{src}\n")
with open(f'{out}/genotypes.sha256','a') as f: f.write(hashlib.sha256(open(f'{out}/scorer_input_long.tsv','rb').read()).hexdigest()+'  scorer_input_long.tsv\n')
print('scorer_input_long.tsv written')
