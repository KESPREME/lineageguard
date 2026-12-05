# Label-derived descriptive stats on Yu-deposit 'training'+'val' rows ONLY.
# These rows are excluded from every v6 clade/T' set ("audit rows, never analysed" in PLAN_v6.0 s3.1).
# No v6 held-out-clade label is read. No model is fit.
import pandas as pd, glob, os, json, collections
base='data/AMR_prediction'
spmap={'kp':('Klebsiella_pneumoniae','metadata_Klebsiella_pneumoniae_checkm.tsv'),'sa':('Staphylococcus_aureus','metadata_Staphylococcus_aureus_checkm.tsv')}
pairs={'kp':['amikacin','cefepime','cefoxitin','gentamicin','imipenem','meropenem','piperacillin_tazobactam','tetracycline','tobramycin'],'sa':['ciprofloxacin','erythromycin']}
# AMRFinder determinants per genome (AMR type only)
det=collections.defaultdict(set)
for f in glob.glob('pilot_v51/amrfinder/tsv/*'):
    b=os.path.basename(f); sp=b.split('_')[0]; gid=b.split('_',1)[1].rsplit('.',1)[0]
    try: d=pd.read_csv(f,sep='\t',dtype=str)
    except: continue
    d=d[d.Type=='AMR']
    for _,r in d.iterrows():
        det[(sp,gid)].add((r['Class'],r['Subclass'],r['Element symbol'],r['Method']))
def explained(sp,drug,s):
    if drug in ('amikacin','gentamicin','tobramycin'):
        return any(c=='AMINOGLYCOSIDE' and (drug.upper() in sc or sc=='AMINOGLYCOSIDE') for c,sc,e,m in s)
    if drug in ('imipenem','meropenem'):
        return any(sc=='CARBAPENEM' for c,sc,e,m in s)
    if drug in ('cefepime','cefoxitin'):
        return any(sc in('CEPHALOSPORIN','CARBAPENEM','CEFIDEROCOL/CEPHALOSPORIN','CEFIDEROCOL') for c,sc,e,m in s)
    if drug=='piperacillin_tazobactam':
        return any(sc in('CEPHALOSPORIN','CARBAPENEM','CEFIDEROCOL/CEPHALOSPORIN') or e.startswith('blaOXA-1') or e.startswith('blaTEM') for c,sc,e,m in s)
    if drug=='tetracycline':
        return any(c=='TETRACYCLINE' for c,sc,e,m in s)
    if drug=='ciprofloxacin':
        return any(c=='QUINOLONE' for c,sc,e,m in s)
    if drug=='erythromycin':
        return any(c in('MACROLIDE','LINCOSAMIDE/MACROLIDE','LINCOSAMIDE/MACROLIDE/STREPTOGRAMIN','MACROLIDE/STREPTOGRAMIN') or 'MACROLIDE' in c for c,sc,e,m in s)
out={}
for sp,(folder,mf) in spmap.items():
    meta=pd.read_csv(f'{base}/metadata/{mf}',sep='\t',dtype=str)
    meta['gid']=meta.genome_id.str.replace(r'0+$','',regex=True).str.rstrip('.')
    for drug in pairs[sp]:
        sp_=pd.read_csv(f'{base}/clade_split/{folder}/train_test_split_{drug}.tsv',sep='\t',dtype=str)
        tv=sp_[sp_.split.isin(['training','val'])]
        m=meta[(meta.antibiotic==drug)&(meta.genome_id.isin(tv.genome_id))].drop_duplicates('genome_id')
        tv=tv.copy(); tv['gid']=tv.genome_id.str.replace(r'0+$','',regex=True).str.rstrip('.')
        n=len(tv); R=(tv.SIR=='R').sum(); S=(tv.SIR=='S').sum()
        tv['annot']=tv.gid.apply(lambda g:(sp,g) in det or os.path.exists(f'pilot_v51/amrfinder/tsv/{sp}_{g}.tsv'))
        tv['expl']=tv.gid.apply(lambda g: explained(sp,drug,det.get((sp,g),set())))
        a=tv[tv.annot]
        o=dict(n_trainval=n,R=int(R),S=int(S),n_annotated=int(len(a)),
          R_without_catalogue_determinant=int(((a.SIR=='R')&(~a.expl)).sum()),
          S_with_catalogue_determinant=int(((a.SIR=='S')&(a.expl)).sum()),
          mic_rows=int((m.laboratory_typing_method.fillna('').str.contains('mic|dilution|vitek',case=False)).sum()),
          censored_mic_rows=int(m.measurement_sign.isin(['>','>=','<','<=']).sum()),
          platforms=m.laboratory_typing_platform.fillna('NA').value_counts().to_dict(),
          standards=(m.testing_standard.fillna('NA')+':'+m.testing_standard_year.fillna('NA')).value_counts().to_dict(),
          mic_levels=m.measurement_value.value_counts().to_dict())
        out[f'{sp}:{drug}']=o
json.dump(out,open('v7/desc_stats_trainval.json','w'),indent=1,default=int)
for k,o in out.items():
    print(k,{x:o[x] for x in ['n_trainval','R','S','n_annotated','R_without_catalogue_determinant','S_with_catalogue_determinant','mic_rows','censored_mic_rows']},o['platforms'])
