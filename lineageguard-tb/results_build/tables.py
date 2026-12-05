import json,statistics as st
S='/workspace/lineageguard/results_src/'
def f6(x): 
    s=f"{x:.6f}"
    return s.replace('-','−')
def f4(x): return f"{x:.4f}".replace('-','−')
T={}
v=json.load(open(S+'veto.json')); a=json.load(open(S+'studyA_descriptive.json'))
beam={(r['drug'],r['fold'],r['lineage']):r['best_delta'] for r in json.load(open(S+'beam_b20.json'))['rows']}
rows=[]
for d in ['RIF','INH']:
    for p in v['drugs'][d]['per_target']:
        if p['space']=='common' and p['eligible']:
            rows.append(p)
order={'fold_L2':0,'fold_L3':1,'fold_L4':2}
L=["| Drug | Source fold | Pseudo-target | n | Resistant 12-SNP blocks | B0 Brier | H_oracle (greedy) | H_oracle (beam-50) | H_E3 | H_oracle ≥ δ? |","|---|---|---|---:|---:|---:|---:|---:|---:|---|"]
for p in sorted(rows,key=lambda p:(p['drug']!='RIF',order[p['fold']],p['lineage'])):
    b=beam[(p['drug'],p['fold'],p['lineage'])]
    L.append(f"| {p['drug']} | {p['fold']} | {p['lineage']} | {p['n']:,} | {p['resistant_12snp_blocks']:,} | {f6(p['b0_brier'])} | {f6(p['h_oracle'])} | {f6(b)} | {f6(p['h_e3'])} | {'yes (non-confirmatory)' if p['h_oracle']>=0.005 else 'no'} |")
T['A_rows']='\n'.join(L)
# beam medians
for d in ['RIF','INH']:
    bs=[beam[(p['drug'],p['fold'],p['lineage'])] for p in rows if p['drug']==d]
    T[f'beam_med_{d}']=st.median(bs)
    T[f'he3_med_{d}']=st.median([p['h_e3'] for p in rows if p['drug']==d])
# Study B
b=json.load(open(S+'studyB_veto.json'))
L=["| Drug | Source fold | Pseudo-target | n (pseudo-target) | λ (n = 50) | Mean H_oracle, n = 50 (50 draws) | Mean H_oracle, n = 20 (descriptive) |","|---|---|---|---:|---:|---:|---:|"]
for d in ['RIF','INH']:
    for fk in ['L2','L3','L4']:
        f=b['drugs'][d]['folds'][fk]['sizes']
        p20={p['lineage']:p for p in f['n20']['pseudo_targets']}
        for p in f['n50']['pseudo_targets']:
            L.append(f"| {d} | fold_{fk} | {p['lineage']} | {p['n_target']:,} | {f['n50']['lambda']} | {f6(p['mean_h_oracle'])} | {f6(p20[p['lineage']]['mean_h_oracle'])} |")
T['B_rows']='\n'.join(L)
# Grok
l=json.load(open(S+'llm_descriptive.json'))
L=["| Drug | Pseudo-target | Identity (B0) | E3 | R1 (mean of 200 random draws) | Grok edit (L = X1) | Oracle (B = 10, κ = 0.5) | Identity − Grok | E3 − Grok | Accepted / rejected edits |","|---|---|---:|---:|---:|---:|---:|---:|---:|---|"]
for p in l['pseudo_targets']:
    A=p['arms']['L']; au=A['audit']
    L.append(f"| {p['drug']} | {p['lineage']} | {f6(A['identity_brier'])} | {f6(A['e3_brier'])} | {f6(A['r1_brier'])} | {f6(A['brier'])} | {f6(A['oracle_brier'])} | {f6(A['delta_vs_identity'])} | {f6(-A['delta_vs_e3']*-1)} | {au['n_accepted_changes']} / {len(au['rejected'])} |")
T['G_rows']='\n'.join(L)
# ceiling
c=json.load(open(S+'ceiling.json'))
L=["| Drug | Source fold | Pseudo-target | n | B0 Brier | Ceiling Brier | Gain (B0 − ceiling) | Gain as % of B0 | Gain ≥ δ? |","|---|---|---|---:|---:|---:|---:|---:|---|"]
for r in sorted(c['rows'],key=lambda r:(r['drug']!='RIF',order[r['fold']],r['lineage'])):
    L.append(f"| {r['drug']} | {r['fold']} | {r['lineage']} | {r['n']:,} | {f6(r['b0_brier'])} | {f6(r['ceiling_brier'])} | {f6(r['gain'])} | {(r['gain']/r['b0_brier']*100):.1f}%".replace('-','−')+f" | {'yes' if r['gain']>=0.005 else 'no'} |")
T['C_rows']='\n'.join(L)
# calibration table: G0 REL, slope, CITL; studyA 10-bin REL, C1 gain
A={}
for fk in ['fold_L2','fold_L3','fold_L4']:
    for d in ['RIF','INH']:
        for p in a['diagnostics_from_committed_pilots'][fk][d]['pseudo_targets']:
            m=p['murphy']; A[(d,fk,p['lineage'])]=(m['B0']['reliability'], m['B0']['brier']-m['C1']['brier'])
L=["| Drug | Source fold | Pseudo-target | REL of B0 (G0 run) | Calibration slope of B0 | CITL of B0 | REL of B0 (10-bin, Stage 4) | C1 calibration-only gain (B0 − C1) |","|---|---|---|---:|---:|---:|---:|---:|"]
for r in sorted(c['rows'],key=lambda r:(r['drug']!='RIF',order[r['fold']],r['lineage'])):
    rel10,c1=A[(r['drug'],r['fold'],r['lineage'])]
    L.append(f"| {r['drug']} | {r['fold']} | {r['lineage']} | {f6(r['reliability'])} | {f4(r['calibration_slope'])} | {f6(r['calibration_in_the_large'])} | {f6(rel10)} | {f6(c1)} |")
for d in ['RIF','INH']:
    rr=[r for r in c['rows'] if r['drug']==d]
    k=[A[(r['drug'],r['fold'],r['lineage'])] for r in rr]
    L.append(f"| **{d} median** | | | **{f6(st.median([r['reliability'] for r in rr]))}** | {f4(st.median([r['calibration_slope'] for r in rr]))} | {f6(st.median([r['calibration_in_the_large'] for r in rr]))} | **{f6(st.median([x[0] for x in k]))}** | **{f6(st.median([x[1] for x in k]))}** |")
T['R_rows']='\n'.join(L)
for d in ['RIF','INH']:
    rr=[r for r in c['rows'] if r['drug']==d]
    T[f'b0med_{d}']=st.median([r['b0_brier'] for r in rr])
    T[f'gainpct_{d}']=st.median([r['gain']/r['b0_brier']*100 for r in rr])
    T[f'neg_{d}']=sum(r['gain']<0 for r in rr)
json.dump({k:v for k,v in T.items() if not isinstance(v,str)},open('scalars.json','w'),indent=1)
for k,v in T.items():
    if isinstance(v,str): open(k+'.md','w').write(v)
print(json.dumps({k:v for k,v in T.items() if not isinstance(v,str)},indent=1))
