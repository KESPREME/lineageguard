import re, json
import duckdb
import pandas as pd
import openpyxl

AA3TO1 = {
    'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G',
    'His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S',
    'Thr':'T','Trp':'W','Tyr':'Y','Val':'V'
}

ESSENTIAL_GENES = {'rpoB', 'gyrA', 'gyrB', 'embB', 'inhA', 'atpE', 'rplC', 'rpsL', 'fabG1'}
LOF_GENES = {'pncA', 'katG', 'ethA', 'gid', 'Rv0678', 'tlyA', 'ddn', 'fbiA', 'fbiB', 'fbiC', 'pepQ', 'eis', 'fgd1', 'Rv2983'}
CORE_23 = sorted(ESSENTIAL_GENES | LOF_GENES)

# 1. Load WHO v2 440 unique (GENE, MUTATION) pairs
v2 = pd.read_parquet('/workspace/lineageguard/lineageguard_v/who_v2_missense.parquet')
v2_pairs = set(zip(v2['GENE'], v2['MUTATION']))
print(f"WHO v2 unique (GENE, MUTATION) pairs: {len(v2_pairs)} across {v2['GENE'].nunique()} genes")

# 2. BLIND WHO v3 code=4 and code=5 audit (STRICTLY ONLY cols 0, 1, 14, 18 — ZERO R/S grading columns read!)
wb = openpyxl.load_workbook('/workspace/lineageguard/panel_sources/B09961-eng.xlsx', read_only=True, data_only=True)
ws = wb['Simplified_Graded_Mutation_List']
it = ws.iter_rows(values_only=True)
hdr = list(next(it))
print(f"WHO v3 header check: col0={hdr[0]!r}, col1={hdr[1]!r}, col14={hdr[14]!r}, col18={hdr[18]!r}")
assert hdr[0] == 'drug' and hdr[1] == 'variant' and hdr[14] == 'SUPPORTING DATASET' and 'Changes' in str(hdr[18])

pat = re.compile(r'^([A-Za-z0-9_]+)_p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$')

rows_by_code = {4: [], 5: []}
hygiene_counts = {4: {'total_code_rows': 0, 'non_missense_pattern': 0, 'synonymous': 0, 'mmpL5': 0, 'pos1_start': 0, 'kept': 0},
                  5: {'total_code_rows': 0, 'non_missense_pattern': 0, 'synonymous': 0, 'mmpL5': 0, 'pos1_start': 0, 'kept': 0}}
pos1_examples = []

for row in it:
    code = row[18]
    if code not in (4, 5):
        continue
    hygiene_counts[code]['total_code_rows'] += 1
    drug = str(row[0]) if row[0] else ''
    var = str(row[1]) if row[1] else ''
    ds = str(row[14]) if row[14] else ''
    m = pat.match(var)
    if not m:
        hygiene_counts[code]['non_missense_pattern'] += 1
        continue
    gene, a1, pos_s, a2 = m.groups()
    pos = int(pos_s)
    if a1 not in AA3TO1 or a2 not in AA3TO1:
        hygiene_counts[code]['non_missense_pattern'] += 1
        continue
    if a1 == a2:
        hygiene_counts[code]['synonymous'] += 1
        continue
    if gene == 'mmpL5':
        hygiene_counts[code]['mmpL5'] += 1
        continue
    if pos == 1:
        hygiene_counts[code]['pos1_start'] += 1
        pos1_examples.append((code, drug, gene, f"{AA3TO1[a1]}{pos}{AA3TO1[a2]}"))
    mut1 = f"{AA3TO1[a1]}{pos}{AA3TO1[a2]}"
    hygiene_counts[code]['kept'] += 1
    rows_by_code[code].append({'code': code, 'drug': drug, 'GENE': gene, 'MUTATION': mut1, 'WT': AA3TO1[a1], 'POS_H37RV': pos, 'MUT': AA3TO1[a2], 'SUPPORTING_DATASET': ds})
wb.close()

print("\n=== BLOCKER 1: WHO v3 HYGIENE & OVERLAP AUDIT (100% BLIND TO R/S) ===")
all_emerging = set()
audit_summary = {}
for code in (4, 5):
    df_c = pd.DataFrame(rows_by_code[code])
    uniq_pairs = set(zip(df_c['GENE'], df_c['MUTATION']))
    overlap = v2_pairs & uniq_pairs
    unseen_pairs = uniq_pairs - v2_pairs
    df_unseen = df_c[df_c.apply(lambda r: (r['GENE'], r['MUTATION']) in unseen_pairs, axis=1)]
    emerging_genes = sorted(set(df_c['GENE']) - set(CORE_23))
    all_emerging.update(emerging_genes)
    print(f"\n--- code={code} ---")
    print("  Hygiene:", hygiene_counts[code])
    print(f"  Kept drug-variant rows: {len(df_c)} | Unique (GENE, MUT): {len(uniq_pairs)}")
    print(f"  Overlap with WHO v2 (|O_{code}|): {len(overlap)} unique pairs")
    if overlap:
        print(f"    Overlapping pairs: {sorted(overlap)}")
    print(f"  Strictly UNSEEN primary set: {len(unseen_pairs)} unique (GENE, MUT) pairs ({len(df_unseen)} drug-variant rows)")
    print(f"  Core-23 unseen pairs: {len([p for p in unseen_pairs if p[0] in CORE_23])}")
    print(f"  Emerging genes ({len(emerging_genes)}): {emerging_genes}")
    audit_summary[f'code{code}'] = {
        'hygiene': hygiene_counts[code],
        'total_rows': len(df_c),
        'unique_pairs': len(uniq_pairs),
        'overlap_count': len(overlap),
        'overlap_pairs': [list(p) for p in sorted(overlap)],
        'unseen_unique_pairs': len(unseen_pairs),
        'unseen_rows': len(df_unseen),
        'emerging_genes': emerging_genes,
    }

print(f"\npos==1 variants in code=4/5: {pos1_examples}")

# Save blind WHO v3 metadata (ZERO R/S labels!) for feature extraction
df_v3_blind = pd.concat([pd.DataFrame(rows_by_code[4]), pd.DataFrame(rows_by_code[5])], ignore_index=True)
df_v3_blind['in_O_v2'] = df_v3_blind.apply(lambda r: (r['GENE'], r['MUTATION']) in v2_pairs, axis=1)
df_v3_blind.to_parquet('/workspace/lineageguard/lineageguard_v/who_v3_blind_meta.parquet', index=False)

# Check which emerging genes appear in CRyPTIC MUTATIONS.parquet
con = duckdb.connect()
em_list = sorted(all_emerging)
em_sql = ",".join(f"'{g}'" for g in em_list)
em_cov = con.execute(f"""
    SELECT GENE, COUNT(*) AS n_rows, COUNT(DISTINCT UNIQUEID) AS n_genomes
    FROM '/workspace/lineageguard/data_g/MUTATIONS.parquet'
    WHERE GENE IN ({em_sql})
    GROUP BY GENE
    ORDER BY GENE
""").df()
print(f"\n=== ALL EMERGING GENES ({len(em_list)}): {em_list} ===")
print("CRyPTIC MUTATIONS.parquet coverage of emerging genes:")
print(em_cov.to_string(index=False) if len(em_cov) else "  NONE")
missing_in_cryptic = sorted(set(em_list) - set(em_cov['GENE']))
print(f"Emerging genes ABSENT from CRyPTIC ({len(missing_in_cryptic)}): {missing_in_cryptic}")

# Also check PREDICTIONS.parquet and UKMYC_PHENOTYPES.parquet schemas (column names only, ZERO phenotype reads!)
print("\n=== SCHEMAS FOR EVAL 1B (column names only) ===")
for p in ['/workspace/lineageguard/data_g/PREDICTIONS.parquet',
          '/workspace/lineageguard/data_g/EFFECTS.parquet',
          '/workspace/lineageguard/.firecrawl/GENOMES.parquet',
          '/workspace/lineageguard/.firecrawl/UKMYC_PHENOTYPES.parquet']:
    cols = con.execute(f"DESCRIBE SELECT * FROM '{p}'").df()[['column_name', 'column_type']]
    print(f"  {p.split('/')[-1]}: {list(zip(cols['column_name'], cols['column_type']))}")

with open('/workspace/lineageguard/lineageguard_v/blocker1_audit.json', 'w') as f:
    json.dump({'audit': audit_summary, 'all_emerging': em_list, 'cryptic_covered_emerging': sorted(em_cov['GENE'].tolist()), 'cryptic_absent_emerging': missing_in_cryptic, 'pos1_examples': pos1_examples}, f, indent=2)
