#!/usr/bin/env python3
"""Stage 1 step 3: build samples.tsv (Geuvadis x 1000G phase 3 overlap).
Usage: 03_samples.py RAW_DIR OUT_DIR WORK_DIR"""
import sys, os, gzip
import pandas as pd
raw, out, work = sys.argv[1:4]
sd = pd.read_csv(f'{raw}/geuvadis/E-GEUV-1.sdrf.txt', sep='\t', dtype=str).drop_duplicates('Assay Name')
sd = sd.rename(columns={'Characteristics[individual]':'sample','Characteristics[sex]':'sex_geuvadis',
    'Characteristics[laboratory]':'lab','Assay Name':'assay_name','Comment[ENA_RUN]':'run_accession',
    'Comment[SEQUENCE_LENGTH]':'read_length','Comment[LIBRARY_LAYOUT]':'layout','Characteristics[ancestry category]':'ancestry_category'})
sd = sd[['sample','assay_name','run_accession','lab','read_length','layout','sex_geuvadis','ancestry_category']]
pn = pd.read_csv(f'{raw}/1000g/integrated_call_samples_v3.20130502.ALL.panel', sep='\t', usecols=[0,1,2,3])
pn.columns = ['sample','pop','superpop','sex']
hdr = gzip.open(f'{raw}/geuvadis/GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz','rt').readline().rstrip('\n').split('\t')[4:]
sd['in_GD462_matrix'] = sd['sample'].isin(hdr)
m = sd.merge(pn, on='sample', how='left')
m['has_phase3_genotype'] = m['pop'].notna()
m.to_csv(f'{out}/samples_all462.tsv', sep='\t', index=False)
ov = m[m.has_phase3_genotype & m.in_GD462_matrix].copy()
ov.to_csv(f'{out}/samples.tsv', sep='\t', index=False)
os.makedirs(work, exist_ok=True)
ov[['sample']].rename(columns={'sample':'#IID'}).to_csv(f'{work}/overlap_keep.txt', sep='\t', index=False)
ov[['sample']].to_csv(f'{work}/overlap_ids.txt', index=False, header=False)
rel = pd.read_csv(f'{raw}/1000g/20140625_related_individuals.txt', sep='\t')
rel.columns = [c.strip() for c in rel.columns]
with open(f'{out}/sample_overlap_summary.txt','w') as f:
    f.write(f'Geuvadis individuals in sdrf (unique assays): {len(sd)}\n')
    f.write(f'... in GD462 matrix header: {int(sd.in_GD462_matrix.sum())}\n')
    f.write(f'... with phase 3 panel genotype: {len(ov)}\n')
    f.write('Geuvadis without phase3 genotype: ' + ','.join(m[~m.has_phase3_genotype]['sample']) + '\n')
    f.write('By population x sex (overlap):\n' + pd.crosstab(ov['pop'], ov['sex'], margins=True).to_string() + '\n')
    f.write('Sex per sdrf vs panel mismatches: %d\n' % int((ov.sex_geuvadis != ov.sex).sum()))
    f.write('Lab x pop (overlap):\n' + pd.crosstab(ov['pop'], ov['lab'], margins=True).to_string() + '\n')
    f.write('Read length (overlap): %s\n' % ov.read_length.value_counts().to_dict())
    f.write('Lab counts (overlap): %s\n' % ov.lab.value_counts().sort_index().to_dict())
    ro = rel[rel['Sample '.strip()].isin(ov['sample'])] if 'Sample' in rel.columns else rel[rel.iloc[:,0].isin(ov['sample'])]
    f.write('Related-individual list (1000G 20140625) rows: %d; of which in overlap: %d\n' % (len(rel), len(ro)))
    f.write(ro.to_string(index=False) + '\n')
    f.write('Pairs where both members are in overlap:\n')
    ids = set(ov['sample'])
    both = []
    for _, r in rel.iterrows():
        other = str(r.iloc[3]).split(':')[-1]
        if r.iloc[0] in ids and other in ids: both.append(f'{r.iloc[0]} {r.iloc[3]}')
    f.write('\n'.join(both) + '\n')
print(open(f'{out}/sample_overlap_summary.txt').read())
# Laboratory by population: chi-square test of independence on the overlap (used in the paper's limitations).
from scipy.stats import chi2_contingency
ct = pd.crosstab(ov['pop'], ov['lab'])
chi2, p, dof, _ = chi2_contingency(ct)
with open(f'{out}/lab_by_pop_test.tsv', 'w') as f:
    f.write('test\tn\tchi2\tdof\tp\n')
    f.write(f'lab_x_pop\t{int(ct.values.sum())}\t{chi2:.6g}\t{dof}\t{p:.6g}\n')
