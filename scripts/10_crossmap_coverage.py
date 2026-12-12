#!/usr/bin/env python3
"""Stage 1 step 10: coverage of Geuvadis genes (GENCODE v12 ids, version stripped) in the Saha-Battle hg19/GENCODE v19 resources.
Usage: 10_crossmap_coverage.py CROSSMAP_DIR RESULTS_DIR   (adds crossmap_* columns to gene_annotation.tsv)"""
import sys, pandas as pd, numpy as np
cm, res = sys.argv[1:3]
A = pd.read_csv(f'{res}/gene_annotation.tsv', sep='\t', dtype={'chr':str})
pre = 'hg19_gencode19_75merExon_36merUTR_2mismatch'
M = pd.read_csv(f'{cm}/{pre}_gene_mappability.txt.gz', sep='\t', header=None, names=['gid','mappability'], na_values=['NA'])
M['g'] = M.gid.str.split('.').str[0]
out_n = {}; in_n = {}; out_sum = {}
for ch in pd.read_csv(f'{cm}/{pre}_cross_mappability.txt.gz', sep='\t', header=None, names=['a','b','v'], chunksize=4_000_000):
    ch['a'] = ch.a.str.split('.').str[0]; ch['b'] = ch.b.str.split('.').str[0]
    for k, s in ch.groupby('a').v.agg(['size','sum']).iterrows(): out_n[k] = out_n.get(k,0)+s['size']; out_sum[k] = out_sum.get(k,0)+s['sum']
    for k, n in ch.groupby('b').size().items(): in_n[k] = in_n.get(k,0)+n
A['crossmap_gene_mappability'] = A.gene_id_nover.map(M.drop_duplicates('g').set_index('g').mappability)
A['in_crossmap_mappability_file'] = A.gene_id_nover.isin(M.g)
A['crossmap_n_targets_out'] = A.gene_id_nover.map(out_n).fillna(0).astype(int)
A['crossmap_n_sources_in'] = A.gene_id_nover.map(in_n).fillna(0).astype(int)
A['crossmap_sum_out'] = A.gene_id_nover.map(out_sum).fillna(0)
A.to_csv(f'{res}/gene_annotation.tsv', sep='\t', index=False)
P = A[A.in_GD462_peer]
L = [f'Cross-mappability resource: {pre}; gene mappability file rows {len(M)}, with NA mappability {int(M.mappability.isna().sum())}; unique unversioned ids {M.g.nunique()}',
     f'Geuvadis published (GD462) genes: {len(P)}; present in gene mappability file (unversioned id match): {int(P.in_crossmap_mappability_file.sum())}; with non-NA mappability: {int(P.crossmap_gene_mappability.notna().sum())}',
     f'  of those with non-NA mappability, mappability < 1: {int((P.crossmap_gene_mappability<1).sum())}; < 0.9: {int((P.crossmap_gene_mappability<0.9).sum())}',
     f'  with at least one nonzero cross-mappability partner as source (outgoing): {int((P.crossmap_n_targets_out>0).sum())}; as target (incoming): {int((P.crossmap_n_sources_in>0).sum())}',
     f'All 53934 GENCODE v12 genes present in gene mappability file: {int(A.in_crossmap_mappability_file.sum())}',
     f'Not present among GD462 genes, by gene type:\n' + P[~P.in_crossmap_mappability_file].gene_type.value_counts().head(10).to_string(),
     f'Versioned ids identical between v12 and v19 for GD462 genes: not tested (match is on unversioned id only; coordinates/exon structure can differ between GENCODE v12 and v19)']
open(f'{res}/crossmap_coverage.txt','w').write('\n'.join(L)+'\n'); print('\n'.join(L))
