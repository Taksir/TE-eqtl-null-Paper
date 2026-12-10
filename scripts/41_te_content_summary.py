#!/usr/bin/env python3
"""Stage 4a task A summary. Usage: 41 ROOT. Writes results/stage4a/gene_te_content_summary.txt"""
import sys, numpy as np, pandas as pd
ROOT = sys.argv[1]
T = pd.read_csv(f'{ROOT}/results/stage4a/gene_te_content.tsv', sep='\t', dtype={'chr': str})
out = []
for arm in ('EUR', 'ALL', 'YRI'):
    S = T[T[f'in_scan_{arm}']]
    out.append(f'== arm {arm}: {len(S)} scan genes (R5 gene table); genes with exon_len > 0: {(S.exon_len > 0).sum()}')
    for reg in ('exon', 'utr5', 'utr3', 'cds'):
        row = []
        for k in ('ALU', 'L1', 'SVA', 'YALU', 'YL1', 'YSVA', 'ANY'):
            row.append(f'{k}:{int((S[f"{reg}_{k}"] > 0).sum())}')
        out.append(f'  genes with >0 {reg} bases: ' + ' '.join(row))
S = T[T.in_scan_EUR]
out.append('')
out.append('== EUR scan genes, distribution of exonic bases and exonic fraction among genes with >0 bases')
out.append('family\tn_genes>0\tbases_median\tbases_q25\tbases_q75\tbases_max\tfrac_median\tfrac_q75\tfrac_q95\tfrac_max')
for k in ('ALU', 'L1', 'SVA', 'YALU', 'YL1', 'YSVA', 'ANY'):
    x = S[S[f'exon_{k}'] > 0]
    b = x[f'exon_{k}']; f = x[f'exon_frac_{k}']
    out.append(f'{k}\t{len(x)}\t{b.median():.0f}\t{b.quantile(.25):.0f}\t{b.quantile(.75):.0f}\t{b.max()}\t{f.median():.4f}\t{f.quantile(.75):.4f}\t{f.quantile(.95):.4f}\t{f.max():.4f}')
out.append('')
out.append('== EUR scan genes by gene_type, share with exonic bases > 0 (ALU, L1, SVA)')
for gt, d in S.groupby('gene_type'):
    if len(d) >= 100:
        out.append(f'{gt}\tn={len(d)}\tALU {(d.exon_ALU>0).mean():.3f}\tL1 {(d.exon_L1>0).mean():.3f}\tSVA {(d.exon_SVA>0).mean():.3f}')
open(f'{ROOT}/results/stage4a/gene_te_content_summary.txt', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
