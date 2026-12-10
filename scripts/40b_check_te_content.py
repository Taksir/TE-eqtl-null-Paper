#!/usr/bin/env python3
"""Brute-force check of exon_ALU / exon_L1 / exon_ANY for 300 random genes with exons (per-base arrays). Usage: 40b ROOT"""
import sys, gzip, re, numpy as np, pandas as pd
ROOT = sys.argv[1]
T = pd.read_csv(f'{ROOT}/results/stage4a/gene_te_content.tsv', sep='\t', dtype={'chr': str})
T = T[T.exon_len > 0].sample(300, random_state=1)
rm = pd.read_csv(f'{ROOT}/data/raw/ucsc/rmsk.txt.gz', sep='\t', header=None, usecols=[5, 6, 7, 10, 11, 12], names=['chr', 's', 'e', 'name', 'cls', 'fam'])
rm['chr'] = rm.chr.str.replace('^chr', '', regex=True)
ex = {}
rx = re.compile(r'gene_id "([^"]+)"'); want = set(T.gene_id)
with gzip.open(f'{ROOT}/data/raw/gencode/gencode.v12.annotation.gtf.gz', 'rt') as fh:
    for ln in fh:
        if ln[0] == '#': continue
        f = ln.split('\t')
        if f[2] != 'exon': continue
        gid = rx.search(f[8]).group(1)
        if gid in want: ex.setdefault(gid, []).append((int(f[3]) - 1, int(f[4])))
bad = 0
for _, r in T.iterrows():
    iv = ex[r.gene_id]; lo = min(a for a, b in iv); hi = max(b for a, b in iv)
    m = np.zeros(hi - lo, bool)
    for a, b in iv: m[a - lo:b - lo] = True
    d = rm[(rm.chr == r.chr) & (rm.e > lo) & (rm.s < hi)]
    for k, sel in (('ALU', d.fam == 'Alu'), ('L1', d.fam == 'L1'), ('ANY', d.cls.str.rstrip('?').isin(['LINE', 'SINE', 'LTR', 'DNA', 'Retroposon']) | d.name.str.startswith('SVA'))):
        t = np.zeros(hi - lo, bool)
        for a, b in zip(d.s[sel], d.e[sel]): t[max(a, lo) - lo:min(b, hi) - lo] = True
        if int((t & m).sum()) != r[f'exon_{k}'] or m.sum() != r.exon_len: bad += 1
print('genes checked', len(T), 'mismatches', bad)
