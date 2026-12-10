#!/usr/bin/env python3
"""Stage 4a task A: exonic TE sequence content per gene (annotation only).
Usage: 40_gene_te_content.py ROOT
Inputs: GENCODE v12 GTF, hg19 rmsk table, results/stage1/gene_annotation.tsv. Output: results/stage4a/gene_te_content.tsv
Definitions: exonic = union of all exon features of the gene over transcripts; UTR5/UTR3 = union of UTR features, split by position
relative to the transcript CDS and strand; CDS = union of CDS features. A base counts once per region even if in several transcripts.
TE sets (union of rmsk intervals, so overlapping repeats are not double counted):
 ALU repFamily Alu; L1 repFamily L1; SVA repName starts with SVA; ANY repClass in LINE,SINE,LTR,DNA,Retroposon (with '?' removed) or SVA.
 Young: ALUY repName starts AluY; L1Y repName in L1HS,L1PA2,L1PA3,L1PA4; SVADEF repName in SVA_D,SVA_E,SVA_F."""
import sys, gzip, re
import numpy as np, pandas as pd
ROOT = sys.argv[1]
CH = [str(i) for i in range(1, 23)] + ['X']

# ---- repeats
rm = pd.read_csv(f'{ROOT}/data/raw/ucsc/rmsk.txt.gz', sep='\t', header=None, usecols=[5, 6, 7, 10, 11, 12],
                 names=['chr', 's', 'e', 'name', 'cls', 'fam'])
rm['chr'] = rm.chr.str.replace('^chr', '', regex=True)
rm = rm[rm.chr.isin(CH)]
cls = rm.cls.str.rstrip('?')
sets = {
    'ALU': rm.fam.eq('Alu'), 'L1': rm.fam.eq('L1'), 'SVA': rm.name.str.startswith('SVA'),
    'YALU': rm.name.str.startswith('AluY'), 'YL1': rm.name.isin(['L1HS', 'L1PA2', 'L1PA3', 'L1PA4']),
    'YSVA': rm.name.isin(['SVA_D', 'SVA_E', 'SVA_F']),
}
sets['ANY'] = cls.isin(['LINE', 'SINE', 'LTR', 'DNA', 'Retroposon']) | sets['SVA']

def merge(s, e):
    """union of half-open intervals; returns arrays (s, e) sorted, disjoint"""
    if len(s) == 0: return np.array([], np.int64), np.array([], np.int64)
    o = np.argsort(s, kind='stable'); s = s[o]; e = e[o]
    ce = np.maximum.accumulate(e)
    new = np.r_[True, s[1:] > ce[:-1]]
    idx = np.where(new)[0]
    return s[idx], np.r_[ce[idx[1:] - 1], ce[-1]]

class Cov:
    def __init__(self, s, e):
        self.s, self.e = merge(s, e)
        self.cum = np.r_[0, np.cumsum(self.e - self.s)]
    def f(self, x):
        """TE bases at positions < x"""
        i = np.searchsorted(self.s, x, side='right')  # intervals starting <= x
        base = self.cum[np.maximum(i - 1, 0)] * (i > 0)
        within = np.where(i > 0, np.minimum(x, self.e[np.maximum(i - 1, 0)]) - self.s[np.maximum(i - 1, 0)], 0)
        return base + np.maximum(within, 0)
    def overlap(self, a, b): return self.f(b) - self.f(a)

cov = {}
for k, m in sets.items():
    d = rm[m]
    cov[k] = {c: Cov(g.s.values.astype(np.int64), g.e.values.astype(np.int64)) for c, g in d.groupby('chr')}

# ---- GTF
rows = []
rx = re.compile(r'gene_id "([^"]+)".*?transcript_id "([^"]+)"')
with gzip.open(f'{ROOT}/data/raw/gencode/gencode.v12.annotation.gtf.gz', 'rt') as fh:
    for ln in fh:
        if ln[0] == '#': continue
        f = ln.rstrip('\n').split('\t')
        if f[2] not in ('exon', 'CDS', 'UTR'): continue
        m = rx.search(f[8])
        rows.append((f[0].replace('chr', '', 1), f[2], int(f[3]) - 1, int(f[4]), f[6], m.group(1), m.group(2)))
g = pd.DataFrame(rows, columns=['chr', 'feat', 's', 'e', 'strand', 'gene', 'tx'])
# CDS span per transcript to split UTR
cds = g[g.feat == 'CDS'].groupby('tx').agg(cs=('s', 'min'), ce=('e', 'max'))
u = g[g.feat == 'UTR'].join(cds, on='tx')
plus = u.strand.eq('+')
u5 = np.where(plus, u.e <= u.cs, u.s >= u.ce)
u3 = np.where(plus, u.s >= u.ce, u.e <= u.cs)
amb = ~(u5 | u3)  # UTR in a transcript without CDS (or odd): not assignable
g['region'] = g.feat
g.loc[u.index[u5], 'region'] = 'UTR5'; g.loc[u.index[u3], 'region'] = 'UTR3'; g.loc[u.index[amb], 'region'] = 'UTR_unassigned'
print('UTR features:', len(u), 'UTR5', int(u5.sum()), 'UTR3', int(u3.sum()), 'unassigned', int(amb.sum()))

ann = pd.read_csv(f'{ROOT}/results/stage1/gene_annotation.tsv', sep='\t', dtype={'chr': str})
out = ann[['gene_id', 'gene_symbol', 'chr', 'start', 'end', 'strand', 'gene_type', 'crossmap_gene_mappability']].copy()
for a in ('EUR', 'ALL', 'YRI'):  # genes of the stage 2 scans (R5 gene table of each arm)
    ids = set(pd.read_csv(f'{ROOT}/data/work/stage2_inputs/{a}/R5/genes.tsv', sep='\t').gene_id)
    out[f'in_scan_{a}'] = ann.gene_id.isin(ids)
gi = {gid: d for gid, d in g.groupby('gene')}
regions = {'exon': ['exon'], 'cds': ['CDS'], 'utr5': ['UTR5'], 'utr3': ['UTR3']}
res = {}
for gid in out.gene_id:
    d = gi.get(gid)
    r = {}
    if d is None:
        res[gid] = r; continue
    ch = d.chr.iloc[0]
    for rn, feats in regions.items():
        x = d[d.region.isin(feats)]
        s, e = merge(x.s.values.astype(np.int64), x.e.values.astype(np.int64))
        L = int((e - s).sum()); r[f'{rn}_len'] = L
        if L == 0:
            for k in sets: r[f'{rn}_{k}'] = 0
            continue
        for k in sets:
            c = cov[k].get(ch)
            r[f'{rn}_{k}'] = int(c.overlap(s, e).sum()) if c is not None else 0
    res[gid] = r
R = pd.DataFrame.from_dict(res, orient='index').reindex(out.gene_id).reset_index(drop=True)
out = pd.concat([out.reset_index(drop=True), R], axis=1)
out = out.fillna({c: 0 for c in R.columns})
for c in R.columns: out[c] = out[c].astype(np.int64)
for k in sets:
    out[f'exon_frac_{k}'] = np.where(out.exon_len > 0, out[f'exon_{k}'] / out.exon_len.where(out.exon_len > 0, 1), 0.0)
out.to_csv(f'{ROOT}/results/stage4a/gene_te_content.tsv', sep='\t', index=False, float_format='%.6g')
print(out.shape)
