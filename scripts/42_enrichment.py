#!/usr/bin/env python3
"""Stage 4a task B: are target genes of family-F hits enriched for exonic family-F sequence?
Usage: 42_enrichment.py ROOT. Unit = gene, counted once per family. Universe = genes tested in the scan (23,633; R6a: keep_R6a genes).
Fisher exact (one-sided greater = enrichment, and two-sided); share with Clopper-Pearson 95% CI; odds ratio with Woolf CI (0.5 added)."""
import sys, os, numpy as np, pandas as pd
from scipy import stats
ROOT = sys.argv[1]
T = pd.read_csv(f'{ROOT}/results/stage4a/gene_te_content.tsv', sep='\t', dtype={'chr': str}).set_index('gene_id')
FAMS = {'ALU': ('exon_ALU', 'exon_YALU'), 'L1': ('exon_L1', 'exon_YL1'), 'SVA': ('exon_SVA', 'exon_YSVA')}
def cp(k, n):
    if n == 0: return (np.nan, np.nan)
    lo = 0.0 if k == 0 else stats.beta.ppf(0.025, k, n - k + 1)
    hi = 1.0 if k == n else stats.beta.ppf(0.975, k + 1, n - k)
    return lo, hi
rows = []
for arm in ('EUR', 'ALL', 'YRI'):
    G = pd.read_csv(f'{ROOT}/data/work/stage2_inputs/{arm}/R5/genes.tsv', sep='\t')
    for rung in ('R0', 'R1', 'R2', 'R3', 'R4', 'R5', 'R6a'):
        f = f'{ROOT}/results/stage2/hits_{arm}_{rung}.tsv.gz'
        if not os.path.exists(f): continue
        H = pd.read_csv(f, sep='\t', dtype={'locus_chr': str, 'gene_chr': str})
        uni = G[G.keep_R6a == 1] if rung == 'R6a' else G
        uni_ids = uni.gene_id.values
        trunc = len(H) >= 200000
        for fam, (c_any, c_young) in FAMS.items():
            Hf = H[H.family == fam]
            genes = pd.unique(Hf.gene_id)
            if len(genes) == 0:
                continue
            for metric, col in (('any_exonic_F', c_any), ('young_exonic_F', c_young)):
                bg = (T.loc[uni_ids, col] > 0).values
                hit = (T.loc[genes, col] > 0).values
                k, n, K, N = int(hit.sum()), len(genes), int(bg.sum()), len(bg)
                tab = [[k, n - k], [K - k, (N - n) - (K - k)]]
                orr, p2 = stats.fisher_exact(tab, alternative='two-sided')
                _, p1 = stats.fisher_exact(tab, alternative='greater')
                a, b, c, d = [x + 0.5 for x in (tab[0][0], tab[0][1], tab[1][0], tab[1][1])]
                se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d); lor = np.log(a * d / (b * c))
                lo, hi = cp(k, n)
                rows.append(dict(arm=arm, rung=rung, family=fam, metric=metric, n_pairs=len(Hf), n_genes_hit=n, n_hit_genes_with_F=k,
                                 share_hit=k / n, share_ci_lo=lo, share_ci_hi=hi, n_universe=N, n_universe_with_F=K, share_universe=K / N,
                                 odds_ratio=orr, or_woolf_lo=np.exp(lor - 1.96 * se), or_woolf_hi=np.exp(lor + 1.96 * se),
                                 p_fisher_greater=p1, p_fisher_two=p2, table_truncated_200k=trunc))
R = pd.DataFrame(rows)
R.to_csv(f'{ROOT}/results/stage4a/enrichment.tsv', sep='\t', index=False, float_format='%.6g')
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 500)
print(R[(R.rung.isin(['R3', 'R4', 'R5', 'R6a']))][['arm', 'rung', 'family', 'metric', 'n_pairs', 'n_genes_hit', 'n_hit_genes_with_F', 'share_hit', 'share_universe', 'odds_ratio', 'p_fisher_greater']].to_string())
