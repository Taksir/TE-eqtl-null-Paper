#!/usr/bin/env python3
"""Stage 2b: writes results/stage2b/STAGE2B_NOTE.md. Every number is read from a table in results/stage2b (scripts 52, 53, 54, 56)."""
import os, numpy as np, pandas as pd
ROOT = os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); R = f'{ROOT}/results/stage2b'
def rd(f):
    p = f'{R}/{f}'
    if not os.path.exists(p) or os.path.getsize(p) < 5: return None
    return pd.read_csv(p, sep='\t', dtype={'rung': str})
def fmt(x):
    if isinstance(x, (float, np.floating)):
        if np.isnan(x): return ''
        if abs(x) >= 1000 or (x != 0 and abs(x) < 0.01): return f'{x:.3g}'
        return f'{x:.3g}'
    return str(x)
def md(df, cols=None):
    if df is None or len(df) == 0: return '(not available yet)\n'
    df = df[[c for c in cols if c in df.columns]] if cols else df
    s = '| ' + ' | '.join(df.columns) + ' |\n|' + '---|' * len(df.columns) + '\n'
    for _, r in df.iterrows(): s += '| ' + ' | '.join(fmt(v) for v in r.values) + ' |\n'
    return s
out = ['# Stage 2b note: fixes and sensitivity analyses after the stage 2 review\n',
 'Date 2026-12-10. Design: `docs/stage2_design.md` (dated note at the bottom). Results of stage 2 in `results/stage2/` are unchanged. All numbers below are read from files in `results/stage2b/` by `scripts/58_make_note.py`. Scans: `scripts/50_run.py` (imports `src/stage2`; same engine, masks, seeds 20261210+i for permutations and 777+i for matched sets, same numbers of replicates: EUR 200 permutations, other arms 100, 100 matched sets). Per-scan table: `per_scan_stage2b.tsv.gz`.\n']
rc = open(f'{R}/repro_check.txt').read() if os.path.exists(f'{R}/repro_check.txt') else ''
out.append('## 0. Reproduction of stage 2\n\nThe re-run of the main variant (all loci, all genes) is compared with `results/stage2/scan_summary.tsv` (`repro_check.txt`):\n\n```\n' + rc + '```\n')
E1 = rd('perm_error_rates.tsv')
out.append('## T1. Permutation-based error rates (review finding 4)\n\nFile: `perm_error_rates.tsv` (all columns, with 95% Clopper-Pearson intervals for the shares). Share of permutations with at least one hit, mean count of hits per permutation, empirical family-wise threshold `emp_thr_p` (the k-th smallest minimum p over the B permutations, k = floor(0.05 B), so that at least one hit occurs in 5% of permutations; hits are p <= threshold) and hits of the observed scan at that threshold (all pairs, then inter-chromosomal and same-chromosome beyond 1 Mb). The minimum p of every permutation was stored by the re-run.\n')
if E1 is not None:
    out.append(md(E1, ['arm', 'rung', 'n_perm', 'share_ge1_bh', 'share_ge1_bonf', 'share_ge1_p1e8', 'mean_count_bh', 'mean_count_bonf', 'mean_count_p1e8', 'emp_thr_p', 'obs_hits_emp_thr', 'obs_hits_emp_thr_inter', 'obs_hits_emp_thr_same_gt1Mb', 'obs_hits_bh']))
L2 = rd('ladder_split.tsv')
out.append('\n## T2. Inter-chromosomal and same-chromosome pairs (review finding 3)\n\nFile: `ladder_split.tsv` (all thresholds). The main BH family is split after the test, not re-run. Same-chromosome = more than 1 Mb between the locus (or matched SNP) position and the gene interval. BH hits:\n')
if L2 is not None: out.append(md(L2[L2.threshold == 'bh'], ['arm', 'rung', 'hit_class', 'observed', 'perm_mean', 'perm_q025', 'perm_q975', 'perm_max', 'matched_mean', 'matched_q025', 'matched_q975', 'matched_max']))
out.append('\nSensitivity run excluding loci/SNPs and genes in three hg19 regions (boundaries approximate, recorded here): extended MHC chr6:25,000,000-34,000,000; 8p23.1 chr8:7,000,000-13,000,000; 17q21.31 chr17:43,000,000-45,500,000. A gene is excluded if its interval overlaps a region. Own BH family. File: `ladder_noregions.tsv` (classes all / inter / same_gt1Mb, all thresholds, main values alongside). BH, all pairs:\n')
N = rd('ladder_noregions.tsv')
if N is not None: out.append(md(N[(N.threshold == 'bh') & (N.hit_class == 'all')], ['arm', 'rung', 'n_loci_observed', 'n_tests_observed', 'observed', 'perm_mean', 'perm_q025', 'perm_q975', 'matched_mean', 'matched_q025', 'matched_q975', 'main_observed', 'main_perm_mean', 'main_matched_mean']))
out.append('\n## T3. Genotype quality and quality-matched control (review finding 1)\n\n(i) Files `locus_quality.tsv`, `locus_quality_summary.tsv`. Definitions are in the header of `scripts/52_quality.py`. The pool of matched SNPs is a 15% thin sample of the 1000 Genomes SNPs, so best r2 with a pool SNP is a lower bound of the value with the full panel. Matched sets 0 to 9.\n')
out.append(md(rd('locus_quality_summary.tsv')))
out.append('\n(ii) High-quality TE set: HWE p >= 1e-3 in every population of the arm and best r2 >= 0.8 with a pool SNP within 50 kb (counts in the table above, `n_hq`). Matched SNPs for this subset (`matched_hq_<arm>.npz`, `matched_hq_quality.tsv`) follow the same HWE rule, must have a pool neighbour (other than themselves) with r2 >= 0.8 within 50 kb, and each set draws a seeded random 10% of this eligible pool. File `ladder_highquality.tsv`. BH, all pairs:\n')
H = rd('ladder_highquality.tsv')
if H is not None and len(H): out.append(md(H[H.threshold == 'bh'], ['arm', 'rung', 'n_loci_observed', 'observed', 'perm_mean', 'perm_q025', 'perm_q975', 'matched_mean', 'matched_q025', 'matched_q975', 'matched_mean_n_loci', 'main_observed', 'main_matched_mean']))
out.append('\n(iii) Permutation controls for the INS-only and HWE-filtered sets: `ladder_sensitivity_controls.tsv`. BH, all pairs:\n')
Sc = rd('ladder_sensitivity_controls.tsv')
if Sc is not None and len(Sc): out.append(md(Sc[Sc.threshold == 'bh'], ['variant', 'arm', 'rung', 'n_loci_observed', 'observed', 'perm_mean', 'perm_q025', 'perm_q975', 'perm_max', 'main_perm_mean']))
out.append('\n## T4. Buja-Eyuboglu K with re-residualised permuted matrices (review finding 5)\n\nFiles `expression_pcs_fixed_<arm>.tsv`, `k_fix_comparison.tsv`. Same seed (20261210) and 200 permutations; each permuted matrix is residualised on sex + 10 ancestry PCs and each gene standardised again before the eigen decomposition (option `reresid=True` of `prep.expr_pcs`; the old behaviour is the default of the function).\n')
K = rd('k_fix_comparison.tsv')
if K is not None:
    out.append(md(K[K.kind == 'K'], ['arm', 'K_old', 'K_new', 'note']))
    big = K[(K.kind != 'K')]
    if len(big):
        out.append('\nChanged arm, BH threshold (old = stage 2 K; new = fixed K; for perm and matched the columns are mean over replicates):\n')
        o = big[(big.threshold == 'bh') & (big.kind == 'observed')]; out.append(md(o, ['arm', 'rung', 'K_old', 'K_new', 'old', 'new']))
        c = big[(big.threshold == 'bh') & (big.kind != 'observed')]; out.append('\n' + md(c, [x for x in ['arm', 'rung', 'kind', 'old_x_mean', 'old_x_q975', 'old_x_max', 'old_share_ge1', 'new_x_mean', 'new_x_q975', 'new_x_max', 'new_share_ge1'] if x in c.columns]))
dev = open(f'{R}/_deviations.md').read() if os.path.exists(f'{R}/_deviations.md') else ''
out.append('\n' + dev)
open(f'{R}/STAGE2B_NOTE.md', 'w').write('\n'.join(out))
print('note written')
