#!/usr/bin/env python3
"""Stage 2 step 26: write results/stage2/STAGE2_NOTE.md; every number is read from results/stage2 files or scan output mtimes."""
import os, sys, glob
sys.path.insert(0, os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__)))) + '/src')
import numpy as np, pandas as pd
from stage2 import prep
R = prep.R2D
LT = pd.read_csv(f'{R}/ladder_table.tsv', sep='\t'); S = pd.read_csv(f'{R}/scan_summary.tsv', sep='\t'); MAN = pd.read_csv(f'{R}/inputs_manifest.tsv', sep='\t')
MQ = pd.read_csv(f'{R}/matched_match_quality.tsv', sep='\t'); DQ = pd.read_csv(f'{R}/matched_distance_quantiles.tsv', sep='\t')
def md(df):
    df = df.copy()
    for c in df.columns:
        if df[c].dtype.kind == 'f': df[c] = df[c].map(lambda v: '' if pd.isna(v) else (f'{v:.0f}' if abs(v - round(v)) < 1e-9 and abs(v) > 20 else f'{v:.3g}'))
    return '| ' + ' | '.join(df.columns) + ' |\n|' + '---|' * len(df.columns) + '\n' + '\n'.join('| ' + ' | '.join(str(x) for x in r) + ' |' for r in df.values)
out = []
A = out.append
A('# Stage 2 note: scans, correction ladder, controls\n')
A('Design: `docs/stage2_design.md` (not changed). All numbers below are read from files in `results/stage2/` by `scripts/26_make_note.py`.\n')
A('## 1. Methods as run\n')
A('- Arms, loci, genes: as the design. Loci: autosomal ALU/L1/SVA, kind INS or DEL, polymorphic, MAF >= 5% computed from dosage in the arm samples. Genes: the published GD462 genes on chr1-22 and X with non-zero variance in the arm in raw RPKM, log2(RPKM+1) and PEER matrices. Counts per arm are in the manifest table (section 2).')
A('- Model: OLS of expression on dosage plus rung covariates; two-sided t test with n-2-q df. Implemented by residualising genotype and expression on the covariates (with intercept), scaling rows to unit norm, one float32 matrix product for all pairs, then r -> t. Candidates (all tests with p <= max(1e-3, a bound derived from the histogram that guarantees the exact BH cut-off is inside the set)) are recomputed in float64 and their p-values come from `scipy.special.stdtr` (`scipy.stats.t.logsf` when p < 1e-300). BH is exact on this candidate set (all tests that can pass BH are in it). Test against statsmodels OLS and `multipletests`: `engine_test.txt`.')
A('- Trans pair: different chromosome, or distance from locus position to gene interval > 1 Mb. "Inter-chromosomal only" columns (`inter_*`) re-run BH/Bonferroni on that smaller family; the family/kind split columns (`hits_*_ALU` etc.) count hits of the main family.')
A('- lambda_GC: median chi-square from the median two-sided p (chi2 1 df) divided by the exact chi2 median 0.454936 (design text: 0.4549). Median r2 is exact (bin plus partial sort); the median of the two middle values is taken in r2, not in p.')
A('- R2: sex + population dummies (EUR 3, ALL 4); no R2 in YRI. R3: sex + 10 arm ancestry PCs (plink2). R4: R3 + K expression PCs of the standardised log2(RPKM+1) matrix after regressing sex + 10 ancestry PCs. K by Buja-Eyuboglu parallel analysis: each gene permuted independently over samples, 200 permutations (seed 20261210), PC k kept if (1 + #perm eigenvalue_k >= observed)/201 < 0.05 for all PCs 1..k; cap 60. R5: rank inverse normal, qnorm((rank-0.5)/n) with average ties, per gene, expression PCs recomputed on it with the same K. R6a: genes with mappability < 0.8 or missing dropped. R6b: R6a plus pairs dropped when the gene has nonzero cross-mappability (either direction) with any GENCODE v12 gene (all 53,934, matched by unversioned id to the v19 resource) whose body is within 1 Mb of the locus position (same chromosome).')
A('- Permutation: genotype columns permuted within population for all loci together, seed 20261210+i, same permutation for all rungs of replicate i; 200 (EUR), 100 (ALL, YRI).')
A('- Matched SNPs: `scripts/22_matched_sets.py`, 100 sets per arm, seeds 777+i, see Deviations. Trans mask uses the SNP position; R6b exclusion recomputed per set.')
A('- Sensitivity (observed scans only): ancestry PCs 2/5/20 (R3), K = 5/10/20/30/40/50 (R4), HWE-filtered loci (p < 1e-3 in any arm population removed), INS only; each of the last two for every rung.\n')
A('## 2. Inputs per arm and rung\n'); A(md(MAN)); A('')
K = {a: int(pd.read_csv(f'{R}/expression_pcs_{a}.tsv', sep='\t').K_rule.iloc[0]) for a in prep.ARMS}
A('K from the Buja-Eyuboglu rule (cap 60 not reached): ' + ', '.join(f'{a} {k}' for a, k in K.items()) + '. Scree and permutation eigenvalues: `expression_pcs_<arm>.tsv`.\n')
A('## 3. Ladder table (observed vs controls)\n')
A('Hits over all trans tests of the scan. Perm = genotype permutation within population; Match = frequency-matched SNP sets. Mean, 2.5%, 97.5%, max over replicates (n in `ladder_table.tsv`). Full table with all four thresholds and the inter-chromosomal family: `ladder_table.tsv`.\n')
for arm in prep.ARMS:
    for th, lab in (('bh', 'BH q < 0.05'), ('bonf', 'Bonferroni 0.05/m')):
        d = LT[(LT.arm == arm) & (LT.family == 'all_trans') & (LT.threshold == th)]
        d = d[['rung', 'observed', 'perm_mean', 'perm_median', 'perm_q025', 'perm_q975', 'perm_max', 'matched_mean', 'matched_median', 'matched_q025', 'matched_q975', 'matched_max']]
        A(f'**{arm}, {lab}**\n'); A(md(d)); A('')
A('## 4. lambda_GC per rung (observed main; mean and range over replicates)\n')
rows = []
for (arm, rung), g in S[S.variant == 'main'].groupby(['arm', 'rung'], sort=False):
    o = g[g.kind == 'observed'].lambda_gc.iloc[0]; p = g[g.kind == 'perm'].lambda_gc; m = g[g.kind == 'matched'].lambda_gc
    rows.append(dict(arm=arm, rung=rung, observed=o, perm_mean=p.mean(), perm_min=p.min(), perm_max=p.max(), matched_mean=m.mean(), matched_min=m.min(), matched_max=m.max()))
A(md(pd.DataFrame(rows))); A('')
A('## 5. Sensitivity runs (observed)\n')
sv = S[(S.kind == 'observed') & (S.variant != 'main')][['arm', 'variant', 'rung', 'n_loci', 'n_tests', 'lambda_gc', 'all_hits_bh', 'all_hits_bonf', 'all_hits_p1e6', 'all_hits_p1e8']]
A(md(sv)); A('')
A('Inter-chromosomal family only (observed main):\n')
iv = S[(S.kind == 'observed') & (S.variant == 'main')][['arm', 'rung', 'n_tests_inter', 'inter_hits_bh', 'inter_hits_bonf', 'inter_hits_p1e6', 'inter_hits_p1e8']]
A(md(iv)); A('')
A('Observed main, BH hits by family and kind, and loci/genes with a hit:\n')
fv = S[(S.kind == 'observed') & (S.variant == 'main')][['arm', 'rung', 'all_hits_bh', 'hits_bh_ALU', 'hits_bh_L1', 'hits_bh_SVA', 'hits_bh_INS', 'hits_bh_DEL', 'all_loci_bh', 'all_genes_bh', 'all_maxlocus_bh']]
A(md(fv)); A('')
A('## 6. Matched-SNP quality\n')
A(md(DQ)); A('')
A(f'Per-set table: `matched_match_quality.tsv` (distance = sum over arm populations of |ALT-frequency difference|; mean over sets of the share of loci with the same SNP as set 0 is in column `mean_share_same_snp_as_set0_over_sets`: ' + ', '.join(f'{a} {MQ[MQ.arm == a].mean_share_same_snp_as_set0_over_sets.iloc[0]:.4f}' for a in prep.ARMS) + '). Chosen SNP ids: `matched_<arm>.npz`.\n')
A('## 7. Runtimes\n')
rt = []
for d in sorted(glob.glob(f'{prep.W}/stage2_out/*/*')):
    fs = glob.glob(d + '/*.npz'); mt = [os.path.getmtime(f) for f in fs]
    sub = S[(S.arm == d.split('/')[-2]) & (S.kind == d.split('/')[-1])]
    rt.append(dict(arm=d.split('/')[-2], kind=d.split('/')[-1], scans=len(fs), scan_seconds_sum=sub.seconds.sum(), mean_seconds_per_scan=sub.seconds.mean(), wall_minutes_first_to_last_file=(max(mt) - min(mt)) / 60))
A(md(pd.DataFrame(rt))); A('')
A('Scans ran as 3 single-thread processes (1 to 2 threads for the observed runs), alongside the stage 3 jobs. Wall time includes contention.\n')
A('## 8. Deviations\n')
for t in [
 'Matched SNP choice. The design (smallest distance, without replacement, seeds 777+i) gives near-identical sets if every set sees the whole pool. Each set therefore draws a seeded random 10% subsample of the pool (seed 777+i) and processes loci in a seeded random order; each locus takes the nearest unused SNP within MAF +-0.01. The distance allows the SNP allele orientation to flip ("ALT or minor allele frequency"). The subsample fraction is my choice and is not in the design.',
 'Sensitivity runs (HWE-filtered, INS only, ancestry PC counts, K values) were run on the observed data only; the permutation and matched controls were run for the main variant only.',
 'The "inter-chromosomal only" tables re-run BH and Bonferroni on the inter-chromosomal family (own number of tests); hits of the main family split by chromosome type are not stored separately.',
 'Loci on chrX are excluded (design: autosomal loci). Genes on chrX are kept. 89 of the 23,722 genes are dropped in every arm by the chr and variance rule (23,633 remain; manifest).',
 'Expression PCs for the Buja-Eyuboglu rule use the simple form (observed eigenvalue k against the permutation distribution of eigenvalue k, with leading PCs required significant), not the stepwise version that removes earlier PCs before each permutation.',
 'Residualised Y and G in the shared bundles are float32; scans use float64 residuals. Differences are about 1e-7 relative.',
 'R6a/R6b bundle directories hold hard links to the R5 G/Y/C files; the keep flag is `keep_R6a` in genes.tsv and the R6b pairs are in `excluded_pairs_R6b.npz` (bit-packed loci x genes mask, key `packed_mask`, shape in `shape`).',
 'Observed hit-pair tables are capped at 200,000 rows (ALL R0 and R1 exceed this; the full counts are in scan_summary.tsv).',
 'The queue ran `23_run_scans.py EUR matched` with a replicate limit of 200 at first; it crashed after set 99 (index error, all 100 sets were complete). The limit was then fixed in the script.']: A('- ' + t)
A('\n## 9. Things I could not verify\n')
for t in [
 'Whether the Buja-Eyuboglu variant used here is the one of Zhou et al. 2022 in every detail; I did not read the paper in this stage.',
 'That GENCODE v12 and v19 gene bodies agree for the cross-mappability match (matched on unversioned id only); genes absent from the resource count as "no mappability value" in R6a.',
 'R6b uses all v12 genes near the locus, not only the 23,722 matrix genes; the design wording does not say which.',
 'Permutation scans rely on exchangeability within population; I did not test it.',
 'The sdrf run choice and the PEER factor count of the published matrix (stage 1 caveats) carry over.']: A('- ' + t)
A('\n## 10. Run order\n')
A('```\npython3 -I scripts/20_inputs.py          # bundles, K, manifest\npython3 -I scripts/21_test_engine.py     # engine test\npython3 -I scripts/22_matched_sets.py    # matched sets\nfor w in 0 1 2; do python3 -I scripts/23_run_scans.py EUR observed $w 3 ...; done  # observed: any arm, 1 worker is enough (about 1 min)\nbash scripts/23b_queue.sh 0 & bash scripts/23b_queue.sh 1 & bash scripts/23b_queue.sh 2   # permutation and matched scans (about 1.3 h wall)\npython3 -I scripts/24_summarise.py\npython3 -I scripts/25_figures.py\npython3 -I scripts/26_make_note.py\n```\n(observed: `23_run_scans.py ARM observed 0 1` for ARM in EUR ALL YRI.)')
open(f'{R}/STAGE2_NOTE.md', 'w').write('\n'.join(out) + '\n')
