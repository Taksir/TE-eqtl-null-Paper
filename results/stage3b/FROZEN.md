# v2 frozen predictions

Frozen commit: `dadd9ac73a39364c82a150a8ddfcb44a088da5cb` ("Stage 3b: frozen v2 predictions ...").
File: `results/stage3b/predictions_v2.tsv` (arms EUR, ALL, YRI; main rungs R0-R6b, YRI without R2;
thresholds BH 0.05, Bonferroni, 1e-6, 1e-8). Code: `src/nullmodel_v2.py`, `scripts/61_mean_v2.py`,
`scripts/62_distribution_v2.py`, `scripts/66_run_queue.sh`, `scripts/68_assemble_v2.py` at that commit.

Statement.

- v2 is a post hoc revision. It was written after the v1 comparison for all three arms was known in
  summary (stage 3 note and the referee report `docs/reviews/stage3_derivation_review.md`).
- v2 was developed on synthetic data and on the EUR arm only (development arm). The EUR permutation
  results were used during development (one engine error and the S-D dependence term were found
  on EUR; see `STAGE3B_NOTE.md`).
- The ALL and YRI permutation results (results/stage2 rows for ALL and YRI, results/stage2b, and the
  ALL and YRI rows of results/stage3/comparison*.tsv) were not used during development, and v2 was
  not run against them for tuning. The ALL and YRI predictions in this file were computed from the
  stage 2 inputs (`data/work/stage2_inputs/<arm>/<rung>/`) and the raw dosages only.
- The code is frozen at the commit above. The held-out comparison (`comparison_v2.tsv`) is made
  after this commit and v2 is not changed after it.

Differences in how the rows were made (all with the same model):

- Monte Carlo size of the mean (sampled genes per locus, column `M_genes_per_locus`): EUR R0-R6a 32,
  EUR R6b 12, ALL and YRI 6 (time budget on a shared machine). The standard error of each mean is in
  `pred_mean_se`.
- EUR R0, R1 and R2 were computed before the S-D dependence term was added (commit `76e0f13`), column
  `sd_dependence_term = False`. The covariate share gamma that drives the term is 0.0028 (median over
  loci) in all three, against 0.114 at R4 (`results/stage3b/dev/gamma_EUR_R0_R2_R4.tsv`); these
  three rungs were not rerun with the frozen code for lack of time. All other rows use the frozen code.
- YRI uses the original stage 2 bundles with K = 17 expression PCs. Stage 2b found that the rule for
  the number of expression PCs gives K = 13 in YRI; the held-out comparison uses the stage 2 bundles
  and their permutations (K = 17), which are consistent with each other.
