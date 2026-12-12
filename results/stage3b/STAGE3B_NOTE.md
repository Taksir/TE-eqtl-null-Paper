# Stage 3b note: errata to the v1 null model and a post hoc revision (v2)

Status: v2 frozen at `dadd9ac`; held-out comparison done. Synthetic validation of the count predictor and the diagnostics were not run. Every number in it comes from a file in
`results/stage3b/` (named next to each number), except where a number is quoted from the referee
report `docs/reviews/stage3_derivation_review.md`, which is said each time.

## 0. What this stage is

- The v1 model made blind predictions (commit `1f4a622`). An independent referee found errors in
  its far-tail layer and its variance layer. The blind predictions, `src/nullmodel.py` and the v1
  comparison files are not changed.
- Errata to v1 statements: `derivation/null_model_errata.tex` (PDF next to it).
- v2 is a POST HOC revision. It was built after the v1 comparison was known. It is developed on
  synthetic data and on the EUR arm only (development arm). ALL and YRI are the held-out arms. The
  v1 comparison summaries for all three arms were known before v2 was written (they are in the
  stage 3 note and the referee report).

## 1. Steps (log)

1. Errata written (`derivation/null_model_errata.tex`).
2. v2 engine written (`src/nullmodel_v2.py`): the within-population permutation law of the
   statistic itself. With y the unit residualised expression vector and g the raw dosage, the
   correlation of the scan is r = S / D with S = sum_i y_i g_pi(i) (exactly, for any covariates,
   because y is already residualised) and D = ||P Pi g||. The tail of S is computed by a
   conditional saddlepoint (labels 0/1/2 drawn with the stratum's dosage frequencies, conditioned
   on the stratum's counts), with the label of the gene's most extreme sample enumerated exactly.
3. Synthetic check against the exact permutation law (lattice dynamic programme):
   `results/stage3b/simulation/saddle_vs_exact.tsv` (script `scripts/60_test_saddle.py`).
4. Development check on EUR R0 (development arm): own within-population permutations of the 118
   sparsest EUR loci (`scripts/64_dev_pairs_eur.py`, `results/stage3b/dev/`). It found one error
   in the first engine version (thresholds of the conditioned remainder on the near side of its
   mean used the wrong tail); fixed before any held-out arm was run.
5. S-D dependence under covariates (commit `76e0f13`): E[D^2 | S] from a uniform rotation of the
   permuted dosage vector (derivation Sec. Q2). Found on EUR R4-R6b (development arm); the
   comparison before it is `results/stage3b/dev/comparison_v2_dev_before_SD_dependence.tsv`.
6. (10:36 UTC, work resumed.) Readiness check. v2 as of `76e0f13` passes 32/32 EUR
   cells (`results/stage3b/comparison_v2_dev_summary.tsv`). The variance layer (scripts/62:
   central hotspot multiplier, k = 1 Hermite shift term, per-LD-cluster frailty, Monte Carlo of
   the fitted law for sd, P(0), BH count, largest single-locus count) is implemented and was
   checked on EUR in that table. Decision: freeze v2 as it stands; no new feature.
   Consistency gap found: the EUR mean files for R0, R1, R2 and R6b were made before the S-D
   dependence term (no `gam` key in their `_mean.npz`). R6b has 43 covariates, so it is rerun with
   the code to be frozen (old output kept in `results/stage3b/dev/pre_gamma/`). R0, R1 (q = 1) and
   R2 (q = 4) have a covariate share near 0 and are rerun only if time allows; this is stated in
   `FROZEN.md` and in the predictions file (column `M_genes_per_locus` and the `gam` flag).
7. Held-out runs (ALL: R0-R6b; YRI: R0, R1, R3-R6b) started 10:36 UTC with
   `scripts/66_run_queue.sh`, two queues, single-threaded. EUR development used M = 32 sampled genes
   per locus. The EUR R6b rerun uses M = 12. The first held-out runs at M = 12 were too slow on the
   shared machine (about 70 pairs per second per process with three other scans running), so they
   were stopped at 10:42 UTC and restarted with M = 6 for all ALL and YRI rungs. M only sets the
   Monte Carlo size of the mean (and of the per-locus clumping variance); the mean's standard error
   is reported (`pred_mean_se`). No ALL or YRI permutation result was opened.
8. EUR R6b rerun with the code to be frozen (M = 12, done 10:47 UTC): predicted mean 56.86 at 1e-6
   and 0.676 at 1e-8 (before the S-D term: 62.90 and 0.816, `results/stage3b/dev/pre_gamma/`);
   permutation means 57.53 and 0.600 (`results/stage3b/comparison_v2_dev.tsv`). EUR development
   comparison regenerated: still 32/32 cells, 26/26 excluding cells whose permutation interval is
   [0,0] or [0,1] (`results/stage3b/comparison_v2_dev_summary.tsv`). EUR R0, R1, R2 remain from
   the code before the S-D term (flag `sd_dependence_term = False` in `predictions_v2.tsv`).

## 2. What v2 is (frozen form)

- Per pair (locus j, gene g) the within-population permutation law of r = S / D. S = sum_i y_i
  g_pi(i) is exact for every rung (y is residualised); its law depends on the locus only through
  the dosage counts (0/1/2) of each population stratum.
- Tail of S: double (conditional) saddlepoint of the stratified permutation law, one-sided in each
  tail, tilt path tau in [0.25, 300], exact support bound, and the label of the gene's most extreme
  sample enumerated exactly.
- Denominator: exact E D^2, Gaussian Var D^2 (5 Gauss-Hermite nodes), and the first-order dependence
  of D on S under covariates (covariate share gamma).
- Mean count: control variate (two-moment proxy with the exact stratified mean and variance, for all
  ~8e7 pairs) plus importance sampling of M genes per locus for the saddlepoint correction; standard
  error reported.
- Law of the count: central part with the v1 hotspot multiplier and cross-locus frailty (k = 2 Haar
  term, k >= 4 terms with the isotropic locus baseline removed), a shared k = 1 Hermite shift term,
  and per-LD-cluster log-normal clumping of the shift + heavy-tail rate from the extreme-sample
  labels; 2000 Monte Carlo replicates give sd, quantiles, P(0), BH count, largest single-locus count.
- Derivation: `derivation/null_model_v2.tex`.

## 3. Development arm (EUR), v1 vs v2

Source: `results/stage3b/comparison_v2_dev.tsv`, `_summary.tsv`, `_ratios.tsv` (EUR outputs as
frozen: R0-R2 without the S-D term, R3-R6b with it).

- Cells whose permutation mean lies in the permutation 2.5-97.5% interval: v2 32/32, v1 23/32;
  excluding the 6 cells whose interval is [0,0] or [0,1]: v2 26/26, v1 17/26.
- Ratio predicted / permutation mean, v2 (v1): 1e-6 0.982-0.999 (0.843-1.049); 1e-8 0.935-1.127
  (0.964-2.835); Bonferroni 0.846-1.166 (1.040-7.595); BH 0.681-1.056 (0.823-4.084).
- Spread: predicted sd / permutation sd, v2 median 0.86 (1e-6), 0.81 (1e-8), 0.86 (Bonferroni),
  0.74 (BH); range 0.40-1.05. v2 underpredicts the sd at R0-R3 (0.40-0.84), where heavy-tail hits
  dominate, and closer at R4-R6b (0.60-1.05). P(count = 0): largest absolute error 0.056 (v2) and 0.388 (v1).
  Largest single-locus count: v2 below the permutation mean at R0-R3 (R0 1e-8: 9.90 vs 14.07).

## 4. Found before the freeze, not fixed (11:04 UTC)

While the held-out runs were going, the held-out prediction file for ALL R3 (not any permutation
result) showed a pathology of the variance layer: at 1e-8 the analytic mean is 16.17 but the Monte
Carlo mean of the fitted law is 23.39 and its sd 157.7, with q975 = 41
(`results/stage3b/work/ALL_R3_pred.tsv`); the BH mean (taken from the Monte Carlo) is 33.3 with
se 7.7. Likely cause (from the code, not verified by a run): the per-LD-cluster log-normal clumping
variance is cv^2 / cl_lam^2 with cl_lam the cluster's shift + heavy rate clipped at 0; where the
heavy part is negative (saddlepoint below the two-moment proxy, as in ALL R3 at Bonferroni:
heavy_excess = -1.40) cl_lam is small, the ratio hits the existing cap of 50, and a few Monte Carlo
replicates carry very large counts. The mean (`pred_mean` at fixed levels) is analytic and not
affected; the sd, quantiles, P(0), largest single-locus count and the BH mean can be. Not fixed:
rerunning the distribution layer for all 23 arm-rungs did not fit the time budget, and a change
made now would be a change after seeing held-out outputs. Untested idea for a fix: bound the
clumping variance by the variance of a Poisson-mixture with the cluster's own sampled maximum, or
compute it on the unclipped positive part of the heavy rate only.

## 5. Not verified / left out

- The full count predictor of the frozen code was not checked on the synthetic scenarios of stage 3
  (`scripts/63_simulate_v2.py` is ready but was not run: machine time went to the held-out runs).
  The only synthetic check is the per-pair exact comparison `simulation/saddle_vs_exact.tsv`, and it
  was made with the first engine version (tilt range up to 14), not the frozen one.
- The per-study diagnostics (`scripts/67_diagnostics.py`, `diagnostics.tsv`) were not run.
- EUR R0, R1, R2 predictions are from the code before the S-D term (gamma 0.0028 there).
- Monte Carlo size: M = 6 sampled genes per locus for ALL and YRI, against 32 for EUR R0-R6a; the
  per-locus clumping variance is a U-statistic over these draws and is noisier at M = 6 (not
  quantified).
- The original logs of the EUR R0 and R1 mean runs were overwritten by an aborted rerun at 10:29 UTC
  (the committed `work/logs/EUR_R0_mean.log` and `EUR_R1_mean.log` are partial); their outputs
  (`work/EUR_R0_pred.tsv`, `EUR_R1_pred.tsv`) are from the 09:08 runs.

## 6. Frozen v2 and held-out results (11:40 UTC)

- Frozen predictions: commit `dadd9ac` (`results/stage3b/FROZEN.md`, `predictions_v2.tsv`). The
  comparison ran after it (commit `17aed5d`), by `scripts/69_freeze_and_compare.sh`. v2 not changed after.
- Pass counts, v2 (v1) (`comparison_v2_summary.tsv`): EUR development 32/32 (23/32), excluding
  near-zero cells 26/26 (17/26). ALL held-out 32/32 (25/32), excluding 28/28 (21/28). YRI held-out
  13/28 (14/28), excluding 13/23 (9/23). ALL + YRI 45/60 (39/60), excluding 41/51 (30/51).
- Ratio predicted / permutation mean, v2 (`comparison_v2_ratios.tsv`): ALL 1e-6 0.968-1.014, 1e-8
  0.922-1.078, Bonferroni 0.626-1.000, BH 0.636-1.864. YRI 1e-6 0.993-2.524, 1e-8 1.017-6.811,
  Bonferroni 1.045-12.28, BH 0.980-20.34.
- YRI failures: all 15 failing cells are at R4-R6b (n = 87, q = 28): v2 overpredicts, ratio
  1.75-5.71 at R4 and 2.50-20.3 at R5-R6b (`comparison_v2.tsv`). Likely cause, not verified: the
  first-order S-D term and the Gaussian D^2 law at a large covariate share (q/n = 0.32; EUR, where
  they were developed, has q/n <= 0.12). Possible fix, untested: the exact sphere (Beta) law for the
  covariate directions. Of the 16 YRI R4-R6b cells v2 passes 1 and v1 passes 12 (`comparison_v2.tsv`).
- Spread: v2 sd / permutation sd median ALL 0.88-1.01, YRI 1.20-2.99 by threshold; maximum ALL
  32.6-36.6 at 1e-8, Bonferroni and BH (ALL R3, the clumping pathology of Section 4). Largest
  |P(0) error|: ALL 0.056 (v1 0.158), YRI 0.640 (v1 0.230), EUR 0.056 (v1 0.388).
- YRI uses the stage 2 bundles with K = 17 expression PCs (q = 28 at R4 = 11 + 17); stage 2b found
  K = 13 by the PC rule; the held-out comparison uses the stage 2 bundles and their permutations,
  which are consistent with each other.
- Decomposition (`decomposition.tsv`), mean = Np + within-stratum variance + shift + heavy tail:
  EUR R0 1e-8: 0.829 - 0.216 + 2.87 + 58.4 = 61.84 (sd 17.7); EUR R2 1e-8: 0.829 + 0.461 + 0 + 47.8
  = 49.12; EUR R5 1e-8: 0.829 + 0.038 + 0.022 + 0.225 = 1.113 (P(0) 0.326); ALL R0 1e-8: 0.848 + 1.5
  + 46 687 + 269 = 46 958 (shift dominates).
