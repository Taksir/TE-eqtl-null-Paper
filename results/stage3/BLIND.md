# Stage 3 blind protocol

## What the blind predictions are

`results/stage3/predictions.tsv` (one row per arm, rung, null type, locus set, pair set and threshold)
and the per-locus files `results/stage3/blind_run/parts/<arm>_<rung>_locus.npz` (expected count and
P(H_j = 0) per locus at Bonferroni, 1e-6 and 1e-8, for each null type and pair set) were computed by
`scripts/32_blind_predictions.py` with `src/nullmodel.py` as committed in the same commit.
`results/stage3/diagnostics.tsv` lists the structure quantities the predictor measured.

## What I had seen when the predictions were committed

Seen:
- `data/work/stage2_inputs/<arm>/<rung>/` (G.npy, Y.npy, C.npy, loci.tsv, genes.tsv, meta.json,
  excluded_pairs_R6b.npz) and the file `data/work/stage2_inputs/DONE`.
- `results/stage2/inputs_manifest.tsv` (whole file) and the first three lines of
  `results/stage2/expression_pcs_EUR.tsv` (PC 1 and 2 eigenvalues, K rule 32).
- Results of stage 1 (`results/stage1/`: samples.tsv, pcs_*.eigenvec, QC.md, pc_variance_explained.tsv).
- Code of stage 2, read only for file formats: `scripts/24_summarise.py` (column names of
  `ladder_table.tsv` and `scan_summary.tsv`) and a grep of `src/stage2/engine.py` for column and
  threshold names. No numbers.
- The one-line titles of stage 2 commits that arrived through `git merge` (for example "Stage 2:
  observed, permutation and matched scans, summaries, figures, note").
- One directory listing of `results/stage2/` piped through a filter that printed only
  `inputs_manifest.tsv` and the `expression_pcs_*.tsv` names.

Not seen:
- Any other file under `results/stage2/` (ladder_table.tsv, scan_summary.tsv, per-locus files,
  hit tables, figures, the stage 2 note). The `git merge` put these files in the working tree; I did
  not open, list or diff them.
- Any stage 2 scan log or output under `data/work/` other than `stage2_inputs/`.
- Any permutation of the real genotypes. The predictor uses no permuted or resampled genotype
  vectors; its Monte Carlo draws only the latent factor-alignment vector, a frailty and Poisson
  counts.

Model choices were fixed using synthetic simulations only (`results/stage3/simulation/`). The cross-
check with real expression and synthetic genotypes was not run before the commit.

## Acceptance test (fixed before the comparison)

For each arm (EUR, ALL, YRI), each main rung (R0, R1, R2 [EUR and ALL only], R3, R4, R5, R6a, R6b)
and each threshold (BH q < 0.05, Bonferroni, p < 1e-6, p < 1e-8), on all trans pairs and all loci:

    pass  <=>  perm_q025 <= pred_mean(null_type = "perm") <= perm_q975

where perm_q025 and perm_q975 are the 2.5% and 97.5% quantiles of the stage 2 permutation counts
(`results/stage2/ladder_table.tsv`, family `all_trans`). For BH, pred_mean is the model Monte Carlo
mean (column `pred_mean`). For YRI the "perm" null equals the "free" null (one population). 23 rung
cells x 4 thresholds = 92 cells. Every cell is reported, pass or fail. The model is not changed after
the comparison; any post hoc refinement goes to a separate, labelled file.

Expected failures, stated before the comparison (from the simulation, `simulation/summary.tsv`):
rungs on a linear expression scale with heavy-tailed genes (R0 raw RPKM, R2 published PEER matrix)
are where the kurtosis correction failed in simulation (lognormal scenarios: predicted mean 0.72 of
the permutation mean at 1e-4 and 1.8 to 2.1 times it at 1e-8 and Bonferroni).

Descriptive comparisons (not part of the test): structured prediction vs matched-SNP counts and vs
the observed count; predicted vs permutation sd and P(H = 0); predicted vs observed lambda_GC.

## Commit

Blind-prediction commit: `1f4a62231060b038c89c85186fabc8a4bc7b3e46` ("Stage 3: blind predictions for all arms and main rungs"), pushed to the development repository before any file under `results/stage2/` other than those listed above was opened.
