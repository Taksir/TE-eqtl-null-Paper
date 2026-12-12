# Stage 4: checks from saved results

These scripts read the saved result tables and write descriptive checks. They do not rerun any scan. All of them are post hoc. Run each from the repository root with `python3 -I -B`.

| Script | Reads | Writes | What it checks |
|---|---|---|---|
| `scripts/checks/audit_counts.py` | `results/stage1` to `results/stage3b` | `variants.tsv`, `scan_audit.tsv`, `model_audit.tsv`, `model_summary.tsv`, `maf_breakdown.tsv`, `pair_trace.tsv` | Counts and tails of the variant runs, error rates with exact intervals, the predictor against the permutations with absolute error, ratio and baselines, the minor allele frequency breakdown of permutation Bonferroni events, and the rank of each residual pair through the steps |
| `scripts/checks/check_gaussian.py` | synthetic Gaussian data only | `gaussian_replicates.tsv`, `gaussian_check.tsv` | Mean prediction of both model versions against the mean count over fresh Gaussian expression, for designs from n = 87 to n = 445 and up to 48 covariates |
| `scripts/checks/kfix_predictor.py` | `results/stage3b/work_kfix`, `results/stage2b/per_scan_stage2b.tsv.gz` | `kfix_model.tsv`, `kfix_model_summary.tsv` | Revised predictor for the Yoruba sample at K = 13 expression PCs against the K = 13 permutations, next to the K = 17 comparison |
| `scripts/checks/check_matching.py` | matched SNP sets in `results/stage2` (or `results/stage2c` with `TEQ_TIEFIX=1`) | `matching_chromosomes.tsv`, `matching_summary.tsv` (`*_tiefix.tsv` with `TEQ_TIEFIX=1`) | Chromosome spread and reuse of the matched SNPs in the main and high-quality sets |
| `scripts/checks/timing.py` | `results/stage3b/work`, `results/stage2b/per_scan_stage2b.tsv.gz` | `timing.tsv` | CPU time of the revised predictor against the permutation scans, per sample and step |

The K = 13 predictions in `results/stage3b/work_kfix` come from `scripts/66_run_queue.sh` with `TEQ_INPUTS=stage2b_inputs TEQ_V2_WORK=work_kfix`. Git keeps their tables and logs but not the large per-pair arrays (`*.npz`).
