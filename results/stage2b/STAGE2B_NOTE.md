# Stage 2b note: fixes and sensitivity analyses after the stage 2 review

Date 2026-12-10. Design: `docs/stage2_design.md` (dated note at the bottom). Results of stage 2 in `results/stage2/` are unchanged. All numbers below are read from files in `results/stage2b/` by `scripts/58_make_note.py`. Scans: `scripts/50_run.py` (imports `src/stage2`; same engine, masks, seeds 20261210+i for permutations and 777+i for matched sets, same numbers of replicates: EUR 200 permutations, other arms 100, 100 matched sets). Per-scan table: `per_scan_stage2b.tsv.gz`.

## 0. Reproduction of stage 2

The re-run of the main variant (all loci, all genes) is compared with `results/stage2/scan_summary.tsv` (`repro_check.txt`):

```
main variant re-run vs results/stage2/scan_summary.tsv: 5423 scans compared; number of scans with a different value: {'all_hits_bh': 0, 'all_hits_bonf': 0, 'all_hits_p1e6': 0, 'all_hits_p1e8': 0, 'n_tests': 0}
  EUR observed: main scans re-run 8
  EUR perm: main scans re-run 1600
  EUR matched: main scans re-run 800
  ALL observed: main scans re-run 8
  ALL perm: main scans re-run 800
  ALL matched: main scans re-run 800
  YRI observed: main scans re-run 7
  YRI perm: main scans re-run 700
  YRI matched: main scans re-run 700
```

## T1. Permutation-based error rates (review finding 4)

File: `perm_error_rates.tsv` (all columns, with 95% Clopper-Pearson intervals for the shares). Share of permutations with at least one hit, mean count of hits per permutation, empirical family-wise threshold `emp_thr_p` (the k-th smallest minimum p over the B permutations, k = floor(0.05 B), so that at least one hit occurs in 5% of permutations; hits are p <= threshold) and hits of the observed scan at that threshold (all pairs, then inter-chromosomal and same-chromosome beyond 1 Mb). The minimum p of every permutation was stored by the re-run.

| arm | rung | n_perm | share_ge1_bh | share_ge1_bonf | share_ge1_p1e8 | mean_count_bh | mean_count_bonf | mean_count_p1e8 | emp_thr_p | obs_hits_emp_thr | obs_hits_emp_thr_inter | obs_hits_emp_thr_same_gt1Mb | obs_hits_bh |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| EUR | R0 | 200 | 1 | 1 | 1 | 207 | 14.7 | 62.3 | 2.79e-15 | 1 | 1 | 0 | 176 |
| EUR | R1 | 200 | 0.965 | 0.94 | 1 | 21 | 3.54 | 17.1 | 4.81e-13 | 2 | 1 | 1 | 27 |
| EUR | R2 | 200 | 1 | 1 | 1 | 132 | 10.5 | 47.5 | 4.28e-15 | 4 | 3 | 1 | 177 |
| EUR | R3 | 200 | 0.92 | 0.865 | 1 | 10.9 | 2.42 | 12.1 | 3.23e-13 | 2 | 1 | 1 | 15 |
| EUR | R4 | 200 | 0.63 | 0.6 | 0.985 | 1.77 | 0.97 | 4.94 | 4.8e-12 | 9 | 4 | 5 | 24 |
| EUR | R5 | 200 | 0.095 | 0.09 | 0.625 | 0.13 | 0.095 | 1.05 | 1.44e-10 | 10 | 5 | 5 | 16 |
| EUR | R6a | 200 | 0.075 | 0.075 | 0.565 | 0.08 | 0.08 | 0.845 | 4.02e-10 | 4 | 3 | 1 | 5 |
| EUR | R6b | 200 | 0.07 | 0.06 | 0.44 | 0.09 | 0.065 | 0.6 | 5.52e-10 | 0 | 0 | 0 | 0 |
| ALL | R0 | 100 | 1 | 1 | 1 | 9.11e+05 | 2.65e+04 | 4.7e+04 | 3.53e-47 | 0 | 0 | 0 | 896757 |
| ALL | R1 | 100 | 1 | 1 | 1 | 9.63e+05 | 2.2e+04 | 4.15e+04 | 9.42e-46 | 0 | 0 | 0 | 946339 |
| ALL | R2 | 100 | 1 | 1 | 1 | 174 | 15.8 | 57.4 | 2.24e-16 | 2 | 2 | 0 | 213 |
| ALL | R3 | 100 | 0.99 | 0.99 | 1 | 17.9 | 4.31 | 16.6 | 1.07e-14 | 2 | 1 | 1 | 21 |
| ALL | R4 | 100 | 0.95 | 0.91 | 1 | 7.06 | 2.68 | 9.95 | 8.13e-15 | 5 | 3 | 2 | 22 |
| ALL | R5 | 100 | 0.17 | 0.17 | 0.79 | 0.26 | 0.23 | 1.55 | 6.8e-11 | 10 | 5 | 5 | 17 |
| ALL | R6a | 100 | 0.12 | 0.12 | 0.64 | 0.15 | 0.15 | 1.1 | 7.22e-11 | 4 | 3 | 1 | 6 |
| ALL | R6b | 100 | 0.13 | 0.13 | 0.55 | 0.15 | 0.14 | 0.8 | 7.22e-11 | 0 | 0 | 0 | 0 |
| YRI | R0 | 100 | 1 | 1 | 1 | 1.29e+03 | 40.8 | 192 | 6.84e-17 | 0 | 0 | 0 | 1010 |
| YRI | R1 | 100 | 1 | 1 | 1 | 272 | 14 | 70.8 | 3.59e-16 | 0 | 0 | 0 | 121 |
| YRI | R3 | 100 | 1 | 0.99 | 1 | 84.2 | 6.39 | 36.9 | 1.44e-14 | 0 | 0 | 0 | 38 |
| YRI | R4 | 100 | 0.82 | 0.77 | 1 | 3.94 | 1.39 | 9.72 | 1.5e-12 | 0 | 0 | 0 | 3 |
| YRI | R5 | 100 | 0.13 | 0.13 | 0.75 | 0.15 | 0.13 | 1.46 | 2.24e-10 | 0 | 0 | 0 | 0 |
| YRI | R6a | 100 | 0.12 | 0.12 | 0.71 | 0.15 | 0.12 | 1.21 | 2.24e-10 | 0 | 0 | 0 | 0 |
| YRI | R6b | 100 | 0.09 | 0.09 | 0.6 | 0.11 | 0.09 | 0.88 | 2.42e-10 | 0 | 0 | 0 | 0 |


## T2. Inter-chromosomal and same-chromosome pairs (review finding 3)

File: `ladder_split.tsv` (all thresholds). The main BH family is split after the test, not re-run. Same-chromosome = more than 1 Mb between the locus (or matched SNP) position and the gene interval. BH hits:

| arm | rung | hit_class | observed | perm_mean | perm_q025 | perm_q975 | perm_max | matched_mean | matched_q025 | matched_q975 | matched_max |
|---|---|---|---|---|---|---|---|---|---|---|---|
| ALL | R0 | inter_chromosomal | 854519 | 8.68e+05 | 8.28e+05 | 9.06e+05 | 925017 | 6.06e+05 | 5.85e+05 | 6.24e+05 | 632485 |
| ALL | R0 | same_chromosome_gt1Mb | 42238 | 4.29e+04 | 4.07e+04 | 4.5e+04 | 45731 | 3.37e+04 | 3.23e+04 | 3.55e+04 | 35650 |
| ALL | R1 | inter_chromosomal | 901247 | 9.17e+05 | 8.73e+05 | 9.61e+05 | 981598 | 6.28e+05 | 6.05e+05 | 6.49e+05 | 656762 |
| ALL | R1 | same_chromosome_gt1Mb | 45092 | 4.58e+04 | 4.35e+04 | 4.84e+04 | 49045 | 3.55e+04 | 3.4e+04 | 3.72e+04 | 37606 |
| ALL | R2 | inter_chromosomal | 196 | 166 | 100 | 264 | 336 | 503 | 342 | 671 | 795 |
| ALL | R2 | same_chromosome_gt1Mb | 17 | 8.19 | 2 | 16 | 18 | 50 | 29 | 74 | 79 |
| ALL | R3 | inter_chromosomal | 16 | 16.9 | 4 | 38 | 43 | 61.4 | 27 | 103 | 114 |
| ALL | R3 | same_chromosome_gt1Mb | 5 | 0.98 | 0 | 3.52 | 4 | 13 | 4 | 26 | 35 |
| ALL | R4 | inter_chromosomal | 16 | 6.79 | 0 | 17.5 | 22 | 68 | 38.5 | 108 | 119 |
| ALL | R4 | same_chromosome_gt1Mb | 6 | 0.27 | 0 | 1 | 3 | 27.3 | 11.9 | 48 | 57 |
| ALL | R5 | inter_chromosomal | 7 | 0.25 | 0 | 1.52 | 7 | 35.6 | 15.5 | 63 | 68 |
| ALL | R5 | same_chromosome_gt1Mb | 10 | 0.01 | 0 | 0 | 1 | 24.2 | 10 | 42.5 | 53 |
| ALL | R6a | inter_chromosomal | 4 | 0.14 | 0 | 1 | 2 | 14.9 | 6 | 24.5 | 27 |
| ALL | R6a | same_chromosome_gt1Mb | 2 | 0.01 | 0 | 0 | 1 | 14.6 | 4 | 32 | 33 |
| ALL | R6b | inter_chromosomal | 0 | 0.15 | 0 | 1 | 2 | 0.98 | 0 | 3 | 4 |
| ALL | R6b | same_chromosome_gt1Mb | 0 | 0 | 0 | 0 | 0 | 1.97 | 0 | 5.53 | 6 |
| EUR | R0 | inter_chromosomal | 163 | 196 | 87 | 388 | 638 | 479 | 304 | 662 | 704 |
| EUR | R0 | same_chromosome_gt1Mb | 13 | 10.8 | 3.98 | 24 | 29 | 42.4 | 27.9 | 59.6 | 66 |
| EUR | R1 | inter_chromosomal | 25 | 19.9 | 0 | 59 | 172 | 54.4 | 25 | 110 | 131 |
| EUR | R1 | same_chromosome_gt1Mb | 2 | 1.06 | 0 | 5 | 10 | 13.9 | 5.47 | 21 | 23 |
| EUR | R2 | inter_chromosomal | 163 | 125 | 40 | 312 | 368 | 394 | 237 | 559 | 670 |
| EUR | R2 | same_chromosome_gt1Mb | 14 | 6.78 | 1 | 17 | 26 | 47 | 27.5 | 66.6 | 73 |
| EUR | R3 | inter_chromosomal | 13 | 10.5 | 0 | 35 | 77 | 37.4 | 15.5 | 75.5 | 86 |
| EUR | R3 | same_chromosome_gt1Mb | 2 | 0.44 | 0 | 2.02 | 7 | 11.5 | 5 | 18 | 19 |
| EUR | R4 | inter_chromosomal | 16 | 1.69 | 0 | 7.03 | 9 | 39.4 | 20 | 70 | 73 |
| EUR | R4 | same_chromosome_gt1Mb | 8 | 0.09 | 0 | 1 | 3 | 27.4 | 14.9 | 43.1 | 53 |
| EUR | R5 | inter_chromosomal | 8 | 0.125 | 0 | 1 | 6 | 21.3 | 7 | 44.7 | 61 |
| EUR | R5 | same_chromosome_gt1Mb | 8 | 0.005 | 0 | 0 | 1 | 25.7 | 14 | 42.2 | 54 |
| EUR | R6a | inter_chromosomal | 3 | 0.075 | 0 | 1 | 1 | 8.29 | 3 | 16.5 | 19 |
| EUR | R6a | same_chromosome_gt1Mb | 2 | 0.005 | 0 | 0 | 1 | 14.8 | 5 | 27 | 35 |
| EUR | R6b | inter_chromosomal | 0 | 0.085 | 0 | 1 | 2 | 1.47 | 0 | 4 | 5 |
| EUR | R6b | same_chromosome_gt1Mb | 0 | 0.005 | 0 | 0 | 1 | 5.48 | 1 | 11.5 | 14 |
| YRI | R0 | inter_chromosomal | 950 | 1.23e+03 | 933 | 1.6e+03 | 1887 | 2.05e+03 | 1.64e+03 | 2.52e+03 | 2884 |
| YRI | R0 | same_chromosome_gt1Mb | 60 | 63.1 | 43.5 | 92.5 | 107 | 199 | 148 | 271 | 305 |
| YRI | R1 | inter_chromosomal | 117 | 257 | 126 | 545 | 747 | 489 | 239 | 958 | 1021 |
| YRI | R1 | same_chromosome_gt1Mb | 4 | 14.3 | 3 | 56.7 | 85 | 34.4 | 15 | 60.1 | 68 |
| YRI | R3 | inter_chromosomal | 37 | 80.4 | 26.9 | 205 | 432 | 117 | 33 | 203 | 297 |
| YRI | R3 | same_chromosome_gt1Mb | 1 | 3.77 | 0 | 9.53 | 23 | 10.4 | 3 | 19.5 | 21 |
| YRI | R4 | inter_chromosomal | 3 | 3.78 | 0 | 13.6 | 18 | 19.6 | 4 | 41.6 | 51 |
| YRI | R4 | same_chromosome_gt1Mb | 0 | 0.16 | 0 | 1 | 2 | 2.58 | 0 | 6.53 | 10 |
| YRI | R5 | inter_chromosomal | 0 | 0.15 | 0 | 1 | 2 | 0.85 | 0 | 4 | 5 |
| YRI | R5 | same_chromosome_gt1Mb | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| YRI | R6a | inter_chromosomal | 0 | 0.15 | 0 | 1.52 | 2 | 0.97 | 0 | 4 | 5 |
| YRI | R6a | same_chromosome_gt1Mb | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| YRI | R6b | inter_chromosomal | 0 | 0.11 | 0 | 1 | 2 | 0.22 | 0 | 1.52 | 2 |
| YRI | R6b | same_chromosome_gt1Mb | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |


Sensitivity run excluding loci/SNPs and genes in three hg19 regions (boundaries approximate, recorded here): extended MHC chr6:25,000,000-34,000,000; 8p23.1 chr8:7,000,000-13,000,000; 17q21.31 chr17:43,000,000-45,500,000. A gene is excluded if its interval overlaps a region. Own BH family. File: `ladder_noregions.tsv` (classes all / inter / same_gt1Mb, all thresholds, main values alongside). BH, all pairs:

| arm | rung | n_loci_observed | n_tests_observed | observed | perm_mean | perm_q025 | perm_q975 | matched_mean | matched_q025 | matched_q975 | main_observed | main_perm_mean | main_matched_mean |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ALL | R0 | 3555 | 82402115 | 860990 | 8.75e+05 | 8.35e+05 | 9.15e+05 | 6.19e+05 | 5.97e+05 | 6.39e+05 | 896757 | 9.11e+05 | 6.4e+05 |
| ALL | R1 | 3555 | 82402115 | 910591 | 9.27e+05 | 8.82e+05 | 9.72e+05 | 6.44e+05 | 6.19e+05 | 6.65e+05 | 946339 | 9.63e+05 | 6.63e+05 |
| ALL | R2 | 3555 | 82402115 | 187 | 170 | 101 | 271 | 505 | 351 | 684 | 213 | 174 | 553 |
| ALL | R3 | 3555 | 82402115 | 18 | 17.7 | 4.47 | 39.1 | 58.7 | 23.5 | 103 | 21 | 17.9 | 74.4 |
| ALL | R4 | 3555 | 82402115 | 13 | 6.92 | 0 | 17.5 | 65.6 | 33 | 108 | 22 | 7.06 | 95.3 |
| ALL | R5 | 3555 | 82402115 | 9 | 0.24 | 0 | 1.52 | 36.5 | 13.5 | 62 | 17 | 0.26 | 59.8 |
| ALL | R6a | 3555 | 68793668 | 4 | 0.16 | 0 | 1.52 | 13.2 | 5 | 22 | 6 | 0.15 | 29.4 |
| ALL | R6b | 3555 | 51393767 | 0 | 0.16 | 0 | 1.52 | 0.82 | 0 | 3 | 0 | 0.15 | 2.95 |
| EUR | R0 | 3472 | 80478026 | 169 | 202 | 91 | 402 | 490 | 305 | 681 | 176 | 207 | 521 |
| EUR | R1 | 3472 | 80478026 | 26 | 21 | 0 | 61 | 50.5 | 18.5 | 110 | 27 | 21 | 68.3 |
| EUR | R2 | 3472 | 80478026 | 168 | 128 | 40.9 | 314 | 398 | 236 | 571 | 177 | 132 | 441 |
| EUR | R3 | 3472 | 80478026 | 14 | 10.6 | 0 | 37 | 35.9 | 10.4 | 75 | 15 | 10.9 | 48.9 |
| EUR | R4 | 3472 | 80478026 | 15 | 1.76 | 0 | 8 | 37.4 | 17 | 69.5 | 24 | 1.77 | 66.8 |
| EUR | R5 | 3472 | 80478026 | 8 | 0.12 | 0 | 1 | 24 | 9 | 48.5 | 16 | 0.13 | 47.1 |
| EUR | R6a | 3472 | 67187365 | 3 | 0.075 | 0 | 1 | 7.04 | 2.48 | 15 | 5 | 0.08 | 23.1 |
| EUR | R6b | 3472 | 50187553 | 0 | 0.09 | 0 | 1 | 0.95 | 0 | 3 | 0 | 0.09 | 6.95 |
| YRI | R0 | 4268 | 98929516 | 938 | 1.25e+03 | 934 | 1.61e+03 | 2.19e+03 | 1.76e+03 | 2.69e+03 | 1010 | 1.29e+03 | 2.25e+03 |
| YRI | R1 | 4268 | 98929516 | 117 | 264 | 125 | 558 | 517 | 255 | 1.01e+03 | 121 | 272 | 524 |
| YRI | R3 | 4268 | 98929516 | 31 | 82 | 27.9 | 207 | 122 | 37.4 | 215 | 38 | 84.2 | 127 |
| YRI | R4 | 4268 | 98929516 | 4 | 4.01 | 0 | 14.1 | 22.1 | 4.47 | 45.6 | 3 | 3.94 | 22.2 |
| YRI | R5 | 4268 | 98929516 | 0 | 0.16 | 0 | 1 | 0.85 | 0 | 4 | 0 | 0.15 | 0.85 |
| YRI | R6a | 4268 | 82591548 | 0 | 0.15 | 0 | 1.52 | 0.99 | 0 | 4 | 0 | 0.15 | 0.97 |
| YRI | R6b | 4268 | 61762543 | 0 | 0.11 | 0 | 1 | 0.22 | 0 | 1.52 | 0 | 0.11 | 0.22 |


## T3. Genotype quality and quality-matched control (review finding 1)

(i) Files `locus_quality.tsv`, `locus_quality_summary.tsv`. Definitions are in the header of `scripts/52_quality.py`. The pool of matched SNPs is a 15% thin sample of the 1000 Genomes SNPs, so best r2 with a pool SNP is a lower bound of the value with the full panel. Matched sets 0 to 9.

| arm | group | n | median_obs_exp_het | share_obs_exp_het_gt_1p2 | median_var_over_2pq | share_hwe_fail_1e3 | median_best_r2_50kb | share_best_r2_ge_0p8 | share_no_pool_neighbour | share_hq | n_hq |
|---|---|---|---|---|---|---|---|---|---|---|---|
| EUR | TE | 3.51e+03 | 1.13 | 0.337 | 0.87 | 0.25 | 0.614 | 0.22 | 0 | 0.218 | 764 |
| EUR | matched_sets0-9_pooled | 3.51e+04 | 1.01 | 0.0081 | 0.994 | 0.0133 | 0.976 | 0.725 | 0 | 0.72 | 2.52e+04 |
| EUR | matched_per_set_min | 3.51e+03 | 1 | 0.00656 | 0.992 | 0.0111 | 0.972 | 0.714 | 0 | 0.707 | 2.48e+03 |
| EUR | matched_per_set_max | 3.51e+03 | 1.01 | 0.00969 | 0.997 | 0.0157 | 0.979 | 0.738 | 0 | 0.732 | 2.57e+03 |
| ALL | TE | 3.59e+03 | 1.13 | 0.332 | 0.866 | 0.278 | 0.597 | 0.173 | 0 | 0.164 | 588 |
| ALL | matched_sets0-9_pooled | 3.59e+04 | 1.01 | 0.0124 | 0.994 | 0.0164 | 0.909 | 0.629 | 0 | 0.625 | 2.24e+04 |
| ALL | matched_per_set_min | 3.59e+03 | 1 | 0.00974 | 0.993 | 0.0114 | 0.903 | 0.621 | 0 | 0.617 | 2.22e+03 |
| ALL | matched_per_set_max | 3.59e+03 | 1.01 | 0.0173 | 0.995 | 0.0212 | 0.917 | 0.642 | 0 | 0.637 | 2.29e+03 |
| YRI | TE | 4.31e+03 | 1.09 | 0.224 | 0.912 | 0.088 | 0.544 | 0.125 | 0 | 0.125 | 539 |
| YRI | matched_sets0-9_pooled | 4.31e+04 | 1.03 | 0.0195 | 0.971 | 0.00502 | 0.883 | 0.568 | 4.64e-05 | 0.567 | 2.44e+04 |
| YRI | matched_per_set_min | 4.31e+03 | 1.03 | 0.0181 | 0.964 | 0.00395 | 0.87 | 0.556 | 0 | 0.555 | 2.39e+03 |
| YRI | matched_per_set_max | 4.31e+03 | 1.04 | 0.0225 | 0.974 | 0.0065 | 0.892 | 0.578 | 0.000232 | 0.576 | 2.48e+03 |


(ii) High-quality TE set: HWE p >= 1e-3 in every population of the arm and best r2 >= 0.8 with a pool SNP within 50 kb (counts in the table above, `n_hq`). Matched SNPs for this subset (`matched_hq_<arm>.npz`, `matched_hq_quality.tsv`) follow the same HWE rule, must have a pool neighbour (other than themselves) with r2 >= 0.8 within 50 kb, and each set draws a seeded random 10% of this eligible pool. File `ladder_highquality.tsv`. BH, all pairs:

| arm | rung | n_loci_observed | observed | perm_mean | perm_q025 | perm_q975 | matched_mean | matched_q025 | matched_q975 | matched_mean_n_loci | main_observed | main_matched_mean |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ALL | R0 | 588 | 271430 | 2.77e+05 | 2.64e+05 | 2.94e+05 | 2.46e+05 | 2.33e+05 | 2.65e+05 | 588 | 896757 | 6.4e+05 |
| ALL | R1 | 588 | 289616 | 2.95e+05 | 2.81e+05 | 3.14e+05 | 2.61e+05 | 2.46e+05 | 2.8e+05 | 588 | 946339 | 6.63e+05 |
| ALL | R2 | 588 | 123 | 129 | 56.5 | 252 | 246 | 160 | 375 | 588 | 213 | 553 |
| ALL | R3 | 588 | 1 | 14 | 2.48 | 37.5 | 33.9 | 8 | 70 | 588 | 21 | 74.4 |
| ALL | R4 | 588 | 9 | 6.3 | 0 | 16 | 33.3 | 18 | 54.5 | 588 | 22 | 95.3 |
| ALL | R5 | 588 | 5 | 0.28 | 0 | 2.52 | 15.7 | 5.95 | 32 | 588 | 17 | 59.8 |
| ALL | R6a | 588 | 2 | 0.17 | 0 | 2 | 8.46 | 1.48 | 18.6 | 588 | 6 | 29.4 |
| ALL | R6b | 588 | 1 | 0.1 | 0 | 1 | 1.68 | 0 | 5 | 588 | 0 | 2.95 |
| EUR | R0 | 764 | 131 | 134 | 48 | 286 | 249 | 138 | 415 | 764 | 176 | 521 |
| EUR | R1 | 764 | 5 | 12.9 | 0 | 44 | 32.5 | 9.47 | 80.2 | 764 | 27 | 68.3 |
| EUR | R2 | 764 | 101 | 101 | 26 | 246 | 208 | 114 | 342 | 764 | 177 | 441 |
| EUR | R3 | 764 | 1 | 8.87 | 0 | 37 | 21.1 | 3 | 50.5 | 764 | 15 | 48.9 |
| EUR | R4 | 764 | 6 | 1.37 | 0 | 6 | 21.7 | 5.47 | 43 | 764 | 24 | 66.8 |
| EUR | R5 | 764 | 8 | 0.085 | 0 | 1 | 11.8 | 4 | 29 | 764 | 16 | 47.1 |
| EUR | R6a | 764 | 1 | 0.06 | 0 | 1 | 5.87 | 0 | 18.5 | 764 | 5 | 23.1 |
| EUR | R6b | 764 | 0 | 0.055 | 0 | 1 | 1.77 | 0 | 6 | 764 | 0 | 6.95 |
| YRI | R0 | 539 | 285 | 398 | 261 | 564 | 417 | 261 | 603 | 539 | 1010 | 2.25e+03 |
| YRI | R1 | 539 | 31 | 88 | 29.5 | 220 | 78 | 24.9 | 197 | 539 | 121 | 524 |
| YRI | R3 | 539 | 5 | 31.9 | 3 | 114 | 22.9 | 5 | 54.1 | 539 | 38 | 127 |
| YRI | R4 | 539 | 6 | 2.73 | 0 | 11 | 2.65 | 0 | 7.53 | 539 | 3 | 22.2 |
| YRI | R5 | 539 | 0 | 0.03 | 0 | 0.525 | 0.31 | 0 | 2 | 539 | 0 | 0.85 |
| YRI | R6a | 539 | 0 | 0.05 | 0 | 1 | 0.31 | 0 | 2 | 539 | 0 | 0.97 |
| YRI | R6b | 539 | 0 | 0.09 | 0 | 1.52 | 0 | 0 | 0 | 539 | 0 | 0.22 |


(iii) Permutation controls for the INS-only and HWE-filtered sets: `ladder_sensitivity_controls.tsv`. BH, all pairs:

| variant | arm | rung | n_loci_observed | observed | perm_mean | perm_q025 | perm_q975 | perm_max | main_perm_mean |
|---|---|---|---|---|---|---|---|---|---|
| ins_only | ALL | R0 | 2611 | 532755 | 5.49e+05 | 5.14e+05 | 5.88e+05 | 597901 | 9.11e+05 |
| ins_only | ALL | R1 | 2611 | 557718 | 5.76e+05 | 5.38e+05 | 6.21e+05 | 631829 | 9.63e+05 |
| ins_only | ALL | R2 | 2611 | 144 | 164 | 90.5 | 280 | 323 | 174 |
| ins_only | ALL | R3 | 2611 | 2 | 16.6 | 4 | 39 | 52 | 17.9 |
| ins_only | ALL | R4 | 2611 | 9 | 5.87 | 0 | 16 | 20 | 7.06 |
| ins_only | ALL | R5 | 2611 | 10 | 0.14 | 0 | 1 | 3 | 0.26 |
| ins_only | ALL | R6a | 2611 | 3 | 0.11 | 0 | 1 | 3 | 0.15 |
| ins_only | ALL | R6b | 2611 | 2 | 0.09 | 0 | 1 | 2 | 0.15 |
| ins_only | EUR | R0 | 2574 | 192 | 217 | 88 | 406 | 764 | 207 |
| ins_only | EUR | R1 | 2574 | 22 | 24.5 | 1 | 63.2 | 218 | 21 |
| ins_only | EUR | R2 | 2574 | 163 | 137 | 45 | 304 | 431 | 132 |
| ins_only | EUR | R3 | 2574 | 12 | 12.1 | 0 | 41 | 103 | 10.9 |
| ins_only | EUR | R4 | 2574 | 13 | 1.81 | 0 | 7 | 9 | 1.77 |
| ins_only | EUR | R5 | 2574 | 6 | 0.1 | 0 | 1 | 2 | 0.13 |
| ins_only | EUR | R6a | 2574 | 1 | 0.075 | 0 | 1 | 2 | 0.08 |
| ins_only | EUR | R6b | 2574 | 0 | 0.08 | 0 | 1 | 2 | 0.09 |
| ins_only | YRI | R0 | 3258 | 1225 | 1.5e+03 | 1.13e+03 | 1.99e+03 | 2294 | 1.29e+03 |
| ins_only | YRI | R1 | 3258 | 161 | 326 | 173 | 675 | 889 | 272 |
| ins_only | YRI | R3 | 3258 | 46 | 106 | 32 | 252 | 552 | 84.2 |
| ins_only | YRI | R4 | 3258 | 3 | 5.21 | 0 | 17.5 | 19 | 3.94 |
| ins_only | YRI | R5 | 3258 | 0 | 0.17 | 0 | 1.52 | 2 | 0.15 |
| ins_only | YRI | R6a | 3258 | 0 | 0.16 | 0 | 2 | 2 | 0.15 |
| ins_only | YRI | R6b | 3258 | 0 | 0.13 | 0 | 1.52 | 2 | 0.11 |
| hwe_filtered | ALL | R0 | 2593 | 583765 | 5.88e+05 | 5.59e+05 | 6.18e+05 | 627327 | 9.11e+05 |
| hwe_filtered | ALL | R1 | 2593 | 611173 | 6.18e+05 | 5.88e+05 | 6.52e+05 | 663297 | 9.63e+05 |
| hwe_filtered | ALL | R2 | 2593 | 252 | 223 | 138 | 338 | 449 | 174 |
| hwe_filtered | ALL | R3 | 2593 | 23 | 23.3 | 6.47 | 48.6 | 58 | 17.9 |
| hwe_filtered | ALL | R4 | 2593 | 19 | 8.59 | 0 | 20 | 20 | 7.06 |
| hwe_filtered | ALL | R5 | 2593 | 15 | 0.15 | 0 | 1.52 | 3 | 0.26 |
| hwe_filtered | ALL | R6a | 2593 | 6 | 0.16 | 0 | 2 | 3 | 0.15 |
| hwe_filtered | ALL | R6b | 2593 | 2 | 0.12 | 0 | 1.52 | 2 | 0.15 |
| hwe_filtered | EUR | R0 | 2630 | 203 | 235 | 109 | 473 | 757 | 207 |
| hwe_filtered | EUR | R1 | 2630 | 26 | 23.5 | 1 | 68.1 | 224 | 21 |
| hwe_filtered | EUR | R2 | 2630 | 187 | 156 | 51 | 364 | 462 | 132 |
| hwe_filtered | EUR | R3 | 2630 | 12 | 13.1 | 0 | 48 | 113 | 10.9 |
| hwe_filtered | EUR | R4 | 2630 | 19 | 1.97 | 0 | 8 | 10 | 1.77 |
| hwe_filtered | EUR | R5 | 2630 | 13 | 0.13 | 0 | 1 | 9 | 0.13 |
| hwe_filtered | EUR | R6a | 2630 | 4 | 0.085 | 0 | 1 | 2 | 0.08 |
| hwe_filtered | EUR | R6b | 2630 | 0 | 0.075 | 0 | 1 | 2 | 0.09 |
| hwe_filtered | YRI | R0 | 3928 | 1096 | 1.38e+03 | 1.07e+03 | 1.79e+03 | 2112 | 1.29e+03 |
| hwe_filtered | YRI | R1 | 3928 | 129 | 293 | 146 | 623 | 872 | 272 |
| hwe_filtered | YRI | R3 | 3928 | 40 | 91.1 | 29.9 | 229 | 494 | 84.2 |
| hwe_filtered | YRI | R4 | 3928 | 4 | 4.38 | 0 | 14.1 | 17 | 3.94 |
| hwe_filtered | YRI | R5 | 3928 | 0 | 0.16 | 0 | 1 | 2 | 0.15 |
| hwe_filtered | YRI | R6a | 3928 | 0 | 0.15 | 0 | 1.52 | 2 | 0.15 |
| hwe_filtered | YRI | R6b | 3928 | 0 | 0.11 | 0 | 1 | 2 | 0.11 |


## T4. Buja-Eyuboglu K with re-residualised permuted matrices (review finding 5)

Files `expression_pcs_fixed_<arm>.tsv`, `k_fix_comparison.tsv`. Same seed (20261210) and 200 permutations; each permuted matrix is residualised on sex + 10 ancestry PCs and each gene standardised again before the eigen decomposition (option `reresid=True` of `prep.expr_pcs`; the old behaviour is the default of the function).

| arm | K_old | K_new | note |
|---|---|---|---|
| EUR | 32 | 32 | K unchanged, no re-run |
| ALL | 37 | 37 | K unchanged, no re-run |
| YRI | 17 | 13 | K changed, R4 R5 R6a R6b re-run |


Changed arm, BH threshold (old = stage 2 K; new = fixed K; for perm and matched the columns are mean over replicates):

| arm | rung | K_old | K_new | old | new |
|---|---|---|---|---|---|
| YRI | R4 | 17 | 13 | 3 | 6 |
| YRI | R5 | 17 | 13 | 0 | 0 |
| YRI | R6a | 17 | 13 | 0 | 0 |
| YRI | R6b | 17 | 13 | 0 | 0 |
| YRI | R6c | 17 | 13 | 0 | 0 |


| arm | rung | kind | old_x_mean | old_x_q975 | old_x_max | old_share_ge1 | new_x_mean | new_x_q975 | new_x_max | new_share_ge1 |
|---|---|---|---|---|---|---|---|---|---|---|
| YRI | R4 | perm | 3.94 | 14.1 | 18 | 0.82 | 6.67 | 18 | 21 | 0.92 |
| YRI | R4 | matched | 22.2 | 45.6 | 54 | 1 | 26.2 | 50.5 | 58 | 1 |
| YRI | R5 | perm | 0.15 | 1 | 2 | 0.13 | 0.11 | 1 | 3 | 0.09 |
| YRI | R5 | matched | 0.85 | 4 | 5 | 0.47 | 0.55 | 2 | 3 | 0.44 |
| YRI | R6a | perm | 0.15 | 1.52 | 2 | 0.12 | 0.11 | 1 | 3 | 0.08 |
| YRI | R6a | matched | 0.97 | 4 | 5 | 0.47 | 0.56 | 2.52 | 3 | 0.44 |
| YRI | R6b | perm | 0.11 | 1 | 2 | 0.09 | 0.1 | 1.52 | 2 | 0.07 |
| YRI | R6b | matched | 0.22 | 1.52 | 2 | 0.19 | 0 | 0 | 0 | 0 |
| YRI | R6c | perm | 0.04 | 1 | 1 |  | 0.09 | 1 | 3 | 0.06 |
| YRI | R6c | matched | 0.22 | 1.52 | 2 |  | 0.01 | 0 | 1 | 0.01 |


## Deviations, limits and things not verified

- Matched SNPs for the high-quality subset: each set draws a random 10% of the eligible pool (HWE and tagging filters applied first), not of the whole pool; the quality filters for matched SNPs use HWE exact p computed here on the pool SNPs (same Wigginton function as stage 1) in the populations of the arm.
- Hits per scan for the split (T2) are taken from the exact float64 candidate list of the scan; per-scan files store BH hit pairs only if there are fewer than 200,000 BH hits; counts by class are always stored.
- Region exclusion: genes are dropped when their interval overlaps a region; loci and matched SNPs when their position lies inside. The BH family of these runs is the family of the remaining pairs.
- The empirical family-wise threshold uses the permutations of the main variant only (200 in EUR, 100 otherwise); with 100 permutations the 5% point rests on the 5 smallest minima.
- Not verified: whether best r2 within 50 kb of a thin 15% pool reflects tagging by the full panel; the Buja-Eyuboglu variant of Zhou et al. 2022 beyond the form implemented here; interaction of the region exclusion with the gene sets of R6b.
