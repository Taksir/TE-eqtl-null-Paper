# Stage 2 note: scans, correction ladder, controls

Design: `docs/stage2_design.md` (not changed). All numbers below are read from files in `results/stage2/` by `scripts/26_make_note.py`.

## 1. Methods as run

- Arms, loci, genes: as the design. Loci: autosomal ALU/L1/SVA, kind INS or DEL, polymorphic, MAF >= 5% computed from dosage in the arm samples. Genes: the published GD462 genes on chr1-22 and X with non-zero variance in the arm in raw RPKM, log2(RPKM+1) and PEER matrices. Counts per arm are in the manifest table (section 2).
- Model: OLS of expression on dosage plus rung covariates; two-sided t test with n-2-q df. Implemented by residualising genotype and expression on the covariates (with intercept), scaling rows to unit norm, one float32 matrix product for all pairs, then r -> t. Candidates (all tests with p <= max(1e-3, a bound derived from the histogram that guarantees the exact BH cut-off is inside the set)) are recomputed in float64 and their p-values come from `scipy.special.stdtr` (`scipy.stats.t.logsf` when p < 1e-300). BH is exact on this candidate set (all tests that can pass BH are in it). Test against statsmodels OLS and `multipletests`: `engine_test.txt`.
- Trans pair: different chromosome, or distance from locus position to gene interval > 1 Mb. "Inter-chromosomal only" columns (`inter_*`) re-run BH/Bonferroni on that smaller family; the family/kind split columns (`hits_*_ALU` etc.) count hits of the main family.
- lambda_GC: median chi-square from the median two-sided p (chi2 1 df) divided by the exact chi2 median 0.454936 (design text: 0.4549). Median r2 is exact (bin plus partial sort); the median of the two middle values is taken in r2, not in p.
- R2: sex + population dummies (EUR 3, ALL 4); no R2 in YRI. R3: sex + 10 arm ancestry PCs (plink2). R4: R3 + K expression PCs of the standardised log2(RPKM+1) matrix after regressing sex + 10 ancestry PCs. K by Buja-Eyuboglu parallel analysis: each gene permuted independently over samples, 200 permutations (seed 20261210), PC k kept if (1 + #perm eigenvalue_k >= observed)/201 < 0.05 for all PCs 1..k; cap 60. R5: rank inverse normal, qnorm((rank-0.5)/n) with average ties, per gene, expression PCs recomputed on it with the same K. R6a: genes with mappability < 0.8 or missing dropped. R6b: R6a plus pairs dropped when the gene has nonzero cross-mappability (either direction) with any GENCODE v12 gene (all 53,934, matched by unversioned id to the v19 resource) whose body is within 1 Mb of the locus position (same chromosome).
- Permutation: genotype columns permuted within population for all loci together, seed 20261210+i, same permutation for all rungs of replicate i; 200 (EUR), 100 (ALL, YRI).
- Matched SNPs: `scripts/22_matched_sets.py`, 100 sets per arm, seeds 777+i, see Deviations. Trans mask uses the SNP position; R6b exclusion recomputed per set.
- Sensitivity (observed scans only): ancestry PCs 2/5/20 (R3), K = 5/10/20/30/40/50 (R4), HWE-filtered loci (p < 1e-3 in any arm population removed), INS only; each of the last two for every rung.

## 2. Inputs per arm and rung

| arm | rung | n | q | df | loci | genes | trans_tests | trans_tests_interchr | K |
|---|---|---|---|---|---|---|---|---|---|
| EUR | R0 | 358 | 1 | 355 | 3508 | 23633 | 82853970 | 78861276 | 0 |
| EUR | R1 | 358 | 1 | 355 | 3508 | 23633 | 82853970 | 78861276 | 0 |
| EUR | R2 | 358 | 4 | 352 | 3508 | 23633 | 82853970 | 78861276 | 0 |
| EUR | R3 | 358 | 11 | 345 | 3508 | 23633 | 82853970 | 78861276 | 0 |
| EUR | R4 | 358 | 43 | 313 | 3508 | 23633 | 82853970 | 78861276 | 32 |
| EUR | R5 | 358 | 43 | 313 | 3508 | 23633 | 82853970 | 78861276 | 32 |
| EUR | R6a | 358 | 43 | 313 | 3508 | 19710 | 69099634 | 65756105 | 32 |
| EUR | R6b | 358 | 43 | 313 | 3508 | 19710 | 51660999 | 49159931 | 32 |
| ALL | R0 | 445 | 1 | 442 | 3592 | 23633 | 84838217 | 80755519 | 0 |
| ALL | R1 | 445 | 1 | 442 | 3592 | 23633 | 84838217 | 80755519 | 0 |
| ALL | R2 | 445 | 5 | 438 | 3592 | 23633 | 84838217 | 80755519 | 0 |
| ALL | R3 | 445 | 11 | 432 | 3592 | 23633 | 84838217 | 80755519 | 0 |
| ALL | R4 | 445 | 48 | 395 | 3592 | 23633 | 84838217 | 80755519 | 37 |
| ALL | R5 | 445 | 48 | 395 | 3592 | 23633 | 84838217 | 80755519 | 37 |
| ALL | R6a | 445 | 48 | 395 | 3592 | 19710 | 70754470 | 67334496 | 37 |
| ALL | R6b | 445 | 48 | 395 | 3592 | 19710 | 52904529 | 50347834 | 37 |
| YRI | R0 | 87 | 1 | 84 | 4307 | 23633 | 101726485 | 96866793 | 0 |
| YRI | R1 | 87 | 1 | 84 | 4307 | 23633 | 101726485 | 96866793 | 0 |
| YRI | R3 | 87 | 11 | 74 | 4307 | 23633 | 101726485 | 96866793 | 0 |
| YRI | R4 | 87 | 28 | 57 | 4307 | 23633 | 101726485 | 96866793 | 17 |
| YRI | R5 | 87 | 28 | 57 | 4307 | 23633 | 101726485 | 96866793 | 17 |
| YRI | R6a | 87 | 28 | 57 | 4307 | 19710 | 84839000 | 80771675 | 17 |
| YRI | R6b | 87 | 28 | 57 | 4307 | 19710 | 63510345 | 60464482 | 17 |

K from the Buja-Eyuboglu rule (cap 60 not reached): EUR 32, ALL 37, YRI 17. Scree and permutation eigenvalues: `expression_pcs_<arm>.tsv`.

## 3. Ladder table (observed vs controls)

Hits over all trans tests of the scan. Perm = genotype permutation within population; Match = frequency-matched SNP sets. Mean, 2.5%, 97.5%, max over replicates (n in `ladder_table.tsv`). Full table with all four thresholds and the inter-chromosomal family: `ladder_table.tsv`.

**EUR, BH q < 0.05**

| rung | observed | perm_mean | perm_median | perm_q025 | perm_q975 | perm_max | matched_mean | matched_median | matched_q025 | matched_q975 | matched_max |
|---|---|---|---|---|---|---|---|---|---|---|---|
| R0 | 176 | 207 | 185 | 92 | 406 | 663 | 521 | 529 | 333 | 712 | 769 |
| R1 | 27 | 21 | 17 | 0 | 60 | 182 | 68.3 | 65.5 | 33.5 | 130 | 145 |
| R2 | 177 | 132 | 111 | 42 | 335 | 386 | 441 | 446 | 273 | 620 | 726 |
| R3 | 15 | 10.9 | 7 | 0 | 38 | 84 | 48.9 | 48 | 21.5 | 89.6 | 104 |
| R4 | 24 | 1.77 | 1 | 0 | 8 | 9 | 66.8 | 64.5 | 38 | 102 | 116 |
| R5 | 16 | 0.13 | 0 | 0 | 1 | 6 | 47.1 | 45 | 27.5 | 84.5 | 93 |
| R6a | 5 | 0.08 | 0 | 0 | 1 | 2 | 23.1 | 23 | 10 | 38 | 46 |
| R6b | 0 | 0.09 | 0 | 0 | 1 | 2 | 6.95 | 7 | 1 | 14 | 16 |

**EUR, Bonferroni 0.05/m**

| rung | observed | perm_mean | perm_median | perm_q025 | perm_q975 | perm_max | matched_mean | matched_median | matched_q025 | matched_q975 | matched_max |
|---|---|---|---|---|---|---|---|---|---|---|---|
| R0 | 17 | 14.7 | 12.5 | 5 | 38 | 108 | 32.5 | 31 | 16.5 | 52 | 64 |
| R1 | 3 | 3.54 | 3 | 0 | 8 | 19 | 14.8 | 14.5 | 6 | 23.5 | 27 |
| R2 | 24 | 10.5 | 8 | 3 | 28.1 | 117 | 40.3 | 39 | 22.5 | 62 | 64 |
| R3 | 3 | 2.42 | 2 | 0 | 7 | 11 | 13.9 | 14 | 6 | 22.5 | 24 |
| R4 | 12 | 0.97 | 1 | 0 | 3.02 | 5 | 31.4 | 30 | 18.9 | 55.6 | 61 |
| R5 | 11 | 0.095 | 0 | 0 | 1 | 2 | 29.3 | 26 | 18 | 56.6 | 62 |
| R6a | 4 | 0.08 | 0 | 0 | 1 | 2 | 14.9 | 14 | 7 | 23.5 | 29 |
| R6b | 0 | 0.065 | 0 | 0 | 1 | 2 | 4.47 | 4 | 1 | 8.53 | 10 |

**ALL, BH q < 0.05**

| rung | observed | perm_mean | perm_median | perm_q025 | perm_q975 | perm_max | matched_mean | matched_median | matched_q025 | matched_q975 | matched_max |
|---|---|---|---|---|---|---|---|---|---|---|---|
| R0 | 896757 | 910972 | 909124 | 869441 | 951085 | 970469 | 639864 | 640519 | 617919 | 658933 | 665921 |
| R1 | 946339 | 962759 | 961708 | 916747 | 1009370 | 1030406 | 663464 | 664594 | 639729 | 685618 | 693539 |
| R2 | 213 | 174 | 166 | 105 | 276 | 346 | 553 | 546 | 375 | 737 | 868 |
| R3 | 21 | 17.9 | 17 | 4.47 | 39.6 | 46 | 74.4 | 74.5 | 34.5 | 122 | 138 |
| R4 | 22 | 7.06 | 6 | 0 | 17.5 | 23 | 95.3 | 93 | 54.4 | 147 | 155 |
| R5 | 17 | 0.26 | 0 | 0 | 1.52 | 7 | 59.8 | 58 | 27.4 | 97 | 100 |
| R6a | 6 | 0.15 | 0 | 0 | 1 | 3 | 29.4 | 29 | 12.5 | 50.5 | 57 |
| R6b | 0 | 0.15 | 0 | 0 | 1 | 2 | 2.95 | 3 | 0 | 8 | 8 |

**ALL, Bonferroni 0.05/m**

| rung | observed | perm_mean | perm_median | perm_q025 | perm_q975 | perm_max | matched_mean | matched_median | matched_q025 | matched_q975 | matched_max |
|---|---|---|---|---|---|---|---|---|---|---|---|
| R0 | 27547 | 2.65e+04 | 2.66e+04 | 2.46e+04 | 2.82e+04 | 28543 | 1.98e+04 | 1.97e+04 | 1.88e+04 | 2.1e+04 | 21241 |
| R1 | 23085 | 2.2e+04 | 2.2e+04 | 2.03e+04 | 23687 | 23875 | 1.6e+04 | 1.6e+04 | 1.51e+04 | 17106 | 17322 |
| R2 | 24 | 15.8 | 15 | 9 | 24.5 | 35 | 57.1 | 54 | 33 | 97 | 103 |
| R3 | 5 | 4.31 | 5 | 1 | 8 | 9 | 19.8 | 18.5 | 9 | 35.6 | 40 |
| R4 | 14 | 2.68 | 3 | 0 | 6 | 9 | 47.1 | 46 | 23 | 73.5 | 76 |
| R5 | 10 | 0.23 | 0 | 0 | 1.52 | 4 | 43.9 | 42.5 | 17.9 | 72.5 | 76 |
| R6a | 4 | 0.15 | 0 | 0 | 1 | 3 | 21.1 | 21 | 7.95 | 35 | 38 |
| R6b | 0 | 0.14 | 0 | 0 | 1 | 2 | 2.25 | 2 | 0 | 6 | 8 |

**YRI, BH q < 0.05**

| rung | observed | perm_mean | perm_median | perm_q025 | perm_q975 | perm_max | matched_mean | matched_median | matched_q025 | matched_q975 | matched_max |
|---|---|---|---|---|---|---|---|---|---|---|---|
| R0 | 1010 | 1.29e+03 | 1.27e+03 | 984 | 1.68e+03 | 1976 | 2.25e+03 | 2238 | 1.79e+03 | 2.78e+03 | 3189 |
| R1 | 121 | 272 | 240 | 130 | 578 | 832 | 524 | 494 | 256 | 1.01e+03 | 1083 |
| R3 | 38 | 84.2 | 70 | 27.9 | 209 | 455 | 127 | 126 | 36.9 | 218 | 315 |
| R4 | 3 | 3.94 | 3 | 0 | 14.1 | 18 | 22.2 | 22 | 4.47 | 45.6 | 54 |
| R5 | 0 | 0.15 | 0 | 0 | 1 | 2 | 0.85 | 0 | 0 | 4 | 5 |
| R6a | 0 | 0.15 | 0 | 0 | 1.52 | 2 | 0.97 | 0 | 0 | 4 | 5 |
| R6b | 0 | 0.11 | 0 | 0 | 1 | 2 | 0.22 | 0 | 0 | 1.52 | 2 |

**YRI, Bonferroni 0.05/m**

| rung | observed | perm_mean | perm_median | perm_q025 | perm_q975 | perm_max | matched_mean | matched_median | matched_q025 | matched_q975 | matched_max |
|---|---|---|---|---|---|---|---|---|---|---|---|
| R0 | 31 | 40.8 | 39.5 | 27.5 | 63 | 95 | 73.9 | 71.5 | 47.9 | 118 | 135 |
| R1 | 12 | 14 | 13 | 5.47 | 26.5 | 38 | 20.2 | 19 | 7.47 | 37.5 | 44 |
| R3 | 7 | 6.39 | 6 | 2 | 13 | 14 | 9.91 | 9 | 4 | 22 | 26 |
| R4 | 2 | 1.39 | 1 | 0 | 4 | 4 | 7.24 | 7 | 2 | 16.5 | 20 |
| R5 | 0 | 0.13 | 0 | 0 | 1 | 1 | 0.63 | 0 | 0 | 2.52 | 3 |
| R6a | 0 | 0.12 | 0 | 0 | 1 | 1 | 0.63 | 0 | 0 | 2.52 | 3 |
| R6b | 0 | 0.09 | 0 | 0 | 1 | 1 | 0.22 | 0 | 0 | 1.52 | 2 |

## 4. lambda_GC per rung (observed main; mean and range over replicates)

| arm | rung | observed | perm_mean | perm_min | perm_max | matched_mean | matched_min | matched_max |
|---|---|---|---|---|---|---|---|---|
| ALL | R0 | 1.39 | 1.39 | 1.37 | 1.41 | 1.34 | 1.33 | 1.35 |
| ALL | R1 | 1.41 | 1.41 | 1.39 | 1.43 | 1.35 | 1.34 | 1.36 |
| ALL | R2 | 1 | 1 | 0.994 | 1 | 1 | 0.996 | 1 |
| ALL | R3 | 1 | 1 | 0.992 | 1.01 | 1 | 0.994 | 1.01 |
| ALL | R4 | 1 | 1 | 0.998 | 1 | 1 | 0.999 | 1 |
| ALL | R5 | 1 | 1 | 0.998 | 1 | 1 | 0.999 | 1 |
| ALL | R6a | 1 | 1 | 0.998 | 1 | 1 | 0.999 | 1 |
| ALL | R6b | 1 | 1 | 0.998 | 1 | 1 | 0.999 | 1 |
| EUR | R0 | 1.03 | 1.03 | 1.01 | 1.05 | 1.02 | 1.01 | 1.03 |
| EUR | R1 | 1.03 | 1.03 | 1.01 | 1.05 | 1.02 | 1.01 | 1.03 |
| EUR | R2 | 1 | 1 | 0.999 | 1.01 | 1 | 0.999 | 1.01 |
| EUR | R3 | 1 | 1 | 0.992 | 1.02 | 1 | 0.996 | 1.01 |
| EUR | R4 | 1 | 1 | 0.999 | 1 | 1 | 1 | 1 |
| EUR | R5 | 1 | 1 | 0.999 | 1 | 1 | 1 | 1 |
| EUR | R6a | 1 | 1 | 0.999 | 1 | 1 | 1 | 1 |
| EUR | R6b | 0.999 | 1 | 0.999 | 1 | 1 | 1 | 1 |
| YRI | R0 | 1.02 | 1.01 | 0.994 | 1.02 | 1 | 0.998 | 1.01 |
| YRI | R1 | 1.01 | 1 | 0.99 | 1.02 | 1 | 0.995 | 1.01 |
| YRI | R3 | 1.01 | 1 | 0.985 | 1.01 | 1 | 0.994 | 1.01 |
| YRI | R4 | 1 | 0.999 | 0.994 | 1.01 | 0.998 | 0.997 | 1 |
| YRI | R5 | 1 | 1 | 0.995 | 1 | 1 | 0.998 | 1 |
| YRI | R6a | 1 | 1 | 0.995 | 1 | 1 | 0.998 | 1 |
| YRI | R6b | 1 | 1 | 0.995 | 1 | 1 | 0.998 | 1 |

## 5. Sensitivity runs (observed)

| arm | variant | rung | n_loci | n_tests | lambda_gc | all_hits_bh | all_hits_bonf | all_hits_p1e6 | all_hits_p1e8 |
|---|---|---|---|---|---|---|---|---|---|
| ALL | K10 | R4 | 3592 | 84838217 | 1 | 34 | 12 | 273 | 23 |
| ALL | K20 | R4 | 3592 | 84838217 | 0.999 | 22 | 13 | 254 | 21 |
| ALL | K30 | R4 | 3592 | 84838217 | 1 | 21 | 14 | 227 | 20 |
| ALL | K40 | R4 | 3592 | 84838217 | 1 | 21 | 13 | 210 | 21 |
| ALL | K5 | R4 | 3592 | 84838217 | 1 | 34 | 9 | 271 | 24 |
| ALL | K50 | R4 | 3592 | 84838217 | 1 | 19 | 13 | 200 | 18 |
| ALL | ancpc2 | R3 | 3592 | 84838217 | 1.01 | 24 | 5 | 282 | 17 |
| ALL | ancpc20 | R3 | 3592 | 84838217 | 1 | 10 | 6 | 285 | 11 |
| ALL | ancpc5 | R3 | 3592 | 84838217 | 1.01 | 17 | 5 | 275 | 17 |
| ALL | hwe | R0 | 2593 | 61244311 | 1.37 | 583765 | 22462 | 96058 | 36267 |
| ALL | hwe | R1 | 2593 | 61244311 | 1.39 | 611173 | 18896 | 92531 | 32130 |
| ALL | hwe | R2 | 2593 | 61244311 | 1 | 252 | 22 | 569 | 62 |
| ALL | hwe | R3 | 2593 | 61244311 | 1 | 23 | 4 | 240 | 14 |
| ALL | hwe | R4 | 2593 | 61244311 | 1 | 19 | 11 | 184 | 16 |
| ALL | hwe | R5 | 2593 | 61244311 | 1 | 15 | 8 | 98 | 15 |
| ALL | hwe | R6a | 2593 | 51077217 | 1 | 6 | 3 | 78 | 8 |
| ALL | hwe | R6b | 2593 | 38300884 | 1 | 2 | 1 | 59 | 5 |
| ALL | ins | R0 | 2611 | 61667880 | 1.38 | 532755 | 15221 | 77110 | 25974 |
| ALL | ins | R1 | 2611 | 61667880 | 1.4 | 557718 | 12509 | 73502 | 22520 |
| ALL | ins | R2 | 2611 | 61667880 | 1 | 144 | 13 | 447 | 40 |
| ALL | ins | R3 | 2611 | 61667880 | 1 | 2 | 2 | 183 | 9 |
| ALL | ins | R4 | 2611 | 61667880 | 0.999 | 9 | 6 | 157 | 10 |
| ALL | ins | R5 | 2611 | 61667880 | 0.999 | 10 | 3 | 86 | 10 |
| ALL | ins | R6a | 2611 | 51430686 | 0.999 | 3 | 1 | 69 | 6 |
| ALL | ins | R6b | 2611 | 38430478 | 0.999 | 2 | 1 | 52 | 5 |
| EUR | K10 | R4 | 3508 | 82853970 | 1 | 83 | 19 | 294 | 48 |
| EUR | K20 | R4 | 3508 | 82853970 | 1 | 37 | 12 | 229 | 29 |
| EUR | K30 | R4 | 3508 | 82853970 | 1 | 23 | 12 | 185 | 23 |
| EUR | K40 | R4 | 3508 | 82853970 | 1 | 23 | 12 | 173 | 20 |
| EUR | K5 | R4 | 3508 | 82853970 | 1 | 59 | 15 | 270 | 42 |
| EUR | K50 | R4 | 3508 | 82853970 | 1 | 22 | 12 | 162 | 18 |
| EUR | ancpc2 | R3 | 3508 | 82853970 | 1.01 | 16 | 3 | 248 | 16 |
| EUR | ancpc20 | R3 | 3508 | 82853970 | 1 | 15 | 3 | 215 | 16 |
| EUR | ancpc5 | R3 | 3508 | 82853970 | 1 | 20 | 3 | 235 | 18 |
| EUR | hwe | R0 | 2630 | 62117731 | 1.02 | 203 | 17 | 534 | 57 |
| EUR | hwe | R1 | 2630 | 62117731 | 1.02 | 26 | 1 | 246 | 16 |
| EUR | hwe | R2 | 2630 | 62117731 | 1 | 187 | 21 | 469 | 52 |
| EUR | hwe | R3 | 2630 | 62117731 | 0.999 | 12 | 1 | 205 | 12 |
| EUR | hwe | R4 | 2630 | 62117731 | 1 | 19 | 10 | 159 | 18 |
| EUR | hwe | R5 | 2630 | 62117731 | 1 | 13 | 9 | 82 | 13 |
| EUR | hwe | R6a | 2630 | 51805611 | 1 | 4 | 3 | 61 | 5 |
| EUR | hwe | R6b | 2630 | 38785781 | 1 | 0 | 0 | 43 | 1 |
| EUR | ins | R0 | 2574 | 60793755 | 1.03 | 192 | 17 | 496 | 55 |
| EUR | ins | R1 | 2574 | 60793755 | 1.03 | 22 | 1 | 237 | 16 |
| EUR | ins | R2 | 2574 | 60793755 | 1 | 163 | 17 | 435 | 45 |
| EUR | ins | R3 | 2574 | 60793755 | 1 | 12 | 1 | 187 | 12 |
| EUR | ins | R4 | 2574 | 60793755 | 1 | 13 | 6 | 144 | 13 |
| EUR | ins | R5 | 2574 | 60793755 | 1 | 6 | 4 | 81 | 8 |
| EUR | ins | R6a | 2574 | 50701655 | 1 | 1 | 1 | 63 | 4 |
| EUR | ins | R6b | 2574 | 37902347 | 1 | 0 | 0 | 46 | 2 |
| YRI | K10 | R4 | 4307 | 101726485 | 1 | 12 | 5 | 306 | 15 |
| YRI | K20 | R4 | 4307 | 101726485 | 1 | 0 | 0 | 245 | 6 |
| YRI | K30 | R4 | 4307 | 101726485 | 1 | 2 | 0 | 201 | 5 |
| YRI | K40 | R4 | 4307 | 101726485 | 1 | 0 | 0 | 149 | 3 |
| YRI | K5 | R4 | 4307 | 101726485 | 1.01 | 20 | 5 | 368 | 20 |
| YRI | K50 | R4 | 4307 | 101726485 | 1 | 2 | 2 | 122 | 3 |
| YRI | ancpc2 | R3 | 4307 | 101726485 | 1.01 | 81 | 9 | 620 | 43 |
| YRI | ancpc20 | R3 | 4307 | 101726485 | 1 | 17 | 1 | 332 | 18 |
| YRI | ancpc5 | R3 | 4307 | 101726485 | 1.01 | 61 | 8 | 553 | 35 |
| YRI | hwe | R0 | 3928 | 92775604 | 1.02 | 1096 | 32 | 1449 | 142 |
| YRI | hwe | R1 | 3928 | 92775604 | 1.01 | 129 | 12 | 681 | 47 |
| YRI | hwe | R3 | 3928 | 92775604 | 1.01 | 40 | 7 | 463 | 24 |
| YRI | hwe | R4 | 3928 | 92775604 | 1 | 4 | 2 | 252 | 9 |
| YRI | hwe | R5 | 3928 | 92775604 | 1 | 0 | 0 | 115 | 1 |
| YRI | hwe | R6a | 3928 | 77373985 | 1 | 0 | 0 | 90 | 1 |
| YRI | hwe | R6b | 3928 | 58030112 | 1 | 0 | 0 | 69 | 0 |
| YRI | ins | R0 | 3258 | 76949992 | 1.01 | 1225 | 35 | 1380 | 140 |
| YRI | ins | R1 | 3258 | 76949992 | 1.01 | 161 | 13 | 655 | 46 |
| YRI | ins | R3 | 3258 | 76949992 | 1.01 | 46 | 7 | 432 | 24 |
| YRI | ins | R4 | 3258 | 76949992 | 1 | 3 | 2 | 221 | 8 |
| YRI | ins | R5 | 3258 | 76949992 | 1 | 0 | 0 | 86 | 1 |
| YRI | ins | R6a | 3258 | 64175674 | 1 | 0 | 0 | 67 | 1 |
| YRI | ins | R6b | 3258 | 48026439 | 1 | 0 | 0 | 54 | 0 |

Inter-chromosomal family only (observed main):

| arm | rung | n_tests_inter | inter_hits_bh | inter_hits_bonf | inter_hits_p1e6 | inter_hits_p1e8 |
|---|---|---|---|---|---|---|
| ALL | R0 | 80755519 | 855067 | 26550 | 128543 | 46204 |
| ALL | R1 | 80755519 | 901574 | 22256 | 123728 | 40824 |
| ALL | R2 | 80755519 | 187 | 18 | 568 | 57 |
| ALL | R3 | 80755519 | 10 | 3 | 254 | 12 |
| ALL | R4 | 80755519 | 12 | 8 | 190 | 13 |
| ALL | R5 | 80755519 | 7 | 5 | 112 | 7 |
| ALL | R6a | 67334496 | 4 | 3 | 90 | 4 |
| ALL | R6b | 50347834 | 0 | 0 | 67 | 1 |
| EUR | R0 | 78861276 | 159 | 15 | 539 | 54 |
| EUR | R1 | 78861276 | 25 | 1 | 264 | 17 |
| EUR | R2 | 78861276 | 163 | 18 | 463 | 47 |
| EUR | R3 | 78861276 | 13 | 1 | 227 | 14 |
| EUR | R4 | 78861276 | 15 | 8 | 169 | 15 |
| EUR | R5 | 78861276 | 7 | 6 | 99 | 8 |
| EUR | R6a | 65756105 | 3 | 3 | 76 | 4 |
| EUR | R6b | 49159931 | 0 | 0 | 51 | 1 |
| YRI | R0 | 96866793 | 940 | 30 | 1383 | 132 |
| YRI | R1 | 96866793 | 119 | 12 | 664 | 47 |
| YRI | R3 | 96866793 | 38 | 7 | 451 | 24 |
| YRI | R4 | 96866793 | 4 | 2 | 251 | 9 |
| YRI | R5 | 96866793 | 0 | 0 | 117 | 1 |
| YRI | R6a | 80771675 | 0 | 0 | 93 | 1 |
| YRI | R6b | 60464482 | 0 | 0 | 72 | 0 |

Observed main, BH hits by family and kind, and loci/genes with a hit:

| arm | rung | all_hits_bh | hits_bh_ALU | hits_bh_L1 | hits_bh_SVA | hits_bh_INS | hits_bh_DEL | all_loci_bh | all_genes_bh | all_maxlocus_bh |
|---|---|---|---|---|---|---|---|---|---|---|
| ALL | R0 | 896757 | 783495 | 89987 | 23275 | 578517 | 318240 | 3583 | 22327 | 4694 |
| ALL | R1 | 946339 | 826684 | 94955 | 24700 | 608596 | 337743 | 3586 | 22305 | 5121 |
| ALL | R2 | 213 | 187 | 20 | 6 | 149 | 64 | 146 | 183 | 7 |
| ALL | R3 | 21 | 19 | 2 | 0 | 12 | 9 | 21 | 21 | 1 |
| ALL | R4 | 22 | 19 | 0 | 3 | 12 | 10 | 21 | 18 | 2 |
| ALL | R5 | 17 | 13 | 0 | 4 | 10 | 7 | 15 | 13 | 2 |
| ALL | R6a | 6 | 6 | 0 | 0 | 3 | 3 | 6 | 6 | 1 |
| ALL | R6b | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| EUR | R0 | 176 | 150 | 18 | 8 | 157 | 19 | 115 | 163 | 6 |
| EUR | R1 | 27 | 24 | 3 | 0 | 22 | 5 | 23 | 27 | 4 |
| EUR | R2 | 177 | 152 | 14 | 11 | 152 | 25 | 122 | 157 | 6 |
| EUR | R3 | 15 | 13 | 2 | 0 | 12 | 3 | 12 | 15 | 4 |
| EUR | R4 | 24 | 19 | 0 | 5 | 13 | 11 | 21 | 20 | 2 |
| EUR | R5 | 16 | 13 | 0 | 3 | 8 | 8 | 15 | 12 | 2 |
| EUR | R6a | 5 | 5 | 0 | 0 | 2 | 3 | 5 | 5 | 1 |
| EUR | R6b | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| YRI | R0 | 1010 | 851 | 126 | 33 | 963 | 47 | 459 | 831 | 23 |
| YRI | R1 | 121 | 97 | 18 | 6 | 118 | 3 | 98 | 116 | 5 |
| YRI | R3 | 38 | 31 | 5 | 2 | 37 | 1 | 34 | 38 | 3 |
| YRI | R4 | 3 | 3 | 0 | 0 | 3 | 0 | 2 | 3 | 2 |
| YRI | R5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| YRI | R6a | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| YRI | R6b | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

## 6. Matched-SNP quality

| arm | n_pairs | n_unmatched | dist_q10.0 | dist_q50.0 | dist_q90.0 | dist_q99.0 | dist_q99.9 | dist_max | share_dist_le_0p01 | share_flipped |
|---|---|---|---|---|---|---|---|---|---|---|
| EUR | 350800 | 0 | 0.00544 | 0.0111 | 0.0222 | 0.0387 | 0.061 | 0.111 | 0.345 | 0.283 |
| ALL | 359200 | 0 | 0.0116 | 0.0331 | 0.0551 | 0.0836 | 0.113 | 0.159 | 0.0369 | 0.266 |
| YRI | 430700 | 0 | 1.19e-07 | 1.13e-06 | 4.29e-06 | 4.95e-06 | 4.95e-06 | 4.95e-06 | 1 | 0.308 |

Per-set table: `matched_match_quality.tsv` (distance = sum over arm populations of |ALT-frequency difference|; mean over sets of the share of loci with the same SNP as set 0 is in column `mean_share_same_snp_as_set0_over_sets`: EUR 0.0502, ALL 0.0516, YRI 0.0019). Chosen SNP ids: `matched_<arm>.npz`.

## 7. Runtimes

| arm | kind | scans | scan_seconds_sum | mean_seconds_per_scan | wall_minutes_first_to_last_file |
|---|---|---|---|---|---|
| ALL | matched | 800 | 1.96e+03 | 2.45 | 14.3 |
| ALL | observed | 33 | 59.5 | 1.8 | 1.03 |
| ALL | perm | 800 | 1.9e+03 | 2.37 | 12.7 |
| EUR | matched | 800 | 1.32e+03 | 1.65 | 10.5 |
| EUR | observed | 33 | 38.5 | 1.17 | 0.727 |
| EUR | perm | 1600 | 2.79e+03 | 1.74 | 18.6 |
| YRI | matched | 700 | 1.07e+03 | 1.53 | 10.1 |
| YRI | observed | 30 | 38.2 | 1.27 | 0.737 |
| YRI | perm | 700 | 969 | 1.38 | 8.19 |

Scans ran as 3 single-thread processes (1 to 2 threads for the observed runs), alongside the stage 3 jobs. Wall time includes contention.

## 8. Deviations

- Matched SNP choice. The design (smallest distance, without replacement, seeds 777+i) gives near-identical sets if every set sees the whole pool. Each set therefore draws a seeded random 10% subsample of the pool (seed 777+i) and processes loci in a seeded random order; each locus takes the nearest unused SNP within MAF +-0.01. The distance allows the SNP allele orientation to flip ("ALT or minor allele frequency"). The subsample fraction is my choice and is not in the design.
- Sensitivity runs (HWE-filtered, INS only, ancestry PC counts, K values) were run on the observed data only; the permutation and matched controls were run for the main variant only.
- The "inter-chromosomal only" tables re-run BH and Bonferroni on the inter-chromosomal family (own number of tests); hits of the main family split by chromosome type are not stored separately.
- Loci on chrX are excluded (design: autosomal loci). Genes on chrX are kept. 89 of the 23,722 genes are dropped in every arm by the chr and variance rule (23,633 remain; manifest).
- Expression PCs for the Buja-Eyuboglu rule use the simple form (observed eigenvalue k against the permutation distribution of eigenvalue k, with leading PCs required significant), not the stepwise version that removes earlier PCs before each permutation.
- Residualised Y and G in the shared bundles are float32; scans use float64 residuals. Differences are about 1e-7 relative.
- R6a/R6b bundle directories hold hard links to the R5 G/Y/C files; the keep flag is `keep_R6a` in genes.tsv and the R6b pairs are in `excluded_pairs_R6b.npz` (bit-packed loci x genes mask, key `packed_mask`, shape in `shape`).
- Observed hit-pair tables are capped at 200,000 rows (ALL R0 and R1 exceed this; the full counts are in scan_summary.tsv).
- The queue ran `23_run_scans.py EUR matched` with a replicate limit of 200 at first; it crashed after set 99 (index error, all 100 sets were complete). The limit was then fixed in the script.

## 9. Things I could not verify

- Whether the Buja-Eyuboglu variant used here is the one of Zhou et al. 2022 in every detail; I did not read the paper in this stage.
- That GENCODE v12 and v19 gene bodies agree for the cross-mappability match (matched on unversioned id only); genes absent from the resource count as "no mappability value" in R6a.
- R6b uses all v12 genes near the locus, not only the 23,722 matrix genes; the design wording does not say which.
- Permutation scans rely on exchangeability within population; I did not test it.
- The sdrf run choice and the PEER factor count of the published matrix (stage 1 caveats) carry over.

## 10. Run order

```
python3 -I scripts/20_inputs.py          # bundles, K, manifest
python3 -I scripts/21_test_engine.py     # engine test
python3 -I scripts/22_matched_sets.py    # matched sets
for w in 0 1 2; do python3 -I scripts/23_run_scans.py EUR observed $w 3 ...; done  # observed: any arm, 1 worker is enough (about 1 min)
bash scripts/23b_queue.sh 0 & bash scripts/23b_queue.sh 1 & bash scripts/23b_queue.sh 2   # permutation and matched scans (about 1.3 h wall)
python3 -I scripts/24_summarise.py
python3 -I scripts/25_figures.py
python3 -I scripts/26_make_note.py
```
(observed: `23_run_scans.py ARM observed 0 1` for ARM in EUR ALL YRI.)
