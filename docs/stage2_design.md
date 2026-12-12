# Stage 2 design: scans, correction ladder, controls

Fixed on 2026-12-10, before any scan ran. Stage 2 (scans) and stage 3 (null model) both follow this
file. A change to this file after the first scan needs a dated note at the bottom.

## Arms

| Arm | Samples | Role |
|---|---|---|
| EUR | CEU, FIN, GBR, TSI (n = 358) | main |
| ALL | EUR + YRI (n = 445) | secondary, the pooled design of Wang et al. 2017 |
| YRI | YRI (n = 87) | secondary |

## Loci and genes

- Loci: autosomal Alu, L1 and SVA polymorphisms from `results/stage1/mei_loci.tsv`, insertions and
  deletions of reference elements (`kind` INS and DEL), with MAF >= 5% in the samples of the arm.
  Every table also reports INS only.
- Genes: the 23,722 genes of the published Geuvadis PEER matrix that lie on chr1 to chr22 and chrX and
  have non-zero variance in the arm, in every rung. The same gene set is used for raw RPKM so that
  the number of tests does not change between rungs.
- Trans pair: locus and gene on different chromosomes, or on the same chromosome with more than 1 Mb
  between the locus position and the nearest gene boundary (start or end). Each table also reports
  inter-chromosomal pairs alone.

## Test

Ordinary least squares of expression on dosage (0, 1, 2) plus the covariates of the rung. Two-sided
t-test with n - 2 - q degrees of freedom, where q is the number of covariate columns without the
intercept. This is the Matrix eQTL linear model.

## Rungs

Corrections are cumulative from R1 on. R2 is a side branch.

| Rung | Expression | Covariates | Note |
|---|---|---|---|
| R0 | raw RPKM | sex | plainest form of the recipe (Koks form) |
| R1 | log2(RPKM + 1) | sex | |
| R2 | published PEER-normalised matrix, as distributed | sex + population label | Wang form. In EUR and ALL arms. |
| R3 | as R1 | sex + 10 ancestry PCs of the arm | sensitivity: 2, 5, 20 PCs |
| R4 | as R1 | R3 + K expression PCs | K from the Buja-Eyuboglu permutation rule (Zhou et al. 2022), fixed before the scan. Expression PCs come from the standardised log matrix after sex and ancestry PCs are regressed out. Sensitivity: K = 5, 10, 20, 30, 40, 50. If the rule gives K > 60, use K = 60 and say so. |
| R5 | rank-based inverse normal transform of log2(RPKM + 1), per gene | as R4, with expression PCs recomputed on the transformed matrix, same K | |
| R6a | as R5 | as R5 | drop genes with mappability < 0.8 or without a mappability value |
| R6b | as R5 | as R5 | R6a plus: drop a pair if the gene has non-zero cross-mappability (either direction) with any gene whose body lies within 1 Mb of the locus |

## Thresholds

For each scan, hits are counted at:

1. Benjamini-Hochberg q < 0.05 across all trans tests of the scan (the published recipe);
2. Bonferroni, 0.05 / number of trans tests;
3. fixed p < 1e-6 and p < 1e-8.

## Controls

- Permutation: sample labels of the genotype matrix are permuted within population (all loci
  together, so that correlation between loci stays). Expression and covariates stay in place.
  200 permutations per rung in the EUR arm, 100 in the other arms. Seeds are `20261210 + i`.
- Matched SNPs: 100 sets. Each TE locus gets one SNP from the pool (`data/work/pool_dosage.npy`),
  without replacement within a set, autosomal, with the smallest sum of absolute differences in ALT or
  minor allele frequency across the populations of the arm, among SNPs whose arm MAF is within 0.01 of
  the locus. Each set runs through every rung. Seeds are `777 + i`.
- Sensitivity: every rung again without loci that fail Hardy-Weinberg at p < 1e-3 in any population
  of the arm.

## Outputs for each scan (rung x arm x {observed, permutation i, matched set i})

- number of tests; hits at each threshold; BH p-value cut-off;
- loci with at least one hit, genes with at least one hit, largest hit count of one locus;
- hit count for each locus (vector) at each threshold;
- genomic inflation factor (median chi-square / 0.4549);
- p-value histogram on a fixed log10 grid (for QQ plots);
- counts split by family (Alu, L1, SVA) and by kind (INS, DEL);
- for observed scans, the table of hit pairs at BH q < 0.05 (all pairs if under 200,000 rows,
  otherwise the 200,000 smallest p-values and the full count).

## Shared inputs for stage 3

Before any scan, stage 2 writes for each arm and rung, to `data/work/stage2_inputs/<arm>/<rung>/`:
`G.npy` (loci x n, covariate-residualised dosage, float32), `Y.npy` (genes x n, covariate-residualised
expression, float32), `C.npy` (covariate matrix with intercept), `loci.tsv`, `genes.tsv`, `meta.json`
(n, q, degrees of freedom, number of trans tests) and `trans_mask` information (chromosome and
coordinates are enough to rebuild it). When all are written, it creates
`data/work/stage2_inputs/DONE`. Stage 3 computes its predictions from these files only, and commits
them before it reads anything in `results/stage2/`.

## Notes after the first scan

### 2026-12-10, stage 2b (after the independent review of stage 2)

No scan of stage 2 changed. The following describes what the stage 2 code did and what stage 2b adds (outputs in `results/stage2b/`, see `STAGE2B_NOTE.md`).

- Trans distance. The text above says "between the locus position and the nearest gene boundary". The code (`engine.cis_mask`, `crossmap.near_matrix`) uses the distance from the locus position to the gene interval, which is 0 when the locus lies inside the gene. A pair is trans when this distance is more than 1 Mb. The code is the rule that was applied.
- Matched SNP sampling. The design says smallest distance, without replacement, seeds 777+i. The sets were drawn as follows: each set i uses a seeded random 10% subsample of the pool (seed 777+i), loci in a seeded random order, nearest unused SNP within MAF +-0.01 (allele orientation may flip). The 10% fraction is not in the design (already in `STAGE2_NOTE.md`, Deviations).
- Buja-Eyuboglu rule. Stage 2 did not residualise the permuted matrices on the covariates again. `prep.expr_pcs` has a new option `reresid` (default False, the stage 2 behaviour); with `reresid=True` each permuted matrix is residualised on the covariates and standardised before the eigen decomposition. Stage 2b uses `reresid=True` for new runs (same seed, 200 permutations). Result and re-runs: `results/stage2b/k_fix_comparison.tsv`.
- Missing dosage. `prep.Arm` now asserts that no MEI dosage is negative (-1 would enter allele frequency and regression as a value). No call is missing in the current data.
- New sensitivity analyses (observed, permutation and matched controls with the same seeds and numbers of replicates): inter-chromosomal and same-chromosome-beyond-1-Mb split of the main hit list; exclusion of loci/SNPs and genes in the extended MHC (chr6:25,000,000-34,000,000), 8p23.1 (chr8:7,000,000-13,000,000) and 17q21.31 (chr17:43,000,000-45,500,000), boundaries approximate (hg19); a high-quality TE subset (HWE p >= 1e-3 in every population of the arm and best r2 >= 0.8 with a pool SNP within 50 kb) with matched SNPs that are also HWE-clean and tagged; permutation controls for the INS-only and HWE-filtered sets; permutation error rates and an empirical family-wise threshold per arm and rung.
