# Stage 3 note: an analytical null model for trans TE-eQTL counts

Every number in this note comes from a file in `results/stage3/`. The file is named next to each
group of numbers. The derivation is in `derivation/null_model.tex` (PDF next to it).

## 1. What the model does

The model predicts how many trans SNP-gene pairs pass a threshold when no SNP has a real trans
effect. It predicts the mean, the spread and P(count = 0). It does this for p < 1e-6, p < 1e-8,
Bonferroni and BH at q < 0.05. It also predicts lambda_GC. It uses the genotype matrix, the
expression matrix and the covariates. It does not permute or resample the real genotypes.

The model has three null types:

- **free**: no population structure. This is the textbook null.
- **perm**: the law of a within-population permutation of the genotypes. This is the null that the
  stage 2 permutation scans sample from. The acceptance test uses this null.
- **structured**: perm plus the 20 SNP principal components of the arm. This is meant to describe
  SNPs that carry the same population structure as the TE loci (the stage 2 matched-SNP null).

The model has four layers.

1. **Mean per test.** After covariate removal, the test statistic is a correlation r. Given the
   projection of the SNP and the gene on a few fixed axes (population indicators, and SNP PCs for
   the structured null), r is a shift plus a scaled Beta variable. This is exact under the
   assumptions in section 2. The shift gives the inflation that population structure causes
   (lambda_GC above 1).
2. **Heavy tails.** When the SNP and the gene both have heavy tails, r has heavy tails under
   permutation. The model uses the exact permutation fourth moment of r and fits a Pearson curve
   with that kurtosis. This changes the count far out in the tail (1e-8 and Bonferroni) a lot.
3. **Correlation between tests.** Genes share expression factors and nearby SNPs are in LD. Counts
   are therefore much more variable than a Poisson count. The model finds the expression factors
   above the Marchenko-Pastur edge (at most 50), and for each locus it integrates over how that
   locus lines up with those factors. A Hermite series with a correction for random rotations
   gives the extra variance between loci. A Gamma frailty carries that variance.
4. **BH.** The model applies BH to simulated count paths. It also gives a simple rule: BH finds
   about nothing when the expected count curve never reaches 20 times the expected number of false
   pairs.

## 2. Assumptions

- A1: given the fixed axes, the residual gene vectors behave like random directions (exact for
  Gaussian noise, approximate otherwise).
- Within-population permutation is the reference law for "perm". The model does not try to say
  whether that reference is right for real data.
- The heavy-tail layer uses a Pearson curve fitted to two moments. This is an approximation and it
  fails for very skewed genes (see section 3).
- The factor layer treats SNP effects on the factors as random. It ignores SNPs that truly drive a
  factor.
- LD clusters use r^2 > 0.5. The factor count rule uses the MP edge times 1.05, capped at 50.
- Each approximation is marked in the tex file.

## 3. Simulation results

Source: `results/stage3/simulation/summary.tsv`. There are 10 synthetic scenarios with
1000 loci, 6000 genes, 200 within-population permutations, 200 redraws, and 8 structured
predictions per scenario. In 48 of 60 cells, the perm-null mean lies inside the 95% interval of
the permutation counts.

Ratio of model mean to permutation mean (perm null):

| scenario | 1e-4 | 1e-5 | 1e-6 | 1e-8 | Bonferroni | BH | cells passed |
|---|---|---|---|---|---|---|---|
| clean | 1.00 | 1.01 | 1.03 | 0.81 | 0.92 | 0.89 | 6/6 |
| distant | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 6/6 |
| popshift | 1.00 | 1.01 | 1.04 | 1.06 | 1.06 | 1.29 | 6/6 |
| factors | 1.00 | 1.04 | 1.18 | 1.48 | 1.39 | 5.56 | 6/6 |
| int_factors | 1.01 | 1.06 | 1.13 | 1.33 | 1.42 | 1.73 | 6/6 |
| admix | 1.00 | 1.02 | 0.99 | 1.52 | 1.45 | 1.64 | 6/6 |
| outliers | 1.00 | 1.04 | 1.34 | 3.66 | 3.83 | 3.75 | 5/6 |
| lognormal_factors | 0.73 | 0.83 | 0.92 | 1.23 | 1.25 | 0.66 | 5/6 |
| lognormal | 0.72 | 0.82 | 1.01 | 1.80 | 1.85 | 0.67 | 1/6 |
| sparse_lognormal | 0.73 | 0.81 | 1.00 | 2.04 | 2.10 | 0.61 | 1/6 |

What this shows:

- For Gaussian or rank-normalised expression, the mean is close at all thresholds. Where the
  ratio is far from 1 at 1e-8 or BH, the permutation mean is a small number and the cell still
  passes.
- lambda_GC from structure is right: distant 1.370 (model) vs 1.371 (permutation), popshift
  1.069 vs 1.069.
- **Failure: skewed (lognormal) expression.** The model underpredicts at 1e-4 (0.72) and
  overpredicts at 1e-8 and Bonferroni (1.8 to 2.1). The model also does not predict the drop in
  lambda_GC below 1 that skewed genes cause (sparse_lognormal 1.000 vs 0.962,
  lognormal_factors 1.000 vs 0.935).
- **Failure: sample outliers.** Overpredicts 3.7 to 3.8 times at 1e-8, Bonferroni and BH.
- Structured null: the mean coverage of the 95% interval across thresholds is 0.98 (clean),
  0.98 (factors), 0.96 (popshift), 0.96 (outliers), 0.92 (int_factors), 0.75 (distant),
  0.71 (lognormal_factors), 0.56 (admix), 0.17 (lognormal), 0.17 (sparse_lognormal). With admixture
  the structured null underpredicts the far tail (ratio 0.78 at 1e-8, 0.77 at Bonferroni).

Variance. Source: `results/stage3/simulation/variance_check.tsv` (Gaussian genotypes, 10 factors).

| threshold | permutation sd | model sd | Hermite series sd |
|---|---|---|---|
| 1e-4 | 107.1 | 168.7 | 138.8 |
| 1e-5 | 23.7 | 33.9 | 35.1 |
| 1e-6 | 4.53 | 6.60 | 9.14 |
| 1e-8 | 0.196 | 0.255 | 0.665 |

The model sd is too large by about 1.3 to 1.6 times in this check.
`results/stage3/simulation/seed_stability.tsv` shows that the model sd depends on the seed. At 1e-4
it is 170.4, 111.4 and 116.7 for three seeds, and the permutation sd is 134.1. The model means are
stable (621.6, 621.8, 624.9 vs 617.4).

An earlier version used a Gaussian-copula variance term and overstated the variance. I kept its
output in `results/stage3/simulation_uncorrected_k2/` and withdrew the claim it led to (see the tex
file).

## 4. Blind protocol

Source: `results/stage3/BLIND.md`. I fixed the model on simulations only. I computed predictions
for all arms and main rungs from the stage 2 inputs. I committed them before I opened any stage 2
result other than the input manifest and the expression PC files.

- Blind-prediction commit: `1f4a62231060b038c89c85186fabc8a4bc7b3e46`, pushed before the comparison.
- The model was not changed after the comparison.
- The acceptance test was fixed before the comparison: pass if the perm-null predicted mean lies
  between the 2.5% and 97.5% quantiles of the stage 2 permutation counts. 92 cells (23 arm-rungs
  times 4 thresholds).
- The trans test counts that the model computes equal the stage 2 counts in every arm-rung
  (`results/stage3/diagnostics.tsv`, columns `n_tests_model` and `n_tests_meta`).

## 5. Comparison with the stage 2 scans

Source: `results/stage3/comparison.tsv`, `results/stage3/comparison_summary.tsv`.

**62 of 92 cells pass**: EUR 23/32, ALL 25/32, YRI 14/28. On inter-chromosomal pairs only, 62 of 92
cells also pass.

Where it passes:

- ALL R0 and R1 (strong structure, lambda_GC about 1.39 to 1.41): every threshold passes, with
  ratios 0.93 to 1.01. Example: BH predicted 917,338 vs permutation mean 910,972.
- All cells at R5, R6a and R6b in all three arms. At BH and Bonferroni here the permutation interval
  is 0 to about 1. So the test cannot tell much apart at those cells. The 1e-6 cells are more
  informative: ratios 0.88 to 0.96. P(count = 0) matches in EUR (for example R5 BH: 0.905 model,
  0.905 permutation).
- Predicted lambda_GC is close to the permutation lambda_GC: ALL R0 1.387 vs 1.392,
  EUR R0 1.025 vs 1.030, and about 1.000 from R4 on. (lambda_GC is not one of the 92 test cells.)

Where it fails (30 cells):

- **Far tail at R0 to R3 in EUR and ALL.** At Bonferroni and 1e-8 the model overpredicts 2.1 to 7.6
  times (for example EUR R2 Bonferroni: 79.7 predicted, 10.5 permutation mean). The far-tail excess comes
  from the heavy-tail layer (section 6). The direction matches the failure in the lognormal
  simulations, which I named in BLIND.md before the comparison, but the size here is larger.
- **ALL R2 and R3 BH**: overpredicted 1.60 and 2.52 times.
- **ALL R4 1e-6**: underpredicted (ratio 0.71).
- **YRI R0 to R4**: 14 of 16 cells fail. The model overpredicts by up to 14 times at Bonferroni
  (YRI R1: 201 predicted, 14.0 permutation mean). YRI has n = 87. The heavy-tail correction is too
  strong at this sample size.
- At 1e-6 the ratio is below 1 in 19 of 23 arm-rungs (lowest 0.71, ALL R4).
- The predicted sd is much too small where structure is strong: ALL R0 BH sd 2,507 (model) vs
  22,978 (permutation). Elsewhere the predicted sd can be too large (EUR R3 1e-8: 177.1 vs 5.7).

Descriptive results (not part of the test):

- The matched-SNP counts in stage 2 are much larger than the structured-null prediction at R4 to
  R6a (for example EUR R5 BH: matched mean 47.1, structured prediction 0.13). So the structured null
  does not describe the matched-SNP null at these rungs.
- The observed TE counts at R5 and R6a are above the perm-null prediction (EUR R5 BH: observed 16,
  predicted 0.11). At R6b the observed BH count is 0 in EUR and ALL. The note does not say whether
  this is biology or a confounder that the permutation keeps; the structured-null prediction falls
  short of the matched null, so it cannot decide that.

## 6. Post hoc (after the blind comparison)

Source: `results/stage3/posthoc_layer2.tsv`, from `scripts/37_posthoc_layer2.py`. These results are
post hoc and did not change `predictions.tsv`.

At the three fixed thresholds (69 cells), N times p (no structure, no heavy tails) lies inside the
permutation interval in 32 cells. The blind perm-null prediction lies inside the interval in 45 of
the same 69 cells. The heavy-tail layer moves the far tail in the right direction but too far. For
example, EUR R0 Bonferroni: N times p 0.05, model 87.0, permutation mean 14.7.

## 7. What I could not verify

- Seven TODO citation comments in the tex file cover permutation moments, the Pearson system, the
  Mehler formula, Haar or Weingarten second moments, the Marchenko-Pastur law, Sobol and importance
  sampling, and Simes and Benjamini-Yekutieli. I did not check them. Only the four allowed references are cited.
- The Haar correction uses a standard irreducibility fact. I checked the correction numerically but
  I did not check a published source for the fact.
- I did not run the planned cross-check with the real expression matrices and synthetic genotypes.
- The model sd depends on the seed (section 3). I did not fix this before the blind commit.
- I cannot explain why the model is a little low at 1e-6 in most rungs.
- I did not find out why the heavy-tail layer overshoots in the real data. Candidates are skewed
  genes on the linear scale (R0, R2), outlier samples, and the small YRI sample. I did not test
  them.
