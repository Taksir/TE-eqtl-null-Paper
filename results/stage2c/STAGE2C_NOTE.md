# Stage 2c: matched SNP sets with random tie-breaking

## Why

The first matched sets (`results/stage2`, `results/stage2b`) gave each TE locus the first tied SNP in genomic order when several SNPs had the same smallest allele-frequency difference. Ties are common in a sample with one population, because SNPs with the same minor allele count have the same frequency. So 90.3% of the Yoruba matched SNPs were on chromosome 1. The European and pooled sets were affected much less (`results/stage4/matching_summary.tsv`).

## What changed

Among the candidates within 1e-6 of the smallest difference, the scripts now pick one uniformly at random with a generator seeded per set (`np.random.default_rng([20261211, set])`). Everything else is as before: the same pool, the same frequency window and the same number of sets. All matched results in the paper come from these sets.

## Commands

Run from the repository root.

```bash
export TEQ_TIEFIX=1
python3 -I scripts/22_matched_sets.py          # all three samples: main sets, results/stage2c/matched_<arm>.npz
python3 -I scripts/52_quality.py               # locus quality of TE loci and matched sets 0-9
python3 -I scripts/53_matched_hq.py            # quality-matched sets, results/stage2c/matched_hq_<arm>.npz
# 20 units in data/work/stage2c_out/units.txt (arm, kind, variant, first and last replicate);
# run 4 workers in parallel:
for w in w1 w2 w3 w4; do bash scripts/51_queue.sh $w & done; wait
python3 -I scripts/57_summarise_tiefix.py
TEQ_TIEFIX=1 python3 -I -B scripts/checks/check_matching.py
```

The units are the main, no-regression and high-quality variants for each sample, and the K = 13 variant for the Yoruba sample, each as replicates 0-49 and 50-99.

## Outputs

| File | Content |
|---|---|
| `matched_<arm>.npz`, `matched_hq_<arm>.npz` | Matched SNP sets |
| `matched_match_quality.tsv`, `matched_hq_quality.tsv` | Frequency distance of each set |
| `locus_quality.tsv`, `locus_quality_summary.tsv` | Genotype quality of TE loci and matched SNPs of sets 0-9 |
| `per_scan_stage2c.tsv.gz` | One row per matched scan (7,300 scans) |
| `ladder_matched.tsv` | Per sample, variant, step, hit class and threshold: TE count, permutation mean, matched summary of these sets and the matched mean of the first sets |
| `seconds.tsv` | CPU seconds of the scans per sample and variant |

`scripts/70_paper_figures.py` and `scripts/71_paper_numbers.py` take every matched value from `ladder_matched.tsv` when it exists. The observed and permutation columns are unchanged.

## Run time

Drawing the sets took about 10 minutes. The 7,300 scans took about 1 hour of wall time with 4 workers on 4 cores, or 3.5 hours of scan CPU time (`seconds.tsv`).

## Effect

European and pooled matched means changed by a few percent at most. The Yoruba matched means changed most after ancestry and expression-PC adjustment, for example at the expression-PC step with BH from 22.2 to 11.4 (`ladder_matched.tsv`, column `matched_mean_first` against `matched_mean`).
