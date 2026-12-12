# How adjustment and mappability filters change trans TE-eQTL discoveries in Geuvadis

Code and result tables for the paper:

> Md Taksir Hasan Majumder. *How adjustment and mappability filters change trans TE-eQTL discoveries in Geuvadis.* Manuscript, 2026.

## What the paper asks

Genome-wide scans have tested transposable element (TE) polymorphisms against the expression of every gene and reported many trans associations. This study asks how much of such a count follows from adjustment and filtering choices.

The study scans Geuvadis lymphoblastoid cell lines against 1000 Genomes TE genotypes in European, pooled and Yoruba samples. It adds one correction at a time: log scale, ancestry principal components, expression principal components, a rank transform, a mappability filter and a cross-mappability filter. Within-population genotype permutations and frequency-matched SNPs are the controls. An exploratory analytical model predicts the permutation mean count.

The manuscript and the derivation notes of the null model are not part of this repository.

## Data

All input data are public. The repository does not store raw data. The download scripts fetch each file, and `data/manifest.tsv` lists its URL, size and SHA-256 checksum.

| Source | Content |
|---|---|
| Geuvadis E-GEUV-1 (EBI ArrayExpress) | Gene expression (RPKM, counts, PEER-normalised matrix) and the sample table |
| 1000 Genomes phase 3, release 20130502 | Alu, L1 and SVA genotypes (integrated SV map) and SNP genotypes |
| Saha and Battle, figshare 10.6084/m9.figshare.7315049.v5 | Gene mappability and gene-pair cross-mappability (hg19) |
| UCSC Genome Browser | RepeatMasker table for hg19 |
| GENCODE release 12 | Gene models |

## Repository layout

| Path | Content |
|---|---|
| `scripts/` | Numbered pipeline steps: downloads, QC, scans, null model and figures |
| `src/` | Shared Python code: scan engine (`src/stage2/`) and the two null-model versions |
| `results/` | Result tables, figures and one note per stage with the exact commands, inputs and outputs |
| `results/stage2c/` | Matched SNP sets with random tie-breaking, and the summaries of their scans |
| `results/stage4/` | Checks computed from the saved results by `scripts/checks/` |
| `docs/stage2_design.md` | Design of the scans, written before they ran |
| `data/manifest.tsv` | Source files with URL, size and checksum |
| `env/` | `setup.sh` and `requirements.txt` (exact Python package versions) for the software |

The scripts write downloads to `data/raw/` and intermediate files to `data/work/`. Git ignores both folders.

## Requirements

- Linux with bash. On Windows, use WSL2 (Ubuntu).
- Python 3 with the package versions in `env/requirements.txt`.
- `bcftools`, `tabix` and `plink2`.
- About 4 cores and 16 GB RAM. The downloads in `data/manifest.tsv` total about 16 GB, and the SNP files are 15.5 GB of that. Stage 1 deletes each SNP file after import.

## How to reproduce

Every number in the paper comes from a file in `results/`. Each stage note in `results/` gives the exact commands, inputs, outputs and run times. Long queue scripts skip finished outputs, so you can restart them.

1. Get the code and install the software:

   ```bash
   git clone https://github.com/Taksir/TE-eqtl-null-paper.git
   cd TE-eqtl-null-paper
   bash env/setup.sh
   export TEQ_ROOT=$PWD
   ```

   The scripts find the repository root from their own location. Set `TEQ_ROOT` if you move them. Run Python as `python3 -I`.

2. Run the stages in this order:

   | Order | Scripts | What they do | Commands and details |
   |---|---|---|---|
   | 1 | `01`-`14` | Downloads, sample table, SNP import, TE dosage, expression matrices, cross-mappability, SNP pool and genotype PCs | `results/stage1/QC.md` |
   | 2 | `20`-`26` | Scan inputs, scan engine test, matched SNP sets (`22`), observed, permutation and matched scans (`23b_queue.sh`), summaries and figures | `results/stage2/STAGE2_NOTE.md` |
   | 3 | `30`-`37` | First null-model version: synthetic check, predictions (`32`), comparison (`31`) and diagnostics | `results/stage3/STAGE3_NOTE.md`, `results/stage3/BLIND.md` |
   | 4 | `40`-`46` | Exonic TE content, enrichment, residual hits and the family filter (`45_run_r6c_all.sh`) | `results/stage4a/STAGE4A_NOTE.md` |
   | 5 | `50`-`58` | Variant runs, locus quality, high-quality subset and the K fix (`51_queue.sh`). With `TEQ_TIEFIX=1`, scripts `22`, `52`, `53` and `51_queue.sh` rebuild the matched SNP sets with random tie-breaking and rerun their scans, and `57` summarises them | `results/stage2b/STAGE2B_NOTE.md`, `results/stage2c/STAGE2C_NOTE.md` |
   | 6 | `60`-`69b` | Revised null model: saddlepoint check, mean and distribution, development and held-out runs (`66_run_queue.sh`) and the comparison with the permutations (`69_freeze_and_compare.sh`, kept as the workflow that ran) | `results/stage3b/STAGE3B_NOTE.md`, `results/stage3b/FROZEN.md` |
   | 7 | `scripts/checks/` | Checks from saved results: count tables, error rates, the Gaussian check of the approximation, the predictor at K = 13, matching by chromosome and run times | `results/stage4/STAGE4_NOTE.md` |
   | 8 | `70` | Figures of the paper from the result tables, written to `paper/figures/` (`71` and `73` need the manuscript source, which is not here) | Script headers |

You can skip both steps to remake only the figures from the committed result tables: run `python3 -I scripts/70_paper_figures.py`.

Run times: the SNP import takes about 11 minutes with 3 parallel jobs. The permutation and matched scans take about 1.3 hours. The matched scans with random tie-breaking (`results/stage2c`) take about 1 hour with 4 parallel jobs. The held-out runs of the revised model take several hours on one thread per queue. Download time depends on your network.

## Prediction commits

Table S1 of the paper's supplement cites two commits of the development repository. Commit `1f4a622` holds the predictions of the first model version for all samples and steps, made before the comparison. Commit `dadd9ac` holds the code and predictions of the revised version for the pooled and Yoruba samples, made before their comparison. These commits are not in the history of this repository. Their files are here unchanged: `results/stage3/blind_run/` and `results/stage3b/predictions_v2.tsv`. The commits record when the files were made. They are not a registered protocol.

## Citation

Please cite the paper. `CITATION.cff` has the metadata, and GitHub shows it under "Cite this repository".

## License

The code and result tables are under the MIT License (`LICENSE`).
