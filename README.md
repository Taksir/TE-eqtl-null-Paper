# A null model for trans TE-eQTL scans

Code, result tables and manuscript for the paper:

> Md Taksir Hasan Majumder. *A null model for trans TE-eQTL scans: expected false associations from population structure, expression factors and heavy tails.* Manuscript, 2026.

## What the paper asks

Published trans TE-eQTL studies test every polymorphic transposable element (TE) against every gene with a linear model and few covariates. No earlier study measured how many trans hits this recipe gives when no trans effect exists, or predicted that number.

This study applies the recipe to Geuvadis lymphoblastoid cell lines with 1000 Genomes TE genotypes. It adds one correction at a time, in European, pooled and Yoruba samples. Within-population permutations and frequency-matched SNPs are the controls. An analytical model predicts the false-hit count. The first version of the model was fixed before the comparison ran.

The compiled paper is `paper/main.pdf`. It includes the supplement.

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
| `paper/` | Manuscript source (`main.tex`, `sections/`, `tables/`, `references.bib`), figures and the compiled `main.pdf` |
| `paper/numbers.tex`, `paper/numbers_table.tsv` | Every number in the text, written by `scripts/71_paper_numbers.py` from `results/` |
| `derivation/` | Derivations of the null model: first version, errata and revised version (LaTeX and PDF) |
| `scripts/` | Numbered pipeline steps: downloads, QC, scans, null model, figures and paper numbers |
| `src/` | Shared Python code: scan engine (`src/stage2/`) and the two null-model versions |
| `results/` | Result tables, figures and one note per stage with the exact commands, inputs and outputs |
| `docs/stage2_design.md` | Design of the scans, written before they ran |
| `data/manifest.tsv` | Source files with URL, size and checksum |
| `env/` | `setup.sh` and `requirements.txt` for the software |

The scripts write downloads to `data/raw/` and intermediate files to `data/work/`. Git ignores both folders.

## Requirements

- Linux with bash. On Windows, use WSL2 (Ubuntu).
- Python 3 with the packages in `env/requirements.txt`.
- `bcftools`, `tabix` and `plink2`.
- A LaTeX installation with `pdflatex` and `bibtex`, to rebuild the PDF.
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
   | 2 | `20`-`26` | Scan inputs, scan engine test, matched SNP sets, observed, permutation and matched scans (`23b_queue.sh`), summaries and figures | `results/stage2/STAGE2_NOTE.md` |
   | 3 | `30`-`37` | First null-model version: synthetic check, predictions (`32`), comparison (`31`) and diagnostics | `results/stage3/STAGE3_NOTE.md`, `results/stage3/BLIND.md` |
   | 4 | `40`-`46` | Exonic TE content, enrichment, residual hits and the family filter (`45_run_r6c_all.sh`) | `results/stage4a/STAGE4A_NOTE.md` |
   | 5 | `50`-`58` | Variant runs, locus quality, high-quality subset and the K fix (`51_queue.sh`) | `results/stage2b/STAGE2B_NOTE.md` |
   | 6 | `60`-`69b` | Revised null model: saddlepoint check, mean and distribution, development and held-out runs (`66_run_queue.sh`), freeze and comparison (`69_freeze_and_compare.sh`) | `results/stage3b/STAGE3B_NOTE.md`, `results/stage3b/FROZEN.md` |
   | 7 | `70`, `71`, `73` | Paper figures, numbers, tables and word count | `paper/figures/README.md` |

3. Build the paper:

   ```bash
   bash paper/build.sh
   ```

   This step runs `scripts/71_paper_numbers.py`, builds `paper/main.pdf` and runs the word count (`scripts/73_wordcount.py`). It takes about 1 minute.

You can skip steps 1 and 2 to rebuild only the figures, numbers and PDF from the committed result tables. Run `python3 -I scripts/70_paper_figures.py` and then step 3.

Run times: the SNP import takes about 11 minutes with 3 parallel jobs. The permutation and matched scans take about 1.3 hours. The held-out runs of the revised model take several hours on one thread per queue. Download time depends on your network.

## Pre-registration commits

The supplement cites two commits. Commit `1f4a622` holds the first model's predictions, made before the comparison. Commit `dadd9ac` holds the frozen revised predictions. Both commits are in the development repository, not in the history of this repository. The files from those commits are here unchanged: `results/stage3/blind_run/` and `results/stage3b/predictions_v2.tsv`.

## Citation

Please cite the paper. `CITATION.cff` has the metadata, and GitHub shows it under "Cite this repository".

## License

The code, result tables and derivations are under the MIT License (`LICENSE`). The manuscript text and figures in `paper/` are under the Creative Commons Attribution 4.0 International License (CC BY 4.0, `LICENSE-CC-BY-4.0`).
