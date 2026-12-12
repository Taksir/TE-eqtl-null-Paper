# Stage 1 QC note: data assembly (no association scan was run)

All counts below come from files in `results/stage1/` (named in brackets) or from logs in `data/work/snp/`.
Run order: `scripts/01` to `scripts/14` (see "Reproduce" at the end). Date of run: 2026-12-10.

## 1. Expression files (E-GEUV-1)

What each file is, from `analysis_results/README` and `GeuvadisRNASeqAnalysisFiles_README.txt` (both in `data/raw/geuvadis/`):

- `GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz`: 462 unique individuals, 23,722 genes. README normalisation: "Library depth & expressed & PEER": library-depth scaling to the median of the set (45M reads), removal of units with 0 counts in more than 50% of samples, then PEER removal of technical variation (file suffix `resk10`; I read this as 10 PEER factors removed; the README does not say so in words). The README notes that this can give negative values. Values are on an RPKM-like linear scale, not log and not rank-normalised (the standard-normal version `...norm.txt.gz` was withdrawn 5 Nov 2013). In the 445 samples: min -3465.2, max 75846.5, 373,524 of 10,556,290 entries negative [expression_qc.txt]. Per-gene transformation (log, rank-inverse-normal) is left to stage 2.
- `GD660.GeneQuantRPKM.txt.gz`, `GD660.GeneQuantCount.txt.gz`: all 53,934 GENCODE v12 genes, 660 QC-passed runs of 462 individuals, no normalisation beyond RPKM (the count file is raw counts per README "None").
- `GD462.RepeatQuantCount.45N.50FRF.samplename.resk0.txt.gz`: downloaded only (466 columns, 47,409 rows); not parsed in stage 1.
- Matrix files carry TargetID (versioned GENCODE v12 gene id), Gene_Symbol (equal to the gene id in GD462), Chr, Coord (strand-aware start). GD462 `Coord` equals the GENCODE v12 TSS for 23,722 of 23,722 genes and chr agrees for all [expression_qc.txt].

Which run per individual (replicates): GD660 has 169 individuals with more than one run (up to 8). The sdrf (`E-GEUV-1.sdrf.txt`) lists exactly one run per individual (462 unique assay names, 462 unique ENA runs). The Geuvadis files do not document the pick. Rule used: the sdrf run. Check: for all 169 replicated individuals the sdrf run is the run whose RPKM column has the highest Spearman correlation with the individual's GD462 column (169 of 169; lowest rho of the sdrf run 0.9453) [run_choice_check.tsv]. So the sdrf run is very likely the run behind GD462, but this is an inference, not documentation.

Expression filter: the README rule (0 counts in more than 50% of samples removed) applied to the 462 sdrf runs of GD660 counts keeps 23,754 genes. All 23,722 published GD462 genes pass; 32 genes pass the rule but are not in GD462 (reason unknown, possibly a different count or RPKM criterion). Applied to the 445 overlap runs, 23,735 genes pass, of which 23,711 are published GD462 genes [expression_qc.txt]. Per-gene flags are in `gene_annotation.tsv` (`in_GD462_peer`, `pass_geuvadis_filter_462`, `pass_geuvadis_filter_445`).

Gene counts [gene_annotation.tsv, expression_qc.txt]:
- GENCODE v12 genes (GRCh37; GTF `gencode.v12.annotation.gtf.gz`, md5 matches host MD5SUMS): 53,934. Gene type, top rows: protein_coding 20,110; pseudogene 12,648; lincRNA 5,749; antisense 3,981; snRNA 1,944; miRNA 1,756; snoRNA 1,521; processed_transcript 1,288; misc_RNA 1,187 (full list in expression_qc.txt).
- Published GD462 genes: 23,722. protein_coding 15,280; pseudogene 4,853; antisense 1,450; lincRNA 1,153; processed_transcript 476; IG_V_gene 114; sense_intronic 91; sense_overlapping 82; others fewer than 40 each. By chromosome: autosomes 1 to 22, X 912, Y 73, M 16.
- TSS = start for + strand, end for - strand.

Per-sample depth: no mapped read count column exists in E-GEUV-1. `samples.tsv` has `gene_count_total` = sum of GD660 raw gene counts for the sample's run (min 17,951,114; median 54,651,700; max 151,223,536 over the 445). This is gene-assigned count, not total mapped reads.

## 2. Samples

Sdrf: 462 individuals; 462 in the GD462 matrix. With a phase 3 genotype (1000G panel, 2,504 unrelated): **445**. The 17 without a phase 3 genotype: HG00104, HG00124, HG00134, HG00135, HG00152, HG00156, HG00247, HG00249, HG00312, HG00359, HG00377, NA07346, NA11993, NA18487, NA19150, NA20537, NA20816 [sample_overlap_summary.txt].

| Population | Female | Male | Total |
|---|---|---|---|
| CEU | 44 | 45 | 89 |
| FIN | 56 | 36 | 92 |
| GBR | 43 | 43 | 86 |
| TSI | 44 | 47 | 91 |
| YRI | 49 | 38 | 87 |
| All | 236 | 209 | 445 |

EUR (CEU+FIN+GBR+TSI) = 358; YRI = 87. Sex in the sdrf and in the 1000G panel agree for all 445.

Batch and technical variables in the sdrf (`samples.tsv`): laboratory (7 centres, coded 1 to 7; counts in the 445: 1=107, 2=92, 3=61, 4=63, 5=42, 6=40, 7=40); sequence length 75 for all 445; layout PAIRED for all; ENA run accession (nominal insert length is in the sdrf but not copied to samples.tsv). Lab is not associated with population (chi-square p = 0.91 for pop x lab; pop x sex p = 0.38; lab x sex p = 0.062; computed ad hoc, not stored as a file). **Age is not available**: the sdrf has only `developmental stage` = adult (no age column). Sex is available.

Relatedness: `20140625_related_individuals.txt` is reachable (31 rows). None of the 445 samples is on it, and no pair has both members in the overlap [sample_overlap_summary.txt]. This is expected: the panel is the unrelated set. Nothing was dropped.

## 3. MEI genotypes (phase 3 SV VCF, GRCh37)

File: `ALL.wgs.integrated_sv_map_v2.20130502.svs.genotypes.vcf.gz` (18,220,381 bytes), 68,818 records [mei_summary.txt].
Kept by INFO `SVTYPE`:
- `ALU` (ALT `<INS:ME:ALU>`): 12,748; `LINE1` (`<INS:ME:LINE1>`): 3,048; `SVA` (`<INS:ME:SVA>`): 835. These are non-reference insertions.
- `DEL_ALU` 1,238, `DEL_LINE1` 56, `DEL_SVA` 9: deletions of reference TE copies; ALT is a one-base allele and the INFO has MEINFO naming the element. These are typed `SVTYPE=DEL_*`, not `DEL`. In the table `kind=DEL`, and the dosage counts the deleted (element-absent) allele. Total kept 17,934. Plain `DEL`, `DUP`, `CNV`, `INV`, `INS:MT` records were not kept.
- Dosage = number of ALT alleles (0, 1, 2) from phased GT; no missing calls at all in the 445 (call rate 1.0 for all kept loci). No multiallelic genotype codes in kept records.
- Polymorphic in the 445 (0 < AF < 1): 11,590 (ALU INS 8,450; ALU DEL 1,165; L1 INS 1,375; L1 DEL 55; SVA INS 537; SVA DEL 8).
- 494 kept loci are on chrX (dosage taken as diploid count for males as given in the VCF). No chrY loci.

Loci by family and MAF (`maf_ALL`, `maf_EUR` in `mei_loci.tsv`; INS + DEL):

| Threshold and sample set | ALU | L1 | SVA | All | of which INS only |
|---|---|---|---|---|---|
| MAF >= 1%, pooled 445 | 5,305 | 604 | 275 | 6,184 | 5,042 |
| MAF >= 5%, pooled 445 | 3,197 | 341 | 135 | 3,673 | 2,658 |
| MAF >= 1%, EUR only (358) | 4,196 | 477 | 234 | 4,907 | 3,857 |
| MAF >= 5%, EUR only (358) | 3,125 | 325 | 137 | 3,587 | 2,619 |

Comparison with Wang et al. 2017 (NAR): the study plan states 2,617 polyTE loci above 5% in the same samples. I did not verify that number (PubMed searches by topic returned nothing; the full text was not read). My count above 5% is 3,673 with deletions of reference elements and 2,658 for non-reference insertions only. The two sets of loci were not compared and the definitions of "polyTE" and "MAF" may differ, so no agreement is claimed.

Hardy-Weinberg (exact test, per population, `hwe_p_*` in mei_loci.tsv), loci with population MAF >= 5%: p < 1e-3 in 591 of 3,651 (CEU), 367 of 3,354 (FIN), 451 of 3,503 (GBR), 645 of 3,602 (TSI), 396 of 4,412 (YRI). That is 9% to 18% of loci, far above expectation. Cause is heterozygote excess in the imputed/phased calls (a chi-square check on 3,000 CEU loci gave 479 below 1e-3, same picture; deletions: 24% fail, insertions 13% in CEU). I did not filter on HWE. Stage 2 should decide.

## 4. SNPs (phase 3 shapeit2 mvncall v5a, autosomes 1 to 22)

Source VCFs: 22 files from `1000genomes.s3.amazonaws.com/release/20130502/`, 15,486,733,888 bytes in total (the study plan says 17.4 GB; the manifest figure is the sum of the 22 autosome files, I did not download chrX/Y/MT). All were downloaded in full to disk, sha256 recorded, VCF deleted after use. Runtime summed over chromosomes (3 in parallel, 1 thread each): download 596 s, import 1,446 s, thin+prune 15 s (CPU-seconds-like totals, per chromosome in `data/work/snp/chr*.time`, wall time of the whole run, chr1 to chr21 plus chr22 done earlier as a test, about 11 minutes: 02:52 to 03:02:43 by file timestamps).

Commands (per chromosome, in `scripts/04_snp_chr.sh`):
- Import: `plink2 --vcf F --keep overlap_keep.txt --snps-only just-acgt --max-alleles 2 --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 20 truncate --rm-dup exclude-all --mac 5 --make-pgen`. Checked on chr22: `--mac 5` acts on the minor allele (min minor-allele count 5, none below).
- Pool: `plink2 --pfile chrN.all --thin 0.15 --seed 20261210 --make-pgen`.
- Pruning: `plink2 --pfile chrN.all --maf 0.05 --exclude bed0 exclude_regions.txt --indep-pairwise 200kb 1 0.1`. Excluded regions (hg19): chr5:44.0-51.5 Mb, chr6:25-34 Mb (MHC), chr8:8-12 Mb (inversion), chr11:45-57 Mb, chr17:40-45 Mb (inversion). Choice: the Price et al. 2008 long-range LD list plus the two inversions the study plan named; the exact boundaries are my own approximations and `bed0` interprets them as 0-based half-open.

Counts [snp_summary.txt]:
- Biallelic ACGT SNPs with minor allele count >= 5 in the 445: 14,540,059 (per chromosome listed in the file). Duplicate-ID removal dropped 2 variants on each of chr8, 12, 14, 17 (log).
- LD-pruned common set: **114,160** SNPs after pruning (MAF >= 5% in the 445 before pruning; the pre-pruning common SNP count is in each `chrN.prune.log`, not summed). In the EUR-only and YRI-only PCA, SNPs with MAF < 5% in that subset were dropped: 108,304 (EUR) and 92,619 (YRI) remain.
- Negative-control pool: **2,180,527** SNPs (above the 1 to 2 million target; the thin probability 0.15 was set before I knew the total). MAF bins in the 445: <1% 430,119; 1-5% 768,917; 5-10% 220,227; 10-30% 446,249; 30-50% 315,015. MAF >= 5%: 981,491; MAF >= 1%: 1,750,408. Autosomes only.

Ancestry PCs (top 20; plink2 `--pca 20`, files `pcs_{ALL,EUR,YRI}.eigenvec/.eigenval`; `pc_variance_explained.tsv`, `pc_summary.txt`). Variance fraction = eigenvalue of the full standardised genotype matrix (numpy SVD check, which agrees with plink2 eigenvalues up to a constant factor equal to the SNP count):

| Set | N samples | SNPs | PC1 | PC2 | PC3 | PC1-5 | PC1-10 | PC1-20 |
|---|---|---|---|---|---|---|---|---|
| ALL | 445 | 114,160 | 0.0588 | 0.0073 | 0.0045 | 0.0777 | 0.0907 | 0.1151 |
| EUR | 358 | 108,304 | 0.0094 | 0.0053 | 0.0048 | 0.0271 | 0.0435 | 0.0748 |
| YRI | 87 | 92,619 | 0.0157 | 0.0139 | 0.0124 | 0.0666 | 0.1277 | 0.2482 |

ALL: PC1 separates YRI (mean 0.096) from EUR (about -0.02 to -0.024); PC2 separates FIN (0.079) from TSI (-0.059). EUR: PC1 separates FIN (0.080) from TSI (-0.060), CEU and GBR between. YRI: PC1 to PC10 are near-flat (0.0122 to 0.0157 each), so there is no visible within-YRI structure in the PCs.

## 5. Cross-mappability (Saha and Battle 2018)

Source: figshare article 7315049, "Mappability resources for hg19 using Gencode v19 annotation", DOI 10.6084/m9.figshare.7315049.v5 (published 2019-03-21; no licence stated in the API). It sits in collection 4297352 "Pre-computed cross-mappability resources for human genomes (hg19 and GRCh38)", DOI 10.6084/m9.figshare.c.4297352.v4 (the GitHub README of battle-lab/crossmap links `c.4297352.v2`; I used the API answer, which is v4). Files used (md5 verified against the host `md5sum.txt`): `hg19_gencode19_75merExon_36merUTR_2mismatch_gene_mappability.txt.gz` and `..._cross_mappability.txt.gz` (75-mers from exons, 36-mers from UTRs, 2 mismatches; the paper default per the resource readme). Other variants (50-mer, 3-mismatch, symmetric mean) exist in the same record and were not downloaded. The paper is F1000Research 7:1860 (readme cites DOI 10.12688/f1000research.17145.1; the study plan cites v2); I did not check the paper itself.

IDs are versioned GENCODE v19 ids; I matched Geuvadis (GENCODE v12) ids after stripping versions [crossmap_coverage.txt]:
- Gene mappability file: 57,820 genes (1,334 with NA).
- Of 23,722 published Geuvadis genes: 23,263 present (98.1%); 23,260 with non-NA mappability. Of those, 17,245 have mappability < 1 and 5,596 below 0.9. 15,126 have at least one non-zero cross-mappability partner as source, 15,838 as target.
- Of all 53,934 v12 genes: 51,079 present.
- Genes missing among the 459 absent GD462 genes (by type): processed_transcript 94, pseudogene 79, antisense 77, protein_coding 70, lincRNA 51, others fewer.
- Caveat: version-stripped id match between GENCODE v12 and v19; gene structure may differ between releases. Cross-mappability pairs file has 31,167,448 lines.

## 6. Other downloads

`rmsk.txt.gz` (UCSC hg19 RepeatMasker, 148,359,433 bytes) is on disk in `data/raw/ucsc/` and in the manifest, for stage 4a. GENCODE v12 GTF and md5 are in `data/raw/gencode/`. `data/manifest.tsv` has one row per downloaded file (40 files; all with sha256, none "streamed").

## 7. Files stage 2 reads

All sample orders equal the row order of `results/stage1/samples.tsv` (445 rows) unless stated.

| Path | Shape | Format | Labels |
|---|---|---|---|
| `data/work/expr_peer.npy` | 23,722 x 445 float32 | Geuvadis PEER-normalised RPKM-scale | rows: `expr_peer_genes.tsv` (gene_id); cols: `expr_samples.tsv` |
| `data/work/expr_rpkm.npy` | 53,934 x 445 float32 | raw GD660 RPKM, sdrf run | rows: `expr_all_genes.tsv` |
| `data/work/expr_count.npy` | 53,934 x 445 float32 | raw GD660 counts, sdrf run | rows: `expr_all_genes.tsv` |
| `data/work/mei_dosage.npy` | 17,934 x 445 int8 (-1 missing; none present) | ALT dosage | rows: `mei_loci_ids.tsv`; cols: `mei_samples.tsv`; attributes in `results/stage1/mei_loci.tsv` |
| `data/work/pool_dosage.npy` | 2,180,527 x 445 int8 | ALT dosage of pool SNPs | rows: `pool_ids.tsv` (also `pool_freq.tsv.gz`, same order); cols: samples.tsv order |
| `data/work/pool_freq.tsv.gz` | 2,180,527 rows | ALT freq in ALL, EUR, CEU, FIN, GBR, TSI, YRI + n alleles | chr, id, REF, ALT, pos |
| `data/work/snp/pool.{pgen,pvar,psam}` | 2,180,527 x 445 | plink2 pgen | same as above |
| `data/work/snp/common_pruned.{pgen,pvar,psam}` | 114,160 x 445 | plink2 pgen | pruned common SNPs |
| `data/work/snp/chr{1..22}.all.{pgen,pvar,psam}` | 14,540,059 SNPs in total | plink2 pgen, MAC >= 5 | full overlap-sample SNP sets (5.1 GB in `data/work/snp/`) |
| `data/work/keep_{ALL,EUR,CEU,FIN,GBR,TSI,YRI}.txt` | | plink2 `--keep` files | |
| `results/stage1/samples.tsv` | 445 x 14 | sample, assay_name, run_accession, lab, read_length, layout, sex_geuvadis, ancestry_category, in_GD462_matrix, pop, superpop, sex, has_phase3_genotype, gene_count_total | |
| `results/stage1/mei_loci.tsv` | 17,934 rows | family, kind, subfamily, length, AF per pop, EUR and ALL, call rate, HWE p, MAF, `polymorphic` flag | |
| `results/stage1/gene_annotation.tsv` | 53,934 rows | gene_id, symbol, chr, start, end, strand, tss, gene_type, flags, `peer_row`, `all_row`, crossmap columns | `peer_row` = row in expr_peer.npy (-1 if absent) |
| `results/stage1/pcs_{ALL,EUR,YRI}.eigenvec` | 445 / 358 / 87 x 20 | plink2 text; header `#IID PC1..PC20` | |
| `results/stage1/pcs_*.eigenval`, `pc_variance_explained.tsv` | | | |

`pool_dosage.npy` is the numpy view of `pool.pgen`; both are kept. Python can also read pgen with `pip install Pgenlib` (added to `env/requirements.txt`).

## 8. Surprises and deviations from the study plan

1. Sample overlap is 445, as expected; 17 Geuvadis individuals have no phase 3 genotype (listed above).
2. The published PEER matrix is not on a log or normal scale: raw RPKM scale with PEER residual structure and some negative values (min -3465). Stage 2 must choose a transform.
3. The Geuvadis README does not state the PEER factor count; `resk10` suggests 10, not confirmed.
4. GD660 has 660 runs (README: 660); the pick of the 462 is not documented in the files. I used the sdrf run and checked it by correlation (169 of 169 replicated individuals agree).
5. 32 genes pass the README 0-count rule but are absent from GD462 (23,754 vs 23,722).
6. MEI table contains deletions of reference TEs (`DEL_ALU`, `DEL_LINE1`, `DEL_SVA`, 1,303 records) as well as insertions (16,631). If the paper wants insertions only, filter on `kind == INS`.
7. HWE: 9% to 18% of common MEI loci fail at p < 1e-3 per population (heterozygote excess). Not filtered.
8. Wang et al. 2017 comparison: 3,673 (with DEL) or 2,658 (INS only) at MAF >= 5% vs 2,617 in the study plan; that figure is unverified.
9. SNP VCF total is 15.49 GB (autosomes) rather than 17.4 GB. The pool has 2.18 M SNPs, above the 1 to 2 M target.
10. Pruning excluded five long-range LD regions chosen by me; boundaries are approximate.
11. Within-YRI PCs show no structure (flat spectrum); EUR PC1 and PC2 separate FIN and TSI.
12. No age variable; no per-sample mapped read count (proxy `gene_count_total` provided).
13. Cross-mappability resource matched on version-stripped ids across GENCODE v12 vs v19; 459 of 23,722 genes absent. Collection DOI version differs between GitHub readme (v2) and API (v4).
14. First run of `01_download_expression.sh` was cut off by a tool timeout and left two truncated files and two manifest rows without checksums; I removed the rows, fixed the helper (`scripts/lib.sh`) and re-ran. Final files all passed through the fixed path, and sizes match the host listing.
15. Each SNP import loaded 2,504 samples and `--keep` retained 445 (plink2 logs, all 22 chromosomes); sample IDs in the SV VCF header and SNP VCFs were matched by name only.

## 9. Reproduce

```
bash env/setup.sh
bash scripts/01_download_expression.sh
bash scripts/02_download_1000g_small.sh
python3 -I scripts/03_samples.py $PWD/data/raw $PWD/results/stage1 $PWD/data/work
bash scripts/05_run_all_snps.sh                 # calls 04_snp_chr.sh per chromosome (about 11 min, 3 parallel)
python3 -I scripts/06_mei_genotypes.py $PWD/data/raw/1000g $PWD/results/stage1 $PWD/data/work
bash scripts/07_download_annotation.sh
python3 -I scripts/08_expression_matrices.py $PWD/data/raw $PWD/results/stage1 $PWD/data/work
bash scripts/09_download_crossmap.sh
python3 -I scripts/10_crossmap_coverage.py $PWD/data/raw/crossmap $PWD/results/stage1   # run after 08
bash scripts/11_merge_snps_pca.sh
python3 -I scripts/12_pc_variance.py $PWD/data/work $PWD/results/stage1
python3 -I scripts/13_pool_table.py $PWD/data/work $PWD/results/stage1
python3 -I scripts/14_pool_to_npy.py $PWD/data/work $PWD/results/stage1
```
Step 03 rewrites `samples.tsv` (without `gene_count_total`); step 08 adds it. Step 08 rewrites `gene_annotation.tsv`; step 10 adds the crossmap columns. Run in the order shown.
