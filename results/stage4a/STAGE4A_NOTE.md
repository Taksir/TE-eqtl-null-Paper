# Stage 4a note: TE sequence in gene exons, and the hits that remain

Every number below comes from a file in `results/stage4a/`.

## A. Exonic TE content (`gene_te_content.tsv`, `gene_te_content_summary.txt`)

Method: GENCODE v12 exons merged per gene, intersected with the hg19 RepeatMasker table (`rmsk.txt.gz`).
Families: Alu (repFamily Alu), L1 (repFamily L1), SVA (repName starts with SVA). "Young" means AluY*,
L1HS and L1PA2 to L1PA4, SVA_D/E/F. Script: `scripts/40_gene_te_content.py`; check: `40b`, `41`.

Of the 23,633 scan genes, 9,092 have exonic Alu bases, 4,859 have exonic L1 bases and 57 have exonic SVA
bases. For young subfamilies the counts are 1,636, 144 and 44.

## B. Enrichment (`enrichment.tsv`)

Hypothesis, fixed before the test: targets of family-F loci are enriched for genes with exonic
family-F sequence. Test: Fisher exact test at the gene level, for each arm, rung (R0 to R6a) and family,
against all tested genes. Script: `scripts/42_enrichment.py`.

Result for the EUR arm: no family at any rung has a one-sided p-value below 0.05. Example: at R0,
50 of 140 target genes of Alu loci carry exonic Alu sequence (35.7%), against 38.5% of all genes. The
other arms are in the table. Hit counts are small from R3 on, so the test has little power there.
Matched-SNP hit pairs were not saved in stage 2, so there is no matched comparison.

## C. Residual hits (`residual_hits.tsv`, `residual_hits_summary.txt`)

Across arms and rungs R3 to R6a there are 96 distinct pairs, 84 loci and 91 genes. In the EUR arm at R5,
16 pairs remain: 8 are on the same chromosome as the gene (3 within 5 Mb), 9 fail the mappability
filter, 14 fail the cross-mappability filter, and 14 are removed at R6b. 13 of the 16 are also hits in
another arm. Script: `scripts/43_residual_hits.py`.

## D. Rung R6c (`r6c_observed.tsv`, `r6c_controls.tsv`, `r6c_check.txt`)

R6c is R6b plus removal of pairs in which the gene has exonic bases of the locus's own family.
Scripts: `scripts/44_r6c.py`, `45_run_r6c_all.sh`, `46_r6c_summary.py`. Permutations and matched SNP sets use
the stage 2 seeds.

| Arm | Rung | Tests | BH hits | Bonferroni hits | Permutation mean (BH) | Matched-SNP mean (BH) |
|---|---|---|---|---|---|---|
| EUR | R6b | 51,660,999 | 0 | 0 | 0.09 | 6.95 |
| EUR | R6c | 40,012,097 | 0 | 0 | 0.11 | 6.58 |
| ALL | R6b | 52,904,529 | 0 | 0 | 0.15 | 2.95 |
| ALL | R6c | 40,978,098 | 2 | 1 | 0.15 | 2.95 |
| YRI | R6b | 63,510,345 | 0 | 0 | 0.11 | 0.22 |
| YRI | R6c | 49,156,521 | 0 | 0 | 0.04 | 0.22 |

The two ALL R6c hits appear because the BH family is smaller than at R6b; the pairs are in
`r6c_observed_ALL_*`.

Check: the R6b re-run gives the same test counts and hit counts as stage 2 in all arms. `r6c_check.txt`
prints "DIFFERENT" for ALL and YRI only because `scan_summary.tsv` stores lambda_GC rounded to 5 or 6
digits (1.00017 against 1.0001658; 1.0038 against 1.0037962).

## Deviations and limits

- The run stopped before it wrote this note. `46_r6c_summary.py` was run afterwards, and the note was
  written from the result files.
- Exonic content comes from annotation overlap, not from k-mer counting of sequence.
- GENCODE v12 gene models are compared with a RepeatMasker table of unknown release date for hg19.

## Run order

```
python3 -I scripts/40_gene_te_content.py ...   # see the usage line in each script
python3 -I scripts/41_te_content_summary.py ...
python3 -I scripts/42_enrichment.py ...
python3 -I scripts/43_residual_hits.py ...
bash scripts/45_run_r6c_all.sh
python3 -I scripts/46_r6c_summary.py $PWD
```
