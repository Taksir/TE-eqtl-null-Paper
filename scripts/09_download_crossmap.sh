#!/usr/bin/env bash
# Stage 1 step 9: Saha & Battle cross-mappability, hg19 / GENCODE v19 (figshare article 7315049, collection 4297352).
source "$(dirname "$0")/lib.sh"
N=https://ndownloader.figshare.com/files; D=$ROOT/data/raw/crossmap
fetch $N/14666324 $D/readme.txt "figshare 7315049 readme"
fetch $N/14657330 $D/md5sum.txt "figshare 7315049 checksums"
fetch $N/14657282 $D/hg19_gencode19_75merExon_36merUTR_2mismatch_gene_mappability.txt.gz "gene mappability (75-mer exon, 36-mer UTR, 2 mismatch)"
fetch $N/14657279 $D/hg19_gencode19_75merExon_36merUTR_2mismatch_cross_mappability.txt.gz "gene-pair cross-mappability (same settings)"
