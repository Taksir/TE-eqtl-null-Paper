#!/usr/bin/env bash
# Stage 1 step 7: GENCODE v12 GTF (GRCh37; gene types), MD5SUMS.
source "$(dirname "$0")/lib.sh"
G=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_12
fetch $G/gencode.v12.annotation.gtf.gz $ROOT/data/raw/gencode/gencode.v12.annotation.gtf.gz "gene coordinates and types"
fetch $G/MD5SUMS $ROOT/data/raw/gencode/MD5SUMS "checksums from host"
