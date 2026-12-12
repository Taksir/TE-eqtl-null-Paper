#!/usr/bin/env bash
# Stage 1 step 4 (per chromosome): download phase 3 SNP VCF, subset to the 445 overlap samples, build
#   chrN.all   : biallelic SNPs (ACGT), minor allele count >= 5 in overlap samples (pgen)
#   chrN.pool  : random thin (keep prob 0.15, seed 20261210) of chrN.all (pgen)
#   chrN.prune.in : LD-pruned common SNPs (MAF>=5% in overlap, r2<0.1, 200kb windows, step 1 variant;
#                   long-range LD regions excluded)
# Then deletes the VCF. Skips if chrN.done exists. Usage: 04_snp_chr.sh CHR
set -euo pipefail
source "$(dirname "$0")/lib.sh"
C=$1
W=$ROOT/data/work/snp; R=$ROOT/data/raw/snps; mkdir -p $W $R
[ -f $W/chr$C.done ] && { echo "chr$C done"; exit 0; }
T0=$(date +%s)
F=ALL.chr$C.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz
fetch https://1000genomes.s3.amazonaws.com/release/20130502/$F $R/$F "phase 3 SNP genotypes chr$C"
T1=$(date +%s)
plink2 --vcf $R/$F --keep $ROOT/data/work/overlap_keep.txt --snps-only just-acgt --max-alleles 2 \
  --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 20 truncate --rm-dup exclude-all \
  --mac 5 --make-pgen --memory 3500 --threads 1 --out $W/chr$C.all > $W/chr$C.import.log 2>&1
T2=$(date +%s)
rm -f $R/$F
plink2 --pfile $W/chr$C.all --thin 0.15 --seed 20261210 --make-pgen --memory 2000 --threads 1 --out $W/chr$C.pool > $W/chr$C.pool.log 2>&1
# long-range LD / inversion regions (hg19), BED-like for --exclude range: chr start end label
cat > $W/exclude_regions.txt <<'EOR'
5 44000000 51500000 LRLD5
6 25000000 34000000 MHC
8 8000000 12000000 INV8
11 45000000 57000000 LRLD11
17 40000000 45000000 INV17
EOR
plink2 --pfile $W/chr$C.all --maf 0.05 --exclude bed0 $W/exclude_regions.txt --indep-pairwise 200kb 1 0.1 \
  --memory 3000 --threads 1 --out $W/chr$C.prune > $W/chr$C.prune.log 2>&1
T3=$(date +%s)
echo "chr$C download_s=$((T1-T0)) import_s=$((T2-T1)) thin_prune_s=$((T3-T2))" > $W/chr$C.time
touch $W/chr$C.done
