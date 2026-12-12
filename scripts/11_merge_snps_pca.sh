#!/usr/bin/env bash
# Stage 1 step 11: merge per-chromosome outputs of step 4; ancestry PCs (3 sample sets); pool allele frequencies.
# Requires data/work/snp/chr{1..22}.done. Skips outputs that exist.
set -euo pipefail
source "$(dirname "$0")/lib.sh"
W=$ROOT/data/work/snp; RES=$ROOT/results/stage1; K=$ROOT/data/work
for c in $(seq 1 22); do [ -f $W/chr$c.done ] || { echo "chr$c not done"; exit 1; }; done
T0=$(date +%s)
# --- pruned common set
if [ ! -f $W/common_pruned.pgen ]; then
  rm -f $W/merge_list_pruned.txt
  for c in $(seq 1 22); do
    plink2 --pfile $W/chr$c.all --extract $W/chr$c.prune.prune.in --make-pgen --memory 3000 --out $W/chr$c.pruned > /dev/null
    echo $W/chr$c.pruned >> $W/merge_list_pruned.txt
  done
  plink2 --pmerge-list $W/merge_list_pruned.txt --make-pgen --memory 3000 --out $W/common_pruned > $W/common_pruned.log
fi
# --- sample subsets
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="sample")s=i; if($i=="pop")p=i}; next} {print $s}' $RES/samples.tsv > /dev/null
python3 -I - <<PY
import pandas as pd
s = pd.read_csv("$RES/samples.tsv", sep="\t")
s[["sample"]].rename(columns={"sample":"#IID"}).to_csv("$K/keep_ALL.txt", sep="\t", index=False)
s[s.superpop=="EUR"][["sample"]].rename(columns={"sample":"#IID"}).to_csv("$K/keep_EUR.txt", sep="\t", index=False)
for p in ["CEU","FIN","GBR","TSI","YRI"]:
    s[s["pop"]==p][["sample"]].rename(columns={"sample":"#IID"}).to_csv(f"$K/keep_{p}.txt", sep="\t", index=False)
PY
# --- PCs: within each sample set, SNPs with MAF>=5% in that set (from the pruned all-overlap list)
for S in ALL EUR YRI; do
  [ -f $RES/pcs_$S.eigenvec ] || plink2 --pfile $W/common_pruned --keep $K/keep_$S.txt --maf 0.05 --pca 20 --memory 3000 --out $RES/pcs_$S > /dev/null
done
# --- pool merge + allele frequencies
if [ ! -f $W/pool.pgen ]; then
  rm -f $W/merge_list_pool.txt; for c in $(seq 1 22); do echo $W/chr$c.pool >> $W/merge_list_pool.txt; done
  plink2 --pmerge-list $W/merge_list_pool.txt --make-pgen --memory 3000 --out $W/pool > $W/pool_merge.log
fi
for S in ALL EUR CEU FIN GBR TSI YRI; do
  [ -f $W/pool_freq_$S.afreq ] || plink2 --pfile $W/pool --keep $K/keep_$S.txt --freq --memory 3000 --out $W/pool_freq_$S > /dev/null
done
echo "merge/pca/freq seconds: $(( $(date +%s) - T0 ))" > $W/merge_pca.time
