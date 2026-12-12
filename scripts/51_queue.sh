#!/bin/bash
# Stage 2b queue worker: claims units (mkdir is atomic) from data/work/stage2b_out/units.txt and runs scripts/50_run.py. Any number of workers; resumable.
# Usage: 51_queue.sh WORKER_NAME
# TEQ_TIEFIX=1: units from data/work/stage2c_out/units.txt (matched runs on the tie-fixed SNP sets in results/stage2c), logs in data/work/logs2c.
R=${TEQ_ROOT:-$(cd "$(dirname "$0")/.." && pwd)}; cd $R
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if [ "$TEQ_TIEFIX" = 1 ]; then U=data/work/stage2c_out; L=data/work/logs2c; MH=results/stage2c; else U=data/work/stage2b_out; L=data/work/logs2b; MH=results/stage2b; fi
mkdir -p $U/claims $L
while read arm kind var lo hi; do
  u="${arm}_${kind}_${var}_${lo}_${hi}"
  [ -f $U/claims/$u.done ] && continue
  mkdir $U/claims/$u 2>/dev/null || continue
  if [ "$var" = hq ] && { [ ! -f results/stage2b/locus_quality.tsv ] || [ ! -f $MH/matched_hq_$arm.npz ]; }; then rmdir $U/claims/$u; continue; fi
  if python3 -I scripts/50_run.py $arm $kind $var $lo $hi >> $L/$1.log 2>&1; then touch $U/claims/$u.done; else touch $U/claims/$u.FAILED; fi
done < $U/units.txt
echo "worker $1 finished pass" >> $L/$1.log
