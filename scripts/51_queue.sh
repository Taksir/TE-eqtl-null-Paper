#!/bin/bash
# Stage 2b queue worker: claims units (mkdir is atomic) from data/work/stage2b_out/units.txt and runs scripts/50_run.py. Any number of workers; resumable.
# Usage: 51_queue.sh WORKER_NAME
R=${TEQ_ROOT:-$(cd "$(dirname "$0")/.." && pwd)}; cd $R
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
U=data/work/stage2b_out; mkdir -p $U/claims data/work/logs2b
while read arm kind var lo hi; do
  u="${arm}_${kind}_${var}_${lo}_${hi}"
  [ -f $U/claims/$u.done ] && continue
  mkdir $U/claims/$u 2>/dev/null || continue
  if [ "$var" = hq ] && { [ ! -f results/stage2b/locus_quality.tsv ] || [ ! -f results/stage2b/matched_hq_$arm.npz ]; }; then rmdir $U/claims/$u; continue; fi
  if python3 -I scripts/50_run.py $arm $kind $var $lo $hi >> data/work/logs2b/$1.log 2>&1; then touch $U/claims/$u.done; else touch $U/claims/$u.FAILED; fi
done < $U/units.txt
echo "worker $1 finished pass" >> data/work/logs2b/$1.log
