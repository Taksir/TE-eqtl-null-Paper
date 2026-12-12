#!/bin/bash
# Stage 2 step 23b: run the control scans (3 workers, 1 thread each). Usage: 23b_queue.sh WORKER  (0..2)
# Needs results/stage2/matched_{EUR,ALL,YRI}.npz (step 22) and the observed bundle inputs (step 20).
w=$1; R=${TEQ_ROOT:-$(cd "$(dirname "$0")/.." && pwd)}; cd $R
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for job in "EUR perm" "ALL perm" "YRI perm" "EUR matched" "ALL matched" "YRI matched"; do
  set -- $job
  while [ "$2" = matched ] && [ ! -f results/stage2/matched_YRI.npz ]; do sleep 20; done
  python3 -I scripts/23_run_scans.py $1 $2 $w 3 >> data/work/logs/${2}_$1_$w.log 2>&1
done
