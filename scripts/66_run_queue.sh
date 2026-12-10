#!/bin/sh
# Stage 3b (POST HOC, v2): run scripts/61 (mean) then scripts/62 (law of the count) for a list of
# rungs of one arm, one after another, single-threaded BLAS. Logs to results/stage3b/work/logs/.
# Usage: sh scripts/66_run_queue.sh REPO_ROOT ARM RUNG [RUNG ...]   (or ARM:RUNG items with ARM=-)
# M (sampled genes per locus, Monte Carlo size of scripts/61) from the environment, default 32.
ROOT=$1; ARM0=$2; shift 2
M=${M:-32}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$ROOT/results/stage3b/work/logs"
for IT in "$@"; do
  case "$IT" in *:*) ARM=${IT%%:*}; R=${IT#*:};; *) ARM=$ARM0; R=$IT;; esac
  python3 -I "$ROOT/scripts/61_mean_v2.py" "$ROOT" "$ARM" "$R" "$M" > "$ROOT/results/stage3b/work/logs/${ARM}_${R}_mean.log" 2>&1 &&
  python3 -I "$ROOT/scripts/62_distribution_v2.py" "$ROOT" "$ARM" "$R" > "$ROOT/results/stage3b/work/logs/${ARM}_${R}_dist.log" 2>&1
  echo "$(date -u +%H:%M:%S) $ARM $R M=$M exit $?"
done
