#!/bin/sh
# HISTORICAL WORKFLOW. This script ran once, on 2026-12-10, to commit the revised predictions
# before the held-out comparison. The Supplementary Methods of the paper list its commits. It is kept to
# document that order. Do not rerun it: it makes new commits. To recompute the comparison from the
# committed predictions, run scripts/65_compare_v2.py directly.
if [ "$TEQ_ALLOW_REFREEZE" != 1 ]; then echo "historical workflow: set TEQ_ALLOW_REFREEZE=1 to rerun" >&2; exit 1; fi
# Stage 3b (POST HOC, v2): after all held-out runs of scripts/66_run_queue.sh are done, assemble the
# predictions of the three arms (scripts/68), commit them as the frozen v2 predictions, write the
# commit hash into results/stage3b/FROZEN.md and commit it, and only then run the held-out
# comparison (scripts/65) and commit it. Stops before the freeze if any arm-rung output is missing.
# Usage: sh scripts/69_freeze_and_compare.sh REPO_ROOT
ROOT=$1
cd "$ROOT" || exit 1
W=results/stage3b/work
for AR in EUR:R0 EUR:R1 EUR:R2 EUR:R3 EUR:R4 EUR:R5 EUR:R6a EUR:R6b ALL:R0 ALL:R1 ALL:R2 ALL:R3 ALL:R4 ALL:R5 ALL:R6a ALL:R6b YRI:R0 YRI:R1 YRI:R3 YRI:R4 YRI:R5 YRI:R6a YRI:R6b; do
  A=${AR%%:*}; R=${AR#*:}
  for F in "$W/${A}_${R}_pred.tsv" "$W/${A}_${R}_mean.npz" "$W/${A}_${R}_info.json"; do
    [ -s "$F" ] || { echo "missing $F: no freeze"; exit 2; }
  done
done
commit() {  # message; waits for index.lock, commits locally (push yourself afterwards)
  i=0
  while [ -e .git/index.lock ] && [ $i -lt 30 ]; do sleep 2; i=$((i+1)); done
  git commit -q -m "$1" || return 1
}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -I scripts/68_assemble_v2.py "$ROOT" EUR,ALL,YRI > $W/logs/assemble.log 2>&1 || { echo "assemble failed"; exit 3; }
git add results/stage3b/predictions_v2.tsv results/stage3b/decomposition.tsv $W/*_pred.tsv $W/*_info.json $W/logs/*.log scripts/6*_* src/nullmodel_v2.py
commit "Stage 3b: frozen v2 predictions (EUR development, ALL and YRI held-out; no ALL or YRI permutation result used)" || exit 4
H=$(git rev-parse HEAD)
sed -i "s/__HASH__/$H/" results/stage3b/FROZEN.md
git add results/stage3b/FROZEN.md
commit "Stage 3b: FROZEN.md with the frozen v2 commit $H" || exit 5
echo "frozen at $H"
python3 -I scripts/65_compare_v2.py "$ROOT" EUR,ALL,YRI > $W/logs/compare.log 2>&1 || { echo "compare failed"; exit 6; }
git add results/stage3b/comparison_v2.tsv results/stage3b/comparison_v2_summary.tsv results/stage3b/comparison_v2_ratios.tsv $W/logs/compare.log
commit "Stage 3b: held-out comparison of the frozen v2 (ALL, YRI) and development comparison (EUR), v1 and v2 side by side" || exit 7
echo "compared"
