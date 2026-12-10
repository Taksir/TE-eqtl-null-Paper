#!/bin/bash
# Stage 4a task D runner: check (R6b reproduction + R6c observed), then perm and matched, 2 workers. Resumable.
cd "${TEQ_ROOT:-$(cd "$(dirname "$0")/.." && pwd)}"
for a in EUR ALL YRI; do python3 -I scripts/44_r6c.py $a check 0 1; done
for a in EUR ALL YRI; do for k in perm matched; do
  python3 -I scripts/44_r6c.py $a $k 0 2 & python3 -I scripts/44_r6c.py $a $k 1 2 & wait
done; done
echo ALLDONE
