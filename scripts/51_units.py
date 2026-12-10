#!/usr/bin/env python3
"""Stage 2b: list of run units (ARM KIND VARIANT LO HI), one per line, in priority order. Usage: 51_units.py > data/work/stage2b_out/units.txt"""
NREP = {('EUR', 'perm'): 200}
CH = 50
def reps(arm, kind): return 1 if kind == 'observed' else NREP.get((arm, kind), 100)
def emit(arm, kind, var):
    n = reps(arm, kind)
    if kind == 'observed': print(arm, kind, var, 0, 1)
    else:
        for a in range(0, n, CH): print(arm, kind, var, a, min(a + CH, n))
arms = ['EUR', 'ALL', 'YRI']
for v in ('main', 'noreg', 'ins', 'hwe', 'kfix'):
    for a in arms:
        if v == 'kfix' and a != 'YRI': continue
        emit(a, 'observed', v)
for v in ('main', 'noreg'):
    for kind in ('perm', 'matched'):
        for a in arms: emit(a, kind, v)
for a in arms:
    for v in ('ins', 'hwe'): emit(a, 'perm', v)
for kind in ('perm', 'matched'): emit('YRI', kind, 'kfix')
for a in arms: emit(a, 'observed', 'hq')
for kind in ('perm', 'matched'):
    for a in arms: emit(a, kind, 'hq')
