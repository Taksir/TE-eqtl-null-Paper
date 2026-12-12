#!/usr/bin/env python3
"""Stage 4a task D summary. Usage: 46 ROOT. Reads data/work/stage4a_out (R6c, and R6b re-run in 'check') and results/stage2/scan_summary.tsv (R6b perm/matched).
Writes results/stage4a/r6c_observed.tsv (tests and hits, observed), r6c_controls.tsv (observed vs perm vs matched, R6b and R6c), r6c_check.txt."""
import sys, glob, json, numpy as np, pandas as pd, shutil, os
ROOT = sys.argv[1]; W = f'{ROOT}/data/work/stage4a_out'
SS = pd.read_csv(f'{ROOT}/results/stage2/scan_summary.tsv', sep='\t')
cols = ['n_tests', 'all_hits_bh', 'all_hits_bonf', 'all_hits_p1e6', 'all_hits_p1e8', 'all_loci_bh', 'lambda_gc']
obs = []; chk = []
for arm in ('EUR', 'ALL', 'YRI'):
    for rung in ('R6b', 'R6c'):
        m = json.load(open(f'{W}/{arm}/check/{rung}__000.json'))
        obs.append(dict(arm=arm, rung=rung, **{c: m[c] for c in cols}, inter_hits_bh=m['inter_hits_bh'], inter_hits_bonf=m['inter_hits_bonf']))
        if rung == 'R6b':
            s = SS[(SS.arm == arm) & (SS.rung == 'R6b') & (SS.kind == 'observed') & (SS.variant == 'main')].iloc[0]
            ok = all(abs(float(s[c]) - float(m[c])) < 1e-6 for c in cols)
            chk.append(f'{arm} R6b re-run vs stage 2 scan_summary on {cols}: {"identical" if ok else "DIFFERENT"}')
O = pd.DataFrame(obs); O.to_csv(f'{ROOT}/results/stage4a/r6c_observed.tsv', sep='\t', index=False)
rows = []
for arm in ('EUR', 'ALL', 'YRI'):
    o = O[(O.arm == arm)].set_index('rung')
    for rung in ('R6b', 'R6c'):
        for kind in ('perm', 'matched'):
            if rung == 'R6b':
                d = SS[(SS.arm == arm) & (SS.rung == 'R6b') & (SS.kind == kind) & (SS.variant == 'main')]
            else:
                d = pd.DataFrame([json.load(open(f)) for f in sorted(glob.glob(f'{W}/{arm}/{kind}/R6c__*.json'))])
            for thr, col in (('BH', 'all_hits_bh'), ('Bonferroni', 'all_hits_bonf'), ('p<1e-6', 'all_hits_p1e6')):
                v = d[col].values.astype(float)
                rows.append(dict(arm=arm, rung=rung, control=kind, threshold=thr, n_replicates=len(v), observed=int(o.loc[rung, col]), mean=v.mean(), median=np.median(v),
                                 q025=np.quantile(v, .025), q975=np.quantile(v, .975), max=v.max(), n_tests_mean=d.n_tests.mean(),
                                 frac_reps_ge_observed=(v >= o.loc[rung, col]).mean()))
C = pd.DataFrame(rows); C.to_csv(f'{ROOT}/results/stage4a/r6c_controls.tsv', sep='\t', index=False, float_format='%.6g')
open(f'{ROOT}/results/stage4a/r6c_check.txt', 'w').write('\n'.join(chk) + '\n')
for a in ('EUR', 'ALL', 'YRI'):
    for f in glob.glob(f'{W}/{a}/check/R6c__000_*_pairs.tsv'):
        shutil.copy(f, f'{ROOT}/results/stage4a/r6c_observed_{a}_{os.path.basename(f).split("000_")[1]}')
pd.set_option('display.width', 250)
print(O.to_string()); print(C[C.threshold.isin(['BH', 'Bonferroni'])].to_string()); print('\n'.join(chk))
