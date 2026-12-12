#!/usr/bin/env python3
"""Tables for the matched-SNP scans rerun with tie-fixed sets (TEQ_TIEFIX=1, audit 2026-12-11).
Reads data/work/stage2c_out/<arm>/matched/<variant>__<rung>__<rep>.npz (scripts/50_run.py output) and
results/stage2b/per_scan_stage2b.tsv.gz (observed TE scans and the matched scans of the first sets).
Writes into results/stage2c:
  per_scan_stage2c.tsv.gz  one row per matched scan
  ladder_matched.tsv       per arm, variant, rung, hit class (all, inter, same) and threshold: TE observed count,
                           permutation mean, matched summary of the tie-fixed sets, and the matched mean of the first sets
  seconds.tsv              CPU seconds of the rerun scans per arm and variant
Usage: 57_summarise_tiefix.py"""
import os, sys, json, glob
ROOT = os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT + '/src')
import numpy as np, pandas as pd
from stage2 import prep

W = f'{prep.W}/stage2c_out'; R2C = f'{ROOT}/results/stage2c'; os.makedirs(R2C, exist_ok=True)
THR = ['bh', 'bonf', 'p1e6', 'p1e8']
ORDER = {r: i for i, r in enumerate(prep.RUNGS)}
recs = []
for f in sorted(glob.glob(f'{W}/*/matched/*.npz')):
    if f.endswith('.tmp.npz'): continue
    recs.append(json.loads(str(np.load(f)['meta'])))
S = pd.DataFrame(recs)
S.to_csv(f'{R2C}/per_scan_stage2c.tsv.gz', sep='\t', index=False, float_format='%.7g')
print('tie-fixed matched scans', len(S), S.groupby(['arm', 'variant']).size().to_dict())
OLD = pd.read_csv(f'{ROOT}/results/stage2b/per_scan_stage2b.tsv.gz', sep='\t')

def col(hc, t):
    return {'all': f'all_hits_{t}', 'inter': f'split_{t}_inter', 'same': f'split_{t}_same'}[hc]

rows = []
for (arm, var, rung), g in S.groupby(['arm', 'variant', 'rung']):
    o = OLD[(OLD.arm == arm) & (OLD.variant == var) & (OLD.rung == rung)]
    obs = o[o.kind == 'observed']; per = o[o.kind == 'perm']; mo = o[o.kind == 'matched']
    for hc in ('all', 'inter', 'same'):
        for t in THR:
            c = col(hc, t); v = g.sort_values('rep')[c].to_numpy(float)
            rows.append(dict(arm=arm, variant=var, rung=rung, hit_class=hc, threshold=t,
                             observed=int(obs[c].iloc[0]) if len(obs) else np.nan,
                             n_perm=len(per), perm_mean=per[c].mean() if len(per) else np.nan,
                             n_matched=len(v), matched_mean=v.mean(), matched_median=np.median(v),
                             matched_q025=np.quantile(v, .025), matched_q975=np.quantile(v, .975), matched_max=v.max(),
                             matched_maxlocus_mean=g[f'all_maxlocus_{t}'].mean() if hc == 'all' else np.nan,
                             n_matched_first=len(mo), matched_mean_first=mo[c].mean() if len(mo) else np.nan,
                             matched_loci_mean=g.L.mean()))
L = pd.DataFrame(rows)
L = L.sort_values(['arm', 'variant', 'rung', 'hit_class', 'threshold'],
                  key=lambda s: s.map(ORDER) if s.name == 'rung' else s, kind='stable')
L.to_csv(f'{R2C}/ladder_matched.tsv', sep='\t', index=False, float_format='%.6g')
sec = S.groupby(['arm', 'variant']).agg(scans=('seconds', 'size'), cpu_seconds=('seconds', 'sum')).reset_index()
sec.to_csv(f'{R2C}/seconds.tsv', sep='\t', index=False, float_format='%.1f')
print(L[(L.hit_class == 'all') & (L.threshold == 'bh')][['arm', 'variant', 'rung', 'observed', 'perm_mean', 'n_matched', 'matched_mean', 'matched_q025', 'matched_q975', 'matched_mean_first']].to_string())
