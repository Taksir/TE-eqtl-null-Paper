#!/usr/bin/env python3
"""Stage 2b: tables from data/work/stage2b_out (scripts/50_run.py output) and results/stage2.
Writes into results/stage2b: perm_error_rates.tsv, ladder_split.tsv, ladder_noregions.tsv, ladder_highquality.tsv, ladder_sensitivity_controls.tsv,
k_fix_comparison.tsv, repro_check.txt, and per_scan_stage2b.tsv.gz (one row per scan). Tables whose inputs are incomplete are written with the scans present
(column n_perm / n_matched give the number of replicates)."""
import os, sys, json, glob
ROOT = os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT + '/src')
import numpy as np, pandas as pd
from scipy import stats
from stage2 import prep
W2 = f'{prep.W}/stage2b_out'; R2B = f'{ROOT}/results/stage2b'
THR = ['bh', 'bonf', 'p1e6', 'p1e8']
RUNG_ORDER = {r: i for i, r in enumerate(prep.RUNGS)}
recs = []
for f in sorted(glob.glob(f'{W2}/*/*/*.npz')):
    if f.endswith('.tmp.npz') or '/pool_quality' in f: continue
    m = json.loads(str(np.load(f)['meta'])); recs.append(m)
S = pd.DataFrame(recs)
S.to_csv(f'{R2B}/per_scan_stage2b.tsv.gz', sep='\t', index=False, float_format='%.7g')
print('scans', len(S), S.groupby(['kind', 'variant']).size().to_dict())

def st(v, pre):
    v = np.asarray(v, float)
    if len(v) == 0: return {f'n_{pre}': 0}
    return {f'n_{pre}': len(v), f'{pre}_mean': v.mean(), f'{pre}_median': np.median(v), f'{pre}_q025': np.quantile(v, .025), f'{pre}_q975': np.quantile(v, .975), f'{pre}_max': v.max()}
def get(arm, kind, variant, rung, col):
    g = S[(S.arm == arm) & (S.kind == kind) & (S.variant == variant) & (S.rung == rung)]
    return g.sort_values('rep')[col].to_numpy()
def sortr(df):
    if len(df) == 0: return df
    return df.sort_values(['arm', 'rung'], key=lambda s: s.map(RUNG_ORDER) if s.name == 'rung' else s, kind='stable').reset_index(drop=True)

# ---- reproduction check of the main variant against results/stage2/scan_summary.tsv
SS = pd.read_csv(f'{ROOT}/results/stage2/scan_summary.tsv', sep='\t')
lines = []
M = S[S.variant == 'main'].merge(SS[SS.variant == 'main'], left_on=['arm', 'kind', 'rung', 'rep'], right_on=['arm', 'kind', 'rung', 'replicate'], suffixes=('', '_s2'))
cols = [f'all_hits_{t}' for t in THR] + ['n_tests']
bad = {c: int((M[c] != M[c + '_s2']).sum()) for c in cols}
lines.append(f'main variant re-run vs results/stage2/scan_summary.tsv: {len(M)} scans compared; number of scans with a different value: {bad}')
for arm in prep.ARMS:
    for kind in ('observed', 'perm', 'matched'):
        lines.append(f'  {arm} {kind}: main scans re-run {int(((S.arm == arm) & (S.kind == kind) & (S.variant == "main")).sum())}')
open(f'{R2B}/repro_check.txt', 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))

# ---- T1: permutation error rates and empirical family-wise threshold
loci_chr = {}; genes_chr = {}
for arm in prep.ARMS:
    loci_chr[arm] = pd.read_csv(f'{prep.INP}/{arm}/R0/loci.tsv', sep='\t', dtype={'chr': str}).chr.values
    genes_chr[arm] = pd.read_csv(f'{prep.INP}/{arm}/R0/genes.tsv', sep='\t', dtype={'chr': str}).chr.values
rows = []
for arm in prep.ARMS:
    for rung in prep.rungs_for(arm):
        r = dict(arm=arm, rung=rung)
        P = S[(S.arm == arm) & (S.kind == 'perm') & (S.variant == 'main') & (S.rung == rung)]
        if len(P) == 0: continue
        B = len(P); r['n_perm'] = B; r['n_tests'] = int(P.n_tests.iloc[0])
        for t, lab in (('bh', 'bh'), ('bonf', 'bonf'), ('p1e8', 'p1e8'), ('p1e6', 'p1e6')):
            v = P[f'all_hits_{t}'].to_numpy(); x = int((v > 0).sum())
            r[f'share_ge1_{lab}'] = x / B; r[f'mean_count_{lab}'] = v.mean()
            r[f'share_ge1_{lab}_ci_lo'] = stats.beta.ppf(0.025, x, B - x + 1) if x > 0 else 0.0
            r[f'share_ge1_{lab}_ci_hi'] = stats.beta.ppf(0.975, x + 1, B - x) if x < B else 1.0
        mp = np.sort(P.min_log10p.fillna(0).to_numpy())   # no candidate (all p > 1e-3) counts as log10 p = 0
        k = int(np.floor(0.05 * B))
        thr = mp[k - 1] if k >= 1 else -np.inf
        r['emp_fwer_k'] = k; r['emp_thr_log10p'] = thr; r['emp_thr_p'] = 10.0 ** thr
        r['emp_thr_perm_share_ge1'] = float((P.min_log10p.fillna(0).to_numpy() <= thr + 1e-12).mean())
        r['perm_median_min_log10p'] = float(np.median(P.min_log10p.fillna(0)))
        r['bonf_log10p'] = float(P.all_bonf_log10p.iloc[0])
        r['emp_thr_vs_bonf_log10_ratio_gap'] = thr - r['bonf_log10p']
        Mx = S[(S.arm == arm) & (S.kind == 'matched') & (S.variant == 'main') & (S.rung == rung)]
        r['n_matched'] = len(Mx)
        for t in ('bh', 'bonf', 'p1e8'): r[f'matched_share_ge1_{t}'] = float((Mx[f'all_hits_{t}'] > 0).mean()) if len(Mx) else np.nan
        if len(Mx):
            r['matched_share_ge1_at_emp_thr'] = float((Mx.min_log10p.fillna(0) <= thr + 1e-12).mean())
        fo = f'{W2}/{arm}/observed/main__{rung}__000.npz'
        if os.path.exists(fo):
            z = np.load(fo); mo = json.loads(str(z['meta']))
            lp = z['cand_log10p']; sel = lp <= thr + 1e-12
            if thr > -6: r['note'] = 'emp threshold above stored observed candidates (p<1e-6)'
            ic = loci_chr[arm][z['cand_rows'][sel]] != genes_chr[arm][z['cand_cols'][sel]]
            r['obs_min_log10p'] = mo['min_log10p']
            r['obs_hits_emp_thr'] = int(sel.sum()); r['obs_hits_emp_thr_inter'] = int(ic.sum()); r['obs_hits_emp_thr_same_gt1Mb'] = int((~ic).sum())
            r['obs_hits_bh'] = mo['all_hits_bh']; r['obs_hits_bonf'] = mo['all_hits_bonf']; r['obs_hits_p1e8'] = mo['all_hits_p1e8']
            r['obs_n_loci_emp_thr'] = int(len(np.unique(z['cand_rows'][sel])))
        rows.append(r)
E1 = pd.DataFrame(rows); E1.to_csv(f'{R2B}/perm_error_rates.tsv', sep='\t', index=False, float_format='%.6g'); print('perm_error_rates', len(E1))

# ---- T2: split of the main hit list
rows = []
for arm in prep.ARMS:
    for rung in prep.rungs_for(arm):
        for t in THR:
            for cl in ('inter', 'same'):
                c = f'split_{t}_{cl}'
                o = get(arm, 'observed', 'main', rung, c)
                r = dict(arm=arm, rung=rung, threshold=t, hit_class={'inter': 'inter_chromosomal', 'same': 'same_chromosome_gt1Mb'}[cl], observed=int(o[0]) if len(o) else np.nan)
                r.update(st(get(arm, 'perm', 'main', rung, c), 'perm')); r.update(st(get(arm, 'matched', 'main', rung, c), 'matched'))
                rows.append(r)
L2 = sortr(pd.DataFrame(rows).rename(columns={})); L2.to_csv(f'{R2B}/ladder_split.tsv', sep='\t', index=False, float_format='%.6g'); print('ladder_split', len(L2))

def ladder(variant, cols_class=False, matched=True, extra_main=False, fname=None, variant_matched=None):
    rows = []
    for arm in prep.ARMS:
        for rung in sorted(S[(S.arm == arm) & (S.variant == variant)].rung.unique(), key=lambda x: RUNG_ORDER[x]):
            classes = [('all', 'all_hits_{t}'), ('inter', 'split_{t}_inter'), ('same_gt1Mb', 'split_{t}_same')] if cols_class else [('all', 'all_hits_{t}')]
            for cl, pat in classes:
                for t in THR:
                    c = pat.format(t=t)
                    o = S[(S.arm == arm) & (S.kind == 'observed') & (S.variant == variant) & (S.rung == rung)]
                    r = dict(arm=arm, rung=rung, hit_class=cl, threshold=t)
                    if len(o):
                        r['n_loci_observed'] = int(o.n_loci_scan.iloc[0]); r['n_tests_observed'] = int(o.n_tests.iloc[0]); r['observed'] = int(o[c].iloc[0])
                    p = S[(S.arm == arm) & (S.kind == 'perm') & (S.variant == variant) & (S.rung == rung)]
                    r.update(st(p[c].to_numpy(), 'perm'))
                    if matched:
                        mm = S[(S.arm == arm) & (S.kind == 'matched') & (S.variant == variant) & (S.rung == rung)]
                        r.update(st(mm[c].to_numpy(), 'matched'))
                        if len(mm): r['matched_mean_n_loci'] = float(mm.n_loci_scan.mean())
                    if extra_main:
                        om = S[(S.arm == arm) & (S.kind == 'observed') & (S.variant == 'main') & (S.rung == rung)]
                        pm = S[(S.arm == arm) & (S.kind == 'perm') & (S.variant == 'main') & (S.rung == rung)]
                        mmm = S[(S.arm == arm) & (S.kind == 'matched') & (S.variant == 'main') & (S.rung == rung)]
                        r['main_observed'] = int(om[c].iloc[0]) if len(om) else np.nan
                        r['main_perm_mean'] = pm[c].mean() if len(pm) else np.nan
                        r['main_matched_mean'] = mmm[c].mean() if len(mmm) else np.nan
                    rows.append(r)
    df = sortr(pd.DataFrame(rows))
    if fname: df.to_csv(f'{R2B}/{fname}', sep='\t', index=False, float_format='%.6g'); print(fname, len(df))
    return df
ladder('noreg', cols_class=True, extra_main=True, fname='ladder_noregions.tsv')
ladder('hq', extra_main=True, fname='ladder_highquality.tsv')
a = ladder('ins', matched=False, extra_main=True); b = ladder('hwe', matched=False, extra_main=True)
a.insert(0, 'variant', 'ins_only'); b.insert(0, 'variant', 'hwe_filtered')
pd.concat([a, b]).to_csv(f'{R2B}/ladder_sensitivity_controls.tsv', sep='\t', index=False, float_format='%.6g'); print('ladder_sensitivity_controls', len(a) + len(b))

# ---- T4: K fix comparison
rows = []
for arm in prep.ARMS:
    old = pd.read_csv(f'{prep.R2D}/expression_pcs_{arm}.tsv', sep='\t'); new = pd.read_csv(f'{R2B}/expression_pcs_fixed_{arm}.tsv', sep='\t')
    Ko, Kn = int(old.K_used.iloc[0]), int(new.K_used.iloc[0])
    rows.append(dict(arm=arm, rung='all', kind='K', threshold='', K_old=Ko, K_new=Kn, note='K unchanged, no re-run' if Ko == Kn else 'K changed, R4 R5 R6a R6b re-run'))
    if Ko == Kn: continue
    for rung in ('R4', 'R5', 'R6a', 'R6b'):
        for kind in ('observed', 'perm', 'matched'):
            for t in THR:
                c = f'all_hits_{t}'
                vo = get(arm, kind, 'main', rung, c); vn = get(arm, kind, 'kfix', rung, c)
                no = get(arm, kind, 'main', rung, 'n_tests'); nn = get(arm, kind, 'kfix', rung, 'n_tests')
                r = dict(arm=arm, rung=rung, kind=kind, threshold=t, K_old=Ko, K_new=Kn)
                if kind == 'observed':
                    r['old'] = vo[0] if len(vo) else np.nan; r['new'] = vn[0] if len(vn) else np.nan
                else:
                    r.update({f'old_{k}': v for k, v in st(vo, 'x').items()}); r.update({f'new_{k}': v for k, v in st(vn, 'x').items()})
                    r['old_share_ge1'] = float((vo > 0).mean()) if len(vo) else np.nan; r['new_share_ge1'] = float((vn > 0).mean()) if len(vn) else np.nan
                rows.append(r)
    # R6c
    try:
        oo = pd.read_csv(f'{ROOT}/results/stage4a/r6c_observed.tsv', sep='\t'); oc = pd.read_csv(f'{ROOT}/results/stage4a/r6c_controls.tsv', sep='\t')
        fx = f'{W2}/r6c_fixedK/{arm}'
        if os.path.exists(f'{fx}/check/R6c__000.json'):
            for kind in ('observed', 'perm', 'matched'):
                for t, col, lab in (('bh', 'all_hits_bh', 'BH'), ('bonf', 'all_hits_bonf', 'Bonferroni'), ('p1e6', 'all_hits_p1e6', 'p<1e-6')):
                    r = dict(arm=arm, rung='R6c', kind=kind, threshold=t, K_old=Ko, K_new=Kn)
                    if kind == 'observed':
                        r['old'] = int(oo[(oo.arm == arm) & (oo.rung == 'R6c')][col].iloc[0]); r['new'] = json.load(open(f'{fx}/check/R6c__000.json'))[col]
                    else:
                        v = np.array([json.load(open(f))[col] for f in sorted(glob.glob(f'{fx}/{kind}/R6c__*.json'))], float)
                        oldrow = oc[(oc.arm == arm) & (oc.rung == 'R6c') & (oc.control == kind) & (oc.threshold == lab)].iloc[0]
                        r.update(old_x_mean=oldrow['mean'], old_x_q025=oldrow.q025, old_x_q975=oldrow.q975, old_x_max=oldrow['max'], old_n_x=oldrow.n_replicates)
                        r.update({f'new_{k}': x for k, x in st(v, 'x').items()}); r['new_share_ge1'] = float((v > 0).mean()) if len(v) else np.nan
                    rows.append(r)
    except Exception as e:
        print('R6c comparison skipped:', e)
pd.DataFrame(rows).to_csv(f'{R2B}/k_fix_comparison.tsv', sep='\t', index=False, float_format='%.6g'); print('k_fix_comparison', len(rows))
