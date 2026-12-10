#!/usr/bin/env python3
"""Stage 2 step 24: aggregate per-scan outputs in data/work/stage2_out into results/stage2 tables.
Writes scan_summary.tsv, ladder_table.tsv, perlocus_*.npz, pvalue_hist_*.npz, hits_*.tsv.gz, matched_distance_quantiles.tsv"""
import os, sys, json, glob, gzip
sys.path.insert(0, os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__)))) + '/src')
import numpy as np, pandas as pd
from stage2 import prep, engine
OUTD = f'{prep.W}/stage2_out'; R = prep.R2D
THR = engine.THR_NAMES
recs = []; perlocus = {}; hists = {}
for f in sorted(glob.glob(f'{OUTD}/*/*/*.npz')):
    if f.endswith('.tmp.npz'): continue
    arm, kind = f.split('/')[-3:-1]
    z = np.load(f)
    m = json.loads(str(z['meta']))
    recs.append(m)
    key = (arm, kind, m['variant'], m['rung'], m['rep'])
    if m['variant'] == 'main':
        perlocus[key] = {t: z[f'pl_all_{t}'] for t in THR}
    hists[key] = z['hist']
S = pd.DataFrame(recs)
S = S.rename(columns={'rep': 'replicate'})
S['bh_cutoff_p'] = 10.0 ** S['all_bh_cut_log10p'].replace(-np.inf, np.nan)
S['bonf_cutoff_p'] = 10.0 ** S['all_bonf_log10p']
first = ['arm', 'rung', 'variant', 'kind', 'replicate', 'n', 'q', 'df', 'L', 'n_tests', 'n_tests_inter', 'bh_cutoff_p', 'bonf_cutoff_p', 'lambda_gc']
cols = first + [c for c in S.columns if c not in first and c != 'all_bh_cut_log10p']
S = S[cols].rename(columns={'L': 'n_loci'})
S = S.sort_values(['arm', 'kind', 'variant', 'rung', 'replicate']).reset_index(drop=True)
S.to_csv(f'{R}/scan_summary.tsv', sep='\t', index=False, float_format='%.6g')
print('scans', len(S), S.groupby(['arm', 'kind']).size().to_dict())

# ---- ladder table
rows = []
for fam, pre in (('all_trans', 'all_hits_'), ('interchr', 'inter_hits_')):
    for (arm, rung), g in S[S.variant == 'main'].groupby(['arm', 'rung']):
        for t in THR:
            c = pre + t
            o = g[g.kind == 'observed'][c]
            r = dict(arm=arm, rung=rung, family=fam, threshold=t, observed=int(o.iloc[0]) if len(o) else np.nan)
            for kind, lab in (('perm', 'perm'), ('matched', 'matched')):
                v = g[g.kind == kind][c].to_numpy()
                r[f'n_{lab}'] = len(v)
                if len(v):
                    r.update({f'{lab}_mean': v.mean(), f'{lab}_median': np.median(v), f'{lab}_q025': np.quantile(v, .025), f'{lab}_q975': np.quantile(v, .975), f'{lab}_max': v.max()})
            rows.append(r)
LT = pd.DataFrame(rows)
order = {r: i for i, r in enumerate(prep.RUNGS)}
LT = LT.sort_values(['family', 'arm', 'rung', 'threshold'], key=lambda s: s.map(order) if s.name == 'rung' else s).reset_index(drop=True)
LT.to_csv(f'{R}/ladder_table.tsv', sep='\t', index=False, float_format='%.6g')

# ---- per-locus vectors and histograms
for arm in prep.ARMS:
    for kind in ('observed', 'perm', 'matched'):
        d = {}
        for (a, k, v, rung, rep), vec in perlocus.items():
            if a == arm and k == kind:
                for t in THR: d.setdefault(f'{rung}_{t}', {})[rep] = vec[t]
        if d:
            np.savez_compressed(f'{R}/perlocus_{arm}_{kind}.npz', **{k: np.stack([v[i] for i in sorted(v)]) for k, v in d.items()},
                                note=np.array('rows = replicates (observed: one row); columns = loci of loci.tsv in data/work/stage2_inputs/<arm>/R0; hits at BH q<0.05, Bonferroni, p<1e-6, p<1e-8 (suffix bh, bonf, p1e6, p1e8); all trans tests'))
    h = {}
    for (a, k, v, rung, rep), arr in hists.items():
        if a == arm: h.setdefault(f'{k}__{v}__{rung}', {})[rep] = arr
    if h:
        np.savez_compressed(f'{R}/pvalue_hist_{arm}.npz', grid_log10p=engine.GRID, **{k: np.stack([v[i] for i in sorted(v)]) for k, v in h.items()},
                            note=np.array('cumulative counts N(p <= 10**grid_log10p) over all trans tests of the scan; rows = replicates; key = kind__variant__rung'))

# ---- hit pair tables (observed, main)
for arm in prep.ARMS:
    for f in sorted(glob.glob(f'{OUTD}/{arm}/observed/main__*__000.npz')):
        rung = f.split('__')[1]
        z = np.load(f); m = json.loads(str(z['meta']))
        d = f'{prep.INP}/{arm}/{rung}'
        L = pd.read_csv(f'{d}/loci.tsv', sep='\t', dtype={'chr': str}); Gn = pd.read_csv(f'{d}/genes.tsv', sep='\t', dtype={'chr': str})
        if rung in ('R6a', 'R6b'): Gn = Gn[Gn.keep_R6a == 1].reset_index(drop=True)
        r_, c_ = z['pairs_rows'], z['pairs_cols']
        T = pd.DataFrame({'locus_id': L.id.values[r_], 'locus_chr': L.chr.values[r_], 'locus_pos': L.pos.values[r_], 'family': L.family.values[r_], 'kind': L.kind.values[r_],
                          'gene_id': Gn.gene_id.values[c_], 'gene_symbol': Gn.gene_symbol.values[c_], 'gene_chr': Gn.chr.values[c_], 'gene_tss': Gn.tss.values[c_],
                          'r': z['pairs_r'], 'log10p': z['pairs_log10p']})
        T.to_csv(f'{R}/hits_{arm}_{rung}.tsv.gz', sep='\t', index=False, float_format='%.5g')
        print(arm, rung, 'BH hits', m['n_bh_pairs'], 'rows written', len(T))

# ---- matched distance quantiles
rows = []
for arm in prep.ARMS:
    z = np.load(f'{R}/matched_{arm}.npz'); d = z['distance'].astype(float); ok = z['pool_idx'] >= 0
    v = d[ok]
    rows.append(dict(arm=arm, n_pairs=int(ok.sum()), n_unmatched=int((~ok).sum()), **{f'dist_q{int(q * 1000) / 10}': float(np.quantile(v, q)) for q in (.1, .5, .9, .99, .999)}, dist_max=float(v.max()), share_dist_le_0p01=float((v <= 0.01).mean()), share_flipped=float(z['flipped'][ok].mean())))
pd.DataFrame(rows).to_csv(f'{R}/matched_distance_quantiles.tsv', sep='\t', index=False)
