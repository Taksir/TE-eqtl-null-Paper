#!/usr/bin/env python3
"""Stage 2b task T6: figures for the paper (PDF + PNG) in results/stage2b/figures. Reads results/stage2b/per_scan_stage2b.tsv.gz (scripts/56_summarise.py).
Grayscale-safe: series differ by marker, line style and grey level. Width 170 mm, fonts >= 8 pt, no titles inside the figure."""
import os, sys
ROOT = os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
R2B = f'{ROOT}/results/stage2b'; FD = f'{R2B}/figures'; os.makedirs(FD, exist_ok=True)
plt.rcParams.update({'font.size': 8.5, 'axes.labelsize': 8.5, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8, 'font.family': 'DejaVu Sans',
                     'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
S = pd.read_csv(f'{R2B}/per_scan_stage2b.tsv.gz', sep='\t', dtype={'rung': str})
RUNGS = ['R0', 'R1', 'R2', 'R3', 'R4', 'R5', 'R6a', 'R6b']
W = 170 / 25.4
def save(fig, name):
    for e in ('pdf', 'png'): fig.savefig(f'{FD}/{name}.{e}', dpi=300, bbox_inches='tight')
    plt.close(fig)
def ladder_ax(ax, rungs, obs, perm, mat, ylabel=True, mat_label='matched SNPs'):
    """obs: dict rung->value; perm/mat: dict rung->array"""
    x = np.arange(len(rungs))
    for d, col, mk, lab, off in ((perm, '0.55', 's', 'permutation, 2.5-97.5%', -0.12), (mat, '0.82', '^', mat_label + ', 2.5-97.5%', 0.12)):
        lo = np.array([np.quantile(d[r], .025) if len(d.get(r, [])) else np.nan for r in rungs]); hi = np.array([np.quantile(d[r], .975) if len(d.get(r, [])) else np.nan for r in rungs])
        md = np.array([np.median(d[r]) if len(d.get(r, [])) else np.nan for r in rungs])
        ax.vlines(x + off, lo, hi, color=col if col != '0.82' else '0.6', lw=5, alpha=1 if col != '0.82' else 0.9, zorder=1)
        ax.plot(x + off, md, mk, color='k' if col != '0.82' else '0.3', mfc='white' if col == '0.82' else col, ms=4, mew=0.8, label=lab, zorder=2)
    ax.plot(x, [obs.get(r, np.nan) for r in rungs], 'o', color='k', ms=5.5, label='observed TE loci', zorder=3)
    ax.set_yscale('symlog', linthresh=1, linscale=0.6); ax.set_ylim(-0.3, None)
    ax.set_xticks(x); ax.set_xticklabels(rungs)
    ax.yaxis.set_major_locator(matplotlib.ticker.FixedLocator([0, 1, 10, 100, 1000, 10000, 100000, 1000000]))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f'{int(v):,}'.replace(',', ' ')))
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.grid(axis='y', color='0.9', lw=0.5)
    if ylabel: ax.set_ylabel('hits (BH q < 0.05), symlog axis')
def vals(arm, kind, variant, col, rungs):
    out = {}
    for r in rungs:
        g = S[(S.arm == arm) & (S.kind == kind) & (S.variant == variant) & (S.rung == r)]
        out[r] = g[col].to_numpy(float)
    return out
# (a) EUR ladder
rr = RUNGS
fig, ax = plt.subplots(figsize=(W * 0.62, 2.9))
o = {r: v[0] for r, v in vals('EUR', 'observed', 'main', 'all_hits_bh', rr).items() if len(v)}
ladder_ax(ax, rr, o, vals('EUR', 'perm', 'main', 'all_hits_bh', rr), vals('EUR', 'matched', 'main', 'all_hits_bh', rr)); ax.legend(frameon=False, loc='upper right')
ax.set_xlabel('correction rung'); save(fig, 'fig_a_ladder_EUR')
# (b) split
fig, axs = plt.subplots(1, 2, figsize=(W, 2.9), sharey=True)
for ax, (cl, lab) in zip(axs, (('inter', 'inter-chromosomal pairs'), ('same', 'same-chromosome pairs beyond 1 Mb'))):
    col = f'split_bh_{cl}'
    o = {r: v[0] for r, v in vals('EUR', 'observed', 'main', col, rr).items() if len(v)}
    ladder_ax(ax, rr, o, vals('EUR', 'perm', 'main', col, rr), vals('EUR', 'matched', 'main', col, rr), ylabel=(cl == 'inter'))
    ax.set_xlabel('correction rung'); ax.text(0.03, 0.96, lab, transform=ax.transAxes, va='top', fontsize=8.5)
axs[0].legend(frameon=False, loc='upper right', bbox_to_anchor=(1.0, 0.88)); save(fig, 'fig_b_ladder_split_EUR')
# (c) high-quality ladder, three arms
fig, axs = plt.subplots(1, 3, figsize=(W, 2.9), sharey=False)
for ax, arm in zip(axs, ('EUR', 'ALL', 'YRI')):
    rg = [r for r in RUNGS if not (arm == 'YRI' and r == 'R2')]
    o = {r: v[0] for r, v in vals(arm, 'observed', 'hq', 'all_hits_bh', rg).items() if len(v)}
    ladder_ax(ax, rg, o, vals(arm, 'perm', 'hq', 'all_hits_bh', rg), vals(arm, 'matched', 'hq', 'all_hits_bh', rg), ylabel=(arm == 'EUR'), mat_label='quality-matched SNPs')
    nl = S[(S.arm == arm) & (S.kind == 'observed') & (S.variant == 'hq')].n_loci_scan
    ax.text(0.03, 0.96, f'{arm}, {int(nl.iloc[0]) if len(nl) else "?"} loci', transform=ax.transAxes, va='top', fontsize=8.5)
    ax.set_xlabel('correction rung'); ax.tick_params(axis='x', labelsize=7.5)
axs[0].legend(frameon=False, loc='upper right', bbox_to_anchor=(1.0, 0.88), fontsize=7.5); save(fig, 'fig_c_ladder_highquality')
# (d) hotspot structure under permutation, EUR, R0 vs R5
fig, axs = plt.subplots(1, 2, figsize=(W, 2.8), gridspec_kw={'width_ratios': [1.1, 1], 'wspace': 0.3})
bins = [(0, 0), (1, 1), (2, 2), (3, 4), (5, 9), (10, 19), (20, 10**9)]; lab = ['0', '1', '2', '3-4', '5-9', '10-19', '20+']
ax = axs[0]; w = 0.38
for k, (r, fc, hatch) in enumerate((('R0', '0.35', ''), ('R5', 'white', '///'))):
    g = S[(S.arm == 'EUR') & (S.kind == 'perm') & (S.variant == 'main') & (S.rung == r)].all_maxlocus_bh.to_numpy()
    sh = [((g >= a) & (g <= b)).mean() for a, b in bins]
    ax.bar(np.arange(len(bins)) + (k - 0.5) * w, sh, w, color=fc, edgecolor='k', hatch=hatch, lw=0.8, label=f'{r} (n = {len(g)} permutations)')
ax.set_xticks(range(len(bins))); ax.set_xticklabels(lab); ax.set_xlabel('largest single-locus hit count (BH)'); ax.set_ylabel('share of permutations'); ax.legend(frameon=False)
ax = axs[1]; x = np.arange(len(RUNGS))
z = [(S[(S.arm == 'EUR') & (S.kind == 'perm') & (S.variant == 'main') & (S.rung == r)].all_hits_bh == 0).mean() for r in RUNGS]
ax.bar(x, z, 0.65, color=['0.35' if r == 'R0' else ('white' if r == 'R5' else '0.8') for r in RUNGS], edgecolor='k', lw=0.8, hatch=None)
for i, r in enumerate(RUNGS):
    if r == 'R5': ax.patches[i].set_hatch('///')
ax.set_xticks(x); ax.set_xticklabels(RUNGS); ax.set_xlabel('correction rung'); ax.set_ylabel('share with zero hits (BH)'); ax.set_ylim(0, 1)
save(fig, 'fig_d_perm_hotspots_EUR')
print('figures written')
