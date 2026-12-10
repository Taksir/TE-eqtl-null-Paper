#!/usr/bin/env python3
"""Stage 2 step 25: figures from results/stage2 tables (PNG + PDF)."""
import os, sys
sys.path.insert(0, os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__)))) + '/src')
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from stage2 import prep, engine
R = prep.R2D; F = f'{R}/figures'; os.makedirs(F, exist_ok=True)
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'figure.dpi': 120})
BLK, BLU, ORG = '#000000', '#0072B2', '#D55E00'
LT = pd.read_csv(f'{R}/ladder_table.tsv', sep='\t'); S = pd.read_csv(f'{R}/scan_summary.tsv', sep='\t')
def save(fig, name):
    fig.savefig(f'{F}/{name}.png', dpi=200, bbox_inches='tight'); fig.savefig(f'{F}/{name}.pdf', bbox_inches='tight'); plt.close(fig)
for arm in prep.ARMS:
    rungs = prep.rungs_for(arm)
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.6))
    for ax, thr, title in zip(axs, ('bh', 'bonf'), ('BH q < 0.05', 'Bonferroni')):
        D = LT[(LT.arm == arm) & (LT.family == 'all_trans') & (LT.threshold == thr)].set_index('rung').loc[rungs]
        x = np.arange(len(rungs))
        for off, lab, col, mk in ((-0.18, 'perm', BLU, 's'), (0.18, 'matched', ORG, '^')):
            if D[f'n_{lab}'].max() > 0:
                lo = D[f'{lab}_q025'].values; hi = D[f'{lab}_q975'].values; mid = D[f'{lab}_mean'].values
                ax.vlines(x + off, lo, hi, color=col, lw=2, alpha=.6)
                ax.plot(x + off, mid, mk, color=col, mfc='white', label=f'{"genotype permutation" if lab == "perm" else "matched SNPs"}: mean, 2.5-97.5%')
                ax.plot(x + off, D[f'{lab}_max'].values, '_', color=col, ms=8)
        ax.plot(x, D.observed.values, 'o', color=BLK, label='observed')
        ax.set_yscale('symlog', linthresh=1); ax.set_xticks(x); ax.set_xticklabels(rungs); ax.set_ylim(bottom=0)
        ax.set_title(f'{arm}: {title}'); ax.set_ylabel('hits (symlog scale)')
    axs[0].legend(frameon=False, fontsize=7, loc='upper right')
    fig.tight_layout(); save(fig, f'ladder_{arm}')
# QQ plots, EUR
H = np.load(f'{R}/pvalue_hist_EUR.npz'); grid = H['grid_log10p']
rungs = prep.rungs_for('EUR')
fig, axs = plt.subplots(2, 4, figsize=(12, 6))
for ax, rg in zip(axs.ravel(), rungs):
    m = S[(S.arm == 'EUR') & (S.kind == 'observed') & (S.variant == 'main') & (S.rung == rg)].n_tests.iloc[0]
    for key, col, lab in ((f'observed__main__{rg}', BLK, 'observed'), (f'perm__main__{rg}', BLU, 'permutation mean'), (f'matched__main__{rg}', ORG, 'matched SNP mean')):
        if key not in H: continue
        N = H[key].mean(0)
        ok = N > 0
        ax.plot(-np.log10(N[ok] / m), -grid[ok], '-', color=col, lw=1.3, label=lab)
    mx = ax.get_xlim()[1]; ax.plot([0, mx], [0, mx], ':', color='grey')
    ax.set_title(f'EUR {rg}'); ax.set_xlabel('expected -log10 p'); ax.set_ylabel('observed -log10 p')
axs[0, 0].legend(frameon=False, fontsize=7)
fig.tight_layout(); save(fig, 'qq_EUR')
# hits per locus, R0-R2, EUR, BH
P = np.load(f'{R}/perlocus_EUR_observed.npz')
fig, axs = plt.subplots(1, 3, figsize=(10, 3))
for ax, rg in zip(axs, ('R0', 'R1', 'R2')):
    v = P[f'{rg}_bh'][0]; mx = int(v.max())
    c = np.bincount(v, minlength=mx + 1)[1:]
    ax.bar(np.arange(1, mx + 1), c, color='0.3'); ax.set_yscale('log'); ax.set_title(f'EUR {rg}: BH hits per locus (loci with >= 1 hit: {int((v > 0).sum())})')
    ax.set_xlabel('hits at one locus'); ax.set_ylabel('loci'); ax.title.set_fontsize(8)
fig.tight_layout(); save(fig, 'hits_per_locus_EUR_R0-R2')
print('figures done')
