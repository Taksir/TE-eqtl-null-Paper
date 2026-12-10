#!/usr/bin/env python3
"""Paper figures 1-4, S1, S2 -> paper/figures/*.pdf, *.png (300 dpi). Reads only files under results/.
Run: python3 -I scripts/70_paper_figures.py"""
import os
ROOT = os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib import ticker

R2, R2B, R3B = f'{ROOT}/results/stage2', f'{ROOT}/results/stage2b', f'{ROOT}/results/stage3b'
FD = f'{ROOT}/paper/figures'; os.makedirs(FD, exist_ok=True)
plt.rcParams.update({'font.size': 8.5, 'axes.labelsize': 8.5, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8,
                     'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'], 'axes.spines.top': False,
                     'axes.spines.right': False, 'pdf.fonttype': 42, 'axes.linewidth': 0.7, 'figure.constrained_layout.use': True})
W = 170 / 25.4
RUNGS = ['R0', 'R1', 'R2', 'R3', 'R4', 'R5', 'R6a', 'R6b']
BLUE, VERM = '#0072B2', '#D55E00'          # Okabe-Ito pair, also distinct in grey level
OMIT = []                                  # notes on omitted cells, written to a text file

def save(fig, name):
    for e in ('pdf', 'png'):
        fig.savefig(f'{FD}/{name}.{e}', dpi=300)
    plt.close(fig)
def letter(ax, s):
    ax.text(-0.02, 1.04, s, transform=ax.transAxes, fontsize=11, fontweight='bold', ha='right', va='bottom')
def numfmt(v, p):
    return f'{int(v):,}'.replace(',', ' ')
def symlog_y(ax, ymax):
    ax.set_yscale('symlog', linthresh=1, linscale=0.5)
    tk = [0] + [10 ** k for k in range(0, 8) if 10 ** k <= ymax * 1.01]
    ax.set_ylim(-0.25, ymax * 2.5)
    ax.yaxis.set_major_locator(ticker.FixedLocator(tk)); ax.yaxis.set_major_formatter(ticker.FuncFormatter(numfmt))
    ax.yaxis.set_minor_locator(ticker.NullLocator()); ax.grid(axis='y', color='0.9', lw=0.5, zorder=0)
def rung_axis(ax, label=True):
    ax.set_xticks(range(len(RUNGS))); ax.set_xticklabels(RUNGS); ax.set_xlim(-0.6, len(RUNGS) - 0.4)
    if label: ax.set_xlabel('correction step')

def ladder(ax, tab, xlab=True):
    """tab: DataFrame indexed by rung with obs, p_lo,p_med,p_hi, m_lo,m_med,m_hi"""
    for off, pre, col, mk, mfc, ls in ((-0.17, 'p', BLUE, 's', BLUE, '-'), (0.17, 'm', VERM, '^', 'white', '--')):
        x = np.array([RUNGS.index(r) for r in tab.index]) + off
        ax.vlines(x, tab[pre + '_lo'], tab[pre + '_hi'], color=col, lw=3.2 if pre == 'p' else 1.6, ls=ls, zorder=2)
        ax.plot(x, tab[pre + '_med'], mk, color=col, mfc=mfc, ms=4.5, mew=1, ls='none', zorder=3)
    ax.plot([RUNGS.index(r) for r in tab.index], tab['obs'], 'o', color='k', ms=5, ls='none', zorder=4)
    rung_axis(ax, xlab)
    return float(tab[['obs', 'p_hi', 'm_hi']].max().max())
LADDER_HANDLES = [Line2D([], [], marker='o', color='k', ls='none', ms=5, label='observed TE loci'),
                  Line2D([], [], marker='s', color=BLUE, lw=3.2, ms=4.5, label='permutations: median, 2.5-97.5%'),
                  Line2D([], [], marker='^', color=VERM, mfc='white', mew=1, lw=1.6, ls='--', ms=4.5, label='matched SNPs: median, 2.5-97.5%')]

L = pd.read_csv(f'{R2}/ladder_table.tsv', sep='\t')
def tab_from(df):
    df = df.set_index('rung')
    return pd.DataFrame({'obs': df.observed, 'p_lo': df.perm_q025, 'p_med': df.perm_median, 'p_hi': df.perm_q975,
                         'm_lo': df.matched_q025, 'm_med': df.matched_median, 'm_hi': df.matched_q975})

# ---------------- Fig 1
fig, axs = plt.subplots(3, 1, figsize=(W, 7.4), sharex=True)
for ax, arm, s in zip(axs, ('EUR', 'ALL', 'YRI'), 'ABC'):
    t = tab_from(L[(L.arm == arm) & (L.family == 'all_trans') & (L.threshold == 'bh')])
    ymax = ladder(ax, t, xlab=(arm == 'YRI')); symlog_y(ax, ymax)
    ax.set_ylabel('hits at FDR 0.05'); letter(ax, s)
    ax.text(0.99, 0.95, {'EUR': 'European (n = 358)', 'ALL': 'pooled (n = 445)', 'YRI': 'Yoruba (n = 87)'}[arm], transform=ax.transAxes, ha='right', va='top')
    if arm == 'YRI': ax.text(RUNGS.index('R2'), 2, 'not run', ha='center', va='bottom', fontsize=7, color='0.35')
fig.legend(handles=LADDER_HANDLES, loc='outside lower center', ncol=3, frameon=False)
save(fig, 'fig1_ladder')

# ---------------- Fig 2
S = pd.read_csv(f'{R2B}/per_scan_stage2b.tsv.gz', sep='\t', dtype={'rung': str})
PE = pd.read_csv(f'{R2B}/perm_error_rates.tsv', sep='\t'); PE = PE[PE.arm == 'EUR'].set_index('rung').loc[RUNGS]
fig = plt.figure(figsize=(W, 5.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05])
a = fig.add_subplot(gs[0, :]); b = fig.add_subplot(gs[1, 0]); c = fig.add_subplot(gs[1, 1])
x = np.arange(8); w = 0.36
z, zlo, zhi = 1 - PE.share_ge1_bh, 1 - PE.share_ge1_bh_ci_hi, 1 - PE.share_ge1_bh_ci_lo
a.bar(x - w / 2, z, w, color='0.75', edgecolor='k', lw=0.7, label='no BH hit (FDR 0.05)', zorder=2)
a.errorbar(x - w / 2, z, yerr=[z - zlo, zhi - z], fmt='none', ecolor='k', lw=0.8, capsize=2, zorder=3)
g, glo, ghi = PE.share_ge1_bonf, PE.share_ge1_bonf_ci_lo, PE.share_ge1_bonf_ci_hi
a.bar(x + w / 2, g, w, color='white', edgecolor=BLUE, hatch='////', lw=0.7, label='at least one Bonferroni hit', zorder=2)
a.errorbar(x + w / 2, g, yerr=[g - glo, ghi - g], fmt='none', ecolor=BLUE, lw=0.8, capsize=2, zorder=3)
rung_axis(a); a.set_ylabel('share of permutations'); a.set_ylim(0, 1.05); a.grid(axis='y', color='0.9', lw=0.5, zorder=0)
a.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.28), ncol=2); letter(a, 'A')
def ecdf(ax, v, **kw):
    v = np.sort(np.log1p(v)); ax.step(v, np.arange(1, len(v) + 1) / len(v), where='post', **kw)
def logtick(ax, vmax):
    tk = [0] + [10 ** k for k in range(0, 8) if 10 ** k <= vmax * 3]
    ax.set_xticks(np.log1p(tk)); ax.set_xticklabels([numfmt(t, 0) for t in tk]); ax.set_xlim(-0.2, np.log1p(vmax) * 1.08)
def ev(kind, col, r): return S[(S.arm == 'EUR') & (S.kind == kind) & (S.variant == 'main') & (S.rung == r)][col].to_numpy(float)
sty = {'R0': ('k', '-'), 'R2': (BLUE, '--'), 'R5': (VERM, '-.')}
vmax = 1
for r, (col, ls) in sty.items():
    p = ev('perm', 'all_hits_bh', r); o = ev('observed', 'all_hits_bh', r)[0]; vmax = max(vmax, p.max(), o)
    ecdf(b, p, color=col, ls=ls, lw=1.4, label=f'{r} permutations')
    b.axvline(np.log1p(o), color=col, ls=':', lw=1.1)
    b.plot([np.log1p(o)], [1.0], marker='v', color=col, ms=5, clip_on=False, zorder=5)
logtick(b, vmax); b.set_xlabel('total hits at FDR 0.05 per scan'); b.set_ylabel('share of permutations (ECDF)'); b.set_ylim(0, 1.0)
b.legend(handles=[Line2D([], [], color=col, ls=ls, lw=1.4, label=f'{r} permutations') for r, (col, ls) in sty.items()] +
         [Line2D([], [], color='0.4', ls=':', marker='v', ms=5, lw=1.1, label='observed (same colour)')], frameon=False,
         loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=2)
letter(b, 'B')
vmax = 1
for r, (col, ls) in (('R0', sty['R0']), ('R5', sty['R5'])):
    p = ev('perm', 'all_maxlocus_bh', r); vmax = max(vmax, p.max()); ecdf(c, p, color=col, ls=ls, lw=1.4, label=f'{r}')
logtick(c, vmax); c.set_xlabel('largest hit count at a single locus'); c.set_ylabel('share of permutations (ECDF)'); c.set_ylim(0, 1.0)
c.legend(handles=[Line2D([], [], color=sty[r][0], ls=sty[r][1], lw=1.4, label=f'{r} permutations') for r in ('R0', 'R5')], frameon=False,
         loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=2)
letter(c, 'C')
save(fig, 'fig2_null_structure')

# ---------------- Fig 3
C = pd.read_csv(f'{R3B}/comparison_v2.tsv', sep='\t')
MK = {'EUR': 'o', 'ALL': 's', 'YRI': '^'}
fig = plt.figure(figsize=(W, 6.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1])
a = fig.add_subplot(gs[0, 0]); leg = fig.add_subplot(gs[0, 1]); leg.axis('off')
omit_cells = []
vals_all = []
for arm, mk in MK.items():
    g = C[C.arm == arm]
    for ver, col, fc in (('v1', '0.45', 'none'), ('v2', 'k', 'k')):
        ok = (g.perm_mean > 0) & (g[f'{ver}_mean'] > 0)
        for _, r in g[~ok].iterrows():
            omit_cells.append(f'{ver} {r.arm} {r.rung} {r.threshold}: perm_mean={r.perm_mean}, {ver}_mean={r[ver + "_mean"]}')
        gg = g[ok]; vals_all += list(gg.perm_mean) + list(gg[f'{ver}_mean'])
        a.plot(gg.perm_mean, gg[f'{ver}_mean'], mk, mfc=fc, mec=col, color=col, ms=4.5, mew=0.8, ls='none', alpha=0.9, zorder=3 if ver == 'v2' else 2)
lo, hi = min(vals_all) / 1.6, max(vals_all) * 1.6
xs = np.array([lo, hi]); a.fill_between(xs, xs / 2, xs * 2, color='0.88', zorder=0); a.plot(xs, xs, color='0.3', lw=0.8, zorder=1)
a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(lo, hi); a.set_ylim(lo, hi); a.set_aspect('equal')
a.set_xlabel('mean false hits in permutations'); a.set_ylabel('predicted false hits'); letter(a, 'A')
hs = [Line2D([], [], marker='o', mfc='none', mec='0.45', color='0.45', ls='none', ms=5, label='first version (committed before comparison)'),
      Line2D([], [], marker='o', color='k', ls='none', ms=5, label='revised version (post hoc)')] + \
     [Line2D([], [], marker=m, mfc='white', mec='k', color='k', ls='none', ms=5, label={'EUR': 'European (development)', 'ALL': 'pooled (shares the 358)', 'YRI': 'Yoruba (new individuals)'}[k]) for k, m in MK.items()] + \
     [Line2D([], [], color='0.3', lw=0.8, label='1:1'), Patch(facecolor='0.88', label='factor 2 band')]
leg.legend(handles=hs, loc='center left', frameon=False)
D = pd.read_csv(f'{R3B}/decomposition.tsv', sep='\t'); D = D[D.threshold == '1e-08']
comps = [('nominal_Np', r'nominal count $N \times p$', 'white', ''), ('central_minus_Np', 'within-population variance term', '0.9', '..'), ('shift_excess', 'shared-structure shift', '0.6', ''), ('heavy_excess', 'heavy-tail term', BLUE, '//')]
clipped = []
bx = [fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
for k, (ax, arm) in enumerate(zip(bx, ('EUR', 'ALL'))):
    d = D[D.arm == arm].set_index('rung'); rr = [r for r in RUNGS if r in d.index]
    pos = np.zeros(len(rr)); ymax = 1
    for col, lab, fc, h in comps:
        v = d.loc[rr, col].to_numpy(float); cl = np.clip(v, 0, None)
        for r, vv in zip(rr, v):
            if vv < 0: clipped.append(f'{arm} {r} {col}={vv}')
        ax.bar(range(len(rr)), cl, 0.7, bottom=pos, color=fc, edgecolor='k', lw=0.6, hatch=h, label=lab, zorder=2); pos = pos + cl
    ymax = pos.max()
    ax.set_yscale('symlog', linthresh=1, linscale=0.5); ax.set_ylim(0, ymax * 2.5)
    tk = [0] + [10 ** j for j in range(0, 8) if 10 ** j <= ymax * 2.5]
    ax.yaxis.set_major_locator(ticker.FixedLocator(tk)); ax.yaxis.set_major_formatter(ticker.FuncFormatter(numfmt)); ax.yaxis.set_minor_locator(ticker.NullLocator())
    ax.set_xticks(range(len(rr))); ax.set_xticklabels(rr); ax.set_xlabel('correction step'); ax.set_ylabel(r'predicted false hits at $p < 10^{-8}$')
    ax.text(0.98, 0.96, {'EUR': 'European', 'ALL': 'pooled'}[arm], transform=ax.transAxes, ha='right', va='top'); ax.grid(axis='y', color='0.9', lw=0.5, zorder=0)
    if k == 0: letter(ax, 'B')
leg.legend(handles=hs + [Patch(facecolor=fc, edgecolor='k', hatch=h, label=lab) for _, lab, fc, h in comps], loc='center left', frameon=False)
save(fig, 'fig4_model')
with open(f'{FD}/fig4_omitted_cells.txt', 'w') as f:
    f.write('Fig 3A: cells omitted because perm_mean or predicted mean is 0 (log axis)\n' + ('\n'.join(omit_cells) if omit_cells else 'none') + '\n')
    f.write('Fig 3B: negative components clipped at 0\n' + ('\n'.join(clipped) if clipped else 'none') + '\n')

# ---------------- Fig 4
Q = pd.read_csv(f'{R2B}/locus_quality.tsv', sep='\t'); Q = Q[Q.arm == 'EUR']
te, mt = Q[Q.group == 'TE'], Q[Q.group == 'matched']
fig = plt.figure(figsize=(W, 6.0)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.1])
a = fig.add_subplot(gs[0, 0]); b = fig.add_subplot(gs[0, 1]); c = fig.add_subplot(gs[1, :])
for ax, col, bins, xl, s in ((a, 'obs_exp_het', np.linspace(0, 2, 41), 'observed / expected heterozygosity', 'A'),
                             (b, 'best_r2_50kb', np.linspace(0, 1, 41), 'best r² with a pool SNP within 50 kb', 'B')):
    ax.hist(mt[col].clip(bins[0], bins[-1]), bins=bins, weights=np.full(len(mt), 1 / len(mt)), histtype='stepfilled', color='0.85', edgecolor='0.4', lw=0.6, label='matched SNPs', zorder=1)
    ax.hist(te[col].clip(bins[0], bins[-1]), bins=bins, weights=np.full(len(te), 1 / len(te)), histtype='step', color='k', lw=1.3, label='TE loci', zorder=2)
    ax.set_xlabel(xl); ax.set_ylabel('share of loci per bin'); letter(ax, s)
    ax.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.24), ncol=2)
H = pd.read_csv(f'{R2B}/ladder_highquality.tsv', sep='\t'); h = H[(H.arm == 'EUR') & (H.hit_class == 'all') & (H.threshold == 'bh')].set_index('rung')
t = pd.DataFrame({'obs': h.observed, 'p_lo': h.perm_q025, 'p_med': h.perm_median, 'p_hi': h.perm_q975, 'm_lo': h.matched_q025, 'm_med': h.matched_median, 'm_hi': h.matched_q975})
ymax = ladder(c, t); symlog_y(c, ymax); c.set_ylabel('hits at FDR 0.05'); letter(c, 'C')
c.legend(handles=[LADDER_HANDLES[0], LADDER_HANDLES[1], Line2D([], [], marker='^', color=VERM, mfc='white', mew=1, lw=1.6, ls='--', ms=4.5, label='quality-matched SNPs: median, 2.5-97.5%')],
         frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=3)
save(fig, 'fig3_quality')

# ---------------- Fig S1 (QQ from stored cumulative p-value histograms)
Z = np.load(f'{R2}/pvalue_hist_EUR.npz'); gr = Z['grid_log10p']
fig, axs = plt.subplots(2, 4, figsize=(W, 4.9), sharex=True, sharey=True)
mx = 0; my = 0
for ax, r, s in zip(axs.ravel(), RUNGS, 'ABCDEFGH'):
    for key, kw in ((f'perm__main__{r}', dict(marker='s', mfc='white', mec=BLUE, color=BLUE, label='one permutation')), (f'observed__main__{r}', dict(marker='o', color='k', label='observed'))):
        h = Z[key][0].astype(float); n = h[0]; ok = h > 0
        ex = -np.log10(h[ok] / n); ob = -gr[ok]; mx = max(mx, ex.max()); my = max(my, ob.max())
        ax.plot(ex, ob, ls='none', ms=2.6, mew=0.6, **kw)
    ax.text(0.04, 0.95, r, transform=ax.transAxes, va='top'); letter(ax, s) if False else None
    ax.text(-0.04, 1.04, s, transform=ax.transAxes, fontsize=11, fontweight='bold', ha='right', va='bottom')
for ax in axs.ravel():
    ax.plot([0, mx], [0, mx], color='0.4', lw=0.7, zorder=0); ax.set_xlim(0, mx * 1.05); ax.set_ylim(0, my * 1.03)
for ax in axs[1]: ax.set_xlabel('expected -log10 p')
for ax in axs[:, 0]: ax.set_ylabel('observed -log10 p')
fig.legend(handles=[Line2D([], [], marker='o', color='k', ls='none', ms=4, label='observed TE loci'), Line2D([], [], marker='s', mfc='white', mec=BLUE, color=BLUE, ls='none', ms=4, label='one permutation (replicate 0)'), Line2D([], [], color='0.4', lw=0.7, label='y = x')],
           loc='outside lower center', ncol=3, frameon=False)
save(fig, 'figS1_qq')

# ---------------- Fig S2
SP = pd.read_csv(f'{R2B}/ladder_split.tsv', sep='\t'); SP = SP[SP.threshold == 'bh']
fig, axs = plt.subplots(2, 2, figsize=(W, 5.6), sharex=True)
for i, arm in enumerate(('EUR', 'ALL')):
    for j, (hc, lab) in enumerate((('inter_chromosomal', 'inter-chromosomal'), ('same_chromosome_gt1Mb', 'same chromosome, > 1 Mb'))):
        ax = axs[i, j]; t = tab_from(SP[(SP.arm == arm) & (SP.hit_class == hc)]); ymax = ladder(ax, t, xlab=(i == 1)); symlog_y(ax, ymax)
        ax.text(0.06, 1.04, f"{ {'EUR': 'European', 'ALL': 'pooled'}[arm]}, {lab}", transform=ax.transAxes, ha='left', va='bottom')
        if j == 0: ax.set_ylabel('hits at FDR 0.05')
        letter(ax, 'ABCD'[2 * i + j])
fig.legend(handles=LADDER_HANDLES, loc='outside lower center', ncol=3, frameon=False)
save(fig, 'figS2_split')
