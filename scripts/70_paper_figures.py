#!/usr/bin/env python3
"""Paper figures 1-4, S1, S2 -> paper/figures/*.pdf, *.png (300 dpi). Reads only files under results/.
Matched-SNP summaries come from the tie-fixed sets (results/stage2c) when results/stage2c/ladder_matched.tsv exists.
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
# The published-matrix step R2 is a side branch after R1: it is drawn last, after a gap, on a grey band.
CUM = [r for r in RUNGS if r != 'R2']; ORDERED = CUM + ['R2']
XPOS = {r: float(i) for i, r in enumerate(CUM)}; XPOS['R2'] = len(CUM) + 0.7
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
def rung_axis(ax, label=True, rungs=ORDERED):
    ax.set_xticks([XPOS[r] for r in rungs]); ax.set_xticklabels(rungs); ax.set_xlim(-0.6, XPOS['R2'] + 0.6)
    ax.axvspan(XPOS['R2'] - 0.5, XPOS['R2'] + 0.6, color='0.93', lw=0, zorder=0)
    ax.axvline(len(CUM) - 0.15, color='0.6', lw=0.6, ls=(0, (2, 2)), zorder=0)
    if label: ax.set_xlabel('correction step (R2: published matrix, side branch)')

def ladder(ax, tab, xlab=True):
    """tab: DataFrame indexed by rung with obs, p_lo,p_med,p_hi, m_lo,m_med,m_hi"""
    for off, pre, col, mk, mfc, ls in ((-0.17, 'p', BLUE, 's', BLUE, '-'), (0.17, 'm', VERM, '^', 'white', '--')):
        x = np.array([XPOS[r] for r in tab.index]) + off
        ax.vlines(x, tab[pre + '_lo'], tab[pre + '_hi'], color=col, lw=3.2 if pre == 'p' else 1.6, ls=ls, zorder=2)
        ax.plot(x, tab[pre + '_med'], mk, color=col, mfc=mfc, ms=4.5, mew=1, ls='none', zorder=3)
    ax.plot([XPOS[r] for r in tab.index], tab['obs'], 'o', color='k', ms=5, ls='none', zorder=4)
    rung_axis(ax, xlab)
    return float(tab[['obs', 'p_hi', 'm_hi']].max().max())
LADDER_HANDLES = [Line2D([], [], marker='o', color='k', ls='none', ms=5, label='observed TE loci'),
                  Line2D([], [], marker='s', color=BLUE, lw=3.2, ms=4.5, label='permutations: median, 2.5-97.5%'),
                  Line2D([], [], marker='^', color=VERM, mfc='white', mew=1, lw=1.6, ls='--', ms=4.5, label='matched SNPs: median, 2.5-97.5%')]

L = pd.read_csv(f'{R2}/ladder_table.tsv', sep='\t')
TIEF = f'{ROOT}/results/stage2c/ladder_matched.tsv'
TIE = pd.read_csv(TIEF, sep='\t').set_index(['arm', 'variant', 'hit_class', 'threshold', 'rung']) if os.path.exists(TIEF) else None
print('matched SNP summaries from', 'results/stage2c (tie-fixed sets)' if TIE is not None else 'the first sets')
def tab_from(df, arm=None, variant='main', hit_class='all', threshold='bh'):
    df = df.set_index('rung')
    t = pd.DataFrame({'obs': df.observed, 'p_lo': df.perm_q025, 'p_med': df.perm_median, 'p_hi': df.perm_q975,
                      'm_lo': df.matched_q025, 'm_med': df.matched_median, 'm_hi': df.matched_q975})
    if TIE is not None and arm is not None:
        for r in t.index:
            m = TIE.loc[(arm, variant, hit_class, threshold, r)]
            if int(m.observed) != int(t.loc[r, 'obs']): raise SystemExit(f'observed count differs: {arm} {variant} {hit_class} {r}')
            t.loc[r, ['m_lo', 'm_med', 'm_hi']] = [m.matched_q025, m.matched_median, m.matched_q975]
    return t

# ---------------- Fig 1
fig, axs = plt.subplots(3, 1, figsize=(W, 7.4), sharex=True)
for ax, arm, s in zip(axs, ('EUR', 'ALL', 'YRI'), 'ABC'):
    t = tab_from(L[(L.arm == arm) & (L.family == 'all_trans') & (L.threshold == 'bh')], arm)
    ymax = ladder(ax, t, xlab=(arm == 'YRI')); symlog_y(ax, ymax)
    ax.set_ylabel('BH hits (q < 0.05)'); letter(ax, s)
    ax.text(0.99, 0.95, {'EUR': 'European (n = 358)', 'ALL': 'pooled (n = 445)', 'YRI': 'Yoruba (n = 87)'}[arm], transform=ax.transAxes, ha='right', va='top')
    if arm == 'YRI': ax.text(XPOS['R2'], 2, 'not run', ha='center', va='bottom', fontsize=7, color='0.35')
fig.legend(handles=LADDER_HANDLES, loc='outside lower center', ncol=3, frameon=False)
save(fig, 'fig1_ladder')

# ---------------- Fig 2
S = pd.read_csv(f'{R2B}/per_scan_stage2b.tsv.gz', sep='\t', dtype={'rung': str})
PE = pd.read_csv(f'{R2B}/perm_error_rates.tsv', sep='\t'); PE = PE[PE.arm == 'EUR'].set_index('rung').loc[ORDERED]
fig = plt.figure(figsize=(W, 5.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05])
a = fig.add_subplot(gs[0, :]); b = fig.add_subplot(gs[1, 0]); c = fig.add_subplot(gs[1, 1])
x = np.array([XPOS[r] for r in ORDERED]); w = 0.36
z, zlo, zhi = 1 - PE.share_ge1_bh, 1 - PE.share_ge1_bh_ci_hi, 1 - PE.share_ge1_bh_ci_lo
a.bar(x - w / 2, z, w, color='0.75', edgecolor='k', lw=0.7, label='no BH hit', zorder=2)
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
for k, (r, (col, ls)) in enumerate(sty.items()):
    p = ev('perm', 'all_hits_bh', r); o = ev('observed', 'all_hits_bh', r)[0]; vmax = max(vmax, p.max(), o)
    ecdf(b, p, color=col, ls=ls, lw=1.4, label=f'{r} permutations')
    b.axvline(np.log1p(o), color=col, ls=':', lw=1.1)
    # markers stacked above the panel: the R0 (176) and R2 (177) observed counts lie on top of each other
    b.plot([np.log1p(o)], [1.04 + 0.07 * k], marker='v', color=col, ms=5, clip_on=False, zorder=5)
logtick(b, vmax); b.set_xlabel('total BH hits per scan'); b.set_ylabel('cumulative share of permutations'); b.set_ylim(0, 1.0)
b.legend(handles=[Line2D([], [], color=col, ls=ls, lw=1.4, label=f'{r} permutations') for r, (col, ls) in sty.items()] +
         [Line2D([], [], color='0.4', ls=':', marker='v', ms=5, lw=1.1, label='observed (same colour)')], frameon=False,
         loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=2)
letter(b, 'B')
vmax = 1
for r, (col, ls) in (('R0', sty['R0']), ('R5', sty['R5'])):
    p = ev('perm', 'all_maxlocus_bh', r); vmax = max(vmax, p.max()); ecdf(c, p, color=col, ls=ls, lw=1.4, label=f'{r}')
logtick(c, vmax); c.set_xlabel('largest BH hit count at a single locus'); c.set_ylabel('cumulative share of permutations'); c.set_ylim(0, 1.0)
c.legend(handles=[Line2D([], [], color=sty[r][0], ls=sty[r][1], lw=1.4, label=f'{r} permutations') for r in ('R0', 'R5')], frameon=False,
         loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=2)
letter(c, 'C')
save(fig, 'fig2_null_structure')

# ---------------- Fig 4 (file fig4_model): (A) predicted / permutation mean by step, (B) signed parts at p < 1e-8
C = pd.read_csv(f'{R3B}/comparison_v2.tsv', sep='\t')
MK = {'EUR': 'o', 'ALL': 's', 'YRI': '^'}; AOFF = {'EUR': -0.24, 'ALL': 0.0, 'YRI': 0.24}
fig = plt.figure(figsize=(W, 6.8)); outer = fig.add_gridspec(2, 1, height_ratios=[1.15, 1])
top = outer[0].subgridspec(1, 2, width_ratios=[1.55, 1]); bot = outer[1].subgridspec(1, 2)
a = fig.add_subplot(top[0, 0]); leg = fig.add_subplot(top[0, 1]); leg.axis('off')
omit_cells = []; ratios = []
for arm, mk in MK.items():
    g = C[C.arm == arm]
    for ver, col, fc, dx in (('v1', '0.45', 'none', -0.05), ('v2', 'k', 'k', 0.05)):
        ok = (g.perm_mean > 0) & (g[f'{ver}_mean'] > 0)
        for _, r in g[~ok].iterrows():
            omit_cells.append(f'{ver} {r.arm} {r.rung} {r.threshold}: perm_mean={r.perm_mean}, {ver}_mean={r[ver + "_mean"]}')
        gg = g[ok]; rt = (gg[f'{ver}_mean'] / gg.perm_mean).to_numpy(float); ratios += list(rt)
        x = np.array([XPOS[r] for r in gg.rung]) + AOFF[arm] + dx
        a.plot(x, rt, mk, mfc=fc, mec=col, color=col, ms=3.8, mew=0.7, ls='none', alpha=0.9, zorder=3 if ver == 'v2' else 2)
lo, hi = min(min(ratios) / 1.5, 0.4), max(max(ratios) * 1.5, 2.5)
a.axhspan(0.5, 2, color='0.88', lw=0, zorder=0.5); a.axhline(1, color='0.3', lw=0.8, zorder=1)
rung_axis(a, rungs=[r for r in ORDERED if r in set(C.rung)])
a.set_yscale('log'); a.set_ylim(lo, hi); a.set_ylabel('predicted / permutation mean')
a.yaxis.set_major_formatter(ticker.FuncFormatter(lambda v, p: f'{v:g}')); letter(a, 'A')
hs = [Line2D([], [], marker='o', mfc='none', mec='0.45', color='0.45', ls='none', ms=5, label='first version (committed before comparison)'),
      Line2D([], [], marker='o', color='k', ls='none', ms=5, label='revised version (post hoc)')] + \
     [Line2D([], [], marker=m, mfc='white', mec='k', color='k', ls='none', ms=5, label={'EUR': 'European (development)', 'ALL': 'pooled (shares the 358)', 'YRI': 'Yoruba (new individuals)'}[k]) for k, m in MK.items()] + \
     [Line2D([], [], color='0.3', lw=0.8, label='ratio 1'), Patch(facecolor='0.88', label='within a factor of 2')]
D = pd.read_csv(f'{R3B}/decomposition.tsv', sep='\t'); D = D[D.threshold == '1e-08']
comps = [('nominal_Np', r'nominal count $mp$', 'white', ''), ('central_minus_Np', 'within-population variance term', '0.85', '..'),
         ('shift_excess', 'shared-structure shift', '0.55', ''), ('heavy_excess', 'tail-approximation residual', BLUE, '//')]
bx = [fig.add_subplot(bot[0, 0]), fig.add_subplot(bot[0, 1])]
neg = []
for k, (ax, arm) in enumerate(zip(bx, ('EUR', 'ALL'))):
    d = D[D.arm == arm].set_index('rung'); rr = [r for r in ORDERED if r in d.index]
    xs = np.arange(len(rr), dtype=float); xs[[i for i, r in enumerate(rr) if r == 'R2']] += 0.5
    bw = 0.2; ymin, ymax = 0, 1
    for j, (col, lab, fc, h) in enumerate(comps):
        v = d.loc[rr, col].to_numpy(float); ymin, ymax = min(ymin, v.min()), max(ymax, v.max())
        neg += [f'{arm} {r} {col}={vv:.4g}' for r, vv in zip(rr, v) if vv < 0]
        ax.bar(xs + (j - 1.5) * bw, v, bw, color=fc, edgecolor='k', lw=0.5, hatch=h, label=lab, zorder=2)
    tot = d.loc[rr, 'pred_mean'].to_numpy(float); ymax = max(ymax, tot.max())
    if not np.allclose(tot, d.loc[rr, [c for c, *_ in comps]].sum(axis=1).to_numpy(float), rtol=1e-5, atol=1e-5):
        raise SystemExit('decomposition parts do not add up to the predicted mean')
    ax.plot(xs, tot, 'x', color=VERM, ms=6, mew=1.4, ls='none', zorder=4, label='total (predicted mean)')
    ax.axhline(0, color='k', lw=0.6, zorder=1)
    ax.set_yscale('symlog', linthresh=1, linscale=0.5)
    top = 10 ** np.ceil(np.log10(ymax * 1.5)); bot = -10 ** np.ceil(np.log10(-ymin)) if ymin < -1 else -1
    ax.set_ylim(bot, top)
    tk = [-(10 ** j) for j in range(7, -1, -1) if 10 ** j <= -bot] + [0] + [10 ** j for j in range(0, 8) if 10 ** j <= top]
    ax.yaxis.set_major_locator(ticker.FixedLocator(tk)); ax.yaxis.set_major_formatter(ticker.FuncFormatter(lambda v, p: f'{v:,.0f}'.replace(',', ' ')))
    ax.yaxis.set_minor_locator(ticker.NullLocator())
    ax.set_xticks(xs); ax.set_xticklabels(rr); ax.set_xlabel('correction step'); ax.grid(axis='y', color='0.9', lw=0.5, zorder=0)
    if k == 0: ax.set_ylabel('parts of the predicted count\nat $p < 10^{-8}$'); letter(ax, 'B')
    ax.set_title({'EUR': 'European', 'ALL': 'pooled'}[arm], fontsize=8.5)
leg.legend(handles=hs + [Patch(facecolor=fc, edgecolor='k', hatch=h, label=lab) for _, lab, fc, h in comps] +
           [Line2D([], [], marker='x', color=VERM, mew=1.4, ls='none', ms=6, label='total (predicted mean)')], loc='center left', frameon=False)
save(fig, 'fig4_model')
with open(f'{FD}/fig4_omitted_cells.txt', 'w') as f:
    f.write('Fig 4A: cells omitted because perm_mean or predicted mean is 0 (log axis)\n' + ('\n'.join(omit_cells) if omit_cells else 'none') + '\n')
    f.write('Fig 4B: negative parts (drawn below zero)\n' + ('\n'.join(neg) if neg else 'none') + '\n')

# ---------------- Fig 4
QF = f'{ROOT}/results/stage2c/locus_quality.tsv' if os.path.exists(f'{ROOT}/results/stage2c/locus_quality.tsv') else f'{R2B}/locus_quality.tsv'
Q = pd.read_csv(QF, sep='\t'); Q = Q[Q.arm == 'EUR']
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
t = tab_from(h.reset_index(), 'EUR', variant='hq')
ymax = ladder(c, t); symlog_y(c, ymax); c.set_ylabel('BH hits (q < 0.05)'); letter(c, 'C')
c.legend(handles=[LADDER_HANDLES[0], LADDER_HANDLES[1], Line2D([], [], marker='^', color=VERM, mfc='white', mew=1, lw=1.6, ls='--', ms=4.5, label='quality-matched SNPs: median, 2.5-97.5%')],
         frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=3)
save(fig, 'fig3_quality')

# ---------------- Fig S1 (QQ from stored cumulative p-value histograms)
Z = np.load(f'{R2}/pvalue_hist_EUR.npz'); gr = Z['grid_log10p']
fig, axs = plt.subplots(2, 4, figsize=(W, 4.9), sharex=True, sharey=True)
mx = 0; my = 0
for ax, r, s in zip(axs.ravel(), ORDERED, 'ABCDEFGH'):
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
        ax = axs[i, j]; t = tab_from(SP[(SP.arm == arm) & (SP.hit_class == hc)], arm, hit_class={'inter_chromosomal': 'inter', 'same_chromosome_gt1Mb': 'same'}[hc]); ymax = ladder(ax, t, xlab=(i == 1)); symlog_y(ax, ymax)
        ax.text(0.06, 1.04, f"{ {'EUR': 'European', 'ALL': 'pooled'}[arm]}, {lab}", transform=ax.transAxes, ha='left', va='bottom')
        if j == 0: ax.set_ylabel('BH hits (q < 0.05)')
        letter(ax, 'ABCD'[2 * i + j])
fig.legend(handles=LADDER_HANDLES, loc='outside lower center', ncol=3, frameon=False)
save(fig, 'figS2_split')
