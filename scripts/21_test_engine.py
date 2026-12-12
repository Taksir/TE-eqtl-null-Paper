#!/usr/bin/env python3
"""Stage 2 step 21: unit test of the scan engine against statsmodels OLS and multipletests.
Output: results/stage2/engine_test.txt"""
import os, sys
sys.path.insert(0, os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__)))) + '/src')
os.environ.setdefault('OMP_NUM_THREADS', '3'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '3')
import numpy as np, pandas as pd, statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from scipy import stats
from stage2 import prep, engine
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
base = prep.Base(); arm = prep.Arm(base, 'EUR')
ep = np.load(f'{prep.W}/stage2_epcs_EUR_log.npy')
C = prep.covariates(arm, 'R4', 10, 32, ep)
n, q = C.shape[0], C.shape[1] - 1; df = n - 2 - q
rng = np.random.default_rng(1)
li = np.sort(rng.choice(arm.L, 300, replace=False)); gi = np.sort(rng.choice(arm.G, 2000, replace=False))
Yraw = prep.expr_for(arm, 'R4')[gi]; Graw = arm.G_raw[li]
# synthetic spike-in (clearly synthetic): 40 genes get a signal from one locus each, to give BH something to find
Ysyn = Yraw.copy(); spike = rng.choice(2000, 40, replace=False)
for j, s in enumerate(spike): Ysyn[s] = Ysyn[s] + (0.35 + 0.01 * j) * Yraw[s].std() * (Graw[j % 300] - Graw[j % 300].mean()) / Graw[j % 300].std() * 3
for label, Y in [('real expression subset (EUR R4 covariates)', Yraw), ('real subset with 40 synthetic spiked genes', Ysyn)]:
    Gres = prep.residualise(Graw, C); Yres = prep.residualise(Y, C)
    lchr = np.asarray(arm.loci.chr, dtype=object)[li]; lpos = arm.loci.pos.to_numpy()[li]
    gg = arm.genes.iloc[gi]
    cis = engine.cis_mask(lchr, lpos, np.asarray(gg.chr, dtype=object), gg.start.to_numpy(), gg.end.to_numpy())
    inter = lchr[:, None] != np.asarray(gg.chr, dtype=object)[None, :]
    sc = engine.Scan(Gres, engine.normalise_rows(Yres)[0], df, ~cis, inter, np.asarray(arm.loci.family)[li], np.asarray(arm.loci.kind)[li], return_pairs=True)
    r = sc.run()
    # direct float64 computation of every test
    R = sc.Gn64 @ sc.Yn64.T
    t = R * np.sqrt(df / (1 - R * R)); P = 2 * stats.t.sf(np.abs(t), df)
    tr = ~cis
    p_all = P[tr]; m = tr.sum()
    say(f'== {label}: {len(li)} loci x {len(gi)} genes, n={n}, q={q}, df={df}, trans tests {m} (engine {r["n_tests"]})')
    rej, qv, _, _ = multipletests(p_all, alpha=0.05, method='fdr_bh')
    cut = p_all[rej].max() if rej.any() else float('nan')
    say(f'BH hits: statsmodels {int(rej.sum())}, engine {r["all_hits_bh"]}; BH cutoff p: statsmodels {cut:.6e}, engine {10 ** r["all_bh_cut_log10p"]:.6e}')
    say(f'Bonferroni hits: direct {(p_all <= 0.05 / m).sum()}, engine {r["all_hits_bonf"]}; p<1e-6: direct {(p_all < 1e-6).sum()}, engine {r["all_hits_p1e6"]}; p<1e-8: direct {(p_all < 1e-8).sum()}, engine {r["all_hits_p1e8"]}')
    lam = stats.chi2.isf(np.median(p_all), 1) / engine.CHI_MED
    say(f'lambda_GC: direct {lam:.6f}, engine {r["lambda_gc"]:.6f}')
    # histogram check
    h = r['_hist']; dh = np.array([(p_all <= 10 ** g).sum() for g in engine.GRID])
    say(f'cumulative p histogram: max abs diff over grid {np.abs(h - dh).max()} (relative to {m} tests); exact below candidate cut: {np.abs(h - dh)[engine.GRID <= np.log10(r["P_candidate"])].max()}')
    # pair-level check against statsmodels OLS on raw (unresidualised) data
    rows, cols, rr, lp, kb = r['_pairs']
    sel = rng.choice(len(rows), min(300, len(rows)), replace=False)
    maxd = 0; maxt = 0
    for s in sel:
        i, j = rows[s], cols[s]
        X = np.column_stack([Graw[i], C[:, 1:]]); X = sm.add_constant(X)
        fit = sm.OLS(Y[j], X).fit()
        d = abs(np.log10(fit.pvalues[1]) - lp[s]); maxd = max(maxd, d)
        maxt = max(maxt, abs(fit.tvalues[1] - rr[s] * np.sqrt(df / (1 - rr[s] ** 2))) / abs(fit.tvalues[1]))
    say(f'{len(sel)} candidate pairs vs statsmodels OLS (const + dosage + covariates): max |log10 p diff| {maxd:.2e}, max relative t diff {maxt:.2e}')
    # random pairs including non-candidates
    sel2 = [(rng.integers(300), rng.integers(2000)) for _ in range(300)]
    md = 0
    for i, j in sel2:
        X = sm.add_constant(np.column_stack([Graw[i], C[:, 1:]])); fit = sm.OLS(Y[j], X).fit()
        md = max(md, abs(fit.pvalues[1] - P[i, j]) / max(fit.pvalues[1], 1e-300) if fit.pvalues[1] > 1e-300 else 0)
    say(f'300 random pairs: max relative p diff, direct formula vs statsmodels: {md:.2e}')
    # linregress, no covariates, quick check of the t formula
    x = Graw[0]; y = Y[0]; lr = stats.linregress(x, y); rx = np.corrcoef(x, y)[0, 1]; df0 = n - 2
    say(f'linregress (no covariates) p {lr.pvalue:.6e} vs formula {2 * stats.t.sf(abs(rx * np.sqrt(df0 / (1 - rx ** 2))), df0):.6e}')
# far-tail check
for tval in [5, 10, 20, 30, 40, 60]:
    a = engine.two_sided_log10p(np.array([tval]), 313)[0]; b = (stats.t.logsf(tval, 313) + np.log(2)) / np.log(10)
    say(f'far tail t={tval}, df=313: log10 p engine {a:.6f} scipy logsf {b:.6f}')
open(f'{prep.R2D}/engine_test.txt', 'w').write('\n'.join(out) + '\n')
