"""Scan engine: all-pairs OLS t-tests from one matrix product, exact BH, thresholds, histograms.
Statistic: r^2 of (residualised) genotype and expression; t = r*sqrt(df/(1-r^2)), df = n - 2 - q."""
import numpy as np, pandas as pd
from scipy import stats, special
from . import prep

THR_NAMES = ['bh', 'bonf', 'p1e6', 'p1e8']
# fixed log10(p) grid for the cumulative p-value histogram
GRID = np.concatenate([np.arange(0, -10.001, -0.25), np.arange(-11, -30.001, -1.0), np.arange(-40, -320.001, -10.0)])
EDGE_LOG10 = np.arange(0, 320.001, 0.05)  # coarse edges for the BH bound (log10 p = -value)
CHI_MED = stats.chi2.ppf(0.5, 1)
P_FLOOR = 1e-3  # all tests with p <= this (and up to the BH bound) are recomputed in float64


def cis_mask(lchr, lpos, gchr, gstart, gend):
    """True where pair is NOT trans: same chromosome and distance from the locus position to the gene interval <= 1 Mb."""
    L = len(lpos); Gn = len(gstart)
    out = np.zeros((L, Gn), bool)
    gchr = np.asarray(gchr); lchr = np.asarray(lchr)
    byc = {c: np.where(gchr == c)[0] for c in np.unique(gchr)}
    for i in range(L):
        ix = byc.get(lchr[i])
        if ix is None: continue
        d = np.maximum(gstart[ix] - lpos[i], 0) + np.maximum(lpos[i] - gend[ix], 0)
        out[i, ix] = d <= prep.CIS_WIN
    return out


def two_sided_log10p(t, df):
    t = np.abs(np.asarray(t, float))
    p = 2 * special.stdtr(df, -t)
    out = np.empty(t.shape)
    pos = p > 1e-300
    out[pos] = np.log10(p[pos])
    if (~pos).any():
        out[~pos] = (stats.t.logsf(t[~pos], df) + np.log(2)) / np.log(10)
    return out


def t_from_log10p_threshold(log10p, df):
    """|t| with two-sided p = 10**log10p (scalar or array)."""
    lp = np.atleast_1d(np.asarray(log10p, float))
    out = np.empty(lp.shape)
    big = lp > -300
    out[big] = stats.t.isf(10.0 ** lp[big] / 2, df)
    for i in np.where(~big)[0]:
        out[i] = stats.t.isf(np.exp(lp[i] * np.log(10) - np.log(2)), df)  # may overflow to inf for extreme; guarded below
    return out


def r2_from_t(t, df):
    t2 = np.asarray(t, float) ** 2
    return t2 / (t2 + df)


def normalise_rows(X):
    """Rows (already residualised) scaled to unit norm in float64; zero rows stay zero. Returns (Xn, norm)."""
    nr = np.sqrt((X * X).sum(1))
    Xn = np.where(nr[:, None] > 1e-10, X / np.maximum(nr, 1e-300)[:, None], 0.0)
    return Xn, nr


def bh_exact(logp_sorted, m, alpha=0.05):
    """logp_sorted ascending log10 p-values of the smallest tests (must contain every test that could pass). Returns k, cutoff log10p."""
    k = np.arange(1, len(logp_sorted) + 1)
    ok = logp_sorted <= np.log10(alpha * k / m)
    if not ok.any(): return 0, -np.inf
    kk = np.where(ok)[0][-1] + 1
    return int(kk), float(logp_sorted[kk - 1])


class Scan:
    """One scan of residualised G (L x n) against residualised Y (genes x n)."""
    def __init__(self, Gres, Yn64, df, trans, inter, loc_family, loc_kind, return_pairs=False):
        """Gres: L x n residualised genotype (float64); Yn64: genes x n residualised expression, rows scaled to unit norm (float64)."""
        self.df = df
        Gn, self.gnorm = normalise_rows(np.asarray(Gres, np.float64))
        self.Gn64, self.Yn64 = Gn, Yn64
        self.Gn = Gn.astype(np.float32); self.Yn = Yn64.astype(np.float32)
        self.trans = trans  # L x G bool, True = tested
        self.inter = inter  # L x G bool
        self.fam = loc_family; self.kind = loc_kind
        self.return_pairs = return_pairs

    def run(self):
        L, Gc = self.trans.shape
        df = self.df
        R = self.Gn @ self.Yn.T
        np.multiply(R, R, out=R)           # r^2 (float32)
        np.multiply(R, self.trans, out=R)  # masked tests -> 0
        m = int(np.count_nonzero(self.trans))
        n_masked = L * Gc - m
        m_inter = int(np.count_nonzero(self.trans & self.inter))
        # --- bit-bin histogram of r^2 (float32 top 16 bits)
        cnt = np.zeros(1 << 15, np.int64)
        step = max(1, 40_000_000 // Gc)
        for a in range(0, L, step):
            b = (R[a:a + step].view(np.int32) >> 16).ravel()
            cnt += np.bincount(b, minlength=1 << 15)
        cnt[0] -= n_masked
        ncum = np.cumsum(cnt[::-1])[::-1]  # ncum[b] = #entries with bin >= b
        def bin_of(r2):
            return (np.asarray(r2, np.float32).view(np.int32) >> 16).astype(np.int64)
        # --- BH bound from coarse bins (upper bound on N(p <= e))
        lp_edges = -EDGE_LOG10
        t_e = t_from_log10p_threshold(lp_edges, df)
        r2_e = np.where(np.isfinite(t_e), r2_from_t(t_e, df), 1.0)
        r2_e = np.clip(r2_e, 0, np.float32(1.0)).astype(np.float32)
        Nup = ncum[np.minimum(bin_of(r2_e), (1 << 15) - 1)].astype(float)
        mm = max(1, min(m, m_inter) if m_inter > 0 else m)
        # bin j between edge j (larger p) and edge j+1 (smaller p): satisfying k in that bin needs N(e_j) *0.05/mm > e_{j+1}-ish; use bound with outer edge
        e = 10.0 ** lp_edges
        g = 0.05 * Nup[:-1] / mm - e[1:]   # N(p<=e_j) upper bound vs the smaller edge e_{j+1}
        # a satisfying k with p_(k) in (e_{j+1}, e_j] needs p_(k) <= 0.05*k/mm <= 0.05*N(e_j)/mm
        jj = np.where(g > 0)[0]
        Pc = max(P_FLOOR, e[jj[0]] if len(jj) else 0.0)   # jj[0] = largest p edge still feasible
        # --- candidates
        t_c = t_from_log10p_threshold(np.log10(min(1.0, Pc * 1.01)), df)[0]
        r2c = np.float32(r2_from_t(t_c, df) * (1 - 1e-5))
        flat = np.flatnonzero(R >= r2c)
        rows = (flat // Gc).astype(np.int32); cols = (flat % Gc).astype(np.int32)
        del flat
        # exact float64 recompute
        rr = np.empty(len(rows))
        CH = 40_000
        for a in range(0, len(rows), CH):
            rr[a:a + CH] = np.einsum('ij,ij->i', self.Gn64[rows[a:a + CH]], self.Yn64[cols[a:a + CH]])
        rr = np.clip(rr, -1 + 1e-15, 1 - 1e-15)
        tt = rr * np.sqrt(df / (1 - rr * rr))
        lp = two_sided_log10p(tt, df)
        keep = lp <= np.log10(min(1.0, Pc * 1.01)) + 1e-12
        rows, cols, rr, tt, lp = rows[keep], cols[keep], rr[keep], tt[keep], lp[keep]
        o = np.argsort(lp, kind='stable')
        rows, cols, rr, tt, lp = rows[o], cols[o], rr[o], tt[o], lp[o]
        isinter = self.inter[rows, cols]
        out = {'n_tests': m, 'n_tests_inter': m_inter, 'P_candidate': Pc, 'n_candidates': int(len(rows)), 'df': df,
               'n_zero_var_loci': int((self.gnorm <= 1e-10).sum())}
        # --- lambda_GC: median r^2 among tested entries, exact from bins
        out['lambda_gc'] = self._lambda(R, cnt, n_masked, m, df)
        # --- thresholds, for the full trans family and for the inter-chromosomal family
        thr = {}
        sets = {'all': np.ones(len(lp), bool), 'inter': isinter}
        for name, sel in sets.items():
            mm_ = m if name == 'all' else m_inter
            lpx = lp[sel]
            k, cut = bh_exact(lpx, mm_)
            bonf = np.log10(0.05 / max(mm_, 1))
            hit = {'bh': np.arange(len(lpx)) < k,
                   'bonf': lpx <= bonf + 1e-12,
                   'p1e6': lpx <= -6 + 1e-12,
                   'p1e8': lpx <= -8 + 1e-12}
            thr[name] = (sel, hit, cut)
            out[f'{name}_bh_cut_log10p'] = cut
            out[f'{name}_bonf_log10p'] = bonf
        # --- per-locus hit vectors and counts
        pl = {}
        for name, (sel, hit, cut) in thr.items():
            idx = np.where(sel)[0]
            for t_ in THR_NAMES:
                h = idx[hit[t_]]
                v = np.bincount(rows[h], minlength=L).astype(np.int32)
                pl[f'{name}_{t_}'] = v
                out[f'{name}_hits_{t_}'] = int(len(h))
                out[f'{name}_loci_{t_}'] = int((v > 0).sum())
                out[f'{name}_genes_{t_}'] = int(len(np.unique(cols[h])))
                out[f'{name}_maxlocus_{t_}'] = int(v.max()) if L else 0
                if name == 'all':
                    for f in ('ALU', 'L1', 'SVA'): out[f'hits_{t_}_{f}'] = int(v[self.fam == f].sum())
                    for kd in ('INS', 'DEL'): out[f'hits_{t_}_{kd}'] = int(v[self.kind == kd].sum())
        # --- cumulative p-value histogram on the fixed log10 grid
        out['_hist'] = self._hist(cnt, ncum, lp, Pc, df)
        out['_perlocus'] = pl
        if self.return_pairs:
            sel, hit, cut = thr['all']
            out['_pairs'] = (rows, cols, rr, lp, int(hit['bh'].sum()))
        return out

    def _lambda(self, R, cnt, n_masked, m, df):
        # exact median of r^2 over tested entries via the bin holding it
        res = []
        tested = cnt.copy()
        cum = np.cumsum(tested)
        ranks = sorted({(m - 1) // 2, m // 2})
        vals = {}
        flatR = None
        for rk in ranks:
            b = int(np.searchsorted(cum, rk, side='right'))
            before = int(cum[b - 1]) if b > 0 else 0
            if b == 0:
                v = 0.0
            else:
                if flatR is None: flatR = R.reshape(-1)
                inb = flatR[(flatR.view(np.int32) >> 16) == b]
                v = float(np.partition(inb, rk - before)[rk - before])
            vals[rk] = v
        med = 0.5 * (vals[(m - 1) // 2] + vals[m // 2])
        t2 = med * df / (1 - med)
        p = 2 * special.stdtr(df, -np.sqrt(t2))
        return float(stats.chi2.isf(p, 1) / CHI_MED)

    def _hist(self, cnt, ncum, lp, Pc, df):
        """N(p <= 10**grid) for the fixed grid. Exact where p <= Pc (from float64 candidates), bin-interpolated above."""
        res = np.zeros(len(GRID), np.int64)
        tg = t_from_log10p_threshold(GRID, df)
        r2g = np.where(np.isfinite(tg), r2_from_t(tg, df), 1.0)
        lcut = np.log10(Pc)
        for i, g in enumerate(GRID):
            if g <= lcut:
                res[i] = int(np.searchsorted(lp, g + 1e-12, side='right'))
            else:
                r2 = np.float32(min(r2g[i], 1.0))
                b = int(np.int32(np.float32(r2).view(np.int32)) >> 16)
                lo = np.int32(b << 16).view(np.float32); hi = np.int32((b + 1) << 16).view(np.float32)
                fr = float((r2 - lo) / max(hi - lo, 1e-30))
                res[i] = int(round(ncum[min(b + 1, (1 << 15) - 1)] + (1 - fr) * cnt[b]))
        return res
