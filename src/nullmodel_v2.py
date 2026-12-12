"""Null model v2 (POST HOC revision of src/nullmodel.py; see derivation/null_model_v2.tex).

v2 replaces Layers 1 and 2 of v1 for the "perm" null by the law of the statistic under the
within-population permutation itself:

    r = S / D,   S = sum_i y_i g_pi(i),   D = || P (Pi g) ||,

where g is the raw dosage vector (values 0, 1, 2) of the locus, y the unit-norm residualised
expression vector of the gene, P the residual projector of the covariates and pi a uniform
permutation within each population (stratum). Because y lies in range(P), S is exactly a linear
permutation statistic in the raw dosage: its law depends on the locus only through the dosage
counts (n0, n1, n2) in each stratum. The tail of S is computed by a conditional (double)
saddlepoint approximation: labels drawn i.i.d. with the stratum's dosage frequencies,
conditioned on the stratum's counts (sampling without replacement), one-sided in each tail.
The denominator D varies a little under the permutation when C holds covariates that vary within
a population (sex, PCs); v2 uses its exact permutation mean and an approximate variance, and
integrates the tail over it by Gauss-Hermite quadrature (independence of S and D assumed).

The sum over ~83 million pairs is computed per locus by a control-variate estimator: a cheap
proxy tail for every gene (exact stratified mean and variance of S, Gaussian shape) plus the
saddlepoint-minus-proxy difference on a sample of genes drawn with probability proportional to
the proxy (deterministic seed). This is numerical integration of the analytic per-pair law over
pairs; no genotype vector is ever permuted or resampled against the expression matrix.

The variance layer (src/nullmodel.py functions are reused, not changed) is described in
derivation/null_model_v2.tex, section 5.
"""
from __future__ import annotations

import numpy as np
from scipy import special, stats

LOG_EPS = -1e30
VALS = np.array([0.0, 1.0, 2.0])


# --------------------------------------------------------------------------------------------
# exact stratified permutation moments of S = sum_i y_i g_pi(i)
# --------------------------------------------------------------------------------------------
def stratum_power_sums(X, strata):
    """For rows of X (k x n): per stratum, sum, centred sum of squares, centred 3rd and 4th power
    sums. Returns dict of arrays (k x S)."""
    out = {"s1": [], "c2": [], "c3": [], "c4": [], "n": []}
    for sl in strata:
        Z = X[:, sl]
        m = Z.mean(1, keepdims=True)
        D = Z - m
        D2 = D * D
        out["s1"].append(Z.sum(1))
        out["c2"].append(D2.sum(1))
        out["c3"].append((D2 * D).sum(1))
        out["c4"].append((D2 * D2).sum(1))
        out["n"].append(sl.stop - sl.start)
    res = {k: np.stack(v, 1) for k, v in out.items() if k != "n"}
    res["n"] = np.array(out["n"], dtype=np.float64)
    return res


def perm_cumulants(PG, PY, upto=3):
    """Exact mean, variance and third cumulant of S = sum_s sum_{i in s} y_i g_pi(i) under
    independent uniform permutations within strata. PG, PY: stratum_power_sums of loci (m x S)
    and genes (G x S). Returns (mean, var, k3) as (m x G) arrays.
    Within one stratum of size n with centred vectors a (locus) and b (gene):
      E  = n * abar * bbar,
      Var = A2 B2 / (n - 1),
      k3 = n A3 B3 / ((n - 1)(n - 2))   (A_k, B_k = centred power sums).
    Strata are independent, so cumulants add."""
    n = PG["n"]
    mean = (PG["s1"] / n) @ PY["s1"].T
    var = (PG["c2"] / (n - 1.0)) @ PY["c2"].T
    if upto < 3:
        return mean, var
    k3 = (PG["c3"] * (n / ((n - 1.0) * (n - 2.0)))) @ PY["c3"].T
    return mean, var, k3


def perm_k4(PG, PY):
    """Exact fourth cumulant of S, summed over strata (Lemma 2 of v1 per stratum, centred,
    unnormalised power sums). Returns m x G."""
    n = PG["n"]
    n2 = n * (n - 1.0)
    n3 = n2 * (n - 2.0)
    n4 = n3 * (n - 3.0)
    A2, A4 = PG["c2"], PG["c4"]
    B2, B4 = PY["c2"], PY["c4"]
    # E r^4 for a, b with zero sum: sum over patterns with power sums p2, p4 (unnormalised)
    # {4}: A4 B4 / n ; {2,2}: 3 (A2^2 - A4)(B2^2 - B4)/n2 ; {3,1}: 4 A4 B4 / n2 ;
    # {2,1,1}: 6 (2A4 - A2^2)(2B4 - B2^2)/n3 ; {1,1,1,1}: (3A2^2 - 6A4)(3B2^2 - 6B4)/n4
    terms = [
        (A4, B4, 1.0 / n),
        (A2 ** 2 - A4, B2 ** 2 - B4, 3.0 / n2),
        (A4, B4, 4.0 / n2),
        (2 * A4 - A2 ** 2, 2 * B4 - B2 ** 2, 6.0 / n3),
        (3 * A2 ** 2 - 6 * A4, 3 * B2 ** 2 - 6 * B4, 1.0 / n4),
    ]
    m4 = sum((a * c) @ b.T for a, b, c in terms)
    # fourth cumulant per stratum = m4_s - 3 var_s^2 ; var_s = A2 B2/(n-1); sum over strata
    k4 = m4.copy()
    for s in range(len(n)):
        v = np.outer(A2[:, s], B2[:, s]) / (n[s] - 1.0)
        k4 -= 3.0 * v * v
    return k4


# --------------------------------------------------------------------------------------------
# conditional (double) saddlepoint for S, batch of pairs, path in t
# --------------------------------------------------------------------------------------------
class SaddlePath:
    """Saddlepoint tail of S for a batch of pairs along a path of tilts t.

    Y      : (P, n) gene vectors (samples ordered by stratum)
    counts : (P, S, 3) dosage counts per stratum (labels 0, 1, 2)
    strata : list of S slices
    For tilt t, per stratum s the labels are tilted to weights p_k exp(lam_k + t v_k y_i); lam
    solves sum_i pi_ik = n_k (the conditioning on the stratum's counts). The profile CGF is
    Khat(t) = sum_s [K_s(t, lam_s) - lam_s . n_s], its derivative is s(t) = sum_s sum_i pi_i.v y_i,
    and the Skovgaard (double saddlepoint) tail is
        P(S >= s(t)) ~ 1 - Phi(w) + phi(w) (1/u - 1/w),   t > 0,
        w = sign(t) sqrt(2 (t s(t) - Khat(t))),
        u = t sqrt(V(t)) sqrt(prod_s det H_s(t) / det H_s(0)),
    with H_s the lam-Hessian of stratum s and V the Schur complement of the full Hessian.
    """

    def __init__(self, Y, counts, strata):
        self.Y = np.asarray(Y, dtype=np.float64)
        self.cnt = np.asarray(counts, dtype=np.float64)
        self.strata = strata
        P, S, _ = self.cnt.shape
        self.P, self.S = P, S
        ns = self.cnt.sum(2)                                   # P x S
        self.ns = ns
        with np.errstate(divide="ignore"):
            self.logp = np.where(self.cnt > 0, np.log(self.cnt / ns[:, :, None]), LOG_EPS)
        ref = self.cnt.argmax(2)                               # reference label per (P, S)
        self.free = (self.cnt > 0)
        self.free[np.arange(P)[:, None], np.arange(S)[None, :], ref] = False
        self.lam = np.zeros((P, S, 3))
        self.ld0 = None

    def _stratum(self, s, t, lam):
        """Quantities of stratum s at tilt t (P,) and lam (P, 3)."""
        sl = self.strata[s]
        y = self.Y[:, sl]                                      # P x ns
        E = self.logp[:, s, None, :] + lam[:, None, :] + (t[:, None, None] * y[:, :, None]) * VALS
        mx = E.max(2, keepdims=True)
        W = np.exp(E - mx)
        Z = W.sum(2, keepdims=True)
        pi = W / Z                                             # P x ns x 3
        K = (np.log(Z[:, :, 0]) + mx[:, :, 0]).sum(1)
        g = pi.sum(1) - self.cnt[:, s, :]                      # gradient in lam
        H = np.einsum("pik,kl->pkl", pi, np.eye(3)) - np.einsum("pik,pil->pkl", pi, pi)
        mv = pi @ VALS                                         # P x ns, E[v | i]
        s_t = (mv * y).sum(1)
        m2 = pi @ (VALS ** 2)
        Ktt = ((m2 - mv ** 2) * y * y).sum(1)
        Ktl = np.einsum("pik,pi->pk", pi * (VALS[None, None, :] - mv[:, :, None]), y)
        return K, g, H, s_t, Ktt, Ktl

    def _free_solve(self, s, H, b):
        """Solve H x = b on the free coordinates of stratum s (others: x = 0)."""
        f = self.free[:, s, :]
        Hm = np.where(f[:, :, None] & f[:, None, :], H, 0.0) + np.where(~f, 1.0, 0.0)[:, :, None] * np.eye(3)
        bm = np.where(f, b, 0.0)
        return np.linalg.solve(Hm, bm[:, :, None])[:, :, 0], Hm

    def eval(self, t, newton=4, tol=1e-10):
        """Solve lam at tilt t (array P), warm-started from the last solution; return dict."""
        out = dict(Khat=np.zeros(self.P), s=np.zeros(self.P), V=np.zeros(self.P), LD=np.zeros(self.P))
        for s in range(self.S):
            lam = self.lam[:, s, :].copy()
            for it in range(newton):
                K, g, H, s_t, Ktt, Ktl = self._stratum(s, t, lam)
                step, _ = self._free_solve(s, H, g)
                lam = lam - step
                if np.max(np.abs(np.where(self.free[:, s, :], g, 0.0))) < tol:
                    break
            K, g, H, s_t, Ktt, Ktl = self._stratum(s, t, lam)
            self.lam[:, s, :] = lam
            x, Hm = self._free_solve(s, H, Ktl)
            out["Khat"] += K - (lam * self.cnt[:, s, :]).sum(1)
            out["s"] += s_t
            out["V"] += Ktt - (np.where(self.free[:, s, :], Ktl, 0.0) * x).sum(1)
            out["LD"] += np.linalg.slogdet(Hm)[1]
            out.setdefault("gmax", 0.0)
            out["gmax"] = max(out["gmax"], float(np.max(np.abs(np.where(self.free[:, s, :], g, 0.0)))))
        return out

    def reset(self):
        self.lam[:] = 0.0

    def path(self, taus, sd):
        """Tilts t = tau / sd for each tau in taus (both signs). Returns s (P x 2T) and log tail
        (P x 2T): for t > 0 log P(S >= s), for t < 0 log P(S <= s)."""
        sd = np.broadcast_to(np.asarray(sd, dtype=np.float64), (self.P,))
        self.reset()
        z = self.eval(np.zeros(self.P))
        LD0 = z["LD"]
        K0 = z["Khat"]
        res_s, res_lp = [], []
        for sign in (1.0, -1.0):
            self.reset()
            ss, lps = [], []
            for tau in taus:
                t = sign * tau / sd
                o = self.eval(t)
                Kh = o["Khat"] - K0
                w2 = np.maximum(2.0 * (t * o["s"] - Kh), 0.0)
                w = np.sign(t) * np.sqrt(w2)
                u = t * np.sqrt(np.maximum(o["V"], 1e-300)) * np.exp(0.5 * (o["LD"] - LD0))
                ss.append(o["s"])
                lps.append(lr_logtail(np.abs(w), np.abs(u)))
            res_s.append(np.stack(ss, 1))
            res_lp.append(np.stack(lps, 1))
        return res_s[0], res_lp[0], res_s[1], res_lp[1]


# --------------------------------------------------------------------------------------------
# fast engine: compressed gene vectors, reference label first, closed-form 2 x 2 algebra
# --------------------------------------------------------------------------------------------
def compress_gene(y, strata, kx=10, nb=10, return_index=False):
    """Weighted point representation of one gene vector, stratum by stratum: the kx largest and
    kx smallest values of the stratum are kept exactly (weight 1); the middle values are cut into
    nb groups of consecutive order statistics and each group is replaced by two points at
    mean +- sd with half the group's weight (keeps the group's mean and variance).
    Strata with at most 2 kx + 2 nb samples are kept exactly. Returns (values, weights) with the
    same length for every gene: sum over strata of min(ns, 2 kx + 2 nb)."""
    vals, wts, idx = [], [], []
    for sl in strata:
        o = np.argsort(y[sl], kind="stable")
        z = y[sl][o]
        ns = len(z)
        if ns <= 2 * kx + 2 * nb:
            vals.append(z)
            wts.append(np.ones(ns))
            idx.append(sl.start + o)
            continue
        idx.append(np.concatenate([sl.start + o[:kx], sl.start + o[ns - kx:], np.full(2 * nb, -1)]))
        mid = z[kx:ns - kx]
        groups = np.array_split(mid, nb)
        mv, wv = [z[:kx], z[ns - kx:]], [np.ones(kx), np.ones(kx)]
        for g in groups:
            m = g.mean()
            sdv = g.std()
            mv.append(np.array([m - sdv, m + sdv]))
            wv.append(np.full(2, len(g) / 2.0))
        vals.append(np.concatenate(mv))
        wts.append(np.concatenate(wv))
    if return_index:
        return np.concatenate(vals), np.concatenate(wts), np.concatenate(idx)
    return np.concatenate(vals), np.concatenate(wts)


def compressed_layout(strata, kx=10, nb=10):
    out, st = [], 0
    for sl in strata:
        ns = sl.stop - sl.start
        k = ns if ns <= 2 * kx + 2 * nb else 2 * kx + 2 * nb
        out.append(slice(st, st + k))
        st += k
    return out


class FastSaddle:
    """Same approximation as SaddlePath, faster: per stratum the labels are re-ordered so that the
    label with the largest count is the reference (lam = 0); the two other labels are free
    (frozen at probability 0 if their count is 0). Gene vectors may be compressed (weights w).

    Y, Wt : (P, npts) values and weights; counts (P, S, 3); strata: slices over points."""

    def __init__(self, Y, Wt, counts, strata):
        self.Y = np.asarray(Y, dtype=np.float64)
        self.W = np.asarray(Wt, dtype=np.float64)
        cnt = np.asarray(counts, dtype=np.float64)
        P, S, _ = cnt.shape
        self.P, self.S, self.strata = P, S, strata
        order = np.argsort(-cnt, axis=2, kind="stable")          # reference first
        self.v = np.take_along_axis(np.broadcast_to(VALS, cnt.shape), order, 2)   # (P,S,3)
        c = np.take_along_axis(cnt, order, 2)
        ns = c.sum(2)
        self.n1 = c[:, :, 1]
        self.n2 = c[:, :, 2]
        with np.errstate(divide="ignore"):
            self.lp = np.where(c > 0, np.log(np.maximum(c, 1e-300) / ns[:, :, None]), LOG_EPS)
        self.f1 = c[:, :, 1] > 0
        self.f2 = c[:, :, 2] > 0
        self.lam = np.zeros((P, S, 2))
        self.lam_prev = None

    def _eval(self, s, t, lam):
        sl = self.strata[s]
        y = self.Y[:, sl]
        w = self.W[:, sl]
        v = self.v[:, s, :]
        ty = t[:, None] * y
        e0 = self.lp[:, s, 0, None] + ty * v[:, 0, None]
        e1 = self.lp[:, s, 1, None] + lam[:, 0, None] + ty * v[:, 1, None]
        e2 = self.lp[:, s, 2, None] + lam[:, 1, None] + ty * v[:, 2, None]
        mx = np.maximum(np.maximum(e0, e1), e2)
        x0 = np.exp(e0 - mx)
        x1 = np.exp(e1 - mx)
        x2 = np.exp(e2 - mx)
        Z = x0 + x1 + x2
        iz = 1.0 / Z
        p1 = x1 * iz
        p2 = x2 * iz
        wp1 = w * p1
        wp2 = w * p2
        K = (w * (np.log(Z) + mx)).sum(1)
        g1 = wp1.sum(1) - self.n1[:, s]
        g2 = wp2.sum(1) - self.n2[:, s]
        h12 = -(wp1 * p2).sum(1)
        h11 = g1 + self.n1[:, s] - (wp1 * p1).sum(1)
        h22 = g2 + self.n2[:, s] - (wp2 * p2).sum(1)
        # E[v | i] relative to the reference label value
        d1 = v[:, 1, None] - v[:, 0, None]
        d2 = v[:, 2, None] - v[:, 0, None]
        mv = p1 * d1 + p2 * d2                                   # (P, n)
        wy = w * y
        s_t = (wy * mv).sum(1) + v[:, 0] * (wy.sum(1))
        m2 = p1 * d1 * d1 + p2 * d2 * d2
        Ktt = (wy * y * (m2 - mv * mv)).sum(1)
        k1 = (wy * p1 * (d1 - mv)).sum(1)
        k2 = (wy * p2 * (d2 - mv)).sum(1)
        # freeze labels with zero count
        f1, f2 = self.f1[:, s], self.f2[:, s]
        g1 = np.where(f1, g1, 0.0)
        g2 = np.where(f2, g2, 0.0)
        k1 = np.where(f1, k1, 0.0)
        k2 = np.where(f2, k2, 0.0)
        h11 = np.where(f1, h11, 1.0)
        h22 = np.where(f2, h22, 1.0)
        h12 = np.where(f1 & f2, h12, 0.0)
        return K, g1, g2, h11, h12, h22, s_t, Ktt, k1, k2

    def eval(self, t, newton=2):
        tot = dict(Khat=np.zeros(self.P), s=np.zeros(self.P), V=np.zeros(self.P), LD=np.zeros(self.P),
                   gmax=0.0)
        for s in range(self.S):
            lam = self.lam[:, s, :]
            for it in range(newton + 1):
                K, g1, g2, h11, h12, h22, s_t, Ktt, k1, k2 = self._eval(s, t, lam)
                det = h11 * h22 - h12 * h12
                if it == newton:
                    break
                with np.errstate(divide="ignore", invalid="ignore"):
                    step = np.stack([(h22 * g1 - h12 * g2) / det, (h11 * g2 - h12 * g1) / det], 1)
                step = np.where(np.isfinite(step), np.clip(step, -20.0, 20.0), 0.0)
                lam = lam - step
            self.lam[:, s, :] = lam
            # first-order correction of s for the remaining gradient
            det = np.where(det > 1e-300, det, 1e-300)
            x1 = (h22 * k1 - h12 * k2) / det
            x2 = (h11 * k2 - h12 * k1) / det
            tot["Khat"] += K - lam[:, 0] * self.n1[:, s] - lam[:, 1] * self.n2[:, s]
            tot["s"] += s_t - (x1 * g1 + x2 * g2)
            tot["V"] += Ktt - (k1 * x1 + k2 * x2)
            tot["LD"] += np.log(np.maximum(det, 1e-300))
            tot["gmax"] = max(tot["gmax"], float(np.max(np.abs(np.concatenate([g1, g2])))))
        return tot

    def path(self, taus, sd, newton=2):
        """As SaddlePath.path; also returns w along the path. Warm start by linear extrapolation
        of lam in tau."""
        sd = np.broadcast_to(np.asarray(sd, dtype=np.float64), (self.P,))
        self.lam[:] = 0.0
        z = self.eval(np.zeros(self.P), newton=1)
        LD0, K0 = z["LD"], z["Khat"]
        self.mean0 = z["s"].copy()
        self.var0 = np.maximum(z["V"], 1e-300)
        res = []
        self.gmax = 0.0
        for sign in (1.0, -1.0):
            self.lam[:] = 0.0
            prev = [np.zeros_like(self.lam), 0.0]
            ss, lps, ws = [], [], []
            for k, tau in enumerate(taus):
                if k >= 1:
                    # extrapolate lam linearly in tau from the last two points
                    lam_now = self.lam.copy()
                    slope = (lam_now - prev[0]) / max(taus[k - 1] - prev[1], 1e-12)
                    prev = [lam_now, taus[k - 1]]
                    self.lam += slope * (tau - taus[k - 1])
                t = sign * tau / sd
                o = self.eval(t, newton=newton)
                self.gmax = max(self.gmax, o["gmax"])
                Kh = o["Khat"] - K0
                w = np.sqrt(np.maximum(2.0 * (t * o["s"] - Kh), 0.0))
                u = np.abs(t) * np.sqrt(np.maximum(o["V"], 1e-300)) * np.exp(0.5 * (o["LD"] - LD0))
                ss.append(o["s"])
                ws.append(w)
                lps.append(lr_logtail(w, u))
            res.append(sanitize_path(np.stack(ss, 1), np.stack(lps, 1), np.stack(ws, 1), sign))
        return res


def sanitize_path(s, lp, w, sign):
    """Cut a saddlepoint path at its first numerically invalid point (non-finite values, or s, w
    not increasing / log P not decreasing along the path in the tail direction) and continue it
    linearly in (s, w) from its last two valid points, with log P - log Phibar(w) held: the same
    rule path_logtail uses beyond the end of a path. At large tilts the Newton solve for lambda can
    fail; this keeps such pairs on the extrapolation instead of on garbage values."""
    P, T = s.shape
    x = sign * s
    ok = np.isfinite(x) & np.isfinite(lp) & np.isfinite(w) & (w > 0)
    ok[:, 1:] &= (np.diff(x, axis=1) > 0) & (np.diff(w, axis=1) > 0) & (np.diff(lp, axis=1) < 0)
    ok = np.logical_and.accumulate(ok, axis=1)
    nv = ok.sum(1)
    bad = np.nonzero(nv < T)[0]
    if len(bad) == 0:
        return s, lp, w
    s, lp, w = s.copy(), lp.copy(), w.copy()
    for p in bad:
        k = int(nv[p])
        if k < 2:
            # fewer than two valid points: Gaussian continuation from the first point
            k = max(k, 1)
            x0 = x[p, 0] if np.isfinite(x[p, 0]) else 0.0
            w0 = w[p, 0] if np.isfinite(w[p, 0]) and w[p, 0] > 0 else 0.25
            dx, dw, dl = max(abs(x0) / max(w0, 1e-3), 1e-6) * 0.25, 0.25, 0.0
            x[p, 0], w[p, 0] = x0, w0
            lp[p, 0] = special.log_ndtr(-w0)
        else:
            dx = x[p, k - 1] - x[p, k - 2]
            dw = w[p, k - 1] - w[p, k - 2]
            dl = lp[p, k - 1] - special.log_ndtr(-w[p, k - 1])
        steps = np.arange(1, T - k + 1)
        x[p, k:] = x[p, k - 1] + steps * dx
        w[p, k:] = w[p, k - 1] + steps * dw
        lp[p, k:] = special.log_ndtr(-w[p, k:]) + dl
        s[p] = sign * x[p]
    return s, lp, w


def hypergeom_label_probs(cnt_s, k):
    """Joint probabilities of the labels of k distinct samples of one stratum under a uniform
    permutation of the stratum's labels (sampling without replacement). cnt_s: (P, 3).
    Returns list of (labels tuple, prob array P)."""
    import itertools
    ns = cnt_s.sum(1)
    out = []
    for lab in itertools.product(range(3), repeat=k):
        pr = np.ones(cnt_s.shape[0])
        c = cnt_s.copy()
        rem = ns.copy()
        for a in lab:
            pr = pr * np.maximum(c[:, a], 0.0) / np.maximum(rem, 1.0)
            c[:, a] -= 1.0
            rem = rem - 1.0
        out.append((lab, pr))
    return out


def conditioned_tails(Yc, Wc, idx_pts, stratum_of_pt, counts, layout, s_up, s_dn, taus, sd,
                      newton=2, return_combos=False):
    """Tail of S with the labels of k chosen gene points (one exact sample each, weight 1)
    enumerated exactly and the remaining samples handled by the saddlepoint.

    Yc, Wc  : (P, npts) compressed gene values and weights
    idx_pts : (P, k) indices (into the point arrays) of the conditioned samples (weight-1 points)
    stratum_of_pt : (npts,) stratum index of each point
    counts  : (P, S, 3) dosage counts per stratum
    s_up, s_dn : (P, Q) thresholds; returns log P(S >= s_up) and log P(S <= s_dn).
    """
    import itertools
    P, k = idx_pts.shape
    S = counts.shape[1]
    combos = list(itertools.product(range(3), repeat=k))
    # probability of each combo: sequential draws without replacement within strata
    probs = np.ones((P, len(combos)))
    cnts = np.repeat(counts[:, None, :, :], len(combos), axis=1).copy()      # (P, C, S, 3)
    shift = np.zeros((P, len(combos)))
    rows = np.arange(P)
    for ci, lab in enumerate(combos):
        for kk, a in enumerate(lab):
            st = stratum_of_pt[idx_pts[:, kk]]
            c = cnts[rows, ci, st, a]
            tot = cnts[rows, ci, st, :].sum(1)
            probs[:, ci] *= np.maximum(c, 0.0) / np.maximum(tot, 1.0)
            cnts[rows, ci, st, a] = c - 1.0
            shift[:, ci] += VALS[a] * Yc[rows, idx_pts[:, kk]]
    ok = probs > 0
    pi_, ci_ = np.nonzero(ok)
    Yb = Yc[pi_]
    Wb = Wc[pi_].copy()
    for kk in range(k):
        Wb[np.arange(len(pi_)), idx_pts[pi_, kk]] = 0.0
    cb = np.maximum(cnts[pi_, ci_], 0.0)
    fs = FastSaddle(Yb, Wb, cb, layout)
    # sd of the remainder: reuse the pair's sd (only sets the tilt scale of the path)
    up_, dn_ = fs.path(taus, sd[pi_], newton=newton)
    sh = shift[pi_, ci_][:, None]
    lu, ld = both_sided_logtail(up_, dn_, fs.mean0, np.sqrt(fs.var0), s_up[pi_] - sh, s_dn[pi_] - sh)
    lw = np.log(probs[pi_, ci_])[:, None]
    out_u = np.full((P, s_up.shape[1]), -np.inf)
    out_d = np.full((P, s_dn.shape[1]), -np.inf)
    np.logaddexp.at(out_u, pi_, lu + lw)
    np.logaddexp.at(out_d, pi_, ld + lw)
    if return_combos:
        return out_u, out_d, fs.gmax, dict(pair=pi_, combo=ci_, combos=combos, lu=lu, ld=ld,
                                           prob=probs[pi_, ci_])
    return out_u, out_d, fs.gmax


def path_logtail(s_path, lp_path, w_path, s_query, upper=True, smax=None):
    """log tail at thresholds s_query (P x Q) from a saddlepoint path. Interpolates w(s) and
    delta(s) = log P - log Phibar(w) linearly in s (both are smooth); beyond the last point, w is
    extrapolated linearly and delta held. Thresholds at or beyond the support bound smax give
    -inf."""
    P, T = s_path.shape
    sgn = 1.0 if upper else -1.0
    x = sgn * s_path
    x = np.maximum.accumulate(x, axis=1)
    q = sgn * s_query
    lphi = special.log_ndtr(-w_path)
    dl = lp_path - lphi
    out = np.empty(q.shape)
    for p in range(P):
        xp = x[p]
        wq = np.interp(q[p], xp, w_path[p])
        dq = np.interp(q[p], xp, dl[p])
        hi = q[p] > xp[-1]
        if hi.any():
            sl = (w_path[p, -1] - w_path[p, -2]) / max(xp[-1] - xp[-2], 1e-12)
            wq[hi] = w_path[p, -1] + sl * (q[p][hi] - xp[-1])
        val = special.log_ndtr(-wq) + dq
        lo = q[p] < xp[0]
        if lo.any():
            val[lo] = np.log(np.maximum(1e-300, special.ndtr(-wq[lo])))
        if smax is not None:
            val[q[p] >= smax[p]] = -np.inf
        out[p] = val
    return out


# tilt grid (in units of 1/sd of S). The upper end 300 lets the path reach the bounded (short) side
# of the law near its support bound; with 14 as upper end the short-side tail was extrapolated and
# overpredicted up to 1e6-fold at n = 87 (synthetic exact test, scripts/60_test_saddle.py).
DEFAULT_TAUS = np.geomspace(0.25, 300.0, 30)


def both_sided_logtail(up, dn, mean, sd, q_up, q_dn):
    """log P(S >= q_up) and log P(S <= q_dn) from the two saddlepoint paths of one pseudo-pair
    set. A query beyond the first point of its own path uses that path; a query on the far side of
    the mean (beyond the first point of the opposite path) uses one minus the opposite tail; a
    query between the two first points (|z| < ~0.25) uses the Gaussian law with the exact mean and
    variance."""
    from scipy import stats as st
    (su, lpu, wu), (sdn, lpd, wd) = up, dn
    mean = mean[:, None]
    sd = sd[:, None]
    # upper queries
    a = path_logtail(su, lpu, wu, q_up, True)
    b = path_logtail(sdn, lpd, wd, q_up, False)              # log P(S <= q_up)
    g = st.norm.logsf((q_up - mean) / sd)
    lu = np.where(q_up >= su[:, :1], a,
                  np.where(q_up <= sdn[:, :1], np.log1p(-np.minimum(np.exp(b), 1.0 - 1e-16)), g))
    # lower queries
    a2 = path_logtail(sdn, lpd, wd, q_dn, False)
    b2 = path_logtail(su, lpu, wu, q_dn, True)               # log P(S >= q_dn)
    g2 = st.norm.logcdf((q_dn - mean) / sd)
    ld = np.where(q_dn <= sdn[:, :1], a2,
                  np.where(q_dn >= su[:, :1], np.log1p(-np.minimum(np.exp(b2), 1.0 - 1e-16)), g2))
    return lu, ld


def lr_logtail(w, u):
    """log of Lugannani-Rice 1 - Phi(w) + phi(w)(1/u - 1/w) for w, u > 0, stable for large w:
    phi(w) [erfcx(w/sqrt2) sqrt(pi/2) + 1/u - 1/w]."""
    w = np.maximum(w, 1e-8)
    mills = special.erfcx(w / np.sqrt(2.0)) * np.sqrt(np.pi / 2.0)
    br = mills + 1.0 / np.maximum(u, 1e-300) - 1.0 / w
    br = np.maximum(br, 1e-300)
    return -0.5 * w * w - 0.5 * np.log(2 * np.pi) + np.log(br)


def interp_tail(s_path, lp_path, s_query, upper=True, smax=None):
    """Interpolate log tail along each pair's path at thresholds s_query (P x Q). Monotone in s.
    Beyond the last path point: linear extrapolation in s of log P (slope of the last segment);
    beyond smax (support bound): -inf."""
    P, T = s_path.shape
    out = np.empty(s_query.shape)
    for p in range(P):
        x = s_path[p] if upper else -s_path[p]
        y = lp_path[p]
        q = s_query[p] if upper else -s_query[p]
        # enforce monotone increasing x
        x = np.maximum.accumulate(x)
        val = np.interp(q, x, y)
        hi = q > x[-1]
        if hi.any():
            slope = (y[-1] - y[-2]) / max(x[-1] - x[-2], 1e-12)
            val[hi] = y[-1] + slope * (q[hi] - x[-1])
        lo = q < x[0]
        if lo.any():
            val[lo] = y[0]
        if smax is not None:
            bound = smax[p] if upper else smax[p]
            val[q >= bound] = -np.inf
        out[p] = val
    return out


# --------------------------------------------------------------------------------------------
# data for one arm and rung
# --------------------------------------------------------------------------------------------
def load_arm_rung(root, arm, rung):
    """Inputs of the v2 predictor. Samples are re-ordered so that strata (populations) are
    contiguous. Raw dosages come from data/work/mei_dosage.npy (checked: residualising them on
    C.npy reproduces G.npy to 1e-7)."""
    import json
    import os
    import pandas as pd
    # TEQ_INPUTS=stage2b_inputs reads the corrected-K bundles (scripts/54_kfix.py); default stage2_inputs.
    d = os.path.join(root, "data", "work", os.environ.get("TEQ_INPUTS", "stage2_inputs"), arm, rung)
    meta = json.load(open(os.path.join(d, "meta.json")))
    Y = np.load(os.path.join(d, "Y.npy")).astype(np.float64)
    C = np.load(os.path.join(d, "C.npy")).astype(np.float64)
    loci = pd.read_csv(os.path.join(d, "loci.tsv"), sep="\t", dtype={"chr": str})
    genes = pd.read_csv(os.path.join(d, "genes.tsv"), sep="\t", dtype={"chr": str})
    extra = None
    gkeep = np.ones(len(genes), dtype=bool)
    if rung in ("R6a", "R6b"):
        gkeep = genes["keep_R6a"].values == 1
    if rung == "R6b":
        z = np.load(os.path.join(d, "excluded_pairs_R6b.npz"), allow_pickle=False)
        pm = np.unpackbits(z["packed_mask"], axis=1)[:, : int(z["shape"][1])].astype(bool)
        pm = pm[:, gkeep]
        extra = [np.nonzero(pm[j])[0] for j in range(pm.shape[0])]
    Y = Y[gkeep]
    genes = genes[gkeep].reset_index(drop=True)
    samples = list(meta["sample_order"])
    st = pd.read_csv(os.path.join(root, "results", "stage1", "samples.tsv"), sep="\t").set_index("sample")
    pop = st.loc[samples, "pop"].astype(str).values
    ids = pd.read_csv(os.path.join(root, "data", "work", "mei_loci_ids.tsv"), sep="\t")["id"].values
    smp = pd.read_csv(os.path.join(root, "data", "work", "mei_samples.tsv"), sep="\t")["sample"].values
    rowi = {k: i for i, k in enumerate(ids)}
    coli = {k: i for i, k in enumerate(smp)}
    li = np.array([rowi[x] for x in loci["id"]])
    si = np.array([coli[x] for x in samples])
    dos = np.load(os.path.join(root, "data", "work", "mei_dosage.npy"), mmap_mode="r")
    Graw = np.asarray(dos[li][:, si]).astype(np.float64)
    order = np.argsort(pop, kind="stable")
    pops = list(np.unique(pop))
    strata, s0 = [], 0
    for p in pops:
        k = int((pop == p).sum())
        strata.append(slice(s0, s0 + k))
        s0 += k
    Yo = Y[:, order]
    Yo = Yo - Yo.mean(1, keepdims=True)
    Yo = Yo / np.linalg.norm(Yo, axis=1, keepdims=True)
    return dict(arm=arm, rung=rung, meta=meta, Graw=Graw[:, order], Yu=Yo, C=C[order], pop=pop[order],
                pops=pops, strata=strata, loci=loci, genes=genes, extra=extra, df=int(meta["df"]),
                n=int(meta["n"]))


def denominator_moments(Graw, C, strata):
    """Exact permutation mean and approximate variance of D^2 = ||P Pi g||^2 under independent
    uniform permutations within strata. D^2 = ||g||^2 - ||X||^2 with X = Q' Pi g (Q orthonormal
    basis of C). X has exact mean m = sum_s gbar_s U_s and covariance
    Sigma = sum_s c_s M_s (c_s = SS_g,s/(n_s - 1), M_s = within-stratum scatter of the rows of Q,
    U_s = sum_{i in s} Q_i). Var ||X||^2 is taken from a Gaussian X: 2 tr Sigma^2 + 4 m' Sigma m."""
    Q, _ = np.linalg.qr(C)
    S = len(strata)
    U = np.stack([Q[sl].sum(0) for sl in strata])                     # S x k
    Ms = []
    for sl in strata:
        Z = Q[sl] - Q[sl].mean(0)
        Ms.append(Z.T @ Z)
    Ms = np.stack(Ms)                                                  # S x k x k
    trM = np.einsum("skk->s", Ms)
    TMM = np.einsum("sab,tba->st", Ms, Ms)                             # tr(M_s M_t)
    UMU = np.einsum("ua,sab,vb->suv", U, Ms, U)                        # U_u' M_s U_v
    PG = stratum_power_sums(Graw, strata)
    gbar = PG["s1"] / PG["n"]
    c = PG["c2"] / (PG["n"] - 1.0)
    m = gbar @ U                                                       # m_j (m x k)
    g2 = (Graw ** 2).sum(1)
    EX2 = c @ trM + (m * m).sum(1)
    ED2 = g2 - EX2
    trS2 = np.einsum("js,st,jt->j", c, TMM, c)
    mSm = np.einsum("js,suv,ju,jv->j", c, UMU, gbar, gbar)
    VD2 = np.maximum(2.0 * trS2 + 4.0 * mSm, 0.0)
    return ED2, VD2, PG


def denominator_gamma(Graw, C, strata):
    """gamma_j = tr Sigma_j / A_j: the covariate share of the within-stratum dosage variance
    (Sigma_j: permutation covariance of X = Q' Pi g; A_j = sum_s A_2,s). Under a uniform rotation of
    the within-stratum centred dosage vector, E[D^2 | S] = E D^2 + gamma_j ((S - E S)^2 - Var S) / B_2
    (B_2 = sum_s B_2,s of the gene): a large |S| leaves less of the fixed norm of the permuted
    vector for the covariate directions, so D is larger when |S| is. Treating S and D as
    independent overstates the tail when the covariates take a sizeable share (EUR R4-R6b, 43
    covariates: by about 10% at 1e-6 and 20-35% at 1e-8)."""
    Q, _ = np.linalg.qr(C)
    trM = np.array([((Q[sl] - Q[sl].mean(0)) ** 2).sum() for sl in strata])
    PG = stratum_power_sums(Graw, strata)
    c = PG["c2"] / (PG["n"] - 1.0)
    A = PG["c2"].sum(1)
    return (c @ trM) / np.maximum(A, 1e-300)


def dependent_thresholds(rc, D2n, mu_S, var_S, B2, gam):
    """Thresholds on S for |S| > r_c D with E[D^2 | S] = D2' + gamma ((S - mu)^2) / B2, where
    D2' = D2n - gamma Var S / B2 (D2n: the Gauss-Hermite nodes of D^2). Solves the quadratic
    (u + mu)^2 = r_c^2 (D2' + k' u^2), u = S - mu, k' = gamma / B2. rc: (T,), D2n: (P, 5);
    mu_S, var_S, B2, gam: (P,). Returns s_up, s_dn as (P, T*5)."""
    P = D2n.shape[0]
    kp = (gam / B2)[:, None, None]
    d2 = np.maximum(D2n[:, None, :] - (gam * var_S / B2)[:, None, None], 1e-6 * D2n[:, None, :])
    r2 = (rc ** 2)[None, :, None]
    k = np.minimum(r2 * kp, 0.5)
    mu = mu_S[:, None, None]
    root = np.sqrt(k * mu * mu + (1.0 - k) * r2 * d2)
    up = mu + (-mu + root) / (1.0 - k)
    dn = mu + (-mu - root) / (1.0 - k)
    return up.reshape(P, -1), dn.reshape(P, -1)


def gh_nodes(k=5):
    x, w = np.polynomial.hermite.hermgauss(k)
    return x * np.sqrt(2.0), w / np.sqrt(np.pi)


def support_bounds(y, counts, strata):
    """Exact max and min of S = sum_i y_i g_pi(i) over within-stratum permutations (rearrangement:
    2s on the largest values, then 1s). y: (P, n) raw-order gene vectors, counts (P, S, 3)."""
    P = y.shape[0]
    smax = np.zeros(P)
    smin = np.zeros(P)
    for s, sl in enumerate(strata):
        z = np.sort(y[:, sl], axis=1)
        ns = z.shape[1]
        cs = np.concatenate([np.zeros((P, 1)), np.cumsum(z, 1)], 1)    # prefix sums
        n1 = counts[:, s, 1].astype(int)
        n2 = counts[:, s, 2].astype(int)
        r = np.arange(P)
        top2 = cs[:, ns] - cs[r, ns - n2]
        top1 = cs[r, ns - n2] - cs[r, ns - n2 - n1]
        bot2 = cs[r, n2]
        bot1 = cs[r, n2 + n1] - cs[r, n2]
        smax += 2 * top2 + top1
        smin += 2 * bot2 + bot1
    return smax, smin


# --------------------------------------------------------------------------------------------
# the v2 predictor of the mean count (per locus, all thresholds of a grid)
# --------------------------------------------------------------------------------------------
def default_grid(n_tests):
    tail = np.logspace(-14, -3, 45)
    mid = np.logspace(-3, np.log10(0.05), 9)[1:]
    med = np.linspace(0.25, 0.75, 21)
    fixed = [1e-6, 1e-8, 0.05 / n_tests]
    return np.unique(np.concatenate([tail, mid, med, fixed]))


class PermMeanV2:
    """Expected count of the within-population permutation null, per locus and threshold.

    For each pair: S = sum_i y_i g_pi(i), exact stratified mean mu_S, variance var_S;
    D^2 with exact mean ED2 and approximate variance VD2.
    proxy q_jg(p): r = mu_S/sqrt(ED2) + sigma~ U, U^2 ~ Beta(1/2, nu/2) scaled to variance
                   var_S/ED2 (two moments, symmetric), from a (mu, sigma~) cell table;
    exact  P_jg(p): conditional saddlepoint of S with the label of the gene's most extreme sample
                   enumerated exactly (k = 1), both tails, averaged over 5 Gauss-Hermite nodes of
                   D^2;
    lam_j(p) = sum_g q_jg(p) + (1/M) sum_{m} (P - q)_{j g_m}(p) / pi_{j g_m}
    with genes g_m drawn with replacement with probability pi_jg (control variate / importance
    sampling over pairs). Returns per-locus arrays and the estimator's standard error."""

    def __init__(self, data, mask, grid, nu, M=48, seed=20261211, kx=10, nb=10, taus=None,
                 mu_step=5e-4, sig_step=5e-3, verbose=True, anchors=None):
        self.d = data
        self.mask = mask
        self.grid = np.asarray(grid)
        self.nu = nu
        self.M = M
        self.seed = seed
        self.kx, self.nb = kx, nb
        self.taus = DEFAULT_TAUS if taus is None else taus
        self.mu_step, self.sig_step = mu_step, sig_step
        self.verbose = verbose
        g = np.asarray(grid)
        if anchors is None:
            anchors = [x for x in np.logspace(-14, -3, 12)] + [1e-6, 1e-8, float(g[np.argmin(g)])]
        self.anchors = np.unique([int(np.argmin(np.abs(np.log(g) - np.log(x)))) for x in anchors])

    def log(self, *a):
        if self.verbose:
            import time
            print(time.strftime("%H:%M:%S"), *a, flush=True)

    def run(self):
        from scipy import stats as st
        import sys
        import os
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import nullmodel as nm
        d = self.d
        G, Yu, strata = d["Graw"], d["Yu"], d["strata"]
        m, n = G.shape
        ng = Yu.shape[0]
        S = len(strata)
        grid = self.grid
        T = len(grid)
        rc = nm.r_threshold(grid, d["df"])
        self.rc = rc
        nu = self.nu
        bt = nm.BetaTail(nu)
        # locus quantities
        ED2, VD2, PG = denominator_moments(G, d["C"], strata)
        self.gam = denominator_gamma(G, d["C"], strata)
        cnt = np.stack([np.stack([(G[:, sl] == v).sum(1) for v in (0, 1, 2)], 1) for sl in strata], 1).astype(float)
        assert np.all(cnt.sum(2) == np.array([sl.stop - sl.start for sl in strata])[None, :]), "dosage not in {0,1,2}"
        PY = stratum_power_sums(Yu, strata)
        self.ED2, self.VD2, self.cnt = ED2, VD2, cnt
        # proxy table over (mu, sigma~) cells
        self.log("proxy: moments range")
        mus_max, sg_min, sg_max = 0.0, 10.0, 0.0
        for j0 in range(0, m, 256):
            mu_S, var_S = perm_cumulants({k: v[j0:j0 + 256] if k != "n" else v for k, v in PG.items()}, PY, upto=2)
            mu_r = mu_S / np.sqrt(ED2[j0:j0 + 256, None])
            sg = np.sqrt((nu + 1.0) * var_S / ED2[j0:j0 + 256, None])
            mus_max = max(mus_max, float(np.abs(mu_r).max()))
            sg_min = min(sg_min, float(sg.min()))
            sg_max = max(sg_max, float(sg.max()))
        mu_max = min(0.95, mus_max + 2 * self.mu_step)
        nmu = int(np.ceil(mu_max / self.mu_step))
        mu_c = np.arange(-nmu, nmu + 1) * self.mu_step
        s_lo = max(0.02, sg_min - self.sig_step)
        nsg = int(np.ceil((sg_max - s_lo) / self.sig_step)) + 2
        sg_c = s_lo + np.arange(nsg) * self.sig_step
        self.log(f"proxy table {len(mu_c)} x {nsg} x {T}; mu max {mus_max:.3f} sigma~ {sg_min:.3f}-{sg_max:.3f}")
        table = np.empty((len(mu_c), nsg, T), dtype=np.float32)
        for b, s_ in enumerate(sg_c):
            table[:, b, :] = bt.two_sided_shift(mu_c[:, None], s_, rc[None, :])
        flat = table.reshape(-1, T)
        mu0 = nmu
        # per-locus sums of the proxy, and sampling of genes
        lam_q = np.zeros((m, T))
        lam_q0 = np.zeros((m, T))
        ntest = np.zeros(m, dtype=np.int64)
        refs = [int(np.argmin(np.abs(np.log(grid) - np.log(x)))) for x in (1e-5, 1e-7, 1e-9)]
        samp_j, samp_g, samp_pi = [], [], []
        rng = np.random.default_rng(self.seed)
        self.log("proxy sums and sampling")
        for j0 in range(0, m, 128):
            j1 = min(m, j0 + 128)
            sub = {k: v[j0:j1] if k != "n" else v for k, v in PG.items()}
            mu_S, var_S, k3 = perm_cumulants(sub, PY, upto=3)
            k4 = perm_k4(sub, PY)
            sdS = np.sqrt(var_S)
            mu_r = mu_S / np.sqrt(ED2[j0:j1, None])
            sg = np.sqrt((nu + 1.0) * var_S / ED2[j0:j1, None])
            mb = np.clip(np.rint(mu_r / self.mu_step).astype(np.int64) + nmu, 0, len(mu_c) - 1)
            sb = np.clip(np.rint((sg - s_lo) / self.sig_step).astype(np.int64), 0, nsg - 1)
            cells = mb * nsg + sb
            cells0 = mu0 * nsg + sb
            g3 = k3 / sdS ** 3
            g4 = k4 / sdS ** 4
            for r, j in enumerate(range(j0, j1)):
                keep = np.ones(ng, dtype=bool)
                keep[self.mask.cis(j)] = False
                ntest[j] = int(keep.sum())
                u, c_ = np.unique(cells[r, keep], return_counts=True)
                lam_q[j] = c_ @ flat[u].astype(np.float64)
                u0, c0 = np.unique(cells0[r, keep], return_counts=True)
                lam_q0[j] = c0 @ flat[u0].astype(np.float64)
                # sampling weights
                h = np.zeros(ng)
                for ti in refs:
                    zc = (rc[ti] * np.sqrt(ED2[j]) - np.abs(mu_S[r])) / sdS[r]
                    zc = np.maximum(zc, 0.5)
                    qv = flat[cells[r], ti].astype(np.float64)
                    rho = np.abs(g3[r]) * zc ** 3 / 6 + np.abs(g4[r]) * zc ** 4 / 24 + g3[r] ** 2 * zc ** 6 / 72
                    hv = qv * (1.0 + rho)
                    hv[~keep] = 0.0
                    h += hv / max(hv.sum(), 1e-300)
                h = 0.95 * h / h.sum() + 0.05 * keep / keep.sum()
                gs = rng.choice(ng, self.M, replace=True, p=h)
                samp_j.append(np.full(self.M, j))
                samp_g.append(gs)
                samp_pi.append(h[gs])
        samp_j = np.concatenate(samp_j)
        samp_g = np.concatenate(samp_g)
        samp_pi = np.concatenate(samp_pi)
        self.lam_q, self.lam_q0, self.ntest = lam_q, lam_q0, ntest
        # saddlepoint on the sampled pairs
        self.log(f"saddlepoint on {len(samp_j)} sampled pairs")
        lay = compressed_layout(strata, self.kx, self.nb)
        npts = lay[-1].stop
        stp = np.concatenate([np.full(sl.stop - sl.start, k) for k, sl in enumerate(lay)])
        ug = np.unique(samp_g)
        Yc = np.zeros((ng, npts), dtype=np.float32)
        Wc = np.zeros((ng, npts), dtype=np.float32)
        Ic = np.full((ng, npts), -1, dtype=np.int32)
        for g in ug:
            a, b, ix = compress_gene(Yu[g], strata, self.kx, self.nb, return_index=True)
            Yc[g], Wc[g], Ic[g] = a, b, ix
        na = len(self.anchors)
        cond = np.zeros((len(samp_j), 3, na))        # P(hit | label of the extreme sample = a)
        istar = np.zeros(len(samp_j), dtype=np.int64)
        xg, wg = gh_nodes(5)
        self.n_nonfinite = 0
        diff = np.zeros((len(samp_j), T))
        Pex = np.zeros((len(samp_j), T))
        gmax = 0.0
        B = 1500
        for b0 in range(0, len(samp_j), B):
            b1 = min(len(samp_j), b0 + B)
            jj, gg = samp_j[b0:b1], samp_g[b0:b1]
            P = b1 - b0
            sub = {k: v[jj] if k != "n" else v for k, v in PG.items()}
            pyb = {k: v[gg] if k != "n" else v for k, v in PY.items()}
            mu_S = ((sub["s1"] / PG["n"]) * pyb["s1"]).sum(1)
            var_S = ((sub["c2"] / (PG["n"] - 1.0)) * pyb["c2"]).sum(1)
            D2n = np.maximum(ED2[jj, None] + np.sqrt(VD2[jj, None]) * xg[None, :], 1e-6 * ED2[jj, None])
            B2g = pyb["c2"].sum(1)
            sq, sqd = dependent_thresholds(rc, D2n, mu_S, var_S, B2g, self.gam[jj])   # P x (T*5)
            yc, wc = Yc[gg].astype(np.float64), Wc[gg].astype(np.float64)
            top = np.argmax(np.abs(yc) * (Ic[gg] >= 0), axis=1)[:, None]
            lu, ld, gm, cb = conditioned_tails(yc, wc, top, stp, cnt[jj], lay, sq, sqd, self.taus,
                                               np.sqrt(var_S), return_combos=True)
            gmax = max(gmax, gm)
            istar[b0:b1] = Ic[gg, top[:, 0]]
            cols = (self.anchors[:, None] * 5 + np.arange(5)[None, :]).ravel()
            pa = (np.exp(cb["lu"][:, cols]) + np.exp(cb["ld"][:, cols])).reshape(-1, na, 5) @ wg
            lab = np.array([c[0] for c in cb["combos"]])[cb["combo"]]
            cond[b0 + cb["pair"], lab, :] = np.minimum(pa, 1.0)
            # support bounds
            smax, smin = support_bounds(Yu[gg], cnt[jj], strata)
            lu[sq >= smax[:, None] - 1e-12] = -np.inf
            ld[sqd <= smin[:, None] + 1e-12] = -np.inf
            # thresholds on the near side of the mean: Gaussian with exact moments
            sdS = np.sqrt(var_S)[:, None]
            zu = (sq - mu_S[:, None]) / sdS
            zd = (sqd - mu_S[:, None]) / sdS
            lu = np.where(zu < 0.25, st.norm.logsf(zu), lu)
            ld = np.where(zd > -0.25, st.norm.logcdf(zd), ld)
            pt = (np.exp(lu) + np.exp(ld)).reshape(P, T, 5) @ wg
            bad = ~np.isfinite(pt)
            if bad.any():
                self.n_nonfinite += int(bad.any(1).sum())
            Pex[b0:b1] = np.minimum(pt, 1.0)
            # proxy at the same cells as the table
            mu_r = mu_S / np.sqrt(ED2[jj])
            sg = np.sqrt((nu + 1.0) * var_S / ED2[jj])
            mb = np.clip(np.rint(mu_r / self.mu_step).astype(np.int64) + nmu, 0, len(mu_c) - 1)
            sb = np.clip(np.rint((sg - s_lo) / self.sig_step).astype(np.int64), 0, nsg - 1)
            qv = flat[mb * nsg + sb].astype(np.float64)
            Pex[b0:b1] = np.where(np.isfinite(Pex[b0:b1]), Pex[b0:b1], qv)   # fallback: proxy
            diff[b0:b1] = (Pex[b0:b1] - qv) / samp_pi[b0:b1, None]
            if (b0 // B) % 10 == 0:
                self.log(f"  {b1}/{len(samp_j)} pairs")
        self.gmax = gmax
        # clumping: variance of E[H_j | label of each extreme sample], first-order (one sample at
        # a time), U-statistic over pairs of sampled genes that share their extreme sample
        sidx = np.zeros(n, dtype=np.int64)
        for k_, sl in enumerate(strata):
            sidx[sl] = k_
        Mj = self.M
        pj = cnt[samp_j, sidx[istar], :] / cnt[samp_j, sidx[istar], :].sum(1, keepdims=True)   # (P, 3)
        Pa = Pex[:, self.anchors]                                                  # (P, na)
        dlt = (cond - Pa[:, None, :]) / samp_pi[:, None, None]                     # (P, 3, na)
        V = np.zeros((m, na))
        for j in range(m):
            sl_ = slice(j * Mj, (j + 1) * Mj)
            ist = istar[sl_]
            u, inv = np.unique(ist, return_inverse=True)
            if len(u) == Mj:
                continue
            x = dlt[sl_]                                                           # (M, 3, na)
            w_ = pj[sl_]                                                           # (M, 3)
            tot = np.zeros((len(u), 3, na))
            np.add.at(tot, inv, x)
            sq_ = np.zeros((len(u), 3, na))
            np.add.at(sq_, inv, x * x)
            pg = np.zeros((len(u), 3))
            pg[inv] = w_
            V[j] = (pg[:, :, None] * (tot * tot - sq_)).sum((0, 1)) / (Mj * (Mj - 1.0))
        self.clump_var = V
        self.istar = istar
        # per-locus estimator
        dj = diff.reshape(m, Mj, T)
        corr = dj.mean(1)
        var_c = dj.var(1, ddof=1) / Mj
        self.lam = lam_q + corr
        self.lam_se2 = var_c
        self.corr = corr
        self.samples = dict(j=samp_j, g=samp_g, pi=samp_pi, P=Pex)
        self.log("done")
        return self


# --------------------------------------------------------------------------------------------
# distribution of the count (variance layer and Monte Carlo of the fitted model)
# --------------------------------------------------------------------------------------------
def distribution_v2(d, mask, z, arm="", rung="", SEED=20261212, N_MC=2000, verbose=True,
                    extra_fixed=None):
    """See scripts/62_distribution_v2.py and derivation/null_model_v2.tex Section 5. z: the mean
    result (dict-like with grid, rc, lam, lam_q, lam_q0, se2, N, nu, anchors, clump_var, ED2).
    Returns (rows, info)."""
    import os
    import sys
    import time
    from scipy.stats import qmc
    from scipy.special import gammaln as special_gammaln
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import nullmodel as nm
    t00 = time.time()

    def _log(*a):
        if verbose:
            print(time.strftime("%H:%M:%S"), *a, flush=True)

    grid, rc = z["grid"], z["rc"]
    lam, lam_q, lam_q0 = z["lam"], z["lam_q"], z["lam_q0"]
    se2 = z["se2"]
    N = int(z["N"])
    nu = int(z["nu"])
    anchors = z["anchors"]
    clump = z["clump_var"]
    G, Yu, strata, C = d["Graw"], d["Yu"], d["strata"], d["C"]
    m, n = G.shape
    ng = Yu.shape[0]
    T = len(grid)
    info = dict(arm=arm, rung=rung, N=N, m=m, genes=ng, nu=nu, n=n)

    # ---------------- rates
    lam_c = np.clip(lam_q0, 0.0, None)                    # central (two-moment law at zero shift)
    lam_s = lam_q - lam_q0                                # shift (structure) excess of the light law
    lam_h = lam - lam_q                                   # heavy-tail / discreteness excess
    lam_nc = lam - lam_c

    # ---------------- LD clusters (residual genotype r^2 > 0.5, as v1)
    Q_C, _ = np.linalg.qr(C)
    Gres = G - (G @ Q_C) @ Q_C.T
    Gu, _ = nm.unit_rows(Gres)
    ld = nm.ld_clusters(Gu, 0.5)
    _, ldl = np.unique(ld, return_inverse=True)
    ncl = int(ldl.max() + 1)
    info["ld_clusters"] = ncl
    _log("LD clusters", ncl)

    # ---------------- population axes and complement directions
    ind = np.stack([(d["pop"] == p).astype(float) for p in d["pops"]], 1)
    E = nm.orth_basis(nm.residualise(ind, C), rel_tol=1e-6, scale=float(np.sqrt((ind * ind).sum(0)).max()))
    A = 0 if E is None else E.shape[1]
    Yr = Yu  # unit rows (residualised on C)
    if A:
        gam = Yr @ E
        W = Yr - gam @ E.T
        om_g = np.sqrt(np.clip(1 - (gam ** 2).sum(1), 0, 1))
        Lc = Gu - (Gu @ E) @ E.T
    else:
        W = Yr
        om_g = np.ones(ng)
        Lc = Gu

    # ---------------- hotspot multiplier for the central part (v1 Layer 3, unchanged method)
    tMi = np.array(sorted(set(int(a) for a in anchors) | {int(np.argmin(np.abs(np.log(grid) - np.log(x))))
                                                          for x in (0.3, 0.5, 0.7)}))
    F, ev, finfo = nm.expression_factors(W, 50)
    K = F.shape[1]
    info.update({f"factor_{k}": v for k, v in finfo.items()})
    Qn = 1024
    M = np.ones((Qn, T))
    wq = np.ones(Qn)
    if K > 0:
        Lf = W @ F
        rho_g = np.sqrt(np.clip(om_g ** 2 - (Lf ** 2).sum(1), 1e-12, None))
        dprime = finfo["dprime"]
        btr = nm.BetaTail(dprime - K - 1)
        s_is = 2.5
        sob = qmc.Sobol(K + 1, scramble=True, seed=SEED)
        Uq = np.clip(sob.random(Qn), 1e-12, 1 - 1e-12)
        Zq = stats.norm.ppf(Uq[:, :K])
        q4 = Qn // 4
        kk = np.arange(Qn - q4) % K
        Zq[q4 + np.arange(Qn - q4), kk] *= s_is
        lr = np.log(1.0 / s_is) + 0.5 * Zq ** 2 * (1.0 - 1.0 / s_is ** 2)
        wq = 1.0 / (0.25 + 0.75 * np.exp(lr).mean(1))
        wq = wq / wq.mean()
        R2 = stats.chi2.ppf(Uq[:, K], dprime - K)
        xi = Zq / np.sqrt((Zq ** 2).sum(1) + R2)[:, None]
        rem = np.sqrt(np.clip(1.0 - (xi ** 2).sum(1), 0.0, 1.0))
        gsub = np.arange(ng)
        if ng > 8000:
            gsub = np.sort(np.random.default_rng(SEED + 1).choice(ng, 8000, replace=False))
        Ls, rs = Lf[gsub], rho_g[gsub]
        Lam = np.zeros((Qn, len(tMi)))
        for q0 in range(0, Qn, 128):
            q1 = min(Qn, q0 + 128)
            sh = Ls @ xi[q0:q1].T
            sc = rs[:, None] * rem[None, q0:q1]
            for k, t in enumerate(tMi):
                Lam[q0:q1, k] = btr.two_sided_shift(sh, sc, rc[t]).sum(0)
        Lmean = (wq[:, None] * Lam).mean(0)
        Mq = Lam / Lmean[None, :]
        lt, ltM = np.log(grid), np.log(grid[tMi])
        for q in range(Qn):
            M[q] = np.interp(lt, ltM, Mq[q])
        info["is_ess_fraction"] = float(wq.sum() ** 2 / (wq ** 2).sum() / Qn)
    VM = (wq[:, None] * (M - 1.0) ** 2).mean(0)
    info["K"] = K
    _log("hotspot multiplier, K =", K)

    # ---------------- cross-locus Hermite variance of the central part (Haar k=2; k>=4 without the
    # isotropic locus baseline)
    bins = np.linspace(-1.0, 1.0, 4001)
    cen = 0.5 * (bins[1:] + bins[:-1])
    Lu, _ = nm.unit_rows(Lc)
    Wu, _ = nm.unit_rows(W)
    rng = np.random.default_rng(SEED + 2)
    sub = np.sort(rng.choice(ng, min(ng, 8000), replace=False))
    hY, _ = nm.corr_histogram(Wu[sub], bins)
    s_ = len(sub)
    hY = hY * (ng * (ng - 1.0)) / (s_ * (s_ - 1.0))
    hG, mG = nm.corr_histogram(Lu, bins, labels=ld)
    dim = d["df"] + 1 - A
    zero = np.zeros_like(hY)


    def _var_k4_baseline(c):
        """k >= 4 part of the cross-locus series that comes from the isotropic locus baseline:
        sum_{k>=4 even} b_k E[rho^k] (pairs) M_k^Y, with E rho^k for independent uniform directions."""
        b = nm.hermite_cov_coeffs(c, 40)
        npairs = hG.sum()
        tot = 0.0
        wY = np.append(hY, ng)
        cY = np.append(cen, 1.0)
        for k in range(4, 41, 2):
            # E[rho^k] for rho = u1 of a uniform unit vector in dim dimensions
            lmom = (special_gammaln((k + 1) / 2) + special_gammaln(dim / 2)
                    - special_gammaln(0.5) - special_gammaln((dim + k) / 2))
            tot += b[k] * np.exp(lmom) * npairs * float((wY * cY ** k).sum())
        return tot



    pc_M = nm.BetaTail(nu).two_sided_shift(0.0, 1.0, rc[tMi])
    Vx, Vk4b = [], []
    for pc in pc_M:
        c = stats.norm.isf(pc / 2.0)
        v_all = nm.mehler_var(hG, hY, cen, mG, ng, c, d=dim)
        v_one = nm.mehler_var(zero, hY, cen, 1, ng, c, d=dim)
        b4 = _var_k4_baseline(c)
        Vx.append(v_all - mG * v_one - b4)
        Vk4b.append(b4)
    Vx = np.array(Vx) * (N / (m * ng)) ** 2
    info["cross_var_anchor"] = dict(zip([f"{x:.3g}" for x in grid[tMi]], [float(v) for v in Vx]))
    info["k4_isotropic_baseline_removed"] = dict(zip([f"{x:.3g}" for x in grid[tMi]],
                                                     [float(v) * (N / (m * ng)) ** 2 for v in Vk4b]))
    g0 = lam_c[:, tMi]
    LamC = g0.sum(0)
    S2C = (g0 ** 2).sum(0)
    vM = np.clip(Vx / np.maximum(LamC ** 2 + S2C * VM[tMi], 1e-300), 0.0, None)
    v_eps = np.clip(np.exp(np.interp(np.log(grid), np.log(grid[tMi]), np.log(vM + 1e-12))) - 1e-12, 0, None)
    _log("cross-locus frailty")

    # ---------------- k = 1 (shift) variance
    k1_idx = np.unique([int(np.argmin(np.abs(np.log(grid) - np.log(x)))) for x in (1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 3e-3)])
    PG = stratum_power_sums(G, strata)
    PY = stratum_power_sums(Yu, strata)
    ED2 = z["ED2"]
    Acen = G.copy()
    Bcen = Yu.copy()
    for sl in strata:
        Acen[:, sl] -= Acen[:, sl].mean(1, keepdims=True)
        Bcen[:, sl] -= Bcen[:, sl].mean(1, keepdims=True)
    nsz = np.array([sl.stop - sl.start for sl in strata], dtype=float)
    Vk1 = np.zeros(len(k1_idx))
    diag = np.zeros(len(k1_idx))
    if A > 0:
        acc = [[np.zeros((sl.stop - sl.start, sl.stop - sl.start)) for sl in strata] for _ in k1_idx]
        for j0 in range(0, m, 128):
            j1 = min(m, j0 + 128)
            subp = {k: v[j0:j1] if k != "n" else v for k, v in PG.items()}
            mu_S, var_S = perm_cumulants(subp, PY, upto=2)
            sdS = np.sqrt(var_S)
            keep = np.ones((j1 - j0, ng), dtype=bool)
            for r, j in enumerate(range(j0, j1)):
                keep[r, mask.cis(j)] = False
            for a_, t in enumerate(k1_idx):
                thr = rc[t] * np.sqrt(ED2[j0:j1, None])
                zu = (thr - mu_S) / sdS
                zl = (-thr - mu_S) / sdS
                c1 = (stats.norm.pdf(zu) - stats.norm.pdf(zl)) * keep
                diag[a_] += float((c1 ** 2).sum())
                cb_ = (c1 / sdS) @ Bcen
                for k, sl in enumerate(strata):
                    acc[a_][k] += Acen[j0:j1, sl].T @ cb_[:, sl]
        for a_ in range(len(k1_idx)):
            Vk1[a_] = sum(float((acc[a_][k] ** 2).sum()) / (nsz[k] - 1.0) for k in range(len(strata))) - diag[a_]
    Vk1 = np.clip(Vk1, 0.0, None)
    info["k1_var_anchor"] = dict(zip([f"{x:.3g}" for x in grid[k1_idx]], [float(v) for v in Vk1]))
    sd_k1 = np.zeros(T)
    if len(k1_idx):
        sd_k1 = np.exp(np.interp(np.log(grid), np.log(grid[k1_idx]), np.log(np.sqrt(Vk1) + 1e-12))) - 1e-12
        sd_k1[grid > 0.06] = 0.0
    sd_k1 = np.clip(sd_k1, 0, None)
    LamS = np.clip(lam_s.sum(0), 1e-12, None)
    _log("k=1 variance", info["k1_var_anchor"])

    # ---------------- clumping frailty for the non-central part, per LD cluster
    cv = np.zeros((ncl, len(anchors)))
    cl_lam = np.zeros((ncl, len(anchors)))
    np.add.at(cv, ldl, np.sqrt(np.clip(clump, 0, None)))
    np.add.at(cl_lam, ldl, np.clip(lam_nc[:, anchors], 0, None))
    v_cl_a = np.where(cl_lam > 1e-12, cv ** 2 / np.maximum(cl_lam, 1e-300) ** 2, 0.0)
    v_cl_a = np.clip(v_cl_a, 0.0, 50.0)
    v_cl = np.zeros((ncl, T))
    la = np.log(grid[anchors])
    for c_ in range(ncl):
        v_cl[c_] = np.clip(np.exp(np.interp(np.log(grid), la, np.log(v_cl_a[c_] + 1e-12))) - 1e-12, 0, None)
    info["clump_total_var_anchor"] = dict(zip([f"{x:.3g}" for x in grid[anchors]],
                                              [float(v) for v in (cv ** 2).sum(0)]))
    _log("clumping variance")

    # ---------------- Monte Carlo of the fitted model
    fixed = {"bonferroni": 0.05 / N, "1e-06": 1e-6, "1e-08": 1e-8}
    fixed.update(extra_fixed or {})
    fidx = {k: int(np.argmin(np.abs(np.log(grid) - np.log(v)))) for k, v in fixed.items()}
    tail = np.nonzero(grid <= 0.05 + 1e-15)[0]
    rng = np.random.default_rng(SEED + 3)
    ub = rng.random(N_MC)
    eps = np.ones((N_MC, T))
    for t in range(T):
        if v_eps[t] > 1e-10:
            eps[:, t] = stats.gamma.ppf(ub, a=1.0 / v_eps[t], scale=v_eps[t])
    zk1 = rng.standard_normal(N_MC)
    eta = np.clip(zk1[:, None] * sd_k1[None, :] / LamS[None, :], -1.0, None)
    per = {k: np.zeros((N_MC, m), dtype=np.int32) for k in fixed}
    tot_curve = np.zeros((N_MC, len(tail)))
    pw = wq / wq.sum()
    bs = 50
    for b0 in range(0, N_MC, bs):
        b1 = min(N_MC, b0 + bs)
        nb_ = b1 - b0
        qcl = rng.choice(Qn, size=(nb_, ncl), p=pw)
        zc = rng.standard_normal((nb_, ncl))
        for t_list, store in ((list(fidx.values()), "fixed"), (list(tail), "tail")):
            tt = np.array(t_list)
            # log-normal frailty, mean 1, variance v (comonotone across thresholds)
            s2 = np.log1p(v_cl[:, tt])
            Gc = np.exp(zc[:, :, None] * np.sqrt(s2)[None] - 0.5 * s2[None])
            Mj = M[qcl[:, ldl]][:, :, tt]                         # (b, m, tt)
            Gj = Gc[:, ldl, :]
            rate = (lam_c[None, :, tt] * eps[b0:b1, None, tt] * Mj
                    + lam_s[None, :, tt] * (1.0 + eta[b0:b1, None, tt]) * Gj
                    + lam_h[None, :, tt] * Gj)
            rate = np.clip(rate, 0.0, None)
            if store == "fixed":
                for i, k in enumerate(fidx):
                    per[k][b0:b1] = rng.poisson(rate[:, :, i])
            else:
                tot_curve[b0:b1] = rate.sum(1)
    tot_curve = np.maximum.accumulate(tot_curve, axis=1)
    inc = np.diff(np.concatenate([np.zeros((N_MC, 1)), tot_curve], axis=1), axis=1)
    H = np.cumsum(rng.poisson(inc), axis=1)
    gt = grid[tail]
    bh = np.array([nm._bh_count(gt, H[b], N, 0.05) for b in range(N_MC)])
    _log("Monte Carlo done")

    # ---------------- outputs
    Ecount = lam.sum(0)
    lam_gc = nm._lambda_from_curve(grid, Ecount / N)
    rows = []
    for k, t in fidx.items():
        h = per[k].sum(1)
        mx = per[k].max(1)
        rows.append(dict(arm=arm, rung=rung, threshold=k, p_cut=grid[t], n_tests=N,
                         pred_mean=float(Ecount[t]), pred_mean_se=float(np.sqrt(se2[:, t].sum())),
                         pred_mean_mc=float(h.mean()), pred_sd=float(h.std(ddof=1)),
                         q025=float(np.quantile(h, 0.025)), q50=float(np.quantile(h, 0.5)),
                         q975=float(np.quantile(h, 0.975)), p_zero=float((h == 0).mean()),
                         max_locus_mean=float(mx.mean()), max_locus_q50=float(np.quantile(mx, 0.5)),
                         max_locus_q975=float(np.quantile(mx, 0.975)),
                         loci_hit_mean=float((per[k] > 0).sum(1).mean()),
                         nominal_Np=float(N * grid[t]), central=float(lam_c[:, t].sum()),
                         shift_excess=float(lam_s[:, t].sum()), heavy_excess=float(lam_h[:, t].sum()),
                         lambda_gc_pred=lam_gc))
    rows.append(dict(arm=arm, rung=rung, threshold="BH0.05", p_cut=np.nan, n_tests=N,
                     pred_mean=float(bh.mean()), pred_mean_se=float(bh.std(ddof=1) / np.sqrt(N_MC)),
                     pred_mean_mc=float(bh.mean()), pred_sd=float(bh.std(ddof=1)),
                     q025=float(np.quantile(bh, 0.025)), q50=float(np.quantile(bh, 0.5)),
                     q975=float(np.quantile(bh, 0.975)), p_zero=float((bh == 0).mean()),
                     bh_meanfield=float(nm._bh_count(gt, Ecount[tail], N, 0.05)), lambda_gc_pred=lam_gc))
    info["seconds_distribution"] = time.time() - t00
    info["v_eps_fixed"] = {k: float(v_eps[fidx[k]]) for k in fidx}
    info["VM_fixed"] = {k: float(VM[fidx[k]]) for k in fidx}
    return rows, info


def mean_v2(d, mask, M=32, seed=20261211, verbose=True):
    """Population axes, grid and the PermMeanV2 run for one data set. Returns a dict with the
    fields that distribution_v2 and the outputs use."""
    import os
    import sys
    import time
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import nullmodel as nm
    t0 = time.time()
    N = mask.n_tests(d["Yu"].shape[0])
    ind = np.stack([(d["pop"] == p).astype(float) for p in d["pops"]], 1)
    E = nm.orth_basis(nm.residualise(ind, d["C"]), rel_tol=1e-6,
                      scale=float(np.sqrt((ind * ind).sum(0)).max()))
    A = 0 if E is None else E.shape[1]
    nu = d["df"] + 1 - A - 1
    grid = default_grid(N)
    pm = PermMeanV2(d, mask, grid, nu, M=M, seed=seed, verbose=verbose).run()
    return dict(grid=grid, rc=pm.rc, lam=pm.lam, lam_q=pm.lam_q, lam_q0=pm.lam_q0, se2=pm.lam_se2,
                ntest=pm.ntest, ED2=pm.ED2, VD2=pm.VD2, cnt=pm.cnt, samp_j=pm.samples["j"],
                samp_g=pm.samples["g"], samp_pi=pm.samples["pi"],
                samp_P=pm.samples["P"].astype(np.float32), N=N, A=A, nu=nu, M=M, gmax=pm.gmax,
                anchors=pm.anchors, clump_var=pm.clump_var, istar=pm.istar, gam=pm.gam,
                n_nonfinite=pm.n_nonfinite, seconds=time.time() - t0)


def pair_tails(G, Yu, C, strata, jj, gg, rc, taus=None, kx=10, nb=10, cond_k=1, batch=1500):
    """v2 per-pair two-sided tail P(|S/D| > rc) for explicit pairs (locus jj[i], gene gg[i]),
    the same computation as PermMeanV2 (development checks and diagnostics). rc: (T,)."""
    from scipy import stats as st
    taus = DEFAULT_TAUS if taus is None else taus
    ED2, VD2, PG = denominator_moments(G, C, strata)
    gam = denominator_gamma(G, C, strata)
    PY = stratum_power_sums(Yu, strata)
    cnt = np.stack([np.stack([(G[:, sl] == v).sum(1) for v in (0, 1, 2)], 1) for sl in strata], 1).astype(float)
    lay = compressed_layout(strata, kx, nb)
    stp = np.concatenate([np.full(sl.stop - sl.start, k) for k, sl in enumerate(lay)])
    xg, wg = gh_nodes(5)
    T = len(rc)
    out = np.zeros((len(jj), T))
    for b0 in range(0, len(jj), batch):
        b1 = min(len(jj), b0 + batch)
        j_, g_ = jj[b0:b1], gg[b0:b1]
        P = b1 - b0
        sub = {k: v[j_] if k != "n" else v for k, v in PG.items()}
        pyb = {k: v[g_] if k != "n" else v for k, v in PY.items()}
        mu_S = ((sub["s1"] / PG["n"]) * pyb["s1"]).sum(1)
        var_S = ((sub["c2"] / (PG["n"] - 1.0)) * pyb["c2"]).sum(1)
        D2n = np.maximum(ED2[j_, None] + np.sqrt(VD2[j_, None]) * xg[None, :], 1e-6 * ED2[j_, None])
        sq, sqd = dependent_thresholds(rc, D2n, mu_S, var_S, pyb["c2"].sum(1), gam[j_])
        yc = np.zeros((P, lay[-1].stop))
        wc = np.zeros_like(yc)
        ic = np.zeros(yc.shape, dtype=np.int64)
        for i, g in enumerate(g_):
            yc[i], wc[i], ic[i] = compress_gene(Yu[g], strata, kx, nb, return_index=True)
        top = np.argsort(-np.abs(yc) * (ic >= 0), axis=1)[:, :cond_k]
        if cond_k == 0:
            fs = FastSaddle(yc, wc, cnt[j_], lay)
            up_, dn_ = fs.path(taus, np.sqrt(var_S))
            lu, ld = both_sided_logtail(up_, dn_, fs.mean0, np.sqrt(fs.var0), sq, sqd)
        else:
            lu, ld, _ = conditioned_tails(yc, wc, top, stp, cnt[j_], lay, sq, sqd, taus, np.sqrt(var_S))
        smax, smin = support_bounds(Yu[g_], cnt[j_], strata)
        lu[sq >= smax[:, None] - 1e-12] = -np.inf
        ld[sqd <= smin[:, None] + 1e-12] = -np.inf
        sdS = np.sqrt(var_S)[:, None]
        zu = (sq - mu_S[:, None]) / sdS
        zd = (sqd - mu_S[:, None]) / sdS
        lu = np.where(zu < 0.25, st.norm.logsf(zu), lu)
        ld = np.where(zd > -0.25, st.norm.logcdf(zd), ld)
        out[b0:b1] = np.minimum((np.exp(lu) + np.exp(ld)).reshape(P, T, 5) @ wg, 1.0)
    return out


def clumping_variance(G, Yu, strata, mask, rc_list, ED2, verbose=False):
    """Clumping variance per locus: first-order variance of E[H_j | label of each sample] through
    the genes' most extreme samples,
        V_j = sum_i sum_a p_a(j, s(i)) ( sum_{g: i*_g = i} (P_jg(hit | L_i = a) - P_jg) )^2,
    with P_jg(hit | a) from a Gaussian law of the remainder S - v_a y_{i*} (exact remainder mean and
    variance given the label). All trans genes of each locus are used (no sampling).
    rc_list: thresholds on r (K,). Returns (m x K)."""
    from scipy import stats as st
    m, n = G.shape
    ng = Yu.shape[0]
    S = len(strata)
    sidx = np.zeros(n, dtype=np.int64)
    nsz = np.array([sl.stop - sl.start for sl in strata], dtype=float)
    for k, sl in enumerate(strata):
        sidx[sl] = k
    ist = np.argmax(np.abs(Yu), axis=1)
    ystar = Yu[np.arange(ng), ist]
    sst = sidx[ist]
    S1y = np.stack([Yu[:, sl].sum(1) for sl in strata], 1)                      # G x S
    Y2 = np.stack([(Yu[:, sl] ** 2).sum(1) for sl in strata], 1)
    B2 = Y2 - S1y ** 2 / nsz[None, :]
    r_ = np.arange(ng)
    S1y_rem = S1y[r_, sst] - ystar
    B2_rem = (Y2[r_, sst] - ystar ** 2) - S1y_rem ** 2 / (nsz[sst] - 1.0)
    cnt = np.stack([np.stack([(G[:, sl] == v).sum(1) for v in (0, 1, 2)], 1) for sl in strata], 1).astype(float)
    sv = cnt @ VALS                                                              # m x S
    sv2 = cnt @ (VALS ** 2)
    gbar = sv / nsz[None, :]
    A2 = sv2 - sv ** 2 / nsz[None, :]
    K = len(rc_list)
    out = np.zeros((m, K))
    for j in range(m):
        keep = np.ones(ng, dtype=bool)
        keep[mask.cis(j)] = False
        mean_full = S1y @ gbar[j]
        var_full = B2 @ (A2[j] / (nsz - 1.0))
        mf = mean_full - gbar[j, sst] * S1y[r_, sst]
        vf = var_full - A2[j, sst] * B2[r_, sst] / (nsz[sst] - 1.0)
        thr = np.asarray(rc_list) * np.sqrt(ED2[j])
        Pa = np.zeros((3, ng, K))
        pa = np.zeros((3, ng))
        for a in range(3):
            c_s = cnt[j, sst, :].copy()                                         # G x 3
            pa[a] = c_s[:, a] / nsz[sst]
            c_s[:, a] -= 1.0
            ok = c_s[:, a] >= 0
            c_s = np.maximum(c_s, 0.0)
            s1 = c_s @ VALS
            s2 = c_s @ (VALS ** 2)
            nr = nsz[sst] - 1.0
            gb = s1 / nr
            a2 = s2 - s1 ** 2 / nr
            mu = mf + gb * S1y_rem + VALS[a] * ystar
            var = np.maximum(vf + a2 * B2_rem / np.maximum(nr - 1.0, 1.0), 1e-300)
            sd = np.sqrt(var)[:, None]
            Pa[a] = np.where(ok[:, None], st.norm.sf((thr[None, :] - mu[:, None]) / sd)
                             + st.norm.cdf((-thr[None, :] - mu[:, None]) / sd), 0.0)
        Pg = (pa[:, :, None] * Pa).sum(0)
        for a in range(3):
            dl = (Pa[a] - Pg) * keep[:, None]
            gs = np.zeros((n, K))
            np.add.at(gs, ist, dl)
            # p_a of sample i: share of label a in its stratum for this locus
            p_i = cnt[j, sidx, a] / nsz[sidx]
            out[j] += (p_i[:, None] * gs ** 2).sum(0)
        if verbose and j % 500 == 0:
            print("clumping", j, flush=True)
    return out
