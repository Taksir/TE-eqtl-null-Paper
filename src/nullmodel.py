"""Null model predictor for naive trans TE-eQTL scans (stage 3).

The predictor gives the expected number and the distribution of false trans hits of a scan that
tests every locus (rows of G) against every gene (rows of Y) with the Matrix eQTL linear model.
G and Y must already be residualised on the covariates of the scan (intercept included). The
derivation is in derivation/null_model.tex; section numbers below refer to it.

Three null types (Section 2):

  free        x_j is a uniformly random direction in the residual space, independent of Y.
              Needs: G (only for the kurtosis correction and LD clusters), Y, df.
  perm        as `free`, but the projection of x_j on the population-indicator axes (residualised
              on the covariates) is held fixed. This is the law of a within-population
              permutation scan. Needs: also C and the population label of each sample.
  structured  as `perm`, with the projections on the ancestry axes (population indicators plus
              the arm's SNP PCs, residualised on the covariates) held fixed. This is "no causal
              effect, but shared ancestry structure the covariates miss"; it is the comparator
              for the observed scan and the matched-SNP scans. Needs: also the PCs.

Four layers (each can be switched off):
  1. exact conditional marginal law of r (Section 3): r = mu + sigma * U, U^2 ~ Beta(1/2, nu/2);
  2. kurtosis tail correction (Section 5): exact permutation fourth moment of r, Pearson fit;
  3. hotspot layer (Section 4): K strong expression factors, the locus alignment xi with them is
     integrated by quasi-Monte Carlo over its exact law; the rest of the gene space is treated
     as independent across genes. This gives the per-locus count distribution (mixed Poisson);
  4. totals and BH (Sections 4 and 6): sum over loci (independent across LD clusters) and the
     BH step-up rule applied to the simulated count process of the model.
The model never sees an observed scan statistic or a permuted genotype vector. Its Monte Carlo
steps draw only the latent K-vector xi and Poisson counts from the fitted rates.
"""
from __future__ import annotations

import numpy as np
from scipy import special, stats
from scipy.stats import qmc

CHI2_MEDIAN = float(stats.chi2.ppf(0.5, 1))  # 0.454936...


# --------------------------------------------------------------------------------------------
# basic geometry
# --------------------------------------------------------------------------------------------
def unit_rows(M):
    """Centre each row and scale it to unit Euclidean norm. Returns (U, ok)."""
    M = np.asarray(M, dtype=np.float64)
    M = M - M.mean(axis=1, keepdims=True)
    nrm = np.sqrt(np.einsum("ij,ij->i", M, M))
    ok = nrm > 1e-12 * max(1.0, float(nrm.max(initial=0.0)))
    U = np.zeros_like(M)
    U[ok] = M[ok] / nrm[ok, None]
    return U, ok


def residualise(V, C):
    """Residualise the columns of V (n x k) on the columns of C (n x p)."""
    if C is None:
        return V - V.mean(axis=0, keepdims=True)
    Qc, _ = np.linalg.qr(np.asarray(C, dtype=np.float64))
    return V - Qc @ (Qc.T @ V)


def orth_basis(V, rel_tol=1e-6, scale=None):
    """Orthonormal basis (n x A) of the column span of V, dropping numerically null directions
    (singular value below rel_tol * scale; scale = largest column norm before residualising)."""
    if V is None or V.shape[1] == 0:
        return None
    U, s, _ = np.linalg.svd(V, full_matrices=False)
    if scale is None:
        scale = np.sqrt((V * V).sum(0)).max()
    keep = s > rel_tol * max(scale, 1e-300)
    if keep.sum() == 0:
        return None
    return U[:, keep]


def r_threshold(p, df):
    """|r| cut-off equal to a two-sided t-test p-value p with df degrees of freedom."""
    tc = stats.t.isf(np.asarray(p, dtype=np.float64) / 2.0, df)
    return tc / np.sqrt(df + tc * tc)


# --------------------------------------------------------------------------------------------
# Layer 1: tails of U with U^2 ~ Beta(1/2, nu/2)  (Section 3)
# --------------------------------------------------------------------------------------------
def beta_tail2(u, nu):
    """P(|U| > u) for U^2 ~ Beta(1/2, nu/2); u >= 0. Exact (regularised incomplete beta)."""
    u = np.abs(np.asarray(u, dtype=np.float64))
    out = np.zeros_like(u)
    m = u < 1.0
    out[m] = special.betainc(nu / 2.0, 0.5, 1.0 - u[m] ** 2)
    return out


class BetaTail:
    """Fast one-sided tail P(U > a), a in R, by interpolation of log P on a fine grid."""

    def __init__(self, nu, step=5e-5):
        self.nu = float(nu)
        a = np.arange(0.0, 1.0, step)
        t2 = beta_tail2(a, self.nu)
        with np.errstate(divide="ignore"):
            lp = np.log(0.5 * t2)
        lp[~np.isfinite(lp)] = -800.0
        self.a = a
        self.lp = lp
        self.step = step

    def upper(self, x):
        """P(U > x) for any real x."""
        x = np.asarray(x, dtype=np.float64)
        ax = np.abs(x)
        pos = ax / self.step
        i = np.minimum(pos.astype(np.int64), len(self.a) - 2)
        f = pos - i
        lp = self.lp[i] * (1.0 - f) + self.lp[i + 1] * f
        p = np.exp(lp)
        p[ax >= self.a[-1]] = 0.0
        return np.where(x >= 0, p, 1.0 - p)

    def two_sided_shift(self, mu, sigma, rc):
        """P(|mu + sigma U| > rc)."""
        sigma = np.maximum(sigma, 1e-9)
        return self.upper((rc - mu) / sigma) + self.upper((rc + mu) / sigma)


# --------------------------------------------------------------------------------------------
# Layer 2: exact permutation moments and the Pearson tail (Section 5)
# --------------------------------------------------------------------------------------------
def perm_m2_m4(A4, B4, n):
    """Exact E[r^2], E[r^4] of r = sum_i a_i b_pi(i) over uniform random permutations pi,
    where a and b each have zero sum and unit sum of squares, A4 = sum a^4, B4 = sum b^4."""
    A4 = np.asarray(A4, dtype=np.float64)
    B4 = np.asarray(B4, dtype=np.float64)
    n = float(n)
    n2 = n * (n - 1.0)
    n3 = n2 * (n - 2.0)
    n4 = n3 * (n - 3.0)
    m2 = 1.0 / (n - 1.0)
    m4 = (A4 * B4 / n
          + 3.0 * (1.0 - A4) * (1.0 - B4) / n2
          + 4.0 * A4 * B4 / n2
          + 6.0 * (2.0 * A4 - 1.0) * (2.0 * B4 - 1.0) / n3
          + (3.0 - 6.0 * A4) * (3.0 - 6.0 * B4) / n4)
    return m2, m4


def perm_excess_kurtosis(A4, B4, n):
    """Kurtosis of the permutation law of r minus its value for two Gaussian-like vectors
    (A4 = B4 = 3/(n+2))."""
    m2, m4 = perm_m2_m4(A4, B4, n)
    g = 3.0 / (n + 2.0)
    m2g, m4g = perm_m2_m4(g, g, n)
    return m4 / m2 ** 2 - m4g / m2g ** 2


def pearson_tail2(u, nu, dkappa):
    """P(|V| > u) for a symmetric V with E V^2 = 1/(nu+1) and kurtosis 3(nu+1)/(nu+3) + dkappa.
    Pearson type II (kappa < 3) or type VII (kappa >= 3). dkappa = 0 gives the Beta law."""
    u = np.abs(np.asarray(u, dtype=np.float64))
    dk = np.asarray(dkappa, dtype=np.float64)
    u, dk = np.broadcast_arrays(u, dk)
    kap = 3.0 * (nu + 1.0) / (nu + 3.0) + dk
    kap = np.clip(kap, 1.05, None)
    m2 = 1.0 / (nu + 1.0)
    out = np.empty(u.shape)
    lo = kap < 3.0 - 1e-9
    hi = kap > 3.0 + 1e-9
    mid = ~(lo | hi)
    if lo.any():
        nup = 3.0 * (kap[lo] - 1.0) / (3.0 - kap[lo])
        s = np.sqrt(m2 * (nup + 1.0))
        w = u[lo] / s
        o = np.zeros_like(w)
        mm = w < 1.0
        o[mm] = special.betainc(nup[mm] / 2.0, 0.5, 1.0 - w[mm] ** 2)
        out[lo] = o
    if hi.any():
        nup = 4.0 + 6.0 / (kap[hi] - 3.0)
        s = np.sqrt(m2 * (nup - 2.0) / nup)
        out[hi] = 2.0 * special.stdtr(nup, -u[hi] / s)
    if mid.any():
        out[mid] = 2.0 * special.ndtr(-u[mid] / np.sqrt(m2))
    return out


# --------------------------------------------------------------------------------------------
# Layer 3 helpers: expression factors and the Gaussian (Mehler) variance check (Section 4)
# --------------------------------------------------------------------------------------------
def expression_factors(W, Kmax=50, margin=1.05):
    """Eigen-decomposition of the gene Gram matrix sum_g w_g w_g^T (W: genes x n).
    K = number of eigenvalues above the Marchenko-Pastur upper edge of G uncorrelated
    directions in the d' dimensional space, times `margin`, capped at Kmax."""
    Gm = W.T @ W
    ev, evec = np.linalg.eigh(Gm)
    order = np.argsort(ev)[::-1]
    ev = ev[order]
    evec = evec[:, order]
    tot = float(ev.sum())
    dprime = int((ev > 1e-8 * ev[0]).sum())
    ngene = W.shape[0]
    edge = (tot / dprime) * (1.0 + np.sqrt(dprime / ngene)) ** 2
    K = int(min(Kmax, (ev[:dprime] > margin * edge).sum()))
    info = dict(dprime=dprime, edge=edge, eig_share_top1=float(ev[0] / tot),
                eig_share_topK=float(ev[:K].sum() / tot) if K else 0.0,
                participation_ratio=float(tot ** 2 / (ev[:dprime] ** 2).sum()), K=K,
                eig_top10=";".join(f"{x / tot:.4g}" for x in ev[:10]),
                factor_max_sample_weight=float((evec[:, :K] ** 2).max()) if K else 0.0)
    return evec[:, :K], ev[:K], info


def hermite_cov_coeffs(c, kmax=400):
    """b_k = c_k^2 / k! for the indicator 1{|Z| > c}, k = 1..kmax (zero for odd k), so that
    Cov(1{|Z1|>c}, 1{|Z2|>c}) = sum_k b_k rho^k for a standard bivariate normal pair."""
    phi = stats.norm.pdf(c)
    h = np.zeros(kmax + 1)          # h_k = He_k(c)/sqrt(k!)
    h[0] = 1.0
    h[1] = c
    for k in range(1, kmax):
        h[k + 1] = (c * h[k] - np.sqrt(k) * h[k - 1]) / np.sqrt(k + 1.0)
    b = np.zeros(kmax + 1)
    ks = np.arange(1, kmax + 1)
    b[1:] = 4.0 * phi ** 2 * h[:-1] ** 2 / ks
    b[1::2] = 0.0                   # odd k vanish
    return b


def biv_tail_cov(rho, c, npts=3000):
    """Cov(1{|Z1|>c}, 1{|Z2|>c}) for a standard bivariate normal pair with correlation rho.
    Vectorised trapezoid rule over Z1 = c + w on a dense grid that is fine near w = 0
    (relative error below 1e-4 against adaptive quadrature for |rho| <= 0.9999)."""
    rho = np.atleast_1d(np.asarray(rho, dtype=np.float64))
    p = 2.0 * stats.norm.sf(c)
    w = np.concatenate([[0.0], np.geomspace(1e-7, 14.0, npts)])
    z = c + w
    lw = stats.norm.logpdf(z)
    out = np.empty_like(rho)
    for i0 in range(0, rho.size, 256):
        r = rho[i0:i0 + 256, None]
        s = np.sqrt(np.clip(1.0 - r * r, 1e-300, None))
        f = np.exp(lw)[None, :] * (special.ndtr(-(c - r * z[None, :]) / s)
                                   + special.ndtr((-c - r * z[None, :]) / s))
        val = np.trapezoid(f, w, axis=1)
        out[i0:i0 + 256] = 2.0 * val - p * p
    return out


def corr_histogram(U, bins, block=2048, labels=None):
    """Histogram of all pairwise correlations rho_ab = <u_a, u_b> (rows of U are unit vectors),
    over ordered pairs a != b (and, if labels are given, with different labels); returns counts
    per bin and the diagonal count."""
    m = U.shape[0]
    counts = np.zeros(len(bins) - 1)
    U32 = U.astype(np.float32)
    for i in range(0, m, block):
        R = U32[i:i + block] @ U32.T
        for k in range(R.shape[0]):
            R[k, i + k] = 2.0       # mark the diagonal, it falls outside the bins
        if labels is not None:
            same = labels[i:i + block, None] == labels[None, :]
            R[same] = 2.0
        counts += np.histogram(R.ravel(), bins=bins)[0]
    return counts, m


def mehler_var(histG, histY, centers, mG, mY, c, rho_switch=0.6, kmax=3000, d=None):
    """Var[H] for H = sum_{j,g} 1{|z_jg| > c} when z is jointly Gaussian with
    corr(z_jg, z_j'g') = rhoG_jj' * rhoY_gg' (Section 4.2). histG/histY: off-diagonal ordered
    pair counts per correlation bin (bin centres `centers`); diagonals (rho = 1) are added here.
    Series: Var = sum_k b_k M_k^G M_k^Y with M_k = sum over pairs of rho^k (separable). For
    cells with |rhoG rhoY| > rho_switch the truncated series is replaced by quadrature."""
    p = 2.0 * stats.norm.sf(c)
    b = hermite_cov_coeffs(c, kmax)
    wG = np.append(histG, mG)
    wY = np.append(histY, mY)
    cG = np.append(centers, 1.0)
    cY = np.append(centers, 1.0)
    ks = np.nonzero(b)[0]
    nzG = wG > 0
    nzY = wY > 0
    total = 0.0
    with np.errstate(under="ignore"):
        for k in ks:
            total += b[k] * float((wG[nzG] * cG[nzG] ** k).sum()) * float((wY[nzY] * cY[nzY] ** k).sum())
    # Haar correction of the k = 2 term (Section 4.2): the Gaussian copula counts the
    # isotropic part of the sample correlations, which a random rotation of the sample space
    # does not move. Exact second moment: 2 (M2G - mG^2/d)(M2Y - mY^2/d) d^2/((d-1)(d+2)).
    if d is not None:
        M2G = float((wG * cG ** 2).sum())
        M2Y = float((wY * cY ** 2).sum())
        tG = max(M2G - mG ** 2 / d, 0.0)
        tY = max(M2Y - mY ** 2 / d, 0.0)
        total += b[2] * (tG * tY * d * d / ((d - 1.0) * (d + 2.0)) - M2G * M2Y)
    # correction for strongly correlated cells
    iG = np.nonzero(nzG & (np.abs(cG) > rho_switch))[0]
    iY = np.nonzero(nzY & (np.abs(cY) > rho_switch))[0]
    if iG.size and iY.size:
        prod = np.outer(cG[iG], cY[iY])
        W = np.outer(wG[iG], wY[iY])
        big = np.abs(prod) > rho_switch
        pv = prod[big]
        wv = W[big]
        with np.errstate(under="ignore"):
            ser = sum(b[k] * pv ** k for k in ks)
        uq, inv = np.unique(np.round(pv, 4), return_inverse=True)
        ex = np.where(np.abs(uq) >= 0.99995, p * (1 - p), 0.0)
        mid = np.abs(uq) < 0.99995
        if mid.any():
            ex[mid] = biv_tail_cov(uq[mid], c)
        total += float((wv * (ex[inv] - ser)).sum())
    return total


# --------------------------------------------------------------------------------------------
# trans mask
# --------------------------------------------------------------------------------------------
class TransMask:
    """cis = same chromosome and locus within `window` bp of the gene body (distance to the
    nearest boundary, zero inside the gene). Everything else is trans. `extra_drop(j)` may return
    gene indices to drop as well for locus j (R6b)."""

    def __init__(self, loci_chr, loci_pos, gene_chr, gene_start, gene_end, window=1_000_000,
                 extra_drop=None):
        self.lc = np.asarray(loci_chr).astype(str)
        self.lp = np.asarray(loci_pos, dtype=np.int64)
        self.gc = np.asarray(gene_chr).astype(str)
        self.gs = np.asarray(gene_start, dtype=np.int64)
        self.ge = np.asarray(gene_end, dtype=np.int64)
        self.window = window
        self.extra = extra_drop
        self.by_chr = {c: np.nonzero(self.gc == c)[0] for c in np.unique(self.gc)}

    def same_chr(self, j):
        return self.by_chr.get(self.lc[j], np.zeros(0, dtype=np.int64))

    def cis(self, j):
        idx = self.same_chr(j)
        p = self.lp[j]
        s = self.gs[idx]
        e = self.ge[idx]
        dist = np.where((p >= s) & (p <= e), 0, np.minimum(np.abs(p - s), np.abs(p - e)))
        out = idx[dist <= self.window]
        if self.extra is not None:
            ex = np.asarray(self.extra(j), dtype=np.int64)
            if ex.size:
                out = np.union1d(out, ex)
        return out

    def interchrom_drop(self, j):
        """Genes not tested as inter-chromosomal pairs: same chromosome, plus extra drops."""
        out = self.same_chr(j)
        if self.extra is not None:
            ex = np.asarray(self.extra(j), dtype=np.int64)
            if ex.size:
                out = np.union1d(out, ex)
        return out

    def n_tests(self, ngene, loci=None, interchrom=False):
        loci = range(len(self.lc)) if loci is None else loci
        if interchrom:
            return int(sum(ngene - len(self.interchrom_drop(j)) for j in loci))
        return int(sum(ngene - len(self.cis(j)) for j in loci))


# --------------------------------------------------------------------------------------------
# LD clusters
# --------------------------------------------------------------------------------------------
def ld_clusters(Gu, r2=0.5, block=1024):
    """Connected components of loci with residual genotype r^2 > r2."""
    m = Gu.shape[0]
    parent = np.arange(m)

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for i in range(0, m, block):
        R = Gu[i:i + block] @ Gu.T
        ii, jj = np.nonzero(R * R > r2)
        for a, b in zip(ii + i, jj):
            if a < b:
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[max(ra, rb)] = min(ra, rb)
    roots = np.array([find(a) for a in range(m)])
    _, lab = np.unique(roots, return_inverse=True)
    return lab


# --------------------------------------------------------------------------------------------
# the predictor
# --------------------------------------------------------------------------------------------
DEFAULT_FIXED = ("bonferroni", 1e-6, 1e-8)


class NullModel:
    """Predictor. See module docstring. All inputs are numpy arrays in the same sample order.

    G : loci x n residualised dosage      Y : genes x n residualised expression
    df: residual degrees of freedom of the scan (n - 2 - q)
    mask : TransMask
    C : covariate matrix with intercept (needed for perm/structured)
    pop : population label per sample (needed for perm/structured)
    pcs : n x P ancestry PCs of the arm (needed for structured)
    """

    def __init__(self, G, Y, df, mask, C=None, pop=None, pcs=None, Kmax=50, Q=4096,
                 seed=20261210, mu_step=5e-4, mu_max=0.8, sig_step=5e-3, sig_min=0.05,
                 use_kurtosis=True, ld_r2=0.5, nsub_mult=8000, verbose=False):
        self.verbose = verbose
        self.Gu, okG = unit_rows(G)
        self.Yu, okY = unit_rows(Y)
        if not okG.all() or not okY.all():
            raise ValueError("zero-variance rows in G or Y; drop them first")
        self.m, self.n = self.Gu.shape
        self.ng = self.Yu.shape[0]
        self.df = int(df)
        self.d = self.df + 1
        self.mask = mask
        self.C = C
        self.pop = None if pop is None else np.asarray(pop).astype(str)
        self.pcs = pcs
        self.Kmax = Kmax
        self.Q = Q
        self.seed = seed
        self.mu_step, self.mu_max, self.sig_step, self.sig_min = mu_step, mu_max, sig_step, sig_min
        self.use_kurtosis = use_kurtosis
        self.nsub_mult = nsub_mult
        self.A4 = (self.Gu ** 4).sum(1)
        self.B4 = (self.Yu ** 4).sum(1)
        self.ld = ld_clusters(self.Gu, ld_r2)
        self.cis = [mask.cis(j).astype(np.int32) for j in range(self.m)]
        self.samechr = [mask.interchrom_drop(j).astype(np.int32) for j in range(self.m)]

    # ---------------- axes for each null type
    def axes(self, null_type):
        if null_type == "free":
            return None
        if self.pop is None or self.C is None:
            raise ValueError(f"{null_type} needs C and pop")
        pops = np.unique(self.pop)
        ind = np.stack([(self.pop == p).astype(np.float64) for p in pops], axis=1)
        V = ind
        if null_type == "structured":
            if self.pcs is None:
                raise ValueError("structured needs pcs")
            V = np.concatenate([ind, np.asarray(self.pcs, dtype=np.float64)], axis=1)
        elif null_type != "perm":
            raise ValueError(null_type)
        V = V - V.mean(axis=0, keepdims=True) if self.C is None else V
        scale = float(np.sqrt((V * V).sum(0)).max())
        return orth_basis(residualise(V, self.C), rel_tol=1e-6, scale=scale)

    # ---------------- threshold grid
    def threshold_grid(self, n_tests_list, extra=()):
        tail = list(np.logspace(-14, np.log10(0.05), 56))
        fixed = [1e-6, 1e-8] + [0.05 / N for N in n_tests_list] + list(extra)
        med = list(np.linspace(0.25, 0.75, 41))
        grid = np.unique(np.array(tail + fixed + med))
        return grid

    # ---------------- main entry
    def predict(self, null_type, locus_sets=None, n_mc=2000, alpha=0.05, extra_thresholds=(),
                pair_sets=("trans", "interchrom"), calibrate=True):
        """Return dict with per-set predictions. locus_sets: dict name -> index array of loci."""
        if locus_sets is None:
            locus_sets = {"all": np.arange(self.m)}
        rng = np.random.default_rng(self.seed)
        E = self.axes(null_type)
        A = 0 if E is None else E.shape[1]
        nu = self.d - A - 1
        info = dict(null_type=null_type, A=A, nu=nu)

        # N per (locus set, pair set)
        ntests = {}
        for ls, idx in locus_sets.items():
            for ps in pair_sets:
                if ps == "trans":
                    ntests[(ls, ps)] = int(sum(self.ng - len(self.cis[j]) for j in idx))
                else:
                    ntests[(ls, ps)] = int(sum(self.ng - len(self.samechr[j]) for j in idx))
        grid = self.threshold_grid(sorted(set(ntests.values())), extra_thresholds)
        rc = r_threshold(grid, self.df)
        tail_cols = grid <= 0.05 + 1e-15
        T = len(grid)
        info["grid"] = grid

        # projections
        if A:
            beta = self.Gu @ E                     # m x A
            gam = self.Yu @ E                      # G x A
            sig_j = np.sqrt(np.clip(1.0 - (beta ** 2).sum(1), 0.0, 1.0))
            om_g = np.sqrt(np.clip(1.0 - (gam ** 2).sum(1), 0.0, 1.0))
            W = self.Yu - gam @ E.T               # gene complement vectors
            info["locus_axis_r2_median"] = float(np.median(1 - sig_j ** 2))
            info["locus_axis_r2_p95"] = float(np.quantile(1 - sig_j ** 2, 0.95))
            info["gene_axis_r2_median"] = float(np.median(1 - om_g ** 2))
            info["gene_axis_r2_p95"] = float(np.quantile(1 - om_g ** 2, 0.95))
        else:
            beta = gam = None
            sig_j = np.ones(self.m)
            om_g = np.ones(self.ng)
            W = self.Yu
        bt = BetaTail(nu)

        # ---------- Layer 1: per-locus expected counts lam_bar[j, t] and central part lam0[j, t]
        lam_bar = {ps: np.zeros((self.m, T)) for ps in ("trans", "interchrom")}
        lam0 = {ps: np.zeros((self.m, T)) for ps in ("trans", "interchrom")}
        if A == 0:
            p_null = bt.two_sided_shift(0.0, 1.0, rc)
            for j in range(self.m):
                nt = self.ng - len(self.cis[j])
                ni = self.ng - len(self.samechr[j])
                lam_bar["trans"][j] = nt * p_null
                lam_bar["interchrom"][j] = ni * p_null
            lam0 = {k: v.copy() for k, v in lam_bar.items()}
        else:
            nmu = int(round(2 * self.mu_max / self.mu_step)) + 1
            mu_c = np.linspace(-self.mu_max, self.mu_max, nmu)
            nsg = int(round((1.0 - self.sig_min) / self.sig_step)) + 1
            sg_c = np.linspace(self.sig_min, 1.0, nsg)
            # table P[mu_bin, sig_bin, t] (float32)
            table = np.empty((nmu, nsg, T), dtype=np.float32)
            for b, s in enumerate(sg_c):
                table[:, b, :] = bt.two_sided_shift(mu_c[:, None], s, rc[None, :])
            mu0 = nmu // 2
            info["mu_clipped_pairs"] = 0
            chunk = 32
            for j0 in range(0, self.m, chunk):
                j1 = min(self.m, j0 + chunk)
                mu = beta[j0:j1] @ gam.T                       # (c x G)
                sg = sig_j[j0:j1, None] * om_g[None, :]
                info["mu_clipped_pairs"] += int((np.abs(mu) > self.mu_max).sum())
                mb = np.clip(np.rint((mu + self.mu_max) / self.mu_step), 0, nmu - 1).astype(np.int64)
                sb = np.clip(np.rint((sg - self.sig_min) / self.sig_step), 0, nsg - 1).astype(np.int64)
                for r, j in enumerate(range(j0, j1)):
                    cells = mb[r] * nsg + sb[r]
                    cells0 = mu0 * nsg + sb[r]
                    flatT = table.reshape(nmu * nsg, T)
                    for ps, drop in (("trans", self.cis[j]), ("interchrom", self.samechr[j])):
                        keep = np.ones(self.ng, dtype=bool)
                        keep[drop] = False
                        u, cnt = np.unique(cells[keep], return_counts=True)
                        lam_bar[ps][j] = cnt @ flatT[u].astype(np.float64)
                        u0, cnt0 = np.unique(cells0[keep], return_counts=True)
                        lam0[ps][j] = cnt0 @ flatT[u0].astype(np.float64)

        # ---------- Layer 2: kurtosis excess (tail thresholds only; added to the central part)
        heavy = {ps: np.zeros((self.m, T)) for ps in ("trans", "interchrom")}
        if self.use_kurtosis:
            Ka = np.log(np.clip(self.n * self.A4, 1.0, None))
            Kb = np.log(np.clip(self.n * self.B4, 1.0, None))
            na_b, nb_b = 60, 160
            ea = np.linspace(0.0, np.log(self.n) + 1e-9, na_b + 1)
            eb = np.linspace(0.0, np.log(self.n) + 1e-9, nb_b + 1)
            ac = np.exp(0.5 * (ea[1:] + ea[:-1])) / self.n
            bc = np.exp(0.5 * (eb[1:] + eb[:-1])) / self.n
            abin = np.clip(np.digitize(Ka, ea) - 1, 0, na_b - 1)
            bbin = np.clip(np.digitize(Kb, eb) - 1, 0, nb_b - 1)
            dk = perm_excess_kurtosis(ac[:, None], bc[None, :], self.n)       # na x nb
            ex = np.zeros((na_b, nb_b, T))
            tc = np.nonzero(tail_cols)[0]
            for t in tc:
                ex[:, :, t] = pearson_tail2(rc[t], nu, dk) - beta_tail2(rc[t], nu)
            hist_all = np.bincount(bbin, minlength=nb_b).astype(np.float64)
            for j in range(self.m):
                for ps, drop in (("trans", self.cis[j]), ("interchrom", self.samechr[j])):
                    h = hist_all - np.bincount(bbin[drop], minlength=nb_b)
                    heavy[ps][j] = h @ ex[abin[j]]
            info["dkappa_pairs_median"] = float(np.median(dk[abin[:200]][:, bbin[:2000]]))
            info["locus_kurtosis_median"] = float(np.median(self.n * self.A4))
            info["gene_kurtosis_median"] = float(np.median(self.n * self.B4))
            info["gene_kurtosis_p99"] = float(np.quantile(self.n * self.B4, 0.99))

        # ---------- Layer 3: hotspot multiplier M[q, t] from the K strong factors of W
        Wn, ok = unit_rows(W)  # direction of complement; scale kept via om_g below
        Wsc = W  # rows have norm om_g
        F, ev, finfo = expression_factors(Wsc, self.Kmax)
        info.update({f"factor_{k}": v for k, v in finfo.items()})
        K = F.shape[1]
        anchors = np.concatenate([np.logspace(-14, np.log10(0.05), 9), [1e-6, 1e-8, 0.3, 0.5, 0.7]])
        tMi = np.unique([int(np.argmin(np.abs(np.log(grid) - np.log(x)))) for x in anchors])
        tM = grid[tMi]
        M = np.ones((self.Q, T))
        wq = np.ones(self.Q)
        if K > 0:
            L = Wsc @ F                                   # G x K loadings
            rho_g = np.sqrt(np.clip(om_g ** 2 - (L ** 2).sum(1), 1e-12, None))
            dprime = finfo["dprime"]
            nu_r = dprime - K - 1
            btr = BetaTail(nu_r)
            # design for xi (Section 4.3): half plain Sobol points, half with one coordinate
            # (k = q mod K) inflated by s_is; defensive importance weights, bounded by 2.
            s_is = 2.5
            sob = qmc.Sobol(K + 1, scramble=True, seed=self.seed)
            Uq = np.clip(sob.random(self.Q), 1e-12, 1 - 1e-12)
            Z = stats.norm.ppf(Uq[:, :K])
            half = self.Q // 4
            kk = np.arange(self.Q - half) % K
            Z[half + np.arange(self.Q - half), kk] *= s_is
            lr = np.log(1.0 / s_is) + 0.5 * Z ** 2 * (1.0 - 1.0 / s_is ** 2)   # log phi_s/phi
            wq = 1.0 / (0.25 + 0.75 * np.exp(lr).mean(1))
            wq = wq / wq.mean()
            R2 = stats.chi2.ppf(Uq[:, K], dprime - K)
            xi = Z / np.sqrt((Z ** 2).sum(1) + R2)[:, None]      # law of the K-coordinates
            rem = np.sqrt(np.clip(1.0 - (xi ** 2).sum(1), 0.0, 1.0))
            # gene subset for the rate (numerical shortcut; Lambda scaled by G / n_sub)
            gsub = np.arange(self.ng)
            if self.ng > self.nsub_mult:
                gsub = np.sort(np.random.default_rng(self.seed + 1).choice(self.ng, self.nsub_mult,
                                                                           replace=False))
            Ls = L[gsub]
            rs = rho_g[gsub]
            Lam = np.zeros((self.Q, len(tM)))
            for q0 in range(0, self.Q, 128):
                q1 = min(self.Q, q0 + 128)
                sh = Ls @ xi[q0:q1].T                               # G_sub x qc
                sc = rs[:, None] * rem[None, q0:q1]
                for k, t in enumerate(tMi):
                    Lam[q0:q1, k] = btr.two_sided_shift(sh, sc, rc[t]).sum(0)
            Lam *= self.ng / len(gsub)
            Lmean = (wq[:, None] * Lam).mean(0)
            Mq = Lam / Lmean[None, :]
            lt = np.log(grid)
            ltM = np.log(grid[tMi])
            for q in range(self.Q):
                M[q] = np.interp(lt, ltM, Mq[q])
            p_an = np.array([bt.two_sided_shift(0.0, om_g, rc[t]).sum() for t in tMi])
            info["qmc_vs_analytic_central_ratio_min"] = float((Lmean / p_an).min())
            info["qmc_vs_analytic_central_ratio_max"] = float((Lmean / p_an).max())
            info["is_weight_min"] = float(wq.min())
            info["is_ess_fraction"] = float(wq.sum() ** 2 / (wq ** 2).sum() / self.Q)
            for lab, x in (("1e-6", 1e-6), ("1e-8", 1e-8), ("median", 0.5)):
                i = int(np.argmin(np.abs(grid[tMi] - x)))
                info[f"multiplier_var_at_{lab}"] = float((wq * (Mq[:, i] - 1) ** 2).mean())
        self._wq = wq
        info["K"] = K
        VM = (wq[:, None] * (M - 1.0) ** 2).mean(0)

        # ---------- Layer 3b: exact Gaussian (Mehler) variance of the central count, all pairs,
        # including the coupling of loci through the shared sample permutation (Section 4.2)
        Lc = self.Gu - (beta @ E.T if A else 0.0)
        Lu, _ = unit_rows(Lc)
        Wu, _ = unit_rows(W)
        pc_M = bt.two_sided_shift(0.0, 1.0, rc[tMi])
        Vmeh = self._mehler_curve(Lu, Wu, pc_M, locus_sets, rng, dim=self.d - A)
        info["mehler_thresholds"] = ";".join(f"{x:.3g}" for x in grid[tMi])

        # ---------- Layer 4: Monte Carlo of the model for each locus set and pair set
        out = {}
        for ls, idx in locus_sets.items():
            for ps in pair_sets:
                N = ntests[(ls, ps)]
                lc = lam0[ps][idx] + heavy[ps][idx]                # central rate
                ls_ = np.clip(lam_bar[ps][idx] - lam0[ps][idx], 0.0, None)  # structured excess
                lam_mean = lc + ls_
                # frailty variance v(t): adds the cross-locus covariance that the independent
                # per-locus mixture misses (Section 4.4)
                g0 = lam0[ps][idx][:, tMi]
                Lam = g0.sum(0)
                S2 = (g0 ** 2).sum(0)
                # the Hermite series counts all m x G pairs; rescale to the pairs this set tests
                Vt = Vmeh[ls] * (N / (len(idx) * self.ng)) ** 2
                vM = np.clip(Vt / np.maximum(Lam ** 2 + S2 * VM[tMi], 1e-300), 0.0, None)
                v = np.exp(np.interp(np.log(grid), np.log(grid[tMi]), np.log(vM + 1e-12))) - 1e-12
                v = np.clip(v, 0.0, None)
                if not calibrate:
                    v = np.zeros_like(v)
                res = self._mc(lc, ls_, M, grid, N, n_mc, alpha, rng, self.ld[idx],
                               extra_thresholds, frailty=v, lh=heavy[ps][idx])
                res["mehler_cross_var"] = dict(zip(grid[tMi], Vt))
                res["frailty_v"] = v
                res["N"] = N
                res["lam_locus"] = lam_mean
                res["E_count_grid"] = lam_mean.sum(0)
                res["grid"] = grid
                # mean-field BH and lambda_GC
                Ecount = lam_mean.sum(0)
                res["bh_meanfield"] = _bh_meanfield(grid, Ecount, N, alpha)
                res["lambda_meanfield"] = _lambda_from_curve(grid, Ecount / N)
                out[(ls, ps)] = res
        return out, info

    # ---------------- Monte Carlo of the fitted model (not of the data)
    def _mehler_curve(self, Lu, Wu, pcs, locus_sets, rng, dim, nsub=8000):
        """Cross-locus part of the variance of the central count (Section 4.4):
        V_cross = V(all loci, pairs within an LD cluster removed) - m * V(one locus), each from
        the Hermite series with the Haar k = 2 term. Gene pair histogram from a gene subset."""
        bins = np.linspace(-1.0, 1.0, 4001)
        cen = 0.5 * (bins[1:] + bins[:-1])
        G = Wu.shape[0]
        s = min(G, nsub)
        sub = np.sort(rng.choice(G, s, replace=False))
        hY, _ = corr_histogram(Wu[sub], bins)
        hY = hY * (G * (G - 1.0)) / (s * (s - 1.0))
        zero = np.zeros_like(hY)
        out = {}
        for ls, idx in locus_sets.items():
            hG, mG = corr_histogram(Lu[idx], bins, labels=self.ld[idx])
            V = []
            for pc in pcs:
                c = stats.norm.isf(pc / 2.0)
                v_all = mehler_var(hG, hY, cen, mG, G, c, d=dim)
                v_one = mehler_var(zero, hY, cen, 1, G, c, d=dim)
                V.append(v_all - mG * v_one)
            out[ls] = np.array(V)
        return out

    def _mc(self, lc, ls_, M, grid, N, n_mc, alpha, rng, ld, extra=(), frailty=None, lh=None):
        """lc: central rate (Gaussian part + kurtosis excess lh); the frailty multiplies only the
        Gaussian part lc - lh, for which the cross-locus variance was computed."""
        m, T = lc.shape
        if lh is None:
            lh = np.zeros_like(lc)
        lg = lc - lh
        fixed = {"bonferroni": 0.05 / N, "1e-06": 1e-6, "1e-08": 1e-8}
        for x in extra:
            fixed[f"{x:.0e}".replace("e-0", "e-")] = float(x)
        fidx = {k: int(np.argmin(np.abs(np.log(grid) - np.log(v)))) for k, v in fixed.items()}
        _, ldl = np.unique(ld, return_inverse=True)
        ncl = ldl.max() + 1
        tot_curve = np.zeros((n_mc, T))
        per_locus = {k: np.zeros((n_mc, m), dtype=np.int32) for k in fixed}
        # global frailty eps_b(t) ~ Gamma(mean 1, var v(t)), comonotone across t
        ub = rng.random(n_mc)
        if frailty is None:
            frailty = np.zeros(T)
        eps = np.ones((n_mc, T))
        for t in range(T):
            if frailty[t] > 1e-10:
                eps[:, t] = stats.gamma.ppf(ub, a=1.0 / frailty[t], scale=frailty[t])
        bs = 100
        for b0 in range(0, n_mc, bs):
            b1 = min(n_mc, b0 + bs)
            qcl = rng.choice(M.shape[0], size=(b1 - b0, ncl), p=self._wq / self._wq.sum())
            qj = qcl[:, ldl]                                       # (b x m)
            for k, t in fidx.items():
                rate = (lg[None, :, t] * eps[b0:b1, t][:, None] + lh[None, :, t]) * M[qj, t] + ls_[None, :, t]
                per_locus[k][b0:b1] = rng.poisson(np.clip(rate, 0, None))
            # total rate curves
            for bi in range(b1 - b0):
                rate = (lg * M[qj[bi]]).sum(0) * eps[b0 + bi] + (lh * M[qj[bi]]).sum(0) + ls_.sum(0)
                tot_curve[b0 + bi] = rate
        # nested Poisson process for the total: increments along the grid
        tot_curve = np.maximum.accumulate(np.clip(tot_curve, 0, None), axis=1)
        inc = np.diff(np.concatenate([np.zeros((n_mc, 1)), tot_curve], axis=1), axis=1)
        H = np.cumsum(rng.poisson(inc), axis=1)
        res = {}
        for k, t in fidx.items():
            h = per_locus[k].sum(1)
            res[k] = dict(threshold=grid[t], mean_analytic=float((lc[:, t] + ls_[:, t]).sum()),
                          mc=h, max_locus=per_locus[k].max(1),
                          loci_hit=(per_locus[k] > 0).sum(1),
                          p_locus_zero=(self._wq[:, None] * np.exp(-(lc[:, t][None, :] * M[:, t][:, None]).clip(0)
                                              - ls_[:, t][None, :])).mean(0))
        # BH on each simulated count process
        res["bh"] = np.array([_bh_count(grid, H[b], N, alpha) for b in range(n_mc)])
        # lambda_GC from each simulated curve (median region)
        res["lambda"] = np.array([_lambda_from_curve(grid, H[b] / N) for b in range(n_mc)])
        return res


def _bh_count(grid, Hc, N, alpha):
    """BH rejections for a count curve H(t) on a log grid: R = H(t*) with
    t* = max{t : H(t) >= N t / alpha}; linear interpolation of H in log t between grid points."""
    tail = grid <= alpha
    g = grid[tail]
    h = Hc[tail].astype(np.float64)
    ok = h >= N * g / alpha
    if not ok.any():
        return 0
    i = np.nonzero(ok)[0].max()
    if i + 1 < len(g):
        # refine between g[i] and g[i+1]
        lg = np.linspace(np.log(g[i]), np.log(g[i + 1]), 200)
        hh = np.interp(lg, [np.log(g[i]), np.log(g[i + 1])], [h[i], h[i + 1]])
        okk = hh >= N * np.exp(lg) / alpha
        if not okk.any():
            return int(h[i])
        k = np.nonzero(okk)[0].max()
        return int(np.floor(hh[k]))
    return int(h[i])


def _bh_meanfield(grid, Ec, N, alpha):
    """Largest fixed point R* = E[H(alpha R*/N)] of the mean count curve (0 if none above 1)."""
    return _bh_count(grid, Ec, N, alpha) if (Ec[grid <= alpha] >= N * grid[grid <= alpha] / alpha).any() else 0


def _lambda_from_curve(grid, frac):
    """lambda_GC = qchisq(1 - t_med, 1) / 0.4549 where frac(t_med) = 0.5 (frac = share of tests
    with p <= t)."""
    m = (grid >= 0.2) & (grid <= 0.8)
    g = grid[m]
    f = np.maximum.accumulate(frac[m])
    if f[0] > 0.5:
        tmed = g[0]
    elif f[-1] < 0.5:
        tmed = g[-1]
    else:
        tmed = float(np.interp(0.5, f, g))
    return float(stats.chi2.isf(tmed, 1) / CHI2_MEDIAN)


def summarise(res_key, alpha=0.05, keys=("bonferroni", "1e-06", "1e-08")):
    """Flatten one (locus set, pair set) result into rows for predictions.tsv."""
    rows = []
    for k in keys:
        r = res_key[k]
        h = r["mc"]
        rows.append(dict(threshold=k, p_cut=r["threshold"], pred_mean=r["mean_analytic"],
                         pred_mean_mc=float(h.mean()), pred_sd=float(h.std(ddof=1)),
                         q025=float(np.quantile(h, 0.025)), q50=float(np.quantile(h, 0.5)),
                         q975=float(np.quantile(h, 0.975)), p_zero=float((h == 0).mean()),
                         max_locus_q50=float(np.quantile(r["max_locus"], 0.5)),
                         max_locus_q975=float(np.quantile(r["max_locus"], 0.975)),
                         loci_hit_mean=float(r["loci_hit"].mean())))
    bh = res_key["bh"]
    rows.append(dict(threshold="BH0.05", p_cut=np.nan, pred_mean=float(bh.mean()),
                     bh_meanfield=float(res_key["bh_meanfield"]),
                     pred_mean_mc=float(bh.mean()), pred_sd=float(bh.std(ddof=1)),
                     q025=float(np.quantile(bh, 0.025)), q50=float(np.quantile(bh, 0.5)),
                     q975=float(np.quantile(bh, 0.975)), p_zero=float((bh == 0).mean()),
                     max_locus_q50=np.nan, max_locus_q975=np.nan, loci_hit_mean=np.nan))
    lam = res_key["lambda"]
    for r in rows:
        r["lambda_gc_pred"] = res_key["lambda_meanfield"]
        r["lambda_gc_q025"] = float(np.quantile(lam, 0.025))
        r["lambda_gc_q975"] = float(np.quantile(lam, 0.975))
    return rows
