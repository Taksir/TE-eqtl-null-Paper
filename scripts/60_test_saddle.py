"""Stage 3b: check of the conditional saddlepoint (src/nullmodel_v2.SaddlePath) against the exact
permutation law of S = sum_i y_i g_pi(i) for single synthetic pairs.

Exact law: dynamic programme over samples on a lattice for S (step h), with the dosage counts per
stratum as state; strata are convolved. This is exact up to the rounding of y to the lattice.
Synthetic data only (no real data are read).

Usage: python3 -I scripts/60_test_saddle.py REPO_ROOT OUTFILE
"""
import os
import sys
import time

import numpy as np
from scipy import stats
from scipy.signal import fftconvolve

ROOT = os.path.abspath(sys.argv[1])
sys.path.insert(0, os.path.join(ROOT, "src"))
import nullmodel_v2 as v2  # noqa: E402


def exact_tail_stratum(y, n1, n2, h):
    """Exact law of S_s = sum_i y_i g_pi(i) for one stratum, g with n1 ones and n2 twos.
    Returns (offset, prob) on lattice points offset + k h."""
    while True:
        q = np.rint(y / h).astype(np.int64)
        lo = 2 * min(0, q.min()) * (n1 + n2)
        hi = 2 * max(0, q.max()) * (n1 + n2)
        L = hi - lo + 1
        if (n1 + 1) * (n2 + 1) * L <= 1.2e7:
            break
        h *= 1.5
    f = np.zeros((n1 + 1, n2 + 1, L))
    f[0, 0, -lo] = 1.0
    for i, qi in enumerate(q):
        g = f.copy()
        if n1:
            g[1:, :, :] += np.roll(f[:-1, :, :], qi, axis=2)
        if n2:
            g[:, 1:, :] += np.roll(f[:, :-1, :], 2 * qi, axis=2)
        f = g
        f /= f.max()
    p = f[n1, n2]
    p = p / p.sum()
    return lo, p, h


def exact_tail(y, counts, strata, h):
    # common lattice step: the coarsest needed by any stratum
    hh = h
    for s, sl in enumerate(strata):
        hh = max(hh, exact_tail_stratum_h(y[sl], int(counts[s, 1]), int(counts[s, 2]), h))
    off, prob = 0, np.array([1.0])
    for s, sl in enumerate(strata):
        o, p, _ = exact_tail_stratum(y[sl], int(counts[s, 1]), int(counts[s, 2]), hh)
        prob = np.clip(fftconvolve(prob, p), 0.0, None)
        off += o
    x = (off + np.arange(len(prob))) * hh
    return x, prob, hh


def exact_tail_stratum_h(y, n1, n2, h):
    while True:
        q = np.rint(y / h).astype(np.int64)
        L = 2 * (max(0, q.max()) - min(0, q.min())) * (n1 + n2) + 1
        if (n1 + 1) * (n2 + 1) * L <= 1.2e7:
            return h
        h *= 1.5


def make_gene(kind, n, rng):
    z = rng.standard_normal(n)
    if kind == "gauss":
        x = z
    elif kind == "lognormal1.0":
        x = np.exp(1.0 * z)
    elif kind == "lognormal1.4":
        x = np.exp(1.4 * z)
    elif kind == "symlognormal1.2":
        x = np.sign(rng.standard_normal(n)) * np.exp(1.2 * z)
    elif kind == "outlier8":
        x = z.copy()
        x[0] += 8.0
    elif kind == "outlier15":
        x = z.copy()
        x[0] += 15.0
    else:
        raise ValueError(kind)
    x = x - x.mean()
    return x / np.linalg.norm(x)


def main():
    out = sys.argv[2]
    rng = np.random.default_rng(606)
    rows = []
    designs = {"one_stratum_358": [358], "four_strata": [89, 92, 86, 91], "one_stratum_87": [87]}
    for dname, sizes in designs.items():
        strata = []
        st = 0
        for s in sizes:
            strata.append(slice(st, st + s))
            st += s
        n = st
        for f in ((0.05,) if dname == "one_stratum_358" else ((0.05, 0.12) if dname == "four_strata" else (0.05, 0.12, 0.3))):
            for kind in ("gauss", "lognormal1.0", "lognormal1.4", "symlognormal1.2", "outlier8", "outlier15"):
                y = make_gene(kind, n, rng)
                # dosage counts at HWE expectation per stratum (rounded), at least one carrier
                cnt = []
                for s in sizes:
                    n2 = int(round(s * f * f))
                    n1 = max(1, int(round(s * 2 * f * (1 - f))))
                    cnt.append([s - n1 - n2, n1, n2])
                # (HWE-rounded counts)
                cnt = np.array(cnt, dtype=float)
                t0 = time.time()
                h = 1e-4
                x, prob, h = exact_tail(y, cnt, strata, h)
                te = time.time() - t0
                up = np.cumsum(prob[::-1])[::-1]          # P(S >= x)
                dn = np.cumsum(prob)                       # P(S <= x)
                mean = (x * prob).sum()
                sd = np.sqrt(((x - mean) ** 2 * prob).sum())
                t0 = time.time()
                lay = v2.compressed_layout(strata)
                yc, wc = v2.compress_gene(y, strata)
                stp = np.concatenate([np.full(sl.stop - sl.start, k) for k, sl in enumerate(lay)])
                order = np.argsort(-np.abs(yc) * (wc == 1))
                taus = v2.DEFAULT_TAUS
                qs_u, qs_d, eu, ed, tg = [], [], [], [], []
                for target in (1e-4, 1e-6, 1e-8, 1e-10):
                    k = np.nonzero(up >= target)[0]
                    k2 = np.nonzero(dn >= target)[0]
                    if len(k) == 0 or len(k2) == 0:
                        continue
                    k, k2 = k.max(), k2.min()
                    qs_u.append(x[k]); eu.append(up[k]); qs_d.append(x[k2]); ed.append(dn[k2]); tg.append(target)
                su = np.array([qs_u]); sdq = np.array([qs_d])
                fs = v2.FastSaddle(yc[None], wc[None], cnt[None], lay)
                (a, b, c), (d, e, f_) = fs.path(taus, sd)
                lu0 = v2.path_logtail(a, b, c, su, True)[0]
                ld0 = v2.path_logtail(d, e, f_, sdq, False)[0]
                lu1, ld1, _ = v2.conditioned_tails(yc[None], wc[None], order[None, :1], stp, cnt[None], lay,
                                                   su, sdq, taus, np.array([sd]))
                tsp = time.time() - t0
                for i, target in enumerate(tg):
                    for side, sq, pe, l0, l1 in (("upper", qs_u[i], eu[i], lu0[i], lu1[0, i]),
                                                 ("lower", qs_d[i], ed[i], ld0[i], ld1[0, i])):
                        z = (sq - mean) / sd
                        pg = stats.norm.sf(abs(z))
                        rows.append(dict(design=dname, f=f, gene=kind, side=side, target=target, s=sq, z=z,
                                         exact=pe, saddle_k0=float(np.exp(l0)), saddle_k1=float(np.exp(l1)),
                                         gauss=pg, h=h, ratio_k0=float(np.exp(l0)) / pe,
                                         ratio_k1=float(np.exp(l1)) / pe, ratio_gauss=pg / pe,
                                         sec_exact=te, sec_sp=tsp))
                print(dname, f, kind, f"exact {te:.1f}s sp {tsp:.2f}s", flush=True)
    import pandas as pd
    df = pd.DataFrame(rows)
    df.to_csv(out, sep="\t", index=False, float_format="%.4g")
    print(df.to_string())


if __name__ == "__main__":
    main()
