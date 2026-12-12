"""Stage 3b (POST HOC, v2): per-study diagnostics for the trustworthiness of the nominal p < 1e-8
threshold under the within-population permutation null, with thresholds backed by the v2 model
and by a synthetic check.

Two parts.

  synth   One stratum, intercept only. A gene vector (Gaussian, or exp(sigma * z), sigma in a grid)
          and a locus at Hardy-Weinberg genotype counts (minor allele frequency in a grid), for
          n = 87, 358 and 1000. For each pair: the exact standardised cumulants of S under
          permutation (skew_S = k3 / sd^3, exkurt_S = k4 / sd^4), the reader index
          H = exkurt_Y * exkurt_G / n (sample excess kurtoses of the two vectors), and the ratio of
          the v2 two-sided permutation tail at the nominal 1e-8 (and 1e-6) cut to the nominal
          level. For n = 87 and for part of n = 358 the exact permutation tail (lattice
          convolution, scripts/60_test_saddle.py) is computed as the synthetic check.
          Writes results/stage3b/simulation/diagnostic_pairs.tsv.

  shift   Gaussian-shift rule: per pair the permutation mean of r is mu = <u, w> on the population
          axes; with delta = sqrt(n) mu ~ N(0, v) across pairs, the expected two-sided tail at cut
          c is 2 Phi(-c / sqrt(1 + v)). The ratio to the nominal level is 2 at 1e-8 for v = 0.0425
          and 10 for v = 0.157. Synthetic check: random unit vectors with a set ancestry share on
          A axes, exact mixture over pairs. Writes results/stage3b/simulation/diagnostic_shift.tsv.

  arms    Per arm and main rung: n, strata, ancestry axes A, the share of genotype and of
          expression variance on the population axes (mean over loci / genes), v = n tr(S_G S_Y)
          (S_G, S_Y: mean outer products of the unit locus / gene vectors projected on the axes),
          quantiles of gene and locus skewness and excess kurtosis, and the share of trans pairs
          (random sample of 200000 pairs) above the heavy-tail thresholds. Uses only the stage 2
          inputs (genotypes, expression, covariates), never stage 2 results.
          Writes results/stage3b/diagnostics.tsv.

Usage: python3 -I scripts/67_diagnostics.py REPO_ROOT synth|shift|arms [ARM ...]
"""
import importlib.util
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.abspath(sys.argv[1])
PART = sys.argv[2]
sys.path.insert(0, os.path.join(ROOT, "src"))
import nullmodel as nm  # noqa: E402
import nullmodel_v2 as v2  # noqa: E402

S3B = os.path.join(ROOT, "results", "stage3b")
SIM = os.path.join(S3B, "simulation")
os.makedirs(SIM, exist_ok=True)


def rc_nominal(p, df):
    tc = stats.t.isf(p / 2.0, df)
    return tc / np.sqrt(df + tc * tc)


def exkurt(x, axis=-1):
    return stats.kurtosis(x, axis=axis, fisher=True, bias=True)


def skew(x, axis=-1):
    return stats.skew(x, axis=axis, bias=True)


if PART == "synth":
    spec = importlib.util.spec_from_file_location("t60", os.path.join(ROOT, "scripts", "60_test_saddle.py"))
    t60 = importlib.util.module_from_spec(spec)
    argv0 = sys.argv
    sys.argv = [argv0[0], ROOT, os.devnull]
    spec.loader.exec_module(t60)
    sys.argv = argv0
    rng = np.random.default_rng(6701)
    rows = []
    for n in (87, 358, 1000):
        for sig in (0.0, 0.5, 0.8, 1.0, 1.2, 1.4):
            z = rng.standard_normal(n)
            y = z if sig == 0 else np.exp(sig * z)
            y = y - y.mean()
            y = y / np.linalg.norm(y)
            for f in (0.01, 0.02, 0.05, 0.1, 0.2, 0.5):
                n2 = int(round(n * f * f))
                n1 = max(1, int(round(n * 2 * f * (1 - f))))
                g = np.concatenate([np.zeros(n - n1 - n2), np.ones(n1), 2 * np.ones(n2)])
                C = np.ones((n, 1))
                strata = [slice(0, n)]
                df = n - 2
                rcs = np.array([rc_nominal(1e-6, df), rc_nominal(1e-8, df)])
                G = g[None, :]
                Y = y[None, :]
                t0 = time.time()
                P = v2.pair_tails(G, Y, C, strata, np.array([0]), np.array([0]), rcs)[0]
                PG = v2.stratum_power_sums(G, strata)
                PY = v2.stratum_power_sums(Y, strata)
                mu, var, k3 = v2.perm_cumulants(PG, PY, upto=3)
                k4 = v2.perm_k4(PG, PY)
                sd = np.sqrt(var[0, 0])
                r = dict(n=n, sigma=sig, maf=f, n_het=n1, n_hom=n2, skew_Y=float(skew(y)),
                         exkurt_Y=float(exkurt(y)), skew_G=float(skew(g)), exkurt_G=float(exkurt(g)),
                         skew_S=float(k3[0, 0] / sd ** 3), exkurt_S=float(k4[0, 0] / sd ** 4),
                         ratio_v2_1e6=float(P[0] / 1e-6), ratio_v2_1e8=float(P[1] / 1e-8),
                         sec_v2=time.time() - t0)
                r["H"] = r["exkurt_Y"] * r["exkurt_G"] / n
                r["K3"] = r["skew_Y"] * r["skew_G"] / np.sqrt(n)
                exact_ok = (n == 87) or (n == 358 and f in (0.02, 0.05, 0.2) and sig in (0.0, 0.8, 1.2))
                if exact_ok:
                    t0 = time.time()
                    cnt = np.array([[n - n1 - n2, n1, n2]], dtype=float)
                    x, prob, h = t60.exact_tail(y, cnt, strata, 1e-4)
                    D = np.linalg.norm(g - g.mean())
                    for lab, rc in zip(("1e6", "1e8"), rcs):
                        thr = rc * D
                        # lattice: points at or beyond the cut, with half a cell of tolerance
                        pe = prob[(x >= thr - h / 2) | (x <= -thr + h / 2)].sum()
                        r[f"ratio_exact_{lab}"] = float(pe / (1e-6 if lab == "1e6" else 1e-8))
                    r["sec_exact"] = time.time() - t0
                    r["lattice_h"] = h
                rows.append(r)
                print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(SIM, "diagnostic_pairs.tsv"), sep="\t", index=False,
                              float_format="%.5g")

elif PART == "shift":
    # (1) model against an explicit pair-level evaluation (random unit vectors with a set share of
    # their variance on A population axes; per pair r ~ N(mu, sig^2 / n)); (2) model against the
    # within-population permutation counts of the stage 3 synthetic scenarios with Gaussian genes
    # (scripts/30_simulate_nullmodel.py, same seeds; data regenerated here).
    rng = np.random.default_rng(6702)
    rows = []
    for p in (1e-8, 1e-6):
        c = stats.norm.isf(p / 2)
        for n in (358, 1000, 2500):
            for A in (1, 3):
                for share in (0.002, 0.005, 0.01, 0.02, 0.05, 0.1):
                    m, ng = 400, 2000
                    U = rng.standard_normal((m, A))
                    U *= np.sqrt(share) / np.linalg.norm(U, axis=1, keepdims=True)
                    W = rng.standard_normal((ng, A))
                    W *= np.sqrt(share) / np.linalg.norm(W, axis=1, keepdims=True)
                    mu = U @ W.T
                    sig = np.sqrt((1.0 - (U ** 2).sum(1))[:, None] * (1.0 - (W ** 2).sum(1))[None, :])
                    sq = sig / np.sqrt(n)
                    tail = (stats.norm.sf((c / np.sqrt(n) - mu) / sq)
                            + stats.norm.cdf((-c / np.sqrt(n) - mu) / sq)).mean()
                    vv = n * float(np.trace((U.T @ U / m) @ (W.T @ W / ng)))
                    rows.append(dict(check="pairs", scenario="", p=p, n=n, A=A, share=share, v=vv,
                                     ratio_check=tail / p,
                                     ratio_model=2 * stats.norm.sf(c / np.sqrt(1 + vv)) / p))
    spec = importlib.util.spec_from_file_location("sim30", os.path.join(ROOT, "scripts", "30_simulate_nullmodel.py"))
    sim30 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sim30)
    ALLS = ["clean", "factors", "lognormal", "outliers", "lognormal_factors", "int_factors",
            "sparse_lognormal", "popshift", "distant", "admix"]
    S3 = os.path.join(ROOT, "results", "stage3", "simulation")
    for name in ("clean", "factors", "popshift", "distant", "admix"):
        rng2 = np.random.default_rng(3000 + ALLS.index(name))
        sc, pop, C, P, P2, anc, Y = sim30.make_scenario(name, rng2)
        n = len(pop)
        Yr = sim30.residualise_rows(Y, C)
        Yr = Yr[Yr.std(1) > 0]
        G0 = sim30.draw_genotypes(rng2, pop, P, P2, anc)
        G0 = G0[G0.std(1) > 0]
        ind = np.stack([(pop == k).astype(float) for k in np.unique(pop)], 1)
        E = nm.orth_basis(nm.residualise(ind, C), rel_tol=1e-6, scale=float(np.sqrt((ind * ind).sum(0)).max()))
        Gu, _ = nm.unit_rows(sim30.residualise_rows(G0, C))
        Yu, _ = nm.unit_rows(Yr)
        u, w = Gu @ E, Yu @ E
        vv = n * float(np.trace((u.T @ u / len(Gu)) @ (w.T @ w / len(Yu))))
        emp = pd.read_csv(os.path.join(S3, f"sim_{name}.tsv"), sep="\t")
        e = emp[emp.source == "perm_empirical"]
        Ntest = len(Gu) * len(Yu)
        for thr_lab, p in (("1e-4", 1e-4), ("1e-5", 1e-5), ("1e-06", 1e-6), ("1e-08", 1e-8)):
            x = e[e.threshold == thr_lab]
            if not len(x):
                continue
            c = stats.norm.isf(p / 2)
            rows.append(dict(check="scenario_perm", scenario=name, p=p, n=n, A=E.shape[1],
                             share=float((u ** 2).sum(1).mean()), v=vv,
                             ratio_check=float(x.iloc[0]["pred_mean"]) / (Ntest * p),
                             ratio_model=2 * stats.norm.sf(c / np.sqrt(1 + vv)) / p))
    D = pd.DataFrame(rows)
    D.to_csv(os.path.join(SIM, "diagnostic_shift.tsv"), sep="\t", index=False, float_format="%.5g")
    print(D.to_string())
    for p, ratio in ((1e-8, 2), (1e-8, 10), (1e-6, 2), (1e-6, 10)):
        c = stats.norm.isf(p / 2)
        cc = stats.norm.isf(ratio * p / 2)
        print(f"p {p:g}: ratio {ratio} at v = {(c / cc) ** 2 - 1:.4f}")

elif PART == "arms":
    arms = sys.argv[3:] or ["EUR", "ALL", "YRI"]
    TH = pd.read_csv(os.path.join(SIM, "diagnostic_thresholds.tsv"), sep="\t")
    thr = dict(zip(TH.key, TH.value))
    rows = []
    for arm in arms:
        rd = os.path.join(ROOT, "data", "work", "stage2_inputs", arm)
        for rung in ["R0", "R1", "R2", "R3", "R4", "R5", "R6a", "R6b"]:
            if not os.path.isdir(os.path.join(rd, rung)):
                continue
            t0 = time.time()
            d = v2.load_arm_rung(ROOT, arm, rung)
            G, Yu, C, strata = d["Graw"], d["Yu"], d["C"], d["strata"]
            m, n = G.shape
            ng = Yu.shape[0]
            ind = np.stack([(d["pop"] == p).astype(float) for p in d["pops"]], 1)
            E = nm.orth_basis(nm.residualise(ind, C), rel_tol=1e-6, scale=float(np.sqrt((ind * ind).sum(0)).max()))
            A = 0 if E is None else E.shape[1]
            Q_C, _ = np.linalg.qr(C)
            Gres = G - (G @ Q_C) @ Q_C.T
            Gu, _ = nm.unit_rows(Gres)
            if A:
                u = Gu @ E
                w = Yu @ E
                share_G = (u ** 2).sum(1)
                share_Y = (w ** 2).sum(1)
                vv = n * float(np.trace((u.T @ u / m) @ (w.T @ w / ng)))
            else:
                share_G = np.zeros(m)
                share_Y = np.zeros(ng)
                vv = 0.0
            # moments within strata (centred per stratum), pooled
            def pooled(X):
                Xc = X.copy()
                for sl in strata:
                    Xc[:, sl] -= Xc[:, sl].mean(1, keepdims=True)
                return skew(Xc), exkurt(Xc)
            sY, kY = pooled(Yu)
            sG, kG = pooled(G)
            rng = np.random.default_rng(6703)
            jj = rng.integers(0, m, 200000)
            gg = rng.integers(0, ng, 200000)
            H = kY[gg] * kG[jj] / n
            K3 = sY[gg] * sG[jj] / np.sqrt(n)
            r = dict(arm=arm, role={"EUR": "development"}.get(arm, "held-out"), rung=rung, n=n,
                     n_strata=len(strata), A=A, m=m, genes=ng,
                     share_G_mean=float(share_G.mean()), share_Y_mean=float(share_Y.mean()),
                     share_G_q99=float(np.quantile(share_G, 0.99)), share_Y_q99=float(np.quantile(share_Y, 0.99)),
                     shift_v=vv, shift_ratio_1e8_model=float(2 * stats.norm.sf(stats.norm.isf(5e-9) / np.sqrt(1 + vv)) / 1e-8),
                     skew_Y_median=float(np.median(sY)), skew_Y_q99=float(np.quantile(sY, 0.99)),
                     exkurt_Y_median=float(np.median(kY)), exkurt_Y_q99=float(np.quantile(kY, 0.99)),
                     skew_G_median=float(np.median(sG)), exkurt_G_median=float(np.median(kG)),
                     exkurt_G_q99=float(np.quantile(kG, 0.99)),
                     H_median=float(np.median(H)), H_q99=float(np.quantile(H, 0.99)),
                     share_pairs_H_above_x2=float((H > thr["H_x2_1e8"]).mean()),
                     share_pairs_H_above_x10=float((H > thr["H_x10_1e8"]).mean()),
                     shift_flag_x2=bool(vv > thr["v_x2_1e8"]), shift_flag_x10=bool(vv > thr["v_x10_1e8"]))
            rows.append(r)
            print(arm, rung, f"{time.time() - t0:.0f}s", {k: r[k] for k in ("n", "A", "shift_v", "H_median", "H_q99",
                                                                         "share_pairs_H_above_x2")}, flush=True)
    out = os.path.join(S3B, "diagnostics.tsv")
    D = pd.DataFrame(rows)
    if os.path.exists(out):
        old = pd.read_csv(out, sep="\t")
        old = old[~old.arm.isin(arms)]
        D = pd.concat([old, D])
    D.to_csv(out, sep="\t", index=False, float_format="%.5g")
