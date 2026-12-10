"""Stage 3 simulation check of the null model (src/nullmodel.py).

Synthetic data with known structure and NO causal effects. For each scenario:
  * expression Y (genes x n) is drawn once and then held fixed, as in a real study;
  * genotype matrix G0 is drawn from population allele frequencies (binomial, HWE);
  * comparator "perm": G0 permuted within population, R times (the stage 2 permutation design);
  * comparator "redraw": fresh genotypes from the same population (and admixture) frequencies,
    R times (a structured null with known truth: no causal effect, shared ancestry);
  * the model predicts the "perm" law from (G0, Y) and the "redraw" law from each redraw's own
    G (structured null, conditional on its ancestry projections).
Outputs in results/stage3/simulation/: one TSV per scenario plus summary.tsv.

Usage: python3 -I scripts/30_simulate_nullmodel.py OUTDIR [scenario ...] [--reps R] [--quick]
"""
import json
import os
import sys
import time

import numpy as np
from scipy import stats

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import nullmodel as nm  # noqa: E402

THRESH = {"1e-4": 1e-4, "1e-5": 1e-5, "1e-06": 1e-6, "1e-08": 1e-8}


# ------------------------------------------------------------------------------------------
# data generator
# ------------------------------------------------------------------------------------------
def make_scenario(name, rng, m=1000, ngene=6000):
    sc = dict(name=name, pops=[89, 92, 86, 91], F=[0.005, 0.005, 0.005, 0.02], tau=0.0,
              factors=0, fstrength=0.0, scale="gauss", outliers=False, sample_outliers=0,
              maf=(0.05, 0.5), admix=0.0, admix_tau=0.0)
    if name == "clean":
        pass
    elif name == "factors":
        sc.update(factors=10, fstrength=1.0)
    elif name == "lognormal":
        sc.update(scale="lognormal")
    elif name == "outliers":
        sc.update(outliers=True, sample_outliers=3)
    elif name == "lognormal_factors":
        sc.update(scale="lognormal", factors=10, fstrength=1.0, sample_outliers=2)
    elif name == "int_factors":
        sc.update(scale="int", factors=10, fstrength=1.0, sample_outliers=2)
    elif name == "sparse_lognormal":
        sc.update(scale="lognormal", maf=(0.05, 0.08))
    elif name == "popshift":
        sc.update(tau=0.3, factors=10, fstrength=1.0, F=[0.005, 0.005, 0.01, 0.03])
    elif name == "distant":
        sc.update(pops=[89, 92, 86, 91, 87], F=[0.005, 0.005, 0.01, 0.03, 0.15], tau=0.5,
                  factors=10, fstrength=1.0)
    elif name == "admix":
        sc.update(admix=1.0, admix_tau=0.6, factors=5, fstrength=0.7)
    else:
        raise ValueError(name)
    sc["m"], sc["ngene"] = m, ngene
    pops = sc["pops"]
    n = sum(pops)
    pop = np.concatenate([[k] * s for k, s in enumerate(pops)])
    sex = rng.integers(0, 2, n).astype(float)
    C = np.column_stack([np.ones(n), sex])
    # allele frequencies: ancestral MAF-ish draw, Balding-Nichols per population
    lo, hi = sc["maf"]
    p0 = rng.uniform(lo, hi, m) if hi - lo < 0.1 else np.clip(rng.beta(0.6, 1.4, m) * 0.5, lo, hi)
    P = np.empty((m, len(pops)))
    for k, F in enumerate(sc["F"]):
        a = p0 * (1 - F) / F
        b = (1 - p0) * (1 - F) / F
        P[:, k] = rng.beta(a, b)
    P = np.clip(P, 0.001, 0.999)
    # continuous admixture axis (within population), and a second frequency vector
    anc = np.zeros(n)
    P2 = None
    if sc["admix"] > 0:
        anc = rng.beta(2, 5, n)
        F2 = 0.1
        P2 = np.clip(rng.beta(p0 * (1 - F2) / F2, (1 - p0) * (1 - F2) / F2), 0.001, 0.999)
    # expression
    G_ = ngene
    Y = rng.standard_normal((G_, n))
    if sc["tau"] > 0:
        shift = rng.standard_normal((G_, len(pops))) * sc["tau"]
        Y += shift[:, pop]
    if sc["admix_tau"] > 0:
        Y += np.outer(rng.standard_normal(G_) * sc["admix_tau"], (anc - anc.mean()) / anc.std())
    if sc["factors"]:
        Kf = sc["factors"]
        Fs = rng.standard_normal((Kf, n))
        for k in range(Kf):
            frac = 0.3 if k < 3 else 0.1
            on = rng.random(G_) < frac
            load = np.zeros(G_)
            load[on] = rng.standard_normal(on.sum()) * sc["fstrength"] * (1.5 if k < 3 else 0.7)
            Y += np.outer(load, Fs[k])
    Y += np.outer(rng.standard_normal(G_) * 0.2, sex)
    if sc["sample_outliers"]:
        for i in rng.choice(n, sc["sample_outliers"], replace=False):
            on = rng.random(G_) < 0.3
            Y[on, i] += 4.0
    if sc["outliers"]:
        on = np.nonzero(rng.random(G_) < 0.05)[0]
        Y[on, rng.integers(0, n, len(on))] += rng.uniform(6, 15, len(on))
    if sc["scale"] == "lognormal":
        sd = Y.std(1, keepdims=True)
        Y = np.exp(1.2 * Y / sd + rng.normal(0, 0.5, (G_, 1)))
    elif sc["scale"] == "int":
        sd = Y.std(1, keepdims=True)
        Y = np.exp(1.2 * Y / sd)
        rk = Y.argsort(1).argsort(1) + 1
        Y = stats.norm.ppf((rk - 0.5) / n)
    sc_out = dict(sc)
    return sc_out, pop, C, P, P2, anc, Y


def draw_genotypes(rng, pop, P, P2, anc):
    if P2 is None:
        f = P[:, pop]
    else:
        f = (1 - anc)[None, :] * P[:, pop] + anc[None, :] * P2[:, None]
    return rng.binomial(2, f).astype(np.float64)


def residualise_rows(M, C):
    Qc, _ = np.linalg.qr(C)
    return M - (M @ Qc) @ Qc.T


# ------------------------------------------------------------------------------------------
# scan engine (exact Matrix eQTL statistic on residualised data)
# ------------------------------------------------------------------------------------------
def scan(Gr, Yu, df, alpha=0.05):
    Gu, _ = nm.unit_rows(Gr)
    R = (Gu.astype(np.float32) @ Yu.T.astype(np.float32))
    N = R.size
    absr = np.abs(R)
    out = {}
    for k, p in THRESH.items():
        rc = nm.r_threshold(p, df)
        per = (absr > rc).sum(1)
        out[k] = int(per.sum())
        out[k + "_max"] = int(per.max())
        out[k + "_loci"] = int((per > 0).sum())
    rcb = nm.r_threshold(0.05 / N, df)
    per = (absr > rcb).sum(1)
    out["bonferroni"] = int(per.sum())
    out["bonferroni_max"] = int(per.max())
    # BH
    rca = nm.r_threshold(alpha, df)
    sel = absr[absr > rca].astype(np.float64)
    if sel.size:
        t = sel * np.sqrt(df / (1 - sel ** 2))
        pv = np.sort(2 * stats.t.sf(t, df))
        k = np.nonzero(pv <= alpha * np.arange(1, pv.size + 1) / N)[0]
        out["BH0.05"] = int(k.max() + 1) if k.size else 0
    else:
        out["BH0.05"] = 0
    med = float(np.median(absr))
    tmed = med * np.sqrt(df / (1 - med ** 2))
    pmed = 2 * stats.t.sf(tmed, df)
    out["lambda"] = float(stats.chi2.isf(pmed, 1) / nm.CHI2_MEDIAN)
    return out


def permute_within(rng, G, pop):
    Gp = G.copy()
    for k in np.unique(pop):
        idx = np.nonzero(pop == k)[0]
        Gp[:, idx] = G[:, rng.permutation(idx)]
    return Gp


# ------------------------------------------------------------------------------------------
def model_rows(model, null_type, tag, n_mc):
    keys = ("bonferroni", "1e-4", "1e-5", "1e-06", "1e-08")
    res, info = model.predict(null_type, n_mc=n_mc, extra_thresholds=(1e-4, 1e-5),
                              pair_sets=("trans",))
    rows = nm.summarise(res[("all", "trans")], keys=keys)
    for r in rows:
        r["source"] = tag
    return rows, info, res[("all", "trans")]


def emp_rows(counts, tag):
    rows = []
    for k in ("bonferroni", "1e-4", "1e-5", "1e-06", "1e-08", "BH0.05"):
        h = np.array([c[k] for c in counts], dtype=float)
        rows.append(dict(source=tag, threshold=k, pred_mean=float(h.mean()), pred_sd=float(h.std(ddof=1)),
                         q025=float(np.quantile(h, 0.025)), q50=float(np.quantile(h, 0.5)),
                         q975=float(np.quantile(h, 0.975)), p_zero=float((h == 0).mean()),
                         max_locus_q50=float(np.quantile([c.get(k + "_max", np.nan) for c in counts], 0.5))
                         if k != "BH0.05" else np.nan,
                         lambda_gc_pred=float(np.mean([c["lambda"] for c in counts])),
                         lambda_gc_q025=float(np.quantile([c["lambda"] for c in counts], 0.025)),
                         lambda_gc_q975=float(np.quantile([c["lambda"] for c in counts], 0.975))))
    return rows


def run(name, outdir, reps, n_mc, Q, n_struct_pred, seed):
    rng = np.random.default_rng(seed)
    t0 = time.time()
    sc, pop, C, P, P2, anc, Y = make_scenario(name, rng)
    n = len(pop)
    df = n - 2 - (C.shape[1] - 1)
    Yr = residualise_rows(Y, C)
    keep = Yr.std(1) > 0
    Yr = Yr[keep]
    Yu, _ = nm.unit_rows(Yr)
    m = P.shape[0]
    G0 = draw_genotypes(rng, pop, P, P2, anc)
    G0 = G0[G0.std(1) > 0]
    G0r = residualise_rows(G0, C)
    mask = nm.TransMask(["L"] * G0.shape[0], np.zeros(G0.shape[0]), ["G"] * Yr.shape[0],
                        np.zeros(Yr.shape[0]), np.zeros(Yr.shape[0]))
    # "PCs" for structured null: noisy estimate of the admixture axis (stands in for SNP PCs)
    pcs = (anc + rng.normal(0, 0.02, n))[:, None] if sc["admix"] > 0 else rng.standard_normal((n, 1))
    rows = []
    # ---- model predictions from (G0, Y)
    model = nm.NullModel(G0r, Yr, df, mask, C=C, pop=pop.astype(str), pcs=pcs, Q=Q, seed=seed)
    infos = {}
    for nt in ("free", "perm"):
        rr, info, _ = model_rows(model, nt, f"model_{nt}", n_mc)
        rows += rr
        infos[nt] = {k: v for k, v in info.items() if k != "grid"}
    # Mehler exact Gaussian variance (free null) at the fixed thresholds
    bins = np.linspace(-1, 1, 4001)
    cen = 0.5 * (bins[1:] + bins[:-1])
    hG, mG = nm.corr_histogram(model.Gu, bins)
    hY, mY = nm.corr_histogram(model.Yu, bins)
    N = model.m * model.ng
    meh = {}
    for k, p in list(THRESH.items()) + [("bonferroni", 0.05 / N)]:
        c = stats.norm.isf(p / 2)
        meh[k] = float(np.sqrt(nm.mehler_var(hG, hY, cen, mG, mY, c, d=df + 1)))
    rows.append(dict(source="mehler_free_sd", **{f"sd_{k}": v for k, v in meh.items()}))
    t1 = time.time()
    # ---- permutation comparator
    counts = [scan(residualise_rows(permute_within(rng, G0, pop), C), Yu, df) for _ in range(reps)]
    rows += emp_rows(counts, "perm_empirical")
    t2 = time.time()
    # ---- redraw comparator + structured predictions for the first n_struct_pred redraws
    rcounts = []
    preds = []
    for r in range(reps):
        Gd = draw_genotypes(rng, pop, P, P2, anc)
        okd = Gd.std(1) > 0
        Gd = Gd[okd]
        Gdr = residualise_rows(Gd, C)
        c = scan(Gdr, Yu, df)
        rcounts.append(c)
        if r < n_struct_pred:
            maskd = nm.TransMask(["L"] * Gd.shape[0], np.zeros(Gd.shape[0]), ["G"] * Yr.shape[0],
                                 np.zeros(Yr.shape[0]), np.zeros(Yr.shape[0]))
            md = nm.NullModel(Gdr, Yr, df, maskd, C=C, pop=pop.astype(str), pcs=pcs, Q=Q // 2,
                              seed=seed + r)
            rr, info, res = model_rows(md, "structured", "model_structured", n_mc // 2)
            for x in rr:
                x["rep"] = r
                obs = c[x["threshold"]]
                x["observed"] = obs
                x["inside95"] = bool(x["q025"] <= obs <= x["q975"])
            preds += rr
    rows += emp_rows(rcounts, "redraw_empirical")
    # aggregate structured predictions over redraws
    import pandas as pd
    pdf = pd.DataFrame(preds)
    for k, g in pdf.groupby("threshold"):
        rows.append(dict(source="model_structured_avg", threshold=k, pred_mean=float(g.pred_mean.mean()),
                         pred_sd=float(np.sqrt((g.pred_sd ** 2).mean() + g.pred_mean.var(ddof=0))),
                         coverage95=float(g.inside95.mean()), n_pred=len(g),
                         lambda_gc_pred=float(g.lambda_gc_pred.mean())))
    t3 = time.time()
    df_out = pd.DataFrame(rows)
    df_out.insert(0, "scenario", name)
    df_out.to_csv(os.path.join(outdir, f"sim_{name}.tsv"), sep="\t", index=False)
    pdf.insert(0, "scenario", name)
    pdf.to_csv(os.path.join(outdir, f"sim_{name}_structured_reps.tsv"), sep="\t", index=False)
    meta = dict(scenario=sc, n=int(n), df=int(df), m=int(model.m), ngene=int(model.ng),
                N=int(N), reps=reps, n_mc=n_mc, Q=Q, seed=seed, info=infos,
                seconds=dict(model=t1 - t0, perm=t2 - t1, redraw=t3 - t2))
    with open(os.path.join(outdir, f"sim_{name}_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1, default=float)
    print(name, "done", round(t3 - t0), "s", flush=True)


if __name__ == "__main__":
    args = sys.argv[1:]
    outdir = args[0]
    reps = 200
    quick = "--quick" in args
    if "--reps" in args:
        reps = int(args[args.index("--reps") + 1])
    names = [a for a in args[1:] if not a.startswith("--") and not a.isdigit()]
    allnames = ["clean", "factors", "lognormal", "outliers", "lognormal_factors", "int_factors",
                "sparse_lognormal", "popshift", "distant", "admix"]
    names = names or allnames
    os.makedirs(outdir, exist_ok=True)
    for i, nme in enumerate(names):
        if os.path.exists(os.path.join(outdir, f"sim_{nme}_meta.json")) and not quick:
            print(nme, "exists, skip")
            continue
        run(nme, outdir, reps=(20 if quick else reps), n_mc=(400 if quick else 2000),
            Q=(256 if quick else 4096), n_struct_pred=(2 if quick else 8),
            seed=3000 + allnames.index(nme))
