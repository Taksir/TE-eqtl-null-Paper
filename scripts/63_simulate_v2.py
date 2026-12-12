"""Stage 3b (POST HOC, v2): synthetic validation of the v2 predictor.

Uses the scenarios and seeds of scripts/30_simulate_nullmodel.py (functions imported read-only),
so that the data (G0, Y) are identical to the stage 3 simulation, and compares the v2 prediction
from (G0, Y) with the within-population permutation counts that the stage 3 simulation stored
(results/stage3/simulation/sim_<scenario>.tsv, rows source == perm_empirical; 200 permutations),
and with the v1 perm-null prediction stored there (source == model_perm).
The script checks that the regenerated data match the stored stage 3 metadata (m, genes, N).

Usage: python3 -I scripts/63_simulate_v2.py REPO_ROOT OUTDIR [scenario ...]
(environment V2_M: sampled genes per locus, default 32)
"""
import importlib.util
import json
import os
import sys
import time

import numpy as np
import pandas as pd

ROOT = os.path.abspath(sys.argv[1])
OUT = os.path.abspath(sys.argv[2])
sys.path.insert(0, os.path.join(ROOT, "src"))
import nullmodel as nm  # noqa: E402
import nullmodel_v2 as v2  # noqa: E402

spec = importlib.util.spec_from_file_location("sim30", os.path.join(ROOT, "scripts", "30_simulate_nullmodel.py"))
sim30 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sim30)

ALL = ["clean", "factors", "lognormal", "outliers", "lognormal_factors", "int_factors",
       "sparse_lognormal", "popshift", "distant", "admix"]
names = sys.argv[3:] or ALL
os.makedirs(OUT, exist_ok=True)
S3 = os.path.join(ROOT, "results", "stage3", "simulation")

for name in names:
    if os.path.exists(os.path.join(OUT, f"sim_v2_{name}.tsv")):
        print(name, "exists, skip", flush=True)
        continue
    t0 = time.time()
    seed = 3000 + ALL.index(name)
    rng = np.random.default_rng(seed)
    sc, pop, C, P, P2, anc, Y = sim30.make_scenario(name, rng)
    n = len(pop)
    df = n - 2 - (C.shape[1] - 1)
    Yr = sim30.residualise_rows(Y, C)
    Yr = Yr[Yr.std(1) > 0]
    G0 = sim30.draw_genotypes(rng, pop, P, P2, anc)
    G0 = G0[G0.std(1) > 0]
    meta1 = json.load(open(os.path.join(S3, f"sim_{name}_meta.json")))
    assert meta1["m"] == G0.shape[0] and meta1["ngene"] == Yr.shape[0], "data differ from stage 3 simulation"
    assert int(np.all(np.diff(pop) >= 0)), "populations must be contiguous"
    pops = [str(k) for k in np.unique(pop)]
    strata, s0 = [], 0
    for k in np.unique(pop):
        c = int((pop == k).sum())
        strata.append(slice(s0, s0 + c))
        s0 += c
    Yu = Yr - Yr.mean(1, keepdims=True)
    Yu /= np.linalg.norm(Yu, axis=1, keepdims=True)
    d = dict(Graw=G0, Yu=Yu, C=C, pop=pop.astype(str), pops=pops, strata=strata, df=df, n=n, extra=None)
    m, ng = G0.shape[0], Yu.shape[0]
    mask = nm.TransMask(["L"] * m, np.zeros(m), ["G"] * ng, np.zeros(ng), np.zeros(ng))
    N = m * ng
    assert N == meta1["N"]
    mres = v2.mean_v2(d, mask, M=int(os.environ.get("V2_M", "32")), verbose=False)
    rows, info = v2.distribution_v2(d, mask, mres, arm="sim", rung=name, verbose=False,
                                    extra_fixed={"1e-4": 1e-4, "1e-5": 1e-5})
    emp = pd.read_csv(os.path.join(S3, f"sim_{name}.tsv"), sep="\t")
    out = []
    for r in rows:
        thr = r["threshold"]
        e = emp[(emp.source == "perm_empirical") & (emp.threshold == thr)]
        v1 = emp[(emp.source == "model_perm") & (emp.threshold == thr)]
        if not len(e):
            continue
        e = e.iloc[0]
        o = dict(scenario=name, M=int(mres["M"]), threshold=thr, v2_mean=r["pred_mean"], v2_mean_se=r.get("pred_mean_se"),
                 v2_sd=r["pred_sd"], v2_p_zero=r["p_zero"], v2_q025=r["q025"], v2_q975=r["q975"],
                 perm_mean=e["pred_mean"], perm_sd=e["pred_sd"], perm_q025=e["q025"], perm_q975=e["q975"],
                 perm_p_zero=e["p_zero"],
                 v1_mean=float(v1.iloc[0]["pred_mean"]) if len(v1) else np.nan,
                 v1_sd=float(v1.iloc[0]["pred_sd"]) if len(v1) else np.nan,
                 nominal_Np=r.get("nominal_Np"), shift_excess=r.get("shift_excess"),
                 heavy_excess=r.get("heavy_excess"), lambda_gc_v2=r.get("lambda_gc_pred"),
                 lambda_gc_perm=e.get("lambda_gc_pred"))
        o["v2_pass"] = bool(o["perm_q025"] <= o["v2_mean"] <= o["perm_q975"])
        o["v1_pass"] = bool(o["perm_q025"] <= o["v1_mean"] <= o["perm_q975"]) if np.isfinite(o["v1_mean"]) else None
        o["v2_ratio"] = o["v2_mean"] / o["perm_mean"] if o["perm_mean"] > 0 else np.nan
        o["v1_ratio"] = o["v1_mean"] / o["perm_mean"] if o["perm_mean"] > 0 else np.nan
        out.append(o)
    pd.DataFrame(out).to_csv(os.path.join(OUT, f"sim_v2_{name}.tsv"), sep="\t", index=False, float_format="%.5g")
    print(name, "done", round(time.time() - t0), "s", flush=True)
    print(pd.DataFrame(out)[["threshold", "v2_mean", "perm_mean", "v1_mean", "v2_sd", "perm_sd", "v2_pass", "v1_pass"]].to_string(), flush=True)

parts = [pd.read_csv(os.path.join(OUT, f"sim_v2_{x}.tsv"), sep="\t") for x in ALL
         if os.path.exists(os.path.join(OUT, f"sim_v2_{x}.tsv"))]
if parts:
    A = pd.concat(parts)
    A.to_csv(os.path.join(OUT, "summary_v2.tsv"), sep="\t", index=False, float_format="%.5g")
    print(A.groupby("scenario")[["v2_pass", "v1_pass"]].sum().to_string())
