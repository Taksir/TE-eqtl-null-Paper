"""Variance check of the hotspot layer (stage 3).

Scenario "factors" of scripts/30_simulate_nullmodel.py (same seed). Loci are drawn as independent
Gaussian vectors, fresh in each replicate, so that assumption A1 holds exactly and loci are
independent. Compares the empirical mean and sd of the hit count with (a) the factor-mixture model
without the cross-locus frailty and (b) the Hermite (Mehler) series with the Haar k = 2 term.
Output: results/stage3/simulation/variance_check.tsv
Usage: python3 -I scripts/34_variance_check.py OUTDIR [reps]
"""
import importlib.util
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
import nullmodel as nm  # noqa: E402

spec = importlib.util.spec_from_file_location("sim", os.path.join(HERE, "30_simulate_nullmodel.py"))
sim = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sim)

out = sys.argv[1]
reps = int(sys.argv[2]) if len(sys.argv) > 2 else 200
rng = np.random.default_rng(3001)
sc, pop, C, P, P2, anc, Y = sim.make_scenario("factors", rng)
n = len(pop)
df = n - 3
Yr = sim.residualise_rows(Y, C)
Yu, _ = nm.unit_rows(Yr)
m = 1000
ths = {"1e-4": 1e-4, "1e-5": 1e-5, "1e-06": 1e-6, "1e-08": 1e-8}
cnt = []
for r in range(reps):
    Gx = rng.standard_normal((m, n))
    c = sim.scan(sim.residualise_rows(Gx, C), Yu, df)
    cnt.append([c[k] for k in ths])
cnt = np.array(cnt, float)
# model on one Gaussian draw, no frailty (independent loci)
G1 = sim.residualise_rows(rng.standard_normal((m, n)), C)
mask = nm.TransMask(["L"] * m, np.zeros(m), ["G"] * Yr.shape[0], np.zeros(Yr.shape[0]), np.zeros(Yr.shape[0]))
model = nm.NullModel(G1, Yr, df, mask, C=C, pop=pop.astype(str), seed=3001)
res, info = model.predict("free", n_mc=2000, extra_thresholds=(1e-4, 1e-5), pair_sets=("trans",),
                          calibrate=False)
r = res[("all", "trans")]
# Hermite series, independent loci: m * V(one locus)
bins = np.linspace(-1, 1, 4001)
cen = 0.5 * (bins[1:] + bins[:-1])
hY, mY = nm.corr_histogram(Yu, bins)
rows = []
for i, (k, p) in enumerate(ths.items()):
    c = stats.norm.isf(p / 2)
    v1 = nm.mehler_var(np.zeros_like(hY), hY, cen, 1, mY, c, d=df + 1)
    rows.append(dict(threshold=k, empirical_mean=cnt[:, i].mean(), empirical_sd=cnt[:, i].std(ddof=1),
                     empirical_p_zero=(cnt[:, i] == 0).mean(), mixture_mean=r[k]["mc"].mean(),
                     mixture_sd=r[k]["mc"].std(ddof=1), mixture_p_zero=(r[k]["mc"] == 0).mean(),
                     hermite_series_sd=np.sqrt(m * v1), reps=reps, loci=m, genes=Yr.shape[0],
                     K=info["K"], is_ess_fraction=info.get("is_ess_fraction")))
os.makedirs(out, exist_ok=True)
pd.DataFrame(rows).to_csv(os.path.join(out, "variance_check.tsv"), sep="\t", index=False, float_format="%.5g")
print(pd.DataFrame(rows).to_string())

# ---- seed stability of the hotspot integration: perm null on one binomial genotype draw,
# three scrambling seeds, compared with 200 within-population permutations of the same draw
G0 = sim.draw_genotypes(np.random.default_rng(3001 + 7), pop, P, P2, anc)
G0 = G0[G0.std(1) > 0]
G0r = sim.residualise_rows(G0, C)
mask0 = nm.TransMask(["L"] * G0.shape[0], np.zeros(G0.shape[0]), ["G"] * Yr.shape[0],
                     np.zeros(Yr.shape[0]), np.zeros(Yr.shape[0]))
prng = np.random.default_rng(99)
pc = np.array([[sim.scan(sim.residualise_rows(sim.permute_within(prng, G0, pop), C), Yu, df)[k]
                for k in ths] for _ in range(reps)], float)
rows2 = []
for i, k in enumerate(ths):
    rows2.append(dict(source="permutation", seed=-1, threshold=k, mean=pc[:, i].mean(),
                      sd=pc[:, i].std(ddof=1), p_zero=(pc[:, i] == 0).mean()))
for seed in (1, 2, 3):
    md = nm.NullModel(G0r, Yr, df, mask0, C=C, pop=pop.astype(str), seed=seed)
    rs, _ = md.predict("perm", n_mc=2000, extra_thresholds=(1e-4, 1e-5), pair_sets=("trans",))
    rr = rs[("all", "trans")]
    for k in ths:
        rows2.append(dict(source="model_perm", seed=seed, threshold=k, mean=rr[k]["mc"].mean(),
                          sd=rr[k]["mc"].std(ddof=1), p_zero=(rr[k]["mc"] == 0).mean()))
pd.DataFrame(rows2).to_csv(os.path.join(out, "seed_stability.tsv"), sep="\t", index=False, float_format="%.5g")
print(pd.DataFrame(rows2).to_string())
