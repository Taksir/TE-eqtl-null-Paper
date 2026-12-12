"""Stage 3b (POST HOC, v2): expected count per locus and threshold under the within-population
permutation null, for one arm and rung. Reads only data/work/stage2_inputs/<arm>/<rung>/, the raw
dosages data/work/mei_dosage.npy and results/stage1/samples.tsv. Never reads results/stage2/.

Writes results/stage3b/work/<arm>_<rung>_mean.npz.
Usage: python3 -I scripts/61_mean_v2.py REPO_ROOT ARM RUNG [M]
"""
import os
import sys
import time

import numpy as np

ROOT = os.path.abspath(sys.argv[1])
sys.path.insert(0, os.path.join(ROOT, "src"))
import nullmodel as nm  # noqa: E402  (v1, read-only use of helper functions)
import nullmodel_v2 as v2  # noqa: E402

arm, rung = sys.argv[2], sys.argv[3]
M = int(sys.argv[4]) if len(sys.argv) > 4 else 32
OUT = os.path.join(ROOT, "results", "stage3b", os.environ.get("TEQ_V2_WORK", "work"))
os.makedirs(OUT, exist_ok=True)
t0 = time.time()
d = v2.load_arm_rung(ROOT, arm, rung)
ex = d["extra"]
mask = nm.TransMask(d["loci"]["chr"].values, d["loci"]["pos"].values, d["genes"]["chr"].values,
                    d["genes"]["start"].values, d["genes"]["end"].values, window=1_000_000,
                    extra_drop=(lambda j: ex[j]) if ex is not None else None)
N = mask.n_tests(d["Yu"].shape[0])
assert N == d["meta"]["n_trans_tests"], (N, d["meta"]["n_trans_tests"])
res = v2.mean_v2(d, mask, M=M)
np.savez_compressed(os.path.join(OUT, f"{arm}_{rung}_mean.npz"), **res)
grid = res["grid"]
tot = res["lam"].sum(0)
for x in (0.05 / N, 1e-6, 1e-8):
    i = int(np.argmin(np.abs(np.log(grid) - np.log(x))))
    print(f"{arm} {rung} p={x:.3g}: v2 mean {tot[i]:.2f} (se {np.sqrt(res["se2"][:, i].sum()):.2f}); "
          f"proxy {res["lam_q"][:, i].sum():.2f}; central {res["lam_q0"][:, i].sum():.2f}; Np {N * x:.2f}")
print("seconds", round(time.time() - t0), "gmax", res["gmax"])
