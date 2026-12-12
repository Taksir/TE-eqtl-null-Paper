"""Stage 3b (POST HOC, v2): law of the false-hit count for one arm and rung, from the per-locus
expected counts of scripts/61_mean_v2.py. Reads only the stage 2 inputs, the raw dosages,
results/stage1/samples.tsv and results/stage3b/work/<arm>_<rung>_mean.npz. Never reads
results/stage2/.

Variance layer (derivation/null_model_v2.tex, Section 5):
  central part   lam_c (two-moment law at zero shift): hotspot multiplier M(xi) of v1 (factor
                 alignment of the locus) and the cross-locus frailty from the Hermite series with the
                 Haar k = 2 term and the k >= 4 terms with the isotropic locus baseline removed;
  shift part     lam_s: k = 1 Hermite term (exact under the rotation law, Gaussian shape of the
                 marginal), one shared Gaussian factor;
  shift + heavy  lam_s + lam_h: per-LD-cluster log-normal frailty with the clumping variance (labels of
                 the genes' most extreme samples, from the saddlepoint conditioning).
Monte Carlo of this fitted model (2000 replicates) gives sd, quantiles, P(0), the largest
single-locus count, and the BH count (BH rule applied to each simulated count path).

Writes results/stage3b/work/<arm>_<rung>_pred.tsv and _info.json.
Usage: python3 -I scripts/62_distribution_v2.py REPO_ROOT ARM RUNG
"""
import json
import os
import sys
import time

import numpy as np
from scipy import stats
from scipy.stats import qmc

ROOT = os.path.abspath(sys.argv[1])
sys.path.insert(0, os.path.join(ROOT, "src"))
import nullmodel as nm  # noqa: E402  (v1 helpers, read-only)
import nullmodel_v2 as v2  # noqa: E402

arm, rung = sys.argv[2], sys.argv[3]
W_DIR = os.path.join(ROOT, "results", "stage3b", os.environ.get("TEQ_V2_WORK", "work"))
SEED = 20261212
N_MC = 2000
t00 = time.time()


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


d = v2.load_arm_rung(ROOT, arm, rung)
ex = d["extra"]
mask = nm.TransMask(d["loci"]["chr"].values, d["loci"]["pos"].values, d["genes"]["chr"].values,
                    d["genes"]["start"].values, d["genes"]["end"].values, window=1_000_000,
                    extra_drop=(lambda j: ex[j]) if ex is not None else None)
z = dict(np.load(os.path.join(W_DIR, f"{arm}_{rung}_mean.npz")))
rows, info = v2.distribution_v2(d, mask, z, arm=arm, rung=rung, SEED=SEED, N_MC=N_MC)
import pandas as pd  # noqa: E402

pd.DataFrame(rows).to_csv(os.path.join(W_DIR, f"{arm}_{rung}_pred.tsv"), sep="\t", index=False,
                          float_format="%.6g")
info["seconds"] = time.time() - t00
with open(os.path.join(W_DIR, f"{arm}_{rung}_info.json"), "w") as fh:
    json.dump(info, fh, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print(pd.DataFrame(rows).to_string())
