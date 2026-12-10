"""Stage 3b (POST HOC, v2): assemble the per arm-rung outputs of scripts/61 and 62
(results/stage3b/work/) into results/stage3b/predictions_v2.tsv and results/stage3b/decomposition.tsv.
Reads no stage 2 result.

Decomposition of the predicted mean count at a fixed threshold (derivation/null_model_v2.tex, Sec. 6):
  nominal_Np                      N x p
  central_minus_Np                two-moment law at zero shift (exact permutation variance) minus N p
  shift_excess                    two-moment law at the exact permutation mean minus the same at zero
  heavy_excess                    v2 saddlepoint (heavy tails, discreteness) minus the two-moment law
  pred_mean = nominal_Np + central_minus_Np + shift_excess + heavy_excess
and the hotspot-driven spread of the fitted law: sd, P(count = 0), E[largest single-locus count].

Usage: python3 -I scripts/68_assemble_v2.py REPO_ROOT ARMS(comma list)
"""
import json
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.abspath(sys.argv[1])
ARMS = sys.argv[2].split(",")
S3B = os.path.join(ROOT, "results", "stage3b")
W = os.path.join(S3B, "work")
ROLE = {"EUR": "development", "ALL": "held-out", "YRI": "held-out"}
RUNGS = ["R0", "R1", "R2", "R3", "R4", "R5", "R6a", "R6b"]

parts = []
for arm in ARMS:
    for rung in RUNGS:
        f = os.path.join(W, f"{arm}_{rung}_pred.tsv")
        if not os.path.exists(f):
            continue
        p = pd.read_csv(f, sep="\t")
        z = np.load(os.path.join(W, f"{arm}_{rung}_mean.npz"))
        info = json.load(open(os.path.join(W, f"{arm}_{rung}_info.json")))
        p.insert(1, "role", ROLE[arm])
        p["M_genes_per_locus"] = int(z["M"])
        p["n_nonfinite_pairs"] = int(z["n_nonfinite"])
        p["sd_dependence_term"] = "gam" in z.files  # False: mean file made before commit 76e0f13
        p["n_samples"] = int(info["n"])
        p["loci"] = int(info["m"])
        p["genes"] = int(info["genes"])
        p["ancestry_axes"] = int(z["A"])
        parts.append(p)
P = pd.concat(parts, ignore_index=True)
P.to_csv(os.path.join(S3B, "predictions_v2.tsv"), sep="\t", index=False, float_format="%.6g")

D = P[P.threshold != "BH0.05"].copy()
D["central_minus_Np"] = D["central"] - D["nominal_Np"]
D = D[["arm", "role", "rung", "threshold", "p_cut", "n_tests", "nominal_Np", "central_minus_Np",
       "shift_excess", "heavy_excess", "pred_mean", "pred_mean_se", "pred_sd", "p_zero",
       "max_locus_mean", "max_locus_q975", "loci_hit_mean"]]
D["check_sum"] = D["nominal_Np"] + D["central_minus_Np"] + D["shift_excess"] + D["heavy_excess"]
D.to_csv(os.path.join(S3B, "decomposition.tsv"), sep="\t", index=False, float_format="%.6g")
print(D.to_string(index=False))
