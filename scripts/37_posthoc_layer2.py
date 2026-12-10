"""POST HOC (after the blind comparison; does not change predictions.tsv).
For the fixed thresholds, compare the permutation mean with (a) N*p, the count of the structure-free
Gaussian null without the kurtosis layer, and (b) the blind "perm" prediction. Shows where the
kurtosis layer (Layer 2) moved the prediction toward or away from the permutation mean.
Output: results/stage3/posthoc_layer2.tsv
Usage: python3 -I scripts/37_posthoc_layer2.py REPO_ROOT"""
import os
import sys

import numpy as np
import pandas as pd

R = os.path.join(os.path.abspath(sys.argv[1]), "results", "stage3")
C = pd.read_csv(os.path.join(R, "comparison.tsv"), sep="\t")
P = pd.read_csv(os.path.join(R, "predictions.tsv"), sep="\t")
C = C[(C.pair_set == "trans") & C.threshold.isin(["bonferroni", "1e-06", "1e-08"])]
rows = []
for _, r in C.iterrows():
    p = P[(P.arm == r.arm) & (P.rung == r.rung) & (P.null_type == "free") & (P.locus_set == "all")
          & (P.pair_set == "trans") & (P.threshold == r.threshold)].iloc[0]
    Np = p["n_tests"] * p["p_cut"]
    rows.append(dict(arm=r.arm, rung=r.rung, threshold=r.threshold, perm_mean=r.perm_mean,
                     perm_q025=r.perm_q025, perm_q975=r.perm_q975, N_times_p=Np,
                     free_pred_mean=p["pred_mean"], perm_pred_mean=r.perm_pred_mean,
                     log2_ratio_Np=np.log2(Np / r.perm_mean) if r.perm_mean > 0 else np.nan,
                     log2_ratio_pred=np.log2(r.perm_pred_mean / r.perm_mean) if r.perm_mean > 0 else np.nan,
                     Np_in_perm95=bool(r.perm_q025 <= Np <= r.perm_q975)))
D = pd.DataFrame(rows)
D.to_csv(os.path.join(R, "posthoc_layer2.tsv"), sep="\t", index=False, float_format="%.4g")
print(D.round(2).to_string(index=False))
print("N*p inside perm 95%:", int(D.Np_in_perm95.sum()), "of", len(D))
