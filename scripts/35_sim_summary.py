"""Summarise the stage 3 simulation (results/stage3/simulation/sim_*.tsv) into summary.tsv.

For each scenario and threshold: model "perm" prediction vs within-population permutations of the
same genotype matrix (200), and the average "structured" prediction over 8 redraws vs 200 genotype
redraws; with the mean ratio, sd ratio, P(H=0), and the share of redraws whose count fell inside
the structured prediction's 95% interval.
Usage: python3 -I scripts/35_sim_summary.py SIMDIR
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

D = sys.argv[1]
rows = []
for f in sorted(glob.glob(os.path.join(D, "sim_*.tsv"))):
    if f.endswith("_structured_reps.tsv"):
        continue
    d = pd.read_csv(f, sep="\t")
    sc = d.scenario.iloc[0]
    reps = pd.read_csv(f.replace(".tsv", "_structured_reps.tsv"), sep="\t")
    for thr in ["1e-4", "1e-5", "1e-06", "1e-08", "bonferroni", "BH0.05"]:
        g = d[d.threshold == thr].set_index("source")
        if not {"model_perm", "perm_empirical"} <= set(g.index):
            continue
        mp, pe = g.loc["model_perm"], g.loc["perm_empirical"]
        r = dict(scenario=sc, threshold=thr,
                 perm_model_mean=mp.pred_mean, perm_emp_mean=pe.pred_mean,
                 perm_mean_ratio=mp.pred_mean / pe.pred_mean if pe.pred_mean > 0 else np.nan,
                 perm_emp_q025=pe.q025, perm_emp_q975=pe.q975,
                 perm_model_mean_in_emp95=bool(pe.q025 <= mp.pred_mean <= pe.q975),
                 perm_model_sd=mp.pred_sd, perm_emp_sd=pe.pred_sd,
                 perm_model_q025=mp.q025, perm_model_q975=mp.q975,
                 perm_model_p_zero=mp.p_zero, perm_emp_p_zero=pe.p_zero,
                 perm_model_lambda=mp.lambda_gc_pred, perm_emp_lambda=pe.lambda_gc_pred)
        if "model_structured_avg" in g.index and "redraw_empirical" in g.index:
            ms, re_ = g.loc["model_structured_avg"], g.loc["redraw_empirical"]
            rr = reps[reps.threshold == thr]
            r.update(struct_model_mean=ms.pred_mean, redraw_emp_mean=re_.pred_mean,
                     struct_mean_ratio=ms.pred_mean / re_.pred_mean if re_.pred_mean > 0 else np.nan,
                     struct_model_sd=ms.pred_sd, redraw_emp_sd=re_.pred_sd,
                     struct_coverage95=float(rr.inside95.mean()) if len(rr) else np.nan,
                     struct_n_pred=len(rr))
        rows.append(r)
S = pd.DataFrame(rows)
S.to_csv(os.path.join(D, "summary.tsv"), sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 40)
print(S.round(3).to_string())
