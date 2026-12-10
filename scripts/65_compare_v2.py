"""Stage 3b: comparison of v2 predictions with the stage 2 within-population permutation scans,
v1 and v2 side by side.

During development this script was run with ARMS=EUR only (development arm). The held-out arms
(ALL, YRI) are compared only after the frozen v2 predictions were committed (results/stage3b/FROZEN.md).

Reads results/stage3b/predictions_v2.tsv (or, with --work, the per arm-rung files in
results/stage3b/work/), results/stage2/ladder_table.tsv, results/stage2/scan_summary.tsv,
results/stage2/perlocus_<arm>_perm.npz (largest single-locus count) and, for v1,
results/stage3/predictions.tsv. Writes results/stage3b/comparison_v2[_dev].tsv and
comparison_v2[_dev]_summary.tsv.

Usage: python3 -I scripts/65_compare_v2.py REPO_ROOT ARMS(comma list) [--work] [--dev]
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.abspath(sys.argv[1])
ARMS = sys.argv[2].split(",")
WORK = "--work" in sys.argv
DEV = "--dev" in sys.argv
S3B = os.path.join(ROOT, "results", "stage3b")
S2 = os.path.join(ROOT, "results", "stage2")
THR = {"bh": "BH0.05", "bonf": "bonferroni", "p1e6": "1e-06", "p1e8": "1e-08"}
MAIN_RUNGS = ["R0", "R1", "R2", "R3", "R4", "R5", "R6a", "R6b"]
ROLE = {"EUR": "development", "ALL": "held-out", "YRI": "held-out"}

if WORK:
    files = sorted(glob.glob(os.path.join(S3B, "work", "*_pred.tsv")))
    pred = pd.concat([pd.read_csv(f, sep="\t") for f in files])
else:
    pred = pd.read_csv(os.path.join(S3B, "predictions_v2.tsv"), sep="\t")
pred = pred[pred.arm.isin(ARMS)]
v1 = pd.read_csv(os.path.join(ROOT, "results", "stage3", "predictions.tsv"), sep="\t")
v1 = v1[(v1.null_type == "perm") & (v1.locus_set == "all") & (v1.pair_set == "trans") & v1.arm.isin(ARMS)]
lad = pd.read_csv(os.path.join(S2, "ladder_table.tsv"), sep="\t")
lad = lad[(lad.family == "all_trans") & lad.arm.isin(ARMS)]
summ = pd.read_csv(os.path.join(S2, "scan_summary.tsv"), sep="\t")
summ = summ[(summ.variant == "main") & (summ.kind == "perm") & summ.arm.isin(ARMS)]

rows = []
for _, L in lad.iterrows():
    arm, rung, thr = L["arm"], L["rung"], THR[L["threshold"]]
    if rung not in MAIN_RUNGS:
        continue
    p2 = pred[(pred.arm == arm) & (pred.rung == rung) & (pred.threshold == thr)]
    if not len(p2):
        continue
    p2 = p2.iloc[0]
    p1 = v1[(v1.arm == arm) & (v1.rung == rung) & (v1.threshold == thr)]
    g = summ[(summ.arm == arm) & (summ.rung == rung)]
    pv = g[f"all_hits_{L['threshold']}"].to_numpy(float)
    mx = g[f"all_maxlocus_{L['threshold']}"].to_numpy(float)
    r = dict(arm=arm, role=ROLE[arm], rung=rung, threshold=thr, n_perm=int(L["n_perm"]),
             perm_mean=L["perm_mean"], perm_q025=L["perm_q025"], perm_q975=L["perm_q975"],
             perm_sd=pv.std(ddof=1), perm_p_zero=float((pv == 0).mean()), perm_max_locus_mean=float(mx.mean()),
             v2_mean=p2["pred_mean"], v2_mean_se=p2.get("pred_mean_se"), v2_sd=p2["pred_sd"],
             v2_q025=p2["q025"], v2_q975=p2["q975"], v2_p_zero=p2["p_zero"],
             v2_max_locus_mean=p2.get("max_locus_mean"))
    if len(p1):
        p1 = p1.iloc[0]
        r.update(v1_mean=p1["pred_mean"], v1_sd=p1["pred_sd"], v1_p_zero=p1["p_zero"])
    r["near_zero_interval"] = bool(L["perm_q975"] <= 1)
    r["v2_pass"] = bool(L["perm_q025"] <= r["v2_mean"] <= L["perm_q975"])
    r["v1_pass"] = bool(L["perm_q025"] <= r.get("v1_mean", np.nan) <= L["perm_q975"]) if "v1_mean" in r else None
    r["v2_ratio"] = r["v2_mean"] / L["perm_mean"] if L["perm_mean"] > 0 else np.nan
    r["v1_ratio"] = r.get("v1_mean", np.nan) / L["perm_mean"] if L["perm_mean"] > 0 else np.nan
    r["v2_sd_ratio"] = r["v2_sd"] / r["perm_sd"] if r["perm_sd"] > 0 else np.nan
    r["v1_sd_ratio"] = r.get("v1_sd", np.nan) / r["perm_sd"] if r["perm_sd"] > 0 else np.nan
    rows.append(r)
C = pd.DataFrame(rows)
suffix = "_dev" if DEV else ""
C.to_csv(os.path.join(S3B, f"comparison_v2{suffix}.tsv"), sep="\t", index=False, float_format="%.6g")


def summ_block(D, label):
    out = []
    for arm, g in list(D.groupby("arm")) + [("total", D)]:
        role = ROLE.get(arm, "all")
        for sub, h in (("all cells", g), ("excluding [0,0]/[0,1] cells", g[~g.near_zero_interval])):
            out.append(dict(arm=arm, role=role, cells=sub, n=len(h), v1_pass=int(h.v1_pass.sum()),
                            v2_pass=int(h.v2_pass.sum()),
                            near_zero_cells=int(g.near_zero_interval.sum()) if sub == "all cells" else 0))
    return out


S = pd.DataFrame(summ_block(C, ""))
# held-out total (ALL + YRI) if both present
ho = C[C.arm.isin(["ALL", "YRI"])]
if len(ho):
    for sub, h in (("all cells", ho), ("excluding [0,0]/[0,1] cells", ho[~ho.near_zero_interval])):
        S = pd.concat([S, pd.DataFrame([dict(arm="ALL+YRI", role="held-out", cells=sub, n=len(h),
                                             v1_pass=int(h.v1_pass.sum()), v2_pass=int(h.v2_pass.sum()),
                                             near_zero_cells=int(ho.near_zero_interval.sum()) if sub == "all cells" else 0)])])
S.to_csv(os.path.join(S3B, f"comparison_v2{suffix}_summary.tsv"), sep="\t", index=False)
# per arm and threshold: range of predicted / permutation mean, of predicted / permutation sd, and the
# error in P(count = 0); all cells, and cells whose permutation interval is not [0,0] or [0,1]
R = []
for (arm, thr), g in C.groupby(["arm", "threshold"]):
    for sub, h in (("all cells", g), ("excluding [0,0]/[0,1] cells", g[~g.near_zero_interval])):
        if not len(h):
            continue
        R.append(dict(arm=arm, role=ROLE[arm], threshold=thr, cells=sub, n=len(h),
                      v2_pass=int(h.v2_pass.sum()), v1_pass=int(h.v1_pass.sum()),
                      v2_ratio_min=h.v2_ratio.min(), v2_ratio_median=h.v2_ratio.median(), v2_ratio_max=h.v2_ratio.max(),
                      v1_ratio_min=h.v1_ratio.min(), v1_ratio_median=h.v1_ratio.median(), v1_ratio_max=h.v1_ratio.max(),
                      v2_sd_ratio_min=h.v2_sd_ratio.min(), v2_sd_ratio_median=h.v2_sd_ratio.median(),
                      v2_sd_ratio_max=h.v2_sd_ratio.max(), v1_sd_ratio_median=h.v1_sd_ratio.median(),
                      v2_p0_abs_err_max=(h.v2_p_zero - h.perm_p_zero).abs().max(),
                      v1_p0_abs_err_max=(h.v1_p_zero - h.perm_p_zero).abs().max()))
pd.DataFrame(R).to_csv(os.path.join(S3B, f"comparison_v2{suffix}_ratios.tsv"), sep="\t", index=False,
                       float_format="%.4g")
print(S.to_string(index=False))
print(C[["arm", "rung", "threshold", "perm_mean", "perm_q025", "perm_q975", "v1_mean", "v2_mean", "v2_pass",
         "v2_ratio", "perm_sd", "v2_sd", "perm_p_zero", "v2_p_zero", "perm_max_locus_mean",
         "v2_max_locus_mean"]].to_string(index=False))
