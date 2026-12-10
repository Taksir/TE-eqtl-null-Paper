"""Stage 3 comparison of the blind predictions with the stage 2 scans.

Run only after the blind-prediction commit (results/stage3/BLIND.md). Reads
results/stage3/predictions.tsv, results/stage2/ladder_table.tsv and results/stage2/scan_summary.tsv.
Writes results/stage3/comparison.tsv and results/stage3/comparison_summary.tsv.

Acceptance test (fixed in advance, results/stage3/BLIND.md): for each arm, rung and threshold, the
predicted mean count of the "perm" null (all loci, all trans pairs) lies inside the central 95%
interval of the permutation counts (perm_q025 .. perm_q975 of ladder_table.tsv).

Usage: python3 -I scripts/31_compare.py REPO_ROOT
"""
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.abspath(sys.argv[1])
S3 = os.path.join(ROOT, "results", "stage3")
S2 = os.path.join(ROOT, "results", "stage2")
THR = {"bh": "BH0.05", "bonf": "bonferroni", "p1e6": "1e-06", "p1e8": "1e-08"}
FAM = {"all_trans": "trans", "interchr": "interchrom"}

pred = pd.read_csv(os.path.join(S3, "predictions.tsv"), sep="\t")
lad = pd.read_csv(os.path.join(S2, "ladder_table.tsv"), sep="\t")
summ = pd.read_csv(os.path.join(S2, "scan_summary.tsv"), sep="\t")
summ = summ[summ["variant"] == "main"]


def pr(arm, rung, nt, ls, ps, thr):
    q = pred[(pred.arm == arm) & (pred.rung == rung) & (pred.null_type == nt) & (pred.locus_set == ls)
             & (pred.pair_set == ps) & (pred.threshold == thr)]
    return q.iloc[0] if len(q) else None


rows = []
for _, L in lad.iterrows():
    arm, rung, thr, ps = L["arm"], L["rung"], THR[L["threshold"]], FAM[L["family"]]
    r = dict(arm=arm, rung=rung, pair_set=ps, threshold=thr, observed=L["observed"],
             perm_n=L.get("n_perm"), perm_mean=L.get("perm_mean"), perm_q025=L.get("perm_q025"),
             perm_q975=L.get("perm_q975"), perm_max=L.get("perm_max"),
             matched_n=L.get("n_matched"), matched_mean=L.get("matched_mean"),
             matched_q025=L.get("matched_q025"), matched_q975=L.get("matched_q975"))
    g = summ[(summ.arm == arm) & (summ.rung == rung)]
    col = ("all_hits_" if ps == "trans" else "inter_hits_") + L["threshold"]
    if col in g.columns:
        pv = g[g.kind == "perm"][col].to_numpy(dtype=float)
        mv = g[g.kind == "matched"][col].to_numpy(dtype=float)
        r.update(perm_sd=pv.std(ddof=1) if len(pv) > 1 else np.nan,
                 perm_p_zero=(pv == 0).mean() if len(pv) else np.nan,
                 matched_sd=mv.std(ddof=1) if len(mv) > 1 else np.nan,
                 matched_p_zero=(mv == 0).mean() if len(mv) else np.nan)
    for nt in ("free", "perm", "structured"):
        p = pr(arm, rung, nt, "all", ps, thr)
        if p is None:
            continue
        r[f"{nt}_pred_mean"] = p["pred_mean"]
        r[f"{nt}_pred_sd"] = p["pred_sd"]
        r[f"{nt}_pred_q025"] = p["q025"]
        r[f"{nt}_pred_q975"] = p["q975"]
        r[f"{nt}_pred_p_zero"] = p["p_zero"]
    # acceptance test: perm prediction mean inside the permutation 95% interval
    if "perm_pred_mean" in r and pd.notna(r["perm_q025"]):
        r["accept_perm_mean_in_perm95"] = bool(r["perm_q025"] <= r["perm_pred_mean"] <= r["perm_q975"])
        r["ratio_pred_to_perm_mean"] = (r["perm_pred_mean"] / r["perm_mean"]) if r["perm_mean"] > 0 else np.nan
    # descriptive checks (not part of the acceptance test)
    if "structured_pred_mean" in r and pd.notna(r.get("matched_q025")):
        r["structured_mean_in_matched95"] = bool(r["matched_q025"] <= r["structured_pred_mean"] <= r["matched_q975"])
    if "structured_pred_q975" in r and pd.notna(r["observed"]):
        r["observed_in_structured_pred95"] = bool(r["structured_pred_q025"] <= r["observed"] <= r["structured_pred_q975"])
        r["observed_above_structured_pred975"] = bool(r["observed"] > r["structured_pred_q975"])
    rows.append(r)

C = pd.DataFrame(rows)
# lambda_GC: predicted vs observed and permutation
lam = []
for (arm, rung), g in summ.groupby(["arm", "rung"]):
    obs = g[g.kind == "observed"]["lambda_gc"]
    pv = g[g.kind == "perm"]["lambda_gc"].to_numpy(dtype=float)
    mv = g[g.kind == "matched"]["lambda_gc"].to_numpy(dtype=float)
    d = dict(arm=arm, rung=rung, pair_set="trans", threshold="lambda_gc",
             observed=float(obs.iloc[0]) if len(obs) else np.nan,
             perm_mean=pv.mean() if len(pv) else np.nan,
             perm_q025=np.quantile(pv, .025) if len(pv) else np.nan,
             perm_q975=np.quantile(pv, .975) if len(pv) else np.nan,
             matched_mean=mv.mean() if len(mv) else np.nan,
             matched_q025=np.quantile(mv, .025) if len(mv) else np.nan,
             matched_q975=np.quantile(mv, .975) if len(mv) else np.nan)
    for nt in ("free", "perm", "structured"):
        p = pr(arm, rung, nt, "all", "trans", "1e-06")
        if p is not None:
            d[f"{nt}_pred_mean"] = p["lambda_gc_pred"]
            d[f"{nt}_pred_q025"] = p["lambda_gc_q025"]
            d[f"{nt}_pred_q975"] = p["lambda_gc_q975"]
    lam.append(d)
C = pd.concat([C, pd.DataFrame(lam)], ignore_index=True)
C.to_csv(os.path.join(S3, "comparison.tsv"), sep="\t", index=False, float_format="%.6g")

acc = C[(C.pair_set == "trans") & C.threshold.isin(THR.values()) & C["accept_perm_mean_in_perm95"].notna()]
summary = acc.groupby("arm")["accept_perm_mean_in_perm95"].agg(["sum", "count"]).reset_index()
summary.columns = ["arm", "pass", "cells"]
tot = pd.DataFrame([dict(arm="total", **{"pass": int(acc["accept_perm_mean_in_perm95"].sum()),
                                         "cells": int(len(acc))})])
summary = pd.concat([summary, tot], ignore_index=True)
summary.to_csv(os.path.join(S3, "comparison_summary.tsv"), sep="\t", index=False)
print(summary.to_string())
