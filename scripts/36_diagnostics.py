"""Collect the measurable structure quantities used by the predictor (per arm, rung, null type)
from results/stage3/blind_run/parts/*_info.json into results/stage3/diagnostics.tsv.
Usage: python3 -I scripts/36_diagnostics.py REPO_ROOT"""
import glob
import json
import os
import sys

import pandas as pd

R = os.path.join(os.path.abspath(sys.argv[1]), "results", "stage3")
rows = []
for f in sorted(glob.glob(os.path.join(R, "blind_run", "parts", "*_info.json"))):
    i = json.load(open(f))
    for nt in ("free", "perm", "structured"):
        d = i[nt]
        rows.append(dict(arm=i["arm"], rung=i["rung"], null_type=nt, n=i["n"], df=i["df"], m=i["m"],
                         genes=i["ngene"], ld_clusters=i["ld_clusters"], axes=d.get("A"),
                         K_factors=d.get("K"), eig_share_top1=d.get("factor_eig_share_top1"),
                         eig_share_topK=d.get("factor_eig_share_topK"),
                         participation_ratio=d.get("factor_participation_ratio"),
                         factor_max_sample_weight=d.get("factor_factor_max_sample_weight"),
                         locus_axis_r2_median=d.get("locus_axis_r2_median"),
                         locus_axis_r2_p95=d.get("locus_axis_r2_p95"),
                         gene_axis_r2_median=d.get("gene_axis_r2_median"),
                         gene_axis_r2_p95=d.get("gene_axis_r2_p95"),
                         locus_kurtosis_median=d.get("locus_kurtosis_median"),
                         gene_kurtosis_median=d.get("gene_kurtosis_median"),
                         gene_kurtosis_p99=d.get("gene_kurtosis_p99"),
                         multiplier_var_1e6=d.get("multiplier_var_at_1e-6"),
                         multiplier_var_1e8=d.get("multiplier_var_at_1e-8"),
                         is_ess_fraction=d.get("is_ess_fraction"),
                         n_tests_model=d.get("n_tests_model"), n_tests_meta=i["meta_n_trans"]))
pd.DataFrame(rows).to_csv(os.path.join(R, "diagnostics.tsv"), sep="\t", index=False, float_format="%.5g")
print(len(rows))
