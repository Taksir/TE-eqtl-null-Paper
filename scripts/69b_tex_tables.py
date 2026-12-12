"""Stage 3b: LaTeX tables for derivation/null_model_v2.tex (Results) from the comparison and
decomposition files. Writes derivation/v2_results_tables.tex.
Usage: python3 -I scripts/69b_tex_tables.py REPO_ROOT
"""
import os
import sys

import pandas as pd

ROOT = os.path.abspath(sys.argv[1])
S3B = os.path.join(ROOT, "results", "stage3b")
S = pd.read_csv(os.path.join(S3B, "comparison_v2_summary.tsv"), sep="\t")
R = pd.read_csv(os.path.join(S3B, "comparison_v2_ratios.tsv"), sep="\t")
D = pd.read_csv(os.path.join(S3B, "decomposition.tsv"), sep="\t")
out = []
out.append("\\begin{table}[h]\\centering\\small\n\\caption{Cells whose predicted mean lies in the "
           "permutation 2.5--97.5\\% interval (v1 / v2). Source: \\texttt{results/stage3b/comparison\\_v2\\_summary.tsv}.}\n"
           "\\begin{tabular}{@{}llrrr@{}}\\toprule\narm & role & cells & v1 & v2\\\\\\midrule")
for _, r in S[S.arm != "total"].iterrows():
    cells = "all" if r.cells == "all cells" else "excl.\\ $[0,0]$/$[0,1]$"
    out.append(f"{r.arm} & {r.role} & {cells} ({r.n}) & {r.v1_pass} & {r.v2_pass}\\\\")
out.append("\\bottomrule\\end{tabular}\\end{table}\n")
out.append("\\begin{table}[h]\\centering\\small\n\\caption{Ratio predicted / permutation mean (range over "
           "rungs), predicted / permutation sd (median), largest error in $P(0)$. Source: "
           "\\texttt{results/stage3b/comparison\\_v2\\_ratios.tsv}, all cells.}\n"
           "\\begin{tabular}{@{}llrrrrr@{}}\\toprule\narm & threshold & v1 ratio & v2 ratio & v2 sd ratio & "
           "$|\\Delta P(0)|$ v1 & $|\\Delta P(0)|$ v2\\\\\\midrule")
for _, r in R[R.cells == "all cells"].iterrows():
    out.append(f"{r.arm} & {r.threshold} & {r.v1_ratio_min:.2f}--{r.v1_ratio_max:.2f} & "
               f"{r.v2_ratio_min:.2f}--{r.v2_ratio_max:.2f} & {r.v2_sd_ratio_median:.2f} & "
               f"{r.v1_p0_abs_err_max:.3f} & {r.v2_p0_abs_err_max:.3f}\\\\")
out.append("\\bottomrule\\end{tabular}\\end{table}\n")
sel = D[D.threshold.isin(["1e-06", "1e-08"]) & (
    ((D.arm == "EUR") & D.rung.isin(["R0", "R2", "R5"])) | ((D.arm == "ALL") & (D.rung == "R0")))]
out.append("\\begin{table}[h]\\centering\\small\n\\caption{Decomposition of the predicted false-hit "
           "count. Source: \\texttt{results/stage3b/decomposition.tsv}.}\n"
           "\\begin{tabular}{@{}lllrrrrrrr@{}}\\toprule\narm & rung & level & $Np$ & within-stratum var. & "
           "shift & heavy tail & mean & sd & $P(0)$\\\\\\midrule")
for _, r in sel.iterrows():
    out.append(f"{r.arm} & {r.rung} & {r.threshold} & {r.nominal_Np:.3g} & {r.central_minus_Np:.3g} & "
               f"{r.shift_excess:.3g} & {r.heavy_excess:.3g} & {r.pred_mean:.4g} & {r.pred_sd:.3g} & {r.p_zero:.3f}\\\\")
out.append("\\bottomrule\\end{tabular}\\end{table}\n")
open(os.path.join(ROOT, "derivation", "v2_results_tables.tex"), "w").write("\n".join(out))
print("\n".join(out))
