#!/usr/bin/env python3
"""Read the result files and write the numbers and tables used by the paper.

Usage: python3 -I scripts/71_paper_numbers.py [REPO_ROOT]

Outputs (all under paper/):
  numbers.tex        one \\newcommand per number used in the text
  numbers_table.tsv  macro, value, source file, selector
  tables/*.tex       tables included by main.tex
No number in these outputs is typed by hand: each one is read from a file in results/.
"""
import csv
import math
import os
import re
import sys

ROOT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), ".."))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "paper")
TAB = os.path.join(OUT, "tables")
os.makedirs(TAB, exist_ok=True)

DIG = {"0": "zero", "1": "one", "2": "two", "3": "three", "4": "four", "5": "five",
       "6": "six", "7": "seven", "8": "eight", "9": "nine"}
MACROS = {}   # name -> (value_tex, raw, source, selector)


def read_tsv(rel):
    with open(os.path.join(RES, rel), newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def macro_name(key):
    parts = re.split(r"[^A-Za-z0-9]+", key)
    name = ""
    for p in parts:
        if not p:
            continue
        p = "".join(DIG[c] if c.isdigit() else c for c in p)
        name += p[0].upper() + p[1:]
    return "n" + name


def fmt(x, kind="auto"):
    """Format a number for LaTeX. kind: int, auto, p (p-value), share, ratio2, ratio3."""
    if x is None or x == "" or (isinstance(x, float) and math.isnan(x)):
        return "--"
    v = float(x)
    if kind == "int" or (kind == "auto" and v == int(v) and abs(v) >= 1):
        s = f"{int(round(v)):,}".replace(",", "{,}")
        return s
    if kind == "p":
        m, e = f"{v:.2e}".split("e")
        return f"{float(m):.2g}\\times10^{{{int(e)}}}".replace("1\\times", "1\\times") if False else \
            f"${m.rstrip('0').rstrip('.')}\\times10^{{{int(e)}}}$"
    if kind == "share":
        return f"{v:.3f}".rstrip("0").rstrip(".") if v not in (0, 1) else str(int(v))
    if kind == "ratio2":
        return f"{v:.2f}"
    if kind == "ratio3":
        return f"{v:.3f}"
    if kind == "pct":
        return f"{100*v:.0f}"
    if kind == "pct1":
        return f"{100*v:.1f}"
    a = abs(v)
    if a >= 100:
        return f"{int(round(v)):,}".replace(",", "{,}")
    if a >= 10:
        return f"{v:.1f}"
    if a >= 1:
        return f"{v:.2f}"
    if a == 0:
        return "0"
    return f"{v:.2g}"


def put(key, value, source, selector, kind="auto"):
    name = macro_name(key)
    tex = fmt(value, kind)
    if name in MACROS and MACROS[name][0] != tex:
        raise SystemExit(f"macro clash {name}: {MACROS[name][0]} vs {tex}")
    MACROS[name] = (tex, value, source, selector)
    return tex


def sel(rows, **kw):
    out = [r for r in rows if all(r.get(k) == v for k, v in kw.items())]
    if len(out) != 1:
        raise SystemExit(f"selector {kw} matched {len(out)} rows")
    return out[0]


ARMS = ["EUR", "ALL", "YRI"]
SNAME = {"EUR": "European", "ALL": "Pooled", "YRI": "Yoruba"}
RUNGS = ["R0", "R1", "R2", "R3", "R4", "R5", "R6a", "R6b"]
THR = ["bh", "bonf", "p1e6", "p1e8"]
THR_LABEL = {"bh": "BH", "bonf": "Bonf.", "p1e6": "$p<10^{-6}$", "p1e8": "$p<10^{-8}$"}


def rungs_of(arm):
    return [r for r in RUNGS if not (arm == "YRI" and r == "R2")]


# ---------------------------------------------------------------- data
samples = read_tsv("stage1/samples.tsv")
put("samples", len(samples), "stage1/samples.tsv", "rows")
for pop in ["CEU", "FIN", "GBR", "TSI", "YRI"]:
    put(f"samples {pop}", sum(1 for r in samples if r["pop"] == pop), "stage1/samples.tsv", f"pop=={pop}")
put("samples EUR", sum(1 for r in samples if r["pop"] != "YRI"), "stage1/samples.tsv", "pop!=YRI")
put("samples female", sum(1 for r in samples if r["sex"].lower().startswith("f") or r["sex"] == "2"),
    "stage1/samples.tsv", "sex female")
put("labs", len(set(r["lab"] for r in samples)), "stage1/samples.tsv", "distinct lab")
put("samples ALL minus YRI", sum(1 for r in samples if r["pop"] != "YRI"), "stage1/samples.tsv", "pooled samples that are European (shared with development)", "int")
put("samples shared pct", sum(1 for r in samples if r["pop"] != "YRI") / len(samples), "stage1/samples.tsv", "share of pooled samples that are European", "pct")
lab = sel(read_tsv("stage1/lab_by_pop_test.tsv"), test="lab_x_pop")
put("lab pop p", lab["p"], "stage1/lab_by_pop_test.tsv", "lab_x_pop,p", "ratio2")
put("lab pop chisq", lab["chi2"], "stage1/lab_by_pop_test.tsv", "lab_x_pop,chi2", "ratio2")
put("lab pop dof", lab["dof"], "stage1/lab_by_pop_test.tsv", "lab_x_pop,dof", "int")

man = read_tsv("stage2/inputs_manifest.tsv")
for r in man:
    a, g = r["arm"], r["rung"]
    for col in ["loci", "genes", "trans_tests", "K", "q", "n"]:
        put(f"man {a} {g} {col}", r[col], "stage2/inputs_manifest.tsv", f"arm={a},rung={g},col={col}", "int")

loci_rows = read_tsv("stage1/mei_loci.tsv")
put("mei records", len(loci_rows), "stage1/mei_loci.tsv", "rows")
_ins = [r for r in loci_rows if r["chr"].isdigit() and r["kind"] == "INS"]
_pres = {r["id"] for r in _ins if float(r["af_ALL"]) > .05}
_comm = {r["id"] for r in _ins if float(r["maf_ALL"]) >= .05}
assert _pres == _comm
put("auto ins five pct", len(_comm), "stage1/mei_loci.tsv", "autosomal INS, af_ALL>0.05 (= maf_ALL>=0.05)", "int")
snp = open(os.path.join(RES, "stage1/snp_summary.txt")).read()
m = re.search(r"Pool \(random thin, keep prob ([0-9.]+), seed \d+\): (\d+) SNPs", snp)
put("pool snps", m.group(2), "stage1/snp_summary.txt", "Pool line", "int")
put("pool frac pct", float(m.group(1)), "stage1/snp_summary.txt", "Pool keep prob", "pct")
m = re.search(r"sum over chr prune.in: (\d+)", snp)
put("pruned snps", m.group(1), "stage1/snp_summary.txt", "prune.in sum", "int")
cm = open(os.path.join(RES, "stage1/crossmap_coverage.txt")).read()

# HWE failure shares from QC tables (locus_quality_summary)
LQS_SRC = "stage2c/locus_quality_summary.tsv" if os.path.exists(os.path.join(RES, "stage2c/locus_quality_summary.tsv")) \
    else "stage2b/locus_quality_summary.tsv"
lqs = read_tsv(LQS_SRC)
for r in lqs:
    a, grp = r["arm"], r["group"]
    if grp not in ("TE", "matched_sets0-9_pooled"):
        continue
    gk = "TE" if grp == "TE" else "SNP"
    put(f"lq {a} {gk} het", r["median_obs_exp_het"], LQS_SRC, f"{a},{grp},median_obs_exp_het", "ratio2")
    put(f"lq {a} {gk} het12", r["share_obs_exp_het_gt_1p2"], LQS_SRC, f"{a},{grp},share_obs_exp_het_gt_1p2", "pct")
    put(f"lq {a} {gk} hwe", r["share_hwe_fail_1e3"], LQS_SRC, f"{a},{grp},share_hwe_fail_1e3", "pct")
    put(f"lq {a} {gk} rtwo", r["median_best_r2_50kb"], LQS_SRC, f"{a},{grp},median_best_r2_50kb", "ratio2")
    put(f"lq {a} {gk} rtwo08", r["share_best_r2_ge_0p8"], LQS_SRC, f"{a},{grp},share_best_r2_ge_0p8", "pct")
    put(f"lq {a} {gk} var2pq", r["median_var_over_2pq"], LQS_SRC, f"{a},{grp},median_var_over_2pq", "ratio2")
    if gk == "TE":
        put(f"lq {a} nhq", r["n_hq"], LQS_SRC, f"{a},TE,n_hq", "int")

# ---------------------------------------------------------------- tie-fixed matched SNP sets (results/stage2c)
# The matched sets were drawn again with a seeded random choice among tied SNPs (scripts/22_matched_sets.py and
# 53_matched_hq.py with TEQ_TIEFIX=1). When results/stage2c/ladder_matched.tsv exists, its matched columns replace
# the matched columns of the stage 2 and 2b tables; observed and permutation columns are unchanged.
TIE = {}
if os.path.exists(os.path.join(RES, "stage2c/ladder_matched.tsv")):
    for r in read_tsv("stage2c/ladder_matched.tsv"):
        TIE[(r["arm"], r["variant"], r["rung"], r["hit_class"], r["threshold"])] = r
HC = {"all_trans": "all", "all": "all", "interchr": "inter", "inter_chromosomal": "inter", "inter": "inter",
      "same_chromosome_gt1Mb": "same", "same_gt1Mb": "same"}
MCOLS = ["n_matched", "matched_mean", "matched_median", "matched_q025", "matched_q975", "matched_max"]


def tiefix(rows, variant, hc_col, default_src):
    """Replace the matched columns of rows by the tie-fixed values; return the source of the matched columns."""
    if not TIE:
        return default_src
    for r in rows:
        k = (r["arm"], variant, r["rung"], HC[r[hc_col]], r["threshold"])
        if k not in TIE:
            raise SystemExit(f"no tie-fixed matched row for {k}")
        for c in MCOLS:
            r[c] = TIE[k][c]
    return "stage2c/ladder_matched.tsv"


# ---------------------------------------------------------------- ladder
lad = read_tsv("stage2/ladder_table.tsv")
lad_msrc = tiefix(lad, "main", "family", "stage2/ladder_table.tsv")
for r in lad:
    if r["family"] != "all_trans":
        continue
    a, g, t = r["arm"], r["rung"], r["threshold"]
    src = "stage2/ladder_table.tsv"
    s = f"arm={a},rung={g},family=all_trans,threshold={t}"
    put(f"lad {a} {g} {t} obs", r["observed"], src, s + ",observed", "int")
    for c in ["perm_mean", "perm_q025", "perm_q975", "perm_max", "matched_mean", "matched_q025", "matched_q975"]:
        src_c = lad_msrc if c.startswith("matched") else src
        put(f"lad {a} {g} {t} {c}", r[c], src_c, s + "," + c)
        put(f"lad {a} {g} {t} {c} round", r[c], src_c, s + "," + c + " (rounded)", "int")
    put(f"nperm {a}", r["n_perm"], src, "n_perm", "int")
    put(f"nmatched {a}", r["n_matched"], lad_msrc, "n_matched", "int")

# ratio observed / matched at R5 for EUR
# lambda GC
scan = read_tsv("stage2/scan_summary.tsv")
for a in ARMS:
    for g in rungs_of(a):
        obs = [r for r in scan if r["arm"] == a and r["rung"] == g and r["variant"] == "main" and r["kind"] == "observed"]
        if len(obs) == 1:
            put(f"lambda {a} {g} obs", obs[0]["lambda_gc"], "stage2/scan_summary.tsv", f"{a},{g},main,observed,lambda_gc", "ratio2")
            put(f"maxlocus {a} {g} obs", obs[0]["all_maxlocus_bh"], "stage2/scan_summary.tsv", f"{a},{g},main,observed,all_maxlocus_bh", "int")
        perm = [r for r in scan if r["arm"] == a and r["rung"] == g and r["variant"] == "main" and r["kind"] == "perm"]
        ml = sorted(float(r["all_maxlocus_bh"]) for r in perm)
        put(f"maxlocus {a} {g} perm mean", sum(ml) / len(ml), "stage2/scan_summary.tsv", f"{a},{g},main,perm,mean(all_maxlocus_bh)")
        put(f"maxlocus {a} {g} perm max", ml[-1], "stage2/scan_summary.tsv", f"{a},{g},main,perm,max(all_maxlocus_bh)", "int")
        lam = [float(r["lambda_gc"]) for r in perm]
        put(f"lambda {a} {g} perm mean", sum(lam) / len(lam), "stage2/scan_summary.tsv", f"{a},{g},main,perm,mean(lambda_gc)", "ratio2")
        if TIE:
            put(f"maxlocus {a} {g} matched mean", TIE[(a, "main", g, "all", "bh")]["matched_maxlocus_mean"],
                "stage2c/ladder_matched.tsv", f"{a},main,{g},all,bh,matched_maxlocus_mean")
        else:
            mt = [r for r in scan if r["arm"] == a and r["rung"] == g and r["variant"] == "main" and r["kind"] == "matched"]
            ml = [float(r["all_maxlocus_bh"]) for r in mt]
            put(f"maxlocus {a} {g} matched mean", sum(ml) / len(ml), "stage2/scan_summary.tsv", f"{a},{g},main,matched,mean(all_maxlocus_bh)")
        # observed BH hits by kind
        if len(obs) == 1:
            put(f"obs {a} {g} bh ins", obs[0]["hits_bh_INS"], "stage2/scan_summary.tsv", f"{a},{g},observed,hits_bh_INS", "int")
            put(f"obs {a} {g} bh loci", obs[0]["all_loci_bh"], "stage2/scan_summary.tsv", f"{a},{g},observed,all_loci_bh", "int")

# sensitivity runs (observed): K and ancestry PC counts, INS, HWE
for r in scan:
    if r["kind"] != "observed" or r["variant"] == "main":
        continue
    a, g, v = r["arm"], r["rung"], r["variant"]
    for t in THR:
        put(f"sens {a} {v} {g} {t}", r[f"all_hits_{t}"], "stage2/scan_summary.tsv", f"{a},{g},{v},observed,all_hits_{t}", "int")
    put(f"sens {a} {v} {g} loci", r["n_loci"], "stage2/scan_summary.tsv", f"{a},{g},{v},observed,n_loci", "int")

# ---------------------------------------------------------------- permutation error rates
per = read_tsv("stage2b/perm_error_rates.tsv")
for r in per:
    a, g = r["arm"], r["rung"]
    src, s = "stage2b/perm_error_rates.tsv", f"arm={a},rung={g}"
    for c in ["share_ge1_bh", "share_ge1_bonf", "share_ge1_p1e8"]:
        put(f"per {a} {g} {c}", r[c], src, s + "," + c, "share")
        put(f"per {a} {g} {c} pct", r[c], src, s + "," + c + " (percent)", "pct")
    put(f"per {a} {g} bonf lo", r["share_ge1_bonf_ci_lo"], src, s + ",share_ge1_bonf_ci_lo", "share")
    put(f"per {a} {g} bonf hi", r["share_ge1_bonf_ci_hi"], src, s + ",share_ge1_bonf_ci_hi", "share")
    put(f"per {a} {g} bonf lo pct", r["share_ge1_bonf_ci_lo"], src, s + ",share_ge1_bonf_ci_lo (percent)", "pct1")
    put(f"per {a} {g} bonf hi pct", r["share_ge1_bonf_ci_hi"], src, s + ",share_ge1_bonf_ci_hi (percent)", "pct1")
    put(f"per {a} {g} empthr", r["emp_thr_p"], src, s + ",emp_thr_p", "p")
    put(f"per {a} {g} bonfthr", 10 ** float(r["bonf_log10p"]), src, s + ",10^bonf_log10p", "p")
    put(f"per {a} {g} obsemp", r["obs_hits_emp_thr"], src, s + ",obs_hits_emp_thr", "int")
    put(f"per {a} {g} obsempinter", r["obs_hits_emp_thr_inter"], src, s + ",obs_hits_emp_thr_inter", "int")
    put(f"per {a} {g} obsempsame", r["obs_hits_emp_thr_same_gt1Mb"], src, s + ",obs_hits_emp_thr_same_gt1Mb", "int")
    put(f"per {a} {g} pzero bh", 1 - float(r["share_ge1_bh"]), src, s + ",1-share_ge1_bh", "share")

# ---------------------------------------------------------------- split, regions, HQ, sensitivity controls
spl = read_tsv("stage2b/ladder_split.tsv")
spl_msrc = tiefix(spl, "main", "hit_class", "stage2b/ladder_split.tsv")
for r in spl:
    if r["threshold"] != "bh":
        continue
    a, g, c = r["arm"], r["rung"], r["hit_class"]
    ck = "inter" if c.startswith("inter") else "same"
    for col in ["observed", "perm_mean", "matched_mean"]:
        put(f"split {a} {g} {ck} {col}", r[col], spl_msrc if col.startswith("matched") else "stage2b/ladder_split.tsv", f"{a},{g},bh,{c},{col}")

nor = read_tsv("stage2b/ladder_noregions.tsv")
nor_msrc = tiefix(nor, "noreg", "hit_class", "stage2b/ladder_noregions.tsv")
for r in nor:
    if r["threshold"] != "bh" or r["hit_class"] != "all":
        continue
    a, g = r["arm"], r["rung"]
    for col in ["observed", "perm_mean", "matched_mean", "n_loci_observed"]:
        put(f"noreg {a} {g} {col}", r[col], nor_msrc if col.startswith("matched") else "stage2b/ladder_noregions.tsv", f"{a},{g},all,bh,{col}")

hq = read_tsv("stage2b/ladder_highquality.tsv")
hq_msrc = tiefix(hq, "hq", "hit_class", "stage2b/ladder_highquality.tsv")
for r in hq:
    if r["threshold"] != "bh" or r["hit_class"] != "all":
        continue
    a, g = r["arm"], r["rung"]
    for col in ["observed", "perm_mean", "perm_q975", "matched_mean", "matched_q025", "matched_q975"]:
        put(f"hq {a} {g} {col}", r[col], hq_msrc if col.startswith("matched") else "stage2b/ladder_highquality.tsv", f"{a},{g},all,bh,{col}")

sc = read_tsv("stage2b/ladder_sensitivity_controls.tsv")
for r in sc:
    if r["threshold"] not in ("bh", "bonf") or r["hit_class"] != "all":
        continue
    v, a, g, t = r["variant"], r["arm"], r["rung"], r["threshold"]
    for col in ["observed", "perm_mean", "perm_q975"]:
        put(f"sc {v} {a} {g} {t} {col}", r[col], "stage2b/ladder_sensitivity_controls.tsv", f"{v},{a},{g},all,{t},{col}")
    put(f"sc {v} {a} loci", r["n_loci_observed"], "stage2b/ladder_sensitivity_controls.tsv", f"{v},{a},n_loci_observed", "int")

# K fix
kf = read_tsv("stage2b/k_fix_comparison.tsv")
if TIE:
    for r in kf:
        if r["kind"] != "matched":
            continue
        if ("YRI", "kfix", r["rung"], "all", r["threshold"]) not in TIE:
            continue  # the family filter (R6c) has no matched rerun and is not in the K table
        for side, var in [("old", "main"), ("new", "kfix")]:
            t_ = TIE[("YRI", var, r["rung"], "all", r["threshold"])]
            r[f"{side}_n_x"] = t_["n_matched"]
            for c in ["mean", "median", "q025", "q975", "max"]:
                r[f"{side}_x_{c}"] = t_[f"matched_{c}"]
            r[f"{side}_share_ge1"] = ""
r = sel(kf, arm="YRI", rung="all", kind="K")
put("K YRI old", r["K_old"], "stage2b/k_fix_comparison.tsv", "YRI,all,K,K_old", "int")
put("K YRI new", r["K_new"], "stage2b/k_fix_comparison.tsv", "YRI,all,K,K_new", "int")
for g in ["R4", "R5", "R6b"]:
    for t in ["bh", "bonf", "p1e8"]:
        r = sel(kf, arm="YRI", rung=g, kind="observed", threshold=t)
        put(f"kfix {g} {t} old", r["old"], "stage2b/k_fix_comparison.tsv", f"YRI,{g},observed,{t},old", "int")
        put(f"kfix {g} {t} new", r["new"], "stage2b/k_fix_comparison.tsv", f"YRI,{g},observed,{t},new", "int")

# ---------------------------------------------------------------- stage 4a
r6o = read_tsv("stage4a/r6c_observed.tsv")
for r in r6o:
    put(f"rsixc {r['arm']} {r['rung']} bh", r["all_hits_bh"], "stage4a/r6c_observed.tsv", f"{r['arm']},{r['rung']},all_hits_bh", "int")
    put(f"rsixc {r['arm']} {r['rung']} bonf", r["all_hits_bonf"], "stage4a/r6c_observed.tsv", f"{r['arm']},{r['rung']},all_hits_bonf", "int")
    put(f"rsixc {r['arm']} {r['rung']} tests", r["n_tests"], "stage4a/r6c_observed.tsv", f"{r['arm']},{r['rung']},n_tests", "int")
enr = read_tsv("stage4a/enrichment.tsv")
eur_enr = [r for r in enr if r["arm"] == "EUR"]
put("enr EUR minp", min(float(r["p_fisher_greater"]) for r in eur_enr), "stage4a/enrichment.tsv", "min p_fisher_greater, arm EUR", "ratio2")
put("enr all minp", min(float(r["p_fisher_greater"]) for r in enr), "stage4a/enrichment.tsv", "min p_fisher_greater, all rows", "ratio2")
put("enr ntests", len(enr), "stage4a/enrichment.tsv", "rows", "int")
r = sel(enr, arm="EUR", rung="R0", family="ALU", metric="any_exonic_F")
put("enr EUR R0 alu ngenes", r["n_genes_hit"], "stage4a/enrichment.tsv", "EUR,R0,ALU,any_exonic_F,n_genes_hit", "int")
put("enr EUR R0 alu nF", r["n_hit_genes_with_F"], "stage4a/enrichment.tsv", "EUR,R0,ALU,any_exonic_F,n_hit_genes_with_F", "int")
put("enr EUR R0 alu share", r["share_hit"], "stage4a/enrichment.tsv", "EUR,R0,ALU,share_hit", "pct1")
put("enr EUR R0 alu universe", r["share_universe"], "stage4a/enrichment.tsv", "EUR,R0,ALU,share_universe", "pct1")
put("enr EUR R0 alu p", r["p_fisher_greater"], "stage4a/enrichment.tsv", "EUR,R0,ALU,p_fisher_greater", "ratio2")
gtc = open(os.path.join(RES, "stage4a/gene_te_content_summary.txt")).read()

res = read_tsv("stage4a/residual_hits.tsv")
eur5 = [r for r in res if r["arm"] == "EUR" and r["rung"] == "R5"]
put("res EUR R5 n", len(eur5), "stage4a/residual_hits.tsv", "arm=EUR,rung=R5 rows", "int")
put("res EUR R5 same", sum(r["same_chr"] == "True" for r in eur5), "stage4a/residual_hits.tsv", "EUR,R5,same_chr==True", "int")
put("res EUR R5 within5", sum(r["same_chr_within_5Mb"] == "True" for r in eur5), "stage4a/residual_hits.tsv", "EUR,R5,same_chr_within_5Mb", "int")
put("res EUR R5 map", sum(r["removed_by_mappability"] == "True" for r in eur5), "stage4a/residual_hits.tsv", "EUR,R5,removed_by_mappability", "int")
put("res EUR R5 cmap", sum(r["removed_by_crossmap"] == "True" for r in eur5), "stage4a/residual_hits.tsv", "EUR,R5,removed_by_crossmap", "int")
put("res EUR R5 rsixb", sum(r["removed_R6b"] == "True" for r in eur5), "stage4a/residual_hits.tsv", "EUR,R5,removed_R6b", "int")
put("res EUR R5 otherarm", sum(int(r["n_arms_same_pair_at_rung"]) > 1 for r in eur5), "stage4a/residual_hits.tsv", "EUR,R5,n_arms_same_pair_at_rung>1", "int")
inter5 = [r for r in eur5 if r["same_chr"] != "True"]
put("res EUR R5 inter", len(inter5), "stage4a/residual_hits.tsv", "EUR,R5,same_chr!=True", "int")
put("res EUR R5 inter pseudo", sum(r["gene_type"] == "pseudogene" for r in inter5), "stage4a/residual_hits.tsv", "EUR,R5,inter,gene_type==pseudogene", "int")
mp = [float(r["gene_mappability"]) for r in inter5 if r["gene_type"] == "pseudogene"]
put("res EUR R5 pseudo mapmin", min(mp), "stage4a/residual_hits.tsv", "EUR,R5,inter pseudogene min gene_mappability", "ratio2")
put("res EUR R5 pseudo mapmax", max(mp), "stage4a/residual_hits.tsv", "EUR,R5,inter pseudogene max gene_mappability", "ratio2")
ps5 = [r for r in inter5 if r["gene_type"] == "pseudogene"]
put("res EUR R5 pseudo lowmap", sum(r["removed_by_mappability"] == "True" for r in ps5), "stage4a/residual_hits.tsv", "EUR,R5,inter pseudogene removed_by_mappability (mappability<0.8)", "int")
put("res EUR R5 pseudo highmap", sum(r["removed_by_mappability"] != "True" and r["removed_by_crossmap"] == "True" for r in ps5), "stage4a/residual_hits.tsv", "EUR,R5,inter pseudogene kept by mappability, removed_by_crossmap", "int")
dist = {(r["arm"], r["rung"], r["locus_id"], r["gene_symbol"]): r for r in res}
blk = [r for r in res if r["gene_symbol"] == "BLK" and r["arm"] in ("EUR", "ALL") and r["rung"] == "R6a"]
if blk:
    put("blk dist mb", float(blk[0]["dist_to_gene"]) / 1e6, "stage4a/residual_hits.tsv", "BLK row R6a,dist_to_gene/1e6", "ratio2")
    for r in blk:
        put(f"blk {r['arm']} logp", float(r["log10p"]), "stage4a/residual_hits.tsv", f"BLK,{r['arm']},R6a,log10p", "ratio2")
lr = [r for r in eur5 if r["gene_symbol"] == "LRRC37A3"]
put("res lrrc nloci", len(set(r["locus_id"] for r in lr)), "stage4a/residual_hits.tsv", "EUR,R5,gene LRRC37A3 distinct loci", "int")
put("res lrrc map", lr[0]["gene_mappability"], "stage4a/residual_hits.tsv", "EUR,R5,LRRC37A3,gene_mappability", "ratio2")
rp5 = [r for r in res if r["gene_symbol"] == "RP5-933K21.2"]
if rp5:
    put("res rpfive map", rp5[0]["gene_mappability"], "stage4a/residual_hits.tsv", "RP5-933K21.2,gene_mappability", "ratio2")
put("res EUR R5 neither", sum(r["removed_by_mappability"] != "True" and r["removed_by_crossmap"] != "True" for r in eur5),
    "stage4a/residual_hits.tsv", "EUR,R5,removed by neither filter", "int")
all5 = [r for r in res if r["arm"] == "ALL" and r["rung"] == "R5"]
put("res ALL R5 n", len(all5), "stage4a/residual_hits.tsv", "arm=ALL,rung=R5 rows", "int")
put("res ALL R5 neither", sum(r["removed_by_mappability"] != "True" and r["removed_by_crossmap"] != "True" for r in all5),
    "stage4a/residual_hits.tsv", "ALL,R5,removed by neither filter", "int")
# The European pairs that neither filter removes: p-values, last step with a BH hit, empirical threshold of R6b
emp6b = float(sel(per, arm="EUR", rung="R6b")["emp_thr_p"])
emp5 = float(sel(per, arm="EUR", rung="R5")["emp_thr_p"])
npass6b = npass5 = 0
for sym, key in [("BLK", "blk"), ("VASN", "vasn")]:
    rr_ = sel(eur5, gene_symbol=sym)
    if rr_["removed_by_mappability"] == "True" or rr_["removed_by_crossmap"] == "True":
        raise SystemExit(f"{sym} expected to be kept by both filters")
    pval = 10 ** float(rr_["log10p"])
    put(f"res two {key} p", pval, "stage4a/residual_hits.tsv", f"EUR,R5,{sym},10^log10p", "p")
    put(f"res two {key} hwefail", rr_["hwe_fail"], "stage4a/residual_hits.tsv", f"EUR,R5,{sym},hwe_fail", "int")
    put(f"res two {key} map", rr_["gene_mappability"], "stage4a/residual_hits.tsv", f"EUR,R5,{sym},gene_mappability", "ratio2")
    npass6b += pval <= emp6b
    npass5 += pval <= emp5
if npass6b or npass5 or sel(eur5, gene_symbol="VASN")["hwe_fail"] != "1" or sel(eur5, gene_symbol="BLK")["same_chr"] != "True":
    raise SystemExit("text on the two pairs kept by both filters no longer matches the files")
if any(r["removed_by_mappability"] == "True" and r["removed_by_crossmap"] != "True" for r in eur5):
    raise SystemExit("text says the cross-mappability filter removes every pair that the mappability filter removes")
put("res two pass emp R6b", npass6b, "stage4a/residual_hits.tsv + stage2b/perm_error_rates.tsv",
    "BLK and VASN p <= EUR R6b emp_thr_p", "int")
put("res two pass emp R5", npass5, "stage4a/residual_hits.tsv + stage2b/perm_error_rates.tsv",
    "BLK and VASN p <= EUR R5 emp_thr_p", "int")
put("res vasn in R6a", sum(r["gene_symbol"] == "VASN" for r in res if r["arm"] == "EUR" and r["rung"] == "R6a"),
    "stage4a/residual_hits.tsv", "EUR,R6a,VASN rows", "int")
put("res blk in R6a", sum(r["gene_symbol"] == "BLK" for r in res if r["arm"] == "EUR" and r["rung"] == "R6a"),
    "stage4a/residual_hits.tsv", "EUR,R6a,BLK rows", "int")
allpairs = set((r["locus_id"], r["gene_id"]) for r in res if r["rung"] in ("R3", "R4", "R5", "R6a"))
put("res distinct pairs", len(allpairs), "stage4a/residual_hits.tsv", "distinct (locus,gene), rungs R3-R6a", "int")

# ---------------------------------------------------------------- null model v1
c1 = read_tsv("stage3/comparison_summary.tsv")
for r in c1:
    put(f"vone pass {r['arm']}", r["pass"], "stage3/comparison_summary.tsv", f"arm={r['arm']},pass", "int")
    put(f"vone cells {r['arm']}", r["cells"], "stage3/comparison_summary.tsv", f"arm={r['arm']},cells", "int")
comp1 = read_tsv("stage3/comparison.tsv")
for a, g, t in [("ALL", "R0", "BH0.05"), ("EUR", "R2", "bonferroni"), ("YRI", "R1", "bonferroni"), ("EUR", "R0", "bonferroni")]:
    r = sel(comp1, arm=a, rung=g, pair_set="trans", threshold=t)
    put(f"vone {a} {g} {t} pred", r["perm_pred_mean"], "stage3/comparison.tsv", f"{a},{g},trans,{t},perm_pred_mean")
    put(f"vone {a} {g} {t} perm", r["perm_mean"], "stage3/comparison.tsv", f"{a},{g},trans,{t},perm_mean")
    put(f"vone {a} {g} {t} ratio", r["ratio_pred_to_perm_mean"], "stage3/comparison.tsv", f"{a},{g},trans,{t},ratio", "ratio2")
r = sel(comp1, arm="ALL", rung="R0", pair_set="trans", threshold="BH0.05")
put("vone ALL R0 bh predsd", r["perm_pred_sd"], "stage3/comparison.tsv", "ALL,R0,trans,BH0.05,perm_pred_sd")
put("vone ALL R0 bh permsd", r["perm_sd"], "stage3/comparison.tsv", "ALL,R0,trans,BH0.05,perm_sd")
pr1 = read_tsv("stage3/predictions.tsv")
for a in ["ALL", "EUR"]:
    r = [x for x in pr1 if x["arm"] == a and x["rung"] == "R0" and x["null_type"] == "perm" and x["pair_set"] == "trans"
         and x["lambda_gc_pred"] not in ("", "nan")][0]
    put(f"vone lambda {a} R0 pred", r["lambda_gc_pred"], "stage3/predictions.tsv", f"{a},R0,perm,trans,lambda_gc_pred (first row)", "ratio3")
# ALL R0/R1 ratio range over 4 thresholds, v1
rr = [float(x["ratio_pred_to_perm_mean"]) for x in comp1 if x["arm"] == "ALL" and x["rung"] in ("R0", "R1") and x["pair_set"] == "trans" and x["ratio_pred_to_perm_mean"]]
put("vone ALL R01 ratio min", min(rr), "stage3/comparison.tsv", "ALL,R0-R1,trans,min ratio", "ratio2")
put("vone ALL R01 ratio max", max(rr), "stage3/comparison.tsv", "ALL,R0-R1,trans,max ratio", "ratio2")
for a in ["ALL", "EUR"]:
    lam = [float(r["lambda_gc"]) for r in scan if r["arm"] == a and r["rung"] == "R0" and r["variant"] == "main" and r["kind"] == "perm"]
    put(f"lambda {a} R0 perm mean three", sum(lam) / len(lam), "stage2/scan_summary.tsv", f"{a},R0,perm mean lambda_gc", "ratio3")
ph = read_tsv("stage3/posthoc_layer2.tsv")
put("posthoc cells", len(ph), "stage3/posthoc_layer2.tsv", "rows", "int")
put("posthoc np pass", sum(r["Np_in_perm95"] == "True" for r in ph), "stage3/posthoc_layer2.tsv", "Np_in_perm95==True", "int")

# ---------------------------------------------------------------- null model v2
c2 = read_tsv("stage3b/comparison_v2_summary.tsv")
for r in c2:
    k = "all" if r["cells"] == "all cells" else "nz"
    a = r["arm"].replace("+", "")
    put(f"vtwo {a} {k} n", r["n"], "stage3b/comparison_v2_summary.tsv", f"arm={r['arm']},cells={r['cells']},n", "int")
    put(f"vtwo {a} {k} pass", r["v2_pass"], "stage3b/comparison_v2_summary.tsv", f"arm={r['arm']},cells={r['cells']},v2_pass", "int")
    put(f"vtwo {a} {k} vonepass", r["v1_pass"], "stage3b/comparison_v2_summary.tsv", f"arm={r['arm']},cells={r['cells']},v1_pass", "int")
rat = read_tsv("stage3b/comparison_v2_ratios.tsv")
for r in rat:
    if r["cells"] != "all cells":
        continue
    a, t = r["arm"], r["threshold"]
    for c in ["v2_ratio_min", "v2_ratio_max", "v2_sd_ratio_median", "v1_ratio_min", "v1_ratio_max"]:
        put(f"rat {a} {t} {c}", r[c], "stage3b/comparison_v2_ratios.tsv", f"{a},{t},all cells,{c}", "ratio2")
dr = read_tsv("stage3b/comparison_v2_dev_ratios.tsv") if os.path.exists(os.path.join(RES, "stage3b/comparison_v2_dev_ratios.tsv")) else []
comp2 = read_tsv("stage3b/comparison_v2.tsv")
yfail = [r for r in comp2 if r["arm"] == "YRI" and r["v2_pass"] == "False"]
put("vtwo YRI nfail", len(yfail), "stage3b/comparison_v2.tsv", "YRI,v2_pass==False", "int")
put("vtwo YRI fail in Rfour plus", sum(r["rung"] in ("R4", "R5", "R6a", "R6b") for r in yfail), "stage3b/comparison_v2.tsv", "YRI fails at R4-R6b", "int")
yr = [float(r["v2_ratio"]) for r in yfail]
put("vtwo YRI fail ratio min", min(yr), "stage3b/comparison_v2.tsv", "YRI fails min v2_ratio", "ratio2")
put("vtwo YRI fail ratio max", max(yr), "stage3b/comparison_v2.tsv", "YRI fails max v2_ratio", "ratio2")
for a in ARMS:
    for grp, rs in [("plain", ("R0", "R1", "R2", "R3")), ("adj", ("R4", "R5", "R6a", "R6b"))]:
        sub = [r for r in comp2 if r["arm"] == a and r["rung"] in rs]
        src_ = "stage3b/comparison_v2.tsv"
        put(f"vtwo {a} {grp} n", len(sub), src_, f"{a},rungs {rs[0]}-{rs[-1]},cells", "int")
        put(f"vtwo {a} {grp} pass", sum(r["v2_pass"] == "True" for r in sub), src_, f"{a},rungs {rs[0]}-{rs[-1]},v2_pass", "int")
        put(f"vtwo {a} {grp} vonepass", sum(r["v1_pass"] == "True" for r in sub), src_, f"{a},rungs {rs[0]}-{rs[-1]},v1_pass", "int")
eurdev = [r for r in comp2 if r["arm"] == "EUR"]
sdr = [float(r["v2_sd_ratio"]) for r in eurdev if r["rung"] in ("R0", "R1", "R2", "R3") and r["v2_sd_ratio"] not in ("", "nan")]
put("vtwo EUR Rzero three sd min", min(sdr), "stage3b/comparison_v2.tsv", "EUR,R0-R3,min v2_sd_ratio", "ratio2")
put("vtwo EUR Rzero three sd max", max(sdr), "stage3b/comparison_v2.tsv", "EUR,R0-R3,max v2_sd_ratio", "ratio2")
allsd = [float(r["v2_sd_ratio"]) for r in comp2 if r["arm"] == "ALL" and r["v2_sd_ratio"] not in ("", "nan")]
put("vtwo ALL sd max", max(allsd), "stage3b/comparison_v2.tsv", "ALL,max v2_sd_ratio", "ratio2")
for a in ARMS:
    p0 = [abs(float(r["v2_p_zero"]) - float(r["perm_p_zero"])) for r in comp2 if r["arm"] == a and r["v2_p_zero"] not in ("", "nan")]
    put(f"vtwo {a} pzero err", max(p0), "stage3b/comparison_v2.tsv", f"{a},max|v2_p_zero-perm_p_zero|", "ratio2")
r = sel(comp2, arm="EUR", rung="R0", threshold="1e-08")
put("vtwo EUR R0 maxloc pred", r["v2_max_locus_mean"], "stage3b/comparison_v2.tsv", "EUR,R0,1e-08,v2_max_locus_mean", "ratio2")
put("vtwo EUR R0 maxloc perm", r["perm_max_locus_mean"], "stage3b/comparison_v2.tsv", "EUR,R0,1e-08,perm_max_locus_mean", "ratio2")
for a, g, t in [("ALL", "R0", "BH0.05"), ("EUR", "R5", "1e-06"), ("EUR", "R0", "1e-08")]:
    r = sel(comp2, arm=a, rung=g, threshold=t)
    put(f"vtwo {a} {g} {t} pred", r["v2_mean"], "stage3b/comparison_v2.tsv", f"{a},{g},{t},v2_mean")
    put(f"vtwo {a} {g} {t} perm", r["perm_mean"], "stage3b/comparison_v2.tsv", f"{a},{g},{t},perm_mean")
pv2 = read_tsv("stage3b/predictions_v2.tsv")
r = sel(pv2, arm="ALL", rung="R3", threshold="1e-08")
put("vtwo ALL R3 1e8 mean", r["pred_mean"], "stage3b/predictions_v2.tsv", "ALL,R3,1e-08,pred_mean")
put("vtwo ALL R3 1e8 sd", r["pred_sd"], "stage3b/predictions_v2.tsv", "ALL,R3,1e-08,pred_sd")
Ms = sorted(set(r["M_genes_per_locus"] for r in pv2 if r["M_genes_per_locus"]))
for a, rs, key in [("EUR", ("R0", "R1", "R2", "R3", "R4", "R5", "R6a"), "EUR main"), ("EUR", ("R6b",), "EUR Rsixb"),
                   ("ALL", tuple(RUNGS), "ALL"), ("YRI", tuple(RUNGS), "YRI")]:
    ms = set(r["M_genes_per_locus"] for r in pv2 if r["arm"] == a and r["rung"] in rs and r["M_genes_per_locus"])
    if len(ms) != 1:
        raise SystemExit(f"M not unique for {a} {rs}: {ms}")
    put(f"M {key}", ms.pop(), "stage3b/predictions_v2.tsv", f"{a},{rs[0]}-{rs[-1]},M_genes_per_locus", "int")

dec = read_tsv("stage3b/decomposition.tsv")
DOM = {}
for r in dec:
    if r["threshold"] != "1e-08":
        continue
    a, g = r["arm"], r["rung"]
    pm = float(r["pred_mean"])
    put(f"dec {a} {g} mean", pm, "stage3b/decomposition.tsv", f"{a},{g},1e-08,pred_mean")
    put(f"dec {a} {g} nominal", r["nominal_Np"], "stage3b/decomposition.tsv", f"{a},{g},1e-08,nominal_Np")
    put(f"dec {a} {g} heavy", r["heavy_excess"], "stage3b/decomposition.tsv", f"{a},{g},1e-08,heavy_excess")
    put(f"dec {a} {g} shift", r["shift_excess"], "stage3b/decomposition.tsv", f"{a},{g},1e-08,shift_excess")
    put(f"dec {a} {g} heavy pct", float(r["heavy_excess"]) / pm, "stage3b/decomposition.tsv", f"{a},{g},1e-08,heavy_excess/pred_mean", "pct")
    put(f"dec {a} {g} shift pct", float(r["shift_excess"]) / pm, "stage3b/decomposition.tsv", f"{a},{g},1e-08,shift_excess/pred_mean", "pct")
    put(f"dec {a} {g} nominal pct", float(r["nominal_Np"]) / pm, "stage3b/decomposition.tsv", f"{a},{g},1e-08,nominal_Np/pred_mean", "pct")
    put(f"dec {a} {g} central", r["central_minus_Np"], "stage3b/decomposition.tsv", f"{a},{g},1e-08,central_minus_Np")
    put(f"dec {a} {g} central pct", float(r["central_minus_Np"]) / pm, "stage3b/decomposition.tsv", f"{a},{g},1e-08,central_minus_Np/pred_mean", "pct")
    parts = {"nominal": float(r["nominal_Np"]), "within": float(r["central_minus_Np"]),
             "shift": float(r["shift_excess"]), "heavy": float(r["heavy_excess"])}
    DOM[(a, g)] = max(parts, key=parts.get)
# Largest part of the decomposition at 1e-8: the steps where each part dominates (checked, used in words)
dom_within_all = [g for g in RUNGS if DOM.get(("ALL", g)) == "within"]
if dom_within_all != ["R2", "R3", "R4", "R5"]:
    raise SystemExit(f"text says within-population term dominates ALL R2-R5; file gives {dom_within_all}")
if [g for g in RUNGS if DOM.get(("ALL", g)) == "nominal"] != ["R6a", "R6b"]:
    raise SystemExit("text says nominal dominates ALL R6a-R6b")
if [g for g in RUNGS if DOM.get(("ALL", g)) == "shift"] != ["R0", "R1"]:
    raise SystemExit("text says shift dominates ALL R0-R1")
if [g for g in RUNGS if DOM.get(("EUR", g)) == "heavy"] != ["R0", "R1", "R2", "R3", "R4"]:
    raise SystemExit("text says heavy tail dominates EUR R0-R4")
if [g for g in RUNGS if DOM.get(("EUR", g)) == "nominal"] != ["R5", "R6a", "R6b"]:
    raise SystemExit("text says nominal dominates EUR R5-R6b")

# ---------------------------------------------------------------- stage 4: checks from saved results (scripts/checks/)
S4 = "stage4/"
sa = read_tsv(S4 + "scan_audit.tsv")
for r in sa:
    a, g = r["arm"], r["step"]
    src, s_ = S4 + "scan_audit.tsv", f"{a},{g}"
    put(f"sa {a} {g} tests", r["tests"], src, s_ + ",tests", "int")
    put(f"sa {a} {g} permgeobs", r["perm_bh_ge_obs"], src, s_ + ",perm_bh_ge_obs", "int")
    put(f"sa {a} {g} B", r["B"], src, s_ + ",B", "int")
    put(f"sa {a} {g} anybonf", r["perm_any_bonf"], src, s_ + ",perm_any_bonf", "int")
    put(f"sa {a} {g} partialr", r["min_abs_partial_r_bonf"], src, s_ + ",min_abs_partial_r_bonf", "ratio3")
    put(f"sa {a} {g} c", r["q"], src, s_ + ",q (covariates besides intercept)", "int")
t5 = float(sel(sa, arm="EUR", step="R5")["tests"]); t6 = float(sel(sa, arm="EUR", step="R6b")["tests"])
put("sa EUR mask share", 1 - t6 / t5, S4 + "scan_audit.tsv", "1 - tests(EUR,R6b)/tests(EUR,R5)", "pct1")
# Which last-step Bonferroni intervals exclude 5% (text names the pooled sample only)
excl = [r["arm"] for r in sa if r["step"] == "R6b" and float(r["ci95_low"]) > 0.05]
if excl != ["ALL"]:
    raise SystemExit(f"text says only the pooled R6b interval excludes 5%; file gives {excl}")
excl5 = [r["arm"] for r in sa if r["step"] == "R5" and float(r["ci95_low"]) > 0.05]
if excl5 != ["EUR", "ALL", "YRI"]:
    raise SystemExit(f"text says all R5 intervals exclude 5%; file gives {excl5}")

ma = read_tsv(S4 + "model_audit.tsv")
for a in ARMS:
    for g in ["R4", "R5", "R6a", "R6b"]:
        r = sel(ma, arm=a, step=g, threshold="p1e6")
        src, s_ = S4 + "model_audit.tsv", f"{a},{g},p1e6"
        put(f"ma {a} {g} pesix perm", r["perm_mean"], src, s_ + ",perm_mean", "ratio2" if float(r["perm_mean"]) < 100 else "auto")
        put(f"ma {a} {g} pesix se", r["perm_mean_se"], src, s_ + ",perm_mean_se", "ratio2")
        put(f"ma {a} {g} pesix nominal", r["nominal"], src, s_ + ",nominal (mp)", "ratio2" if float(r["nominal"]) < 100 else "auto")
        put(f"ma {a} {g} pesix excess pct", float(r["perm_mean"]) / float(r["nominal"]) - 1, src, s_ + ",perm_mean/nominal-1", "pct")
        put(f"ma {a} {g} pesix vtwo", r["v2_pred"], src, s_ + ",v2_pred", "auto")
ex = [float(sel(ma, arm=a, step="R6b", threshold="p1e6")["perm_mean"]) / float(sel(ma, arm=a, step="R6b", threshold="p1e6")["nominal"]) - 1 for a in ARMS]
put("ma Rsixb excess min pct", min(ex), S4 + "model_audit.tsv", "min over samples of R6b p1e6 perm_mean/nominal-1", "pct")
put("ma Rsixb excess max pct", max(ex), S4 + "model_audit.tsv", "max over samples of R6b p1e6 perm_mean/nominal-1", "pct")
for a, g, t in [("YRI", "R5", "p1e8"), ("YRI", "R4", "bonf")]:
    r = sel(ma, arm=a, step=g, threshold=t)
    put(f"ma {a} {g} {t} perm", r["perm_mean"], S4 + "model_audit.tsv", f"{a},{g},{t},perm_mean", "ratio2")
    put(f"ma {a} {g} {t} vtwo", r["v2_pred"], S4 + "model_audit.tsv", f"{a},{g},{t},v2_pred", "ratio2")
    put(f"ma {a} {g} {t} nominal", r["nominal"], S4 + "model_audit.tsv", f"{a},{g},{t},nominal", "ratio2")
r = sel(ma, arm="ALL", step="R3", threshold="bh")
put("ma ALL R3 bh vtwo sd", r["v2_sd"], S4 + "model_audit.tsv", "ALL,R3,bh,v2_sd", "auto")
put("ma ALL R3 bh perm sd", r["perm_sd"], S4 + "model_audit.tsv", "ALL,R3,bh,perm_sd", "ratio2")
put("ma ALL R3 bh vtwo", r["v2_pred"], S4 + "model_audit.tsv", "ALL,R3,bh,v2_pred", "auto")
put("ma ALL R3 bh perm", r["perm_mean"], S4 + "model_audit.tsv", "ALL,R3,bh,perm_mean", "auto")
put("ma cells", len(ma), S4 + "model_audit.tsv", "rows", "int")
put("ma zero pass", sum(r["zero_pass"] == "1" for r in ma), S4 + "model_audit.tsv", "zero_pass==1", "int")

ms = read_tsv(S4 + "model_summary.tsv")
for r in ms:
    a, grp = r["arm"], r["group"].replace("_", " ")
    src, s_ = S4 + "model_summary.tsv", f"{a},{r['group']}"
    for c in ["cells", "v1_pass", "v2_pass", "zero_pass", "v2_closer", "v2_within_20pct", "fixed_cells",
              "nominal_pass_fixed", "v2_pass_fixed", "nominal_closer_fixed"]:
        put(f"ms {a} {grp} {c.replace('_', ' ')}", r[c], src, s_ + "," + c, "int")
    put(f"ms {a} {grp} relerr pct", r["v2_median_abs_rel_err"], src, s_ + ",v2_median_abs_rel_err", "pct")

mb = read_tsv(S4 + "maf_breakdown.tsv")
for g in ["R2", "R5", "R6b"]:
    r = sel(mb, arm="EUR", step=g, threshold="bonf")
    src, s_ = S4 + "maf_breakdown.tsv", f"EUR,{g},bonf"
    put(f"mb EUR {g} loci", r["loci"], src, s_ + ",loci", "int")
    put(f"mb EUR {g} lowloci", r["loci_maf_lt_10pct"], src, s_ + ",loci_maf_lt_10pct", "int")
    put(f"mb EUR {g} lowloci pct", r["locus_share"], src, s_ + ",locus_share", "pct1")
    put(f"mb EUR {g} events", r["perm_hit_events"], src, s_ + ",perm_hit_events", "int")
    put(f"mb EUR {g} lowevents", r["low_maf_hit_events"], src, s_ + ",low_maf_hit_events", "int")
    put(f"mb EUR {g} lowevents pct", r["low_maf_event_share"], src, s_ + ",low_maf_event_share", "pct1")

gc_ = read_tsv(S4 + "gaussian_check.tsv")
for n_, c_ in [(87, 28), (87, 24), (87, 11), (358, 43), (445, 48)]:
    for p_, pk in [("1e-06", "six"), ("1e-08", "eight")]:
        r = [x for x in gc_ if int(x["n"]) == n_ and int(x["q"]) == c_ and float(x["p"]) == float(p_)][0]
        put(f"gc {n_} {c_} {pk} vtwo", r["v2_mean_over_Np"], S4 + "gaussian_check.tsv", f"n={n_},q={c_},p={p_},v2_mean_over_Np", "ratio2")
        put(f"gc {n_} {c_} {pk} se", r["replicate_SE"], S4 + "gaussian_check.tsv", f"n={n_},q={c_},p={p_},replicate_SE", "ratio3")
        put(f"gc {n_} {c_} {pk} denom", r["v2_denominator_exact_numerator_over_p"], S4 + "gaussian_check.tsv",
            f"n={n_},q={c_},p={p_},v2_denominator_exact_numerator_over_p", "ratio2")
put("gc reps", len({x["rep"] for x in read_tsv(S4 + "gaussian_replicates.tsv")}), S4 + "gaussian_replicates.tsv", "distinct rep", "int")

tm = read_tsv(S4 + "timing.tsv")
tr = [float(r["ratio_predictor_over_perm"]) for r in tm]
put("time ratio min", min(tr), S4 + "timing.tsv", "min ratio_predictor_over_perm", "ratio2")
put("time ratio max", max(tr), S4 + "timing.tsv", "max ratio_predictor_over_perm", "ratio2")
put("time cells", len(tm), S4 + "timing.tsv", "rows", "int")

# Chromosome spread of the matched SNPs under the first-in-order tie rule (old) and the random tie rule (new)
for suf, lab in [("", "old"), ("_tiefix", "new")]:
    f = S4 + f"matching_summary{suf}.tsv"
    for r in read_tsv(f):
        g = "" if r["group"] == "main" else " hq"
        a = r["arm"]
        put(f"match {a}{g} chrone {lab} pct", float(r["SNP_chr1_pct"]) / 100, f, f"{a},{r['group']},SNP_chr1_pct", "pct1")
        put(f"match {a}{g} distinct {lab}", r["distinct_SNPs"], f, f"{a},{r['group']},distinct_SNPs", "int")
        put(f"match {a}{g} chroms {lab}", r["represented_chromosomes"], f, f"{a},{r['group']},represented_chromosomes", "int")
        if lab == "new":
            put(f"match {a}{g} te chrone pct", float(r["TE_chr1_pct"]) / 100, f, f"{a},{r['group']},TE_chr1_pct", "pct1")

# Yoruba adjusted steps: revised approximation at K=13 against K=13 permutations (scripts/checks/kfix_predictor.py)
kms = read_tsv(S4 + "kfix_model_summary.tsv")
for r in kms:
    kw = {"13": "thirteen", "17": "seventeen"}[r["K"]]
    src, s_ = S4 + "kfix_model_summary.tsv", f"K={r['K']}"
    for c in ["cells", "pred_pass", "zero_pass", "within_20pct", "fixed_cells", "nominal_pass_fixed", "pred_pass_fixed", "nominal_closer_fixed"]:
        put(f"kfm YRI {kw} {c.replace('_', ' ').replace('pred ', '')}", r[c], src, s_ + "," + c, "int")
    put(f"kfm YRI {kw} relerr pct", r["median_abs_rel_err"], src, s_ + ",median_abs_rel_err", "pct")
kmc = read_tsv(S4 + "kfix_model.tsv")
_r13 = [float(r["ratio"]) for r in kmc if r["K"] == "13"]
assert len(_r13) == 16 and min(_r13) > 1, "K=13 approximation no longer overpredicts every adjusted Yoruba cell"
put("kfm YRI thirteen ratio min", min(_r13), S4 + "kfix_model.tsv", "K=13,min(ratio)", "ratio2")

va = read_tsv(S4 + "variants.tsv")
for a in ARMS:
    for v in ["ins", "hwe", "hq", "noreg", "main"] + (["kfix"] if a == "YRI" else []):
        r = sel(va, arm=a, step="R6b", variant=v)
        src, s_ = S4 + "variants.tsv", f"{a},R6b,{v}"
        put(f"va {a} {v} obs", r["obs_bh"], src, s_ + ",obs_bh", "int")
        put(f"va {a} {v} perm", r["perm_bh_mean"], src, s_ + ",perm_bh_mean", "ratio2")
        put(f"va {a} {v} geobs", r["perm_bh_ge_obs"], src, s_ + ",perm_bh_ge_obs", "int")
        put(f"va {a} {v} B", r["B"], src, s_ + ",B", "int")
        put(f"va {a} {v} anybonf", r["perm_any_bonf"], src, s_ + ",perm_any_bonf", "int")
nz = [(r["arm"], r["variant"]) for r in va if r["step"] == "R6b" and int(r["obs_bh"]) > 0]
if sorted(nz) != [("ALL", "hq"), ("ALL", "hwe"), ("ALL", "ins")]:
    raise SystemExit(f"text says only pooled insertion, HWE and high-quality runs keep R6b BH hits; file gives {nz}")

pt = read_tsv(S4 + "pair_trace.tsv")
for sym in ["BLK", "VASN"]:
    for g in ["R5", "R6a", "R6b"]:
        r = sel(pt, arm="EUR", step=g, gene=sym)
        src, s_ = S4 + "pair_trace.tsv", f"EUR,{g},{sym}"
        put(f"pt {sym} {g} rank", float(r["rank_in_R5_survivors"]), src, s_ + ",rank_in_R5_survivors", "int")
        put(f"pt {sym} {g} line", r["BH_rank_line"], src, s_ + ",BH_rank_line", "p")
        put(f"pt {sym} {g} bh", r["observed_BH"], src, s_ + ",observed_BH", "int")
    put(f"pt {sym} p", sel(pt, arm="EUR", step="R5", gene=sym)["p_approx"], S4 + "pair_trace.tsv", f"EUR,R5,{sym},p_approx", "p")
for g in ["R5", "R6a", "R6b"]:
    ts = {r["tests"] for r in pt if r["arm"] == "EUR" and r["step"] == g}
    put(f"pt EUR {g} tests", ts.pop(), S4 + "pair_trace.tsv", f"EUR,{g},tests", "int")

# The 16 European pairs of the rank-transform step: distances, regions and distinct pseudogenes
REG = {"MHC": ("6", 25_000_000, 34_000_000), "8p23.1": ("8", 7_000_000, 13_000_000), "17q21.31": ("17", 43_000_000, 45_500_000)}
same5 = [r for r in eur5 if r["same_chr"] == "True"]
inreg = [r for r in same5 if any(r["locus_chr"] == c and lo_ <= int(r["locus_pos"]) <= hi_ for c, lo_, hi_ in REG.values())]
put("res EUR R5 same inreg", len(inreg), "stage4a/residual_hits.tsv", "EUR,R5,same_chr, locus in MHC/8p23.1/17q21.31 (scripts/50_run.py bounds)", "int")
if [r["gene_symbol"] for r in same5 if r not in inreg] != ["NPIPL2"]:
    raise SystemExit("text says NPIPL2 is the only same-chromosome pair with a locus outside the three regions")
put("res EUR R5 pseudo distinct", len({r["gene_symbol"] for r in ps5}), "stage4a/residual_hits.tsv", "EUR,R5,inter pseudogene distinct genes", "int")
put("res EUR R5 only", sum(int(r["n_arms_same_pair_at_rung"]) == 1 for r in eur5), "stage4a/residual_hits.tsv", "EUR,R5,n_arms_same_pair_at_rung==1", "int")
for sym, key in [("DSE", "dse"), ("NPIPL2", "npipl"), ("HCG4P7", "hcg")]:
    put(f"res {key} dist mb", float(sel(eur5, gene_symbol=sym)["dist_to_gene"]) / 1e6, "stage4a/residual_hits.tsv", f"EUR,R5,{sym},dist_to_gene/1e6", "auto")
ld = [float(r["dist_to_gene"]) / 1e6 for r in lr]
put("res lrrc dist min", min(ld), "stage4a/residual_hits.tsv", "EUR,R5,LRRC37A3 min dist_to_gene/1e6", "auto")
put("res lrrc dist max", max(ld), "stage4a/residual_hits.tsv", "EUR,R5,LRRC37A3 max dist_to_gene/1e6", "auto")

# ---------------------------------------------------------------- tables
def w(name, text):
    with open(os.path.join(TAB, name), "w") as fh:
        fh.write("% generated by scripts/71_paper_numbers.py; do not edit\n" + text)


def iv(r, pre):
    return f"{fmt(r[pre + '_mean'])} [{fmt(r[pre + '_q025'])}, {fmt(r[pre + '_q975'])}]"


ladkey = {(r["arm"], r["rung"], r["family"], r["threshold"]): r for r in lad}
perkey = {(r["arm"], r["rung"]): r for r in per}

# Table 2: main ladder, BH, all arms
lines = []
for a in ARMS:
    lines.append(f"\\multicolumn{{6}}{{@{{}}l}}{{\\textit{{{SNAME[a]} sample, $n={MACROS[macro_name('man '+a+' R0 n')][0]}$}}}}\\\\")
    # cumulative steps first, then the published-matrix side branch R2 in italics after a gap (audit item 19)
    for g in [x for x in rungs_of(a) if x != "R2"] + [x for x in rungs_of(a) if x == "R2"]:
        r = ladkey[(a, g, "all_trans", "bh")]
        p = perkey[(a, g)]
        rb = ladkey[(a, g, "all_trans", "bonf")]
        if g == "R2":
            lines.append("\\addlinespace[2pt]")
        lab = "\\textit{R2}" if g == "R2" else g
        lines.append(f"{lab} & {fmt(r['observed'], 'int')} & {iv(r, 'perm')} & {iv(r, 'matched')} & "
                     f"{fmt(rb['observed'], 'int')} & {fmt(p['share_ge1_bonf'], 'share')}\\\\")
    lines.append("\\addlinespace")
w("tab_ladder_main.tex", "\\begin{tabular}{@{}lrllrr@{}}\n\\toprule\n"
  "Step & TE loci & Permutation mean [95\\% interval] & Matched SNPs mean [95\\% interval] & TE loci & Share \\\\\n"
  " & BH & BH & BH & Bonf. & perm.\\ $\\ge$1 Bonf.\\\\\n\\midrule\n" + "\n".join(lines[:-1]) + "\n\\bottomrule\n\\end{tabular}\n")

# Table 4: what the residual hits are (R4-R6b): main, inter, same-chr, regions out, HQ, INS-only, HWE
splkey = {(r["arm"], r["rung"], r["threshold"], r["hit_class"]): r for r in spl}
norkey = {(r["arm"], r["rung"], r["threshold"], r["hit_class"]): r for r in nor}
hqkey = {(r["arm"], r["rung"], r["threshold"], r["hit_class"]): r for r in hq}
sckey = {(r["variant"], r["arm"], r["rung"], r["threshold"], r["hit_class"]): r for r in sc}
lines = []
for a in ["EUR", "ALL", "YRI"]:
    for g in ["R4", "R5", "R6a", "R6b"]:
        m_ = ladkey[(a, g, "all_trans", "bh")]
        i_ = splkey[(a, g, "bh", "inter_chromosomal")]
        s_ = splkey[(a, g, "bh", "same_chromosome_gt1Mb")]
        n_ = norkey[(a, g, "bh", "all")]
        h_ = hqkey[(a, g, "bh", "all")]
        ins = sckey[("ins_only", a, g, "bh", "all")]
        hw = sckey[("hwe_filtered", a, g, "bh", "all")]
        def ob(x):
            return f"{fmt(x['observed'], 'int')} ({fmt(x['perm_mean'])})"
        lines.append(f"{SNAME[a]} & {g} & {ob(m_)} & {ob(i_)} & {ob(s_)} & {ob(n_)} & {ob(h_)} & {ob(ins)} & {ob(hw)}\\\\")
    lines.append("\\addlinespace")
w("tab_residual.tex", "\\begin{tabular}{@{}llrrrrrrr@{}}\n\\toprule\n"
  "Sample & Step & All pairs & Inter- & Same chr., & Three regions & High-quality & Insertions & HWE-\\\\\n"
  " & & & chromosomal & $>$1 Mb & excluded & TE subset & only & filtered\\\\\n\\midrule\n" + "\n".join(lines[:-1]) + "\n\\bottomrule\n\\end{tabular}\n")

# Table 3: accuracy of the approximation by sample and adjustment (scripts/checks/audit_counts.py -> stage4/model_summary.tsv)
lines = []
for a, role in [("EUR", "development"), ("ALL", "shares the development samples"), ("YRI", "new individuals")]:
    for grp, lab in [("plain", "plain"), ("adjusted", "adjusted")]:
        r = sel(ms, arm=a, group=grp)
        lines.append(f"{SNAME[a] if grp == 'plain' else ''} & {role if grp == 'plain' else ''} & {lab} & {r['cells']} & {r['v1_pass']} & {r['v2_pass']} & {r['zero_pass']} & "
                     f"{r['v2_within_20pct']} & {fmt(r['v2_median_abs_rel_err'], 'pct')} & {r['fixed_cells']} & {r['v2_pass_fixed']} & {r['nominal_pass_fixed']} & {r['nominal_closer_fixed']}\\\\")
    lines.append("\\addlinespace")
w("tab_model.tex", "\\begin{tabular}{@{}lllrrrrrrrrrr@{}}\n\\toprule\n"
  " & & & \\multicolumn{6}{c}{All cells} & \\multicolumn{4}{c}{Fixed-threshold cells}\\\\\n"
  "\\cmidrule(lr){4-9}\\cmidrule(l){10-13}\n"
  "Sample & Role & Steps & Cells & First & Revised & Zero & Revised & Median rel. & Cells & Revised & $mp$ & $mp$\\\\\n"
  " & & & & passes & passes & passes & within 20\\% & error (\\%) & & passes & passes & closer\\\\\n\\midrule\n"
  + "\n".join(lines[:-1]) + "\n\\bottomrule\n\\end{tabular}\n")

# EUR development ratio ranges (for text), from dev ratios file if present
if dr:
    for r in dr:
        if r.get("cells") != "all cells":
            continue
        t = r["threshold"]
        put(f"rat EUR {t} v2_ratio_min", r["v2_ratio_min"], "stage3b/comparison_v2_dev_ratios.tsv", f"EUR,{t},v2_ratio_min", "ratio2")
        put(f"rat EUR {t} v2_ratio_max", r["v2_ratio_max"], "stage3b/comparison_v2_dev_ratios.tsv", f"EUR,{t},v2_ratio_max", "ratio2")

# Supplementary: full ladder longtable
lines = []
for a in ARMS:
    for t in THR:
        for g in rungs_of(a):
            r = ladkey[(a, g, "all_trans", t)]
            lines.append(f"{a} & {THR_LABEL[t]} & {g} & {fmt(r['observed'], 'int')} & {iv(r, 'perm')} & {fmt(r['perm_max'])} & {iv(r, 'matched')}\\\\")
        lines.append("\\addlinespace")
w("tabS_ladder_full.tex", "{\\small\\setlength{\\tabcolsep}{3pt}\n\\begin{longtable}{@{}lllrlrl@{}}\n"
  "\\caption{Hits over all trans pairs for every sample, threshold and step. Permutation and matched-SNP columns give the mean and the 2.5--97.5\\% interval over replicates.}\\label{tab:S_ladder}\\\\\n"
  "\\toprule\nSample & Threshold & Step & TE loci & Permutation & Perm.\\ max & Matched SNPs\\\\\n\\midrule\n\\endfirsthead\n"
  "\\toprule\nSample & Threshold & Step & TE loci & Permutation & Perm.\\ max & Matched SNPs\\\\\n\\midrule\n\\endhead\n"
  "\\bottomrule\n\\endlastfoot\n" + "\n".join(lines[:-1]) + "\n\\end{longtable}\n}\n")

# Supplementary: permutation error rates
lines = []
for r in per:
    lines.append(f"{r['arm']} & {r['rung']} & {r['n_perm']} & {fmt(r['share_ge1_bh'], 'share')} & {fmt(r['share_ge1_bonf'], 'share')} "
                 f"[{fmt(r['share_ge1_bonf_ci_lo'], 'share')}, {fmt(r['share_ge1_bonf_ci_hi'], 'share')}] & {fmt(r['share_ge1_p1e8'], 'share')} & "
                 f"{fmt(r['emp_thr_p'], 'p')} & {fmt(10 ** float(r['bonf_log10p']), 'p')} & {fmt(r['obs_hits_emp_thr'], 'int')} & {fmt(r['obs_hits_bh'], 'int')}\\\\")
w("tabS_perm_error.tex", "\\begin{tabular}{@{}llrrlrllrr@{}}\n\\toprule\n"
  "Sample & Step & Perm. & \\multicolumn{3}{c}{Share of permutations with $\\ge$1 hit} & Empirical & Bonferroni & \\multicolumn{2}{c}{TE hits}\\\\\n"
  "\\cmidrule(lr){4-6}\\cmidrule(l){9-10}\n & & & BH & Bonf.\\ [95\\% CI] & $10^{-8}$ & threshold & threshold & emp.\\ thr. & BH\\\\\n\\midrule\n"
  + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")

# Supplementary: sensitivity (observed) K and ancestry PCs
lines = []
for a in ARMS:
    for v, g in [("ancpc2", "R3"), ("ancpc5", "R3"), ("ancpc20", "R3"), ("K5", "R4"), ("K10", "R4"), ("K20", "R4"), ("K30", "R4"), ("K40", "R4"), ("K50", "R4")]:
        rr = [r for r in scan if r["arm"] == a and r["variant"] == v and r["rung"] == g and r["kind"] == "observed"][0]
        lab = (f"{v[5:]} ancestry PCs" if v.startswith("ancpc") else f"$K={v[1:]}$ expression PCs")
        lines.append(f"{a} & {g} & {lab} & {fmt(rr['all_hits_bh'], 'int')} & {fmt(rr['all_hits_bonf'], 'int')} & {fmt(rr['all_hits_p1e6'], 'int')} & {fmt(rr['all_hits_p1e8'], 'int')}\\\\")
    lines.append("\\addlinespace")
w("tabS_sens_K.tex", "\\begin{tabular}{@{}lllrrrr@{}}\n\\toprule\nSample & Step & Variant & BH & Bonf. & $10^{-6}$ & $10^{-8}$\\\\\n\\midrule\n"
  + "\n".join(lines[:-1]) + "\n\\bottomrule\n\\end{tabular}\n")

# Supplementary: INS-only and HWE-filtered with permutation controls
lines = []
for v in ["ins_only", "hwe_filtered"]:
    for a in ARMS:
        for g in rungs_of(a):
            r = sckey[(v, a, g, "bh", "all")]
            rb = sckey[(v, a, g, "bonf", "all")]
            lines.append(f"{ {'ins_only': 'Insertions only', 'hwe_filtered': 'HWE-filtered'}[v]} & {a} & {g} & {fmt(r['n_loci_observed'], 'int')} & {fmt(r['observed'], 'int')} & "
                         f"{fmt(r['perm_mean'])} [{fmt(r['perm_q025'])}, {fmt(r['perm_q975'])}] & {fmt(rb['observed'], 'int')} & {fmt(rb['perm_mean'])}\\\\")
        lines.append("\\addlinespace")
w("tabS_sens_controls.tex", "{\\small\\setlength{\\tabcolsep}{3pt}\n\\begin{longtable}{@{}lllrrlrr@{}}\n"
  "\\caption{Insertion-only and HWE-filtered locus sets with their own permutation controls. BH and Bonferroni hits over all trans pairs.}\\label{tab:S_senscontrols}\\\\\n"
  "\\toprule\nSet & Sample & Step & Loci & BH & Perm.\\ BH mean [95\\%] & Bonf. & Perm.\\ Bonf.\\ mean\\\\\n\\midrule\n\\endfirsthead\n"
  "\\toprule\nSet & Sample & Step & Loci & BH & Perm.\\ BH mean [95\\%] & Bonf. & Perm.\\ Bonf.\\ mean\\\\\n\\midrule\n\\endhead\n\\bottomrule\n\\endlastfoot\n"
  + "\n".join(lines[:-1]) + "\n\\end{longtable}\n}\n")

# Supplementary: K fix YRI
lines = []
for g in ["R4", "R5", "R6a", "R6b"]:
    for t in THR:
        r = sel(kf, arm="YRI", rung=g, kind="observed", threshold=t)
        rp = sel(kf, arm="YRI", rung=g, kind="perm", threshold=t)
        rm = sel(kf, arm="YRI", rung=g, kind="matched", threshold=t)
        k17 = sel(kmc, K="17", step=g, threshold=t); k13 = sel(kmc, K="13", step=g, threshold=t)
        assert abs(float(k17["perm_mean"]) - float(rp["old_x_mean"])) < 1e-6 and abs(float(k13["perm_mean"]) - float(rp["new_x_mean"])) < 1e-6
        lines.append(f"{g} & {THR_LABEL[t]} & {fmt(r['old'], 'int')} & {fmt(r['new'], 'int')} & {fmt(rp['old_x_mean'])} & {fmt(rp['new_x_mean'])} & {fmt(rm['old_x_mean'])} & {fmt(rm['new_x_mean'])} & {fmt(k17['pred'])} & {fmt(k13['pred'])}\\\\")
KO, KN = MACROS[macro_name('K YRI old')][0], MACROS[macro_name('K YRI new')][0]
w("tabS_kfix.tex", "\\begin{tabular}{@{}llrrrrrrrr@{}}\n\\toprule\n"
  f"Step & Threshold & \\multicolumn{{2}}{{c}}{{TE loci}} & \\multicolumn{{2}}{{c}}{{Permutation mean}} & \\multicolumn{{2}}{{c}}{{Matched mean}} & \\multicolumn{{2}}{{c}}{{Approximation}}\\\\\n"
  "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}\\cmidrule(l){9-10}\n"
  " & " + f" & $K={KO}$ & $K={KN}$" * 4 + "\\\\\n\\midrule\n"
  + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")

# Supplementary: the European pairs of the rank-transform step
def yn(x): return "yes" if x in ("True", "1") else "no"
lines = []
for r in sorted(eur5, key=lambda r: float(r["log10p"])):
    d = "--" if r["same_chr"] != "True" else f"{float(r['dist_to_gene']) / 1e6:.1f}"
    gt = {"protein_coding": "protein coding", "pseudogene": "pseudogene"}.get(r["gene_type"], r["gene_type"].replace("_", " "))
    lines.append(f"\\texttt{{{r['locus_id'].replace('_', '\\_')}}} & {r['family'].replace('ALU', 'Alu')} & {r['locus_chr']}:{int(r['locus_pos']):,} & "
                 f"\\textit{{{r['gene_symbol']}}} & {r['gene_chr']} & {gt} & {d} & {fmt(10 ** float(r['log10p']), 'p')} & "
                 f"{float(r['gene_mappability']):.2f} & {yn(r['removed_by_mappability'])} & {yn(r['removed_by_crossmap'])} & {yn(r['hwe_fail'])} & {'yes' if int(r['n_arms_same_pair_at_rung']) > 1 else 'no'}\\\\")
w("tabS_pairs.tex", "\\begin{tabular}{@{}lllllllllllll@{}}\n\\toprule\n"
  "TE locus & Family & Position & Gene & Gene & Gene type & Distance & $p$ & Mappa- & Removed by & Removed by & HWE & Pooled\\\\\n"
  " & & (hg19) & & chr. & & (Mb) & & bility & mappability & cross-mappability & fail & hit\\\\\n\\midrule\n"
  + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")

# Supplementary: matching quality and locus quality
MQ_SRC = "stage2c/matched_match_quality.tsv" if TIE else "stage2/matched_match_quality.tsv"
mq = read_tsv(MQ_SRC)
lines = []
for a in ARMS:
    rows = [r for r in mq if r["arm"] == a]
    dmax = max(float(r["dmaf_max"]) for r in rows)
    unm = sum(int(r["unmatched"]) for r in rows)
    dmed = sorted(float(r["dist_median"]) for r in rows)[len(rows) // 2]
    dmx = max(float(r["dist_max"]) for r in rows)
    share = float(rows[0]["mean_share_same_snp_as_set0_over_sets"])
    lines.append(f"{a} & {len(rows)} & {unm} & {fmt(dmax, 'ratio3') if dmax >= 0.001 else fmt(dmax)} & {dmed:.2g} & {dmx:.2g} & {share:.3f}\\\\")
w("tabS_match.tex", "\\begin{tabular}{@{}lrrrrrr@{}}\n\\toprule\nSample & Sets & Unmatched & Max $|\\Delta\\mathrm{MAF}|$ & Median distance & Max distance & Share same SNP as set 0\\\\\n\\midrule\n"
  + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")
for a in ARMS:
    rows = [r for r in mq if r["arm"] == a]
    put(f"match {a} dmafmax", max(float(r["dmaf_max"]) for r in rows), MQ_SRC, f"{a},max dmaf_max", "ratio3")

lines = []
for r in lqs:
    grp = {"TE": "TE loci", "matched_sets0-9_pooled": "Matched SNPs, sets 0--9", "matched_per_set_min": "Matched, per-set min", "matched_per_set_max": "Matched, per-set max"}[r["group"]]
    lines.append(f"{r['arm']} & {grp} & {fmt(r['n'], 'int')} & {float(r['median_obs_exp_het']):.2f} & {fmt(r['share_obs_exp_het_gt_1p2'], 'pct')} & "
                 f"{float(r['median_var_over_2pq']):.2f} & {fmt(r['share_hwe_fail_1e3'], 'pct1')} & {float(r['median_best_r2_50kb']):.2f} & {fmt(r['share_best_r2_ge_0p8'], 'pct')}\\\\")
w("tabS_quality.tex", "\\begin{tabular}{@{}llrrrrrrr@{}}\n\\toprule\nSample & Group & $n$ & Obs./exp. & \\% $>$1.2 & Var./$2pq$ & \\% HWE & Best $r^2$ & \\% best\\\\\n"
  " & & & het.\\ (median) & & (median) & $p<10^{-3}$ & 50 kb (median) & $r^2\\ge0.8$\\\\\n\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")

# Supplementary: model comparison per cell (longtable)
TL = {"BH0.05": "BH", "bonferroni": "Bonf.", "1e-06": "$10^{-6}$", "1e-08": "$10^{-8}$"}
lines = []
for r in comp2:
    lines.append(f"{r['arm']} & {r['rung']} & {TL[r['threshold']]} & {fmt(r['perm_mean'])} [{fmt(r['perm_q025'])}, {fmt(r['perm_q975'])}] & "
                 f"{fmt(r['v1_mean'])} & {'yes' if r['v1_pass'] == 'True' else 'no'} & {fmt(r['v2_mean'])} & {'yes' if r['v2_pass'] == 'True' else 'no'} & "
                 f"{fmt(r['perm_sd'])} & {fmt(r['v1_sd'])} & {fmt(r['v2_sd'])}\\\\")
w("tabS_model_cells.tex", "{\\scriptsize\\setlength{\\tabcolsep}{2pt}\n\\begin{longtable}{@{}llllllllllr@{}}\n"
  "\\caption{Predicted against permutation counts in every cell (sample, step, threshold). Permutation: mean [2.5\\%, 97.5\\%]. A cell passes when the predicted mean lies in the interval. The cells share data and are correlated.}\\label{tab:S_cells}\\\\\n"
  "\\toprule\nSample & Step & Thr. & Permutation & First & Pass & Revised & Pass & Perm.\\ sd & First sd & Revised sd\\\\\n\\midrule\n\\endfirsthead\n"
  "\\toprule\nSample & Step & Thr. & Permutation & First & Pass & Revised & Pass & Perm.\\ sd & First sd & Revised sd\\\\\n\\midrule\n\\endhead\n\\bottomrule\n\\endlastfoot\n"
  + "\n".join(lines) + "\n\\end{longtable}\n}\n")

# Supplementary: decomposition
lines = []
TLD = {"bonferroni": "Bonf.", "1e-06": "$10^{-6}$", "1e-08": "$10^{-8}$"}
for r in dec:
    if r["threshold"] not in TLD:
        continue
    lines.append(f"{r['arm']} & {r['rung']} & {TLD[r['threshold']]} & {fmt(r['nominal_Np'])} & {fmt(r['central_minus_Np'])} & {fmt(r['shift_excess'])} & {fmt(r['heavy_excess'])} & {fmt(r['pred_mean'])}\\\\")
w("tabS_decomp.tex", "{\\small\\setlength{\\tabcolsep}{4pt}\n\\begin{longtable}{@{}lllrrrrr@{}}\n"
  "\\caption{Decomposition of the predicted mean count of false hits (revised version) into the nominal count $mp$, the within-population variance term, the shared-structure shift and the tail-approximation residual (Methods, equation~1), in this column order. The split is internal to the model and descriptive.}\\label{tab:S_decomp}\\\\\n"
  "\\toprule\nSample & Step & Thr. & $mp$ & Variance term & Shift & Residual & Total\\\\\n\\midrule\n\\endfirsthead\n"
  "\\toprule\nSample & Step & Thr. & $mp$ & Variance term & Shift & Residual & Total\\\\\n\\midrule\n\\endhead\n\\bottomrule\n\\endlastfoot\n"
  + "\n".join(lines) + "\n\\end{longtable}\n}\n")

# Supplementary: manifest
lines = []
for r in man:
    lines.append(f"{r['arm']} & {r['rung']} & {r['n']} & {r['q']} & {r['df']} & {fmt(r['loci'], 'int')} & {fmt(r['genes'], 'int')} & {fmt(r['trans_tests'], 'int')} & {fmt(r['trans_tests_interchr'], 'int')}\\\\")
w("tabS_manifest.tex", "\\begin{tabular}{@{}llrrrrrrr@{}}\n\\toprule\nSample & Step & $n$ & $c$ & df & Loci & Genes & Trans tests & Inter-chromosomal\\\\\n\\midrule\n"
  + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")

# ---------------------------------------------------------------- write numbers
with open(os.path.join(OUT, "numbers.tex"), "w") as fh:
    fh.write("% generated by scripts/71_paper_numbers.py from results/; do not edit\n")
    for k in sorted(MACROS):
        fh.write(f"\\newcommand{{\\{k}}}{{{MACROS[k][0]}}}\n")
with open(os.path.join(OUT, "numbers_table.tsv"), "w") as fh:
    fh.write("macro\tvalue\tsource\tselector\n")
    for k in sorted(MACROS):
        fh.write(f"\\{k}\t{MACROS[k][0]}\tresults/{MACROS[k][2]}\t{MACROS[k][3]}\n")
print(f"{len(MACROS)} macros; tables in {TAB}")
