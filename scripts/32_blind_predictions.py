"""Stage 3 blind predictions on the real stage 2 inputs.

Reads only data/work/stage2_inputs/<arm>/<rung>/ (G, Y, C, loci, genes, meta, R6b pair mask),
results/stage1/samples.tsv (population labels) and results/stage1/pcs_<ARM>.eigenvec.
Never reads results/stage2/ scan outputs.

Writes, per arm and rung, to OUTDIR/parts/:
  <arm>_<rung>.tsv        prediction rows (all null types, locus sets, pair sets, thresholds)
  <arm>_<rung>_locus.npz  per-locus expected counts and P(H_j = 0) at the fixed thresholds
  <arm>_<rung>_info.json  diagnostics (factor spectrum, axis loadings, kurtosis, test counts)
and finally OUTDIR/predictions.tsv (all parts concatenated).

Usage: python3 -I scripts/32_blind_predictions.py REPO_ROOT OUTDIR [ARM/RUNG ...]
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd

ROOT = os.path.abspath(sys.argv[1])
sys.path.insert(0, os.path.join(ROOT, "src"))
import nullmodel as nm  # noqa: E402

OUT = os.path.abspath(sys.argv[2])
INP = os.path.join(ROOT, "data", "work", "stage2_inputs")
RUNGS = ["R0", "R1", "R2", "R3", "R4", "R5", "R6a", "R6b"]
ARMS = ["EUR", "ALL", "YRI"]
FIXED = ("bonferroni", "1e-06", "1e-08")


def load(arm, rung):
    d = os.path.join(INP, arm, rung)
    meta = json.load(open(os.path.join(d, "meta.json")))
    G = np.load(os.path.join(d, "G.npy")).astype(np.float64)
    Y = np.load(os.path.join(d, "Y.npy")).astype(np.float64)
    C = np.load(os.path.join(d, "C.npy")).astype(np.float64)
    loci = pd.read_csv(os.path.join(d, "loci.tsv"), sep="\t", dtype={"chr": str})
    genes = pd.read_csv(os.path.join(d, "genes.tsv"), sep="\t", dtype={"chr": str})
    extra = None
    gkeep = np.ones(len(genes), dtype=bool)
    if rung in ("R6a", "R6b"):
        gkeep = genes["keep_R6a"].values == 1
    if rung == "R6b":
        z = np.load(os.path.join(d, "excluded_pairs_R6b.npz"), allow_pickle=False)
        pm = np.unpackbits(z["packed_mask"], axis=1)[:, : int(z["shape"][1])].astype(bool)
        pm = pm[:, gkeep]
        extra = [np.nonzero(pm[j])[0] for j in range(pm.shape[0])]
    Y = Y[gkeep]
    genes = genes[gkeep].reset_index(drop=True)
    samples = meta["sample_order"]
    st = pd.read_csv(os.path.join(ROOT, "results", "stage1", "samples.tsv"), sep="\t").set_index("sample")
    pop = st.loc[samples, "pop"].astype(str).values
    pcs = pd.read_csv(os.path.join(ROOT, "results", "stage1", f"pcs_{arm}.eigenvec"), sep="\t")
    pcs = pcs.set_index(pcs.columns[0]).loc[samples].values.astype(np.float64)
    return meta, G, Y, C, loci, genes, extra, pop, pcs


def run_one(arm, rung, n_mc=2000, Q=1024):
    t0 = time.time()
    meta, G, Y, C, loci, genes, extra, pop, pcs = load(arm, rung)
    df = int(meta["df"])
    ex_fn = (lambda j: extra[j]) if extra is not None else None
    mask = nm.TransMask(loci["chr"].values, loci["pos"].values, genes["chr"].values,
                        genes["start"].values, genes["end"].values, window=1_000_000,
                        extra_drop=ex_fn)
    ins = np.nonzero(loci["kind"].values == "INS")[0]
    locus_sets = {"all": np.arange(len(loci)), "INS": ins}
    model = nm.NullModel(G, Y, df, mask, C=C, pop=pop, pcs=pcs, Q=Q, seed=20261210)
    info_all = dict(arm=arm, rung=rung, n=int(meta["n"]), df=df, m=model.m, ngene=model.ng,
                    meta_n_trans=meta["n_trans_tests"], meta_n_interchr=meta["n_trans_tests_interchr"],
                    ld_clusters=int(model.ld.max() + 1))
    rows = []
    per_locus = {}
    for nt in ("free", "perm", "structured"):
        res, info = model.predict(nt, locus_sets=locus_sets, n_mc=n_mc)
        info = {k: (v if not isinstance(v, np.ndarray) else None) for k, v in info.items()}
        info_all[nt] = {k: v for k, v in info.items() if v is not None}
        for (ls, ps), r in res.items():
            for row in nm.summarise(r, keys=FIXED):
                row.update(arm=arm, rung=rung, null_type=nt, locus_set=ls, pair_set=ps,
                           n_tests=r["N"], A_axes=info["A"], K_factors=info["K"])
                rows.append(row)
            if ls == "all":
                for k in FIXED:
                    per_locus[f"{nt}_{ps}_{k}_expected"] = r["lam_locus"][:, int(np.argmin(np.abs(
                        np.log(r["grid"]) - np.log(r[k]["threshold"]))))]
                    per_locus[f"{nt}_{ps}_{k}_p_zero"] = r[k]["p_locus_zero"]
            if (ls, ps) == ("all", "trans"):
                info_all[nt]["n_tests_model"] = r["N"]
                info_all[nt]["mehler_cross_var"] = {f"{k:.3g}": float(v) for k, v in r["mehler_cross_var"].items()}
    info_all["seconds"] = time.time() - t0
    df_rows = pd.DataFrame(rows)
    first = ["arm", "rung", "null_type", "locus_set", "pair_set", "threshold", "p_cut", "n_tests",
             "pred_mean", "pred_mean_mc", "pred_sd", "q025", "q50", "q975", "p_zero",
             "lambda_gc_pred", "lambda_gc_q025", "lambda_gc_q975", "max_locus_q50", "max_locus_q975",
             "loci_hit_mean", "bh_meanfield", "A_axes", "K_factors"]
    df_rows = df_rows[[c for c in first if c in df_rows.columns]]
    os.makedirs(os.path.join(OUT, "parts"), exist_ok=True)
    df_rows.to_csv(os.path.join(OUT, "parts", f"{arm}_{rung}.tsv"), sep="\t", index=False)
    np.savez_compressed(os.path.join(OUT, "parts", f"{arm}_{rung}_locus.npz"),
                        locus_id=loci["id"].values.astype(str), **per_locus)
    with open(os.path.join(OUT, "parts", f"{arm}_{rung}_info.json"), "w") as fh:
        json.dump(info_all, fh, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print(arm, rung, "done", round(time.time() - t0), "s", flush=True)


def combine():
    parts = []
    for arm in ARMS:
        for rung in RUNGS:
            f = os.path.join(OUT, "parts", f"{arm}_{rung}.tsv")
            if os.path.exists(f):
                parts.append(pd.read_csv(f, sep="\t"))
    if parts:
        pd.concat(parts).to_csv(os.path.join(OUT, "predictions.tsv"), sep="\t", index=False,
                                float_format="%.6g")


if __name__ == "__main__":
    todo = sys.argv[3:]
    if todo == ["combine"]:
        combine()
        sys.exit(0)
    if not todo:
        todo = [f"{a}/{r}" for a in ARMS for r in RUNGS if os.path.isdir(os.path.join(INP, a, r))]
    for ar in todo:
        arm, rung = ar.split("/")
        if os.path.exists(os.path.join(OUT, "parts", f"{arm}_{rung}.tsv")):
            print(ar, "exists, skip", flush=True)
            continue
        run_one(arm, rung)
    combine()
