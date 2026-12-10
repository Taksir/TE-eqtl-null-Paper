"""Stage 3b DEVELOPMENT check on the EUR arm only (development arm). Not part of the predictor.

Within-population permutations of the raw dosages of a set of EUR loci (as stage 2: permute raw
dosage within population, residualise on C), per-pair hit counts, and the v2 per-pair saddlepoint
tail for the pairs with the most permutation hits and for a random sample of pairs.
Usage: python3 -I scripts/64_dev_pairs_eur.py REPO_ROOT RUNG NPERM SELECTION(sparse|random) NLOCI
"""
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.abspath(sys.argv[1])
sys.path.insert(0, os.path.join(ROOT, "src"))
import nullmodel as nm  # noqa: E402
import nullmodel_v2 as v2  # noqa: E402

rung, B, selmode, nl = sys.argv[2], int(sys.argv[3]), sys.argv[4], int(sys.argv[5])
arm = "EUR"
d = v2.load_arm_rung(ROOT, arm, rung)
ex = d["extra"]
mask = nm.TransMask(d["loci"]["chr"].values, d["loci"]["pos"].values, d["genes"]["chr"].values,
                    d["genes"]["start"].values, d["genes"]["end"].values, window=1_000_000,
                    extra_drop=(lambda j: ex[j]) if ex is not None else None)
G, Yu, strata, C = d["Graw"], d["Yu"], d["strata"], d["C"]
m, n = G.shape
ng = Yu.shape[0]
N = mask.n_tests(ng)
rng = np.random.default_rng(99)
mac = np.minimum(G.sum(1), 2 * n - G.sum(1))
if selmode == "sparse":
    sel = np.argsort(mac)[:nl]
else:
    sel = np.sort(rng.choice(m, nl, replace=False))
trans = np.ones((nl, ng), dtype=bool)
for k, j in enumerate(sel):
    trans[k, mask.cis(j)] = False
thr = {"1e-6": 1e-6, "1e-8": 1e-8, "bonf": 0.05 / N}
rc = {k: float(nm.r_threshold(v, d["df"])) for k, v in thr.items()}
Q, _ = np.linalg.qr(C)
Gs = G[sel]
cnt = {k: np.zeros((nl, ng), dtype=np.int32) for k in thr}
Y32 = Yu.T.astype(np.float32)
t0 = time.time()
for b in range(B):
    perm = np.arange(n)
    for sl in strata:
        perm[sl] = sl.start + rng.permutation(sl.stop - sl.start)
    Gp = Gs[:, perm]
    R = Gp - (Gp @ Q) @ Q.T
    R /= np.linalg.norm(R, axis=1, keepdims=True)
    r = R.astype(np.float32) @ Y32
    ar = np.abs(r)
    for k, c in rc.items():
        cnt[k] += (ar > c) & trans
print("perm seconds", round(time.time() - t0), flush=True)
# v2 per-pair tails for top pairs and random pairs
res = v2.mean_v2(d, mask, M=4, verbose=False) if False else None
out = dict(rung=rung, B=B, selmode=selmode, nloci=nl, emp={k: float(v.sum() / B) for k, v in cnt.items()})
np.savez_compressed(os.path.join(ROOT, "results", "stage3b", "dev", f"perm_pairs_EUR_{rung}_{selmode}.npz"),
                    sel=sel, B=B, **{f"cnt_{k}": v for k, v in cnt.items()}, trans=trans)
print(json.dumps(out))
