#!/usr/bin/env python3
"""Stage 2 step 22: frequency-matched SNP sets (100 per arm), seeds 777+i.
Per locus: SNP from the pool (autosomal), arm MAF within 0.01 of the locus, smallest sum over the arm's populations of
|ALT-frequency difference| (SNP allele orientation may be flipped, i.e. ALT or minor allele frequency), without replacement
within a set. Loci are processed in a random order per set; each set draws from a seeded random 10% subsample of the pool
(see STAGE2_NOTE.md, Deviations). Output: results/stage2/matched_<arm>.npz and matched_match_quality.tsv
TEQ_TIEFIX=1 (audit 2026-12-11): among candidates whose distance is within 1e-6 of the minimum, pick one uniformly with a
seeded generator (np.random.default_rng([20261211, set])), instead of the first in genomic order; output goes to results/stage2c/.
The original rule kept the first candidate, which in the one-population Yoruba sample put about 90% of SNPs on chromosome 1."""
import os, sys, time
sys.path.insert(0, os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__)))) + '/src')
import numpy as np, pandas as pd
from stage2 import prep
NSET = 100; FRAC = 0.10
TIEFIX = os.environ.get('TEQ_TIEFIX') == '1'
OUTD = prep.R2D.replace('/stage2', '/stage2c') if TIEFIX else prep.R2D
os.makedirs(OUTD, exist_ok=True)
t0 = time.time()
base = prep.Base()
pf = pd.read_csv(f'{prep.W}/pool_freq.tsv.gz', sep='\t', dtype={'chr': str})
pid = pd.read_csv(f'{prep.W}/pool_ids.tsv')['id'].values
assert (pf.id.values == pid).all()
armcol = {'EUR': 'alt_freq_EUR', 'ALL': 'alt_freq_ALL', 'YRI': 'alt_freq_YRI'}
rows = []
for an in prep.ARMS:
    arm = prep.Arm(base, an)
    pops = prep.ARM_POPS[an]
    F = pf[[f'alt_freq_{p}' for p in pops]].to_numpy(np.float32)
    fa = pf[armcol[an]].to_numpy(np.float32); maf_pool = np.minimum(fa, 1 - fa)
    LF = arm.loci[[f'calc_af_{p}' for p in pops]].to_numpy(np.float32)
    lmaf = arm.loci.arm_maf.to_numpy()
    Lc = arm.L
    out_idx = np.full((NSET, Lc), -1, np.int32); out_dist = np.full((NSET, Lc), np.nan, np.float32); out_flip = np.zeros((NSET, Lc), bool); out_dmaf = np.full((NSET, Lc), np.nan, np.float32)
    for i in range(NSET):
        rng = np.random.default_rng(777 + i)
        sub = np.where(rng.random(len(pf)) < FRAC)[0]
        o = np.argsort(maf_pool[sub], kind='stable'); sub = sub[o]
        ms = maf_pool[sub]; Fs = F[sub]
        used = np.zeros(len(sub), bool)
        tie_rng = np.random.default_rng([20261211, i])
        for l in rng.permutation(Lc):
            lo = np.searchsorted(ms, lmaf[l] - 0.01 - 1e-9, 'left'); hi = np.searchsorted(ms, lmaf[l] + 0.01 + 1e-9, 'right')
            if hi <= lo: continue
            f = Fs[lo:hi]
            d1 = np.abs(f - LF[l]).sum(1); d2 = np.abs((1 - f) - LF[l]).sum(1)
            d = np.minimum(d1, d2)
            d = np.where(used[lo:hi], np.inf, d)
            j = int(np.argmin(d))
            if not np.isfinite(d[j]): continue
            if TIEFIX:
                ties = np.flatnonzero(d <= d[j] + 1e-6); j = int(tie_rng.choice(ties))
            used[lo + j] = True
            out_idx[i, l] = sub[lo + j]; out_dist[i, l] = d[j]; out_flip[i, l] = d2[j] < d1[j]; out_dmaf[i, l] = abs(ms[lo + j] - lmaf[l])
        ok = out_idx[i] >= 0
        rows.append(dict(arm=an, set=i, seed=777 + i, loci=Lc, matched=int(ok.sum()), unmatched=int((~ok).sum()), flipped=int(out_flip[i][ok].sum()),
                         dist_mean=float(out_dist[i][ok].mean()), dist_median=float(np.median(out_dist[i][ok])), dist_p90=float(np.quantile(out_dist[i][ok], .9)),
                         dist_p99=float(np.quantile(out_dist[i][ok], .99)), dist_max=float(out_dist[i][ok].max()), dmaf_mean=float(out_dmaf[i][ok].mean()), dmaf_max=float(out_dmaf[i][ok].max())))
    # overlap between sets: share of loci whose SNP is identical in two sets (set i vs set 0, mean over i>0)
    same = np.mean([(out_idx[i] == out_idx[0]).mean() for i in range(1, NSET)])
    ids = pid[np.maximum(out_idx, 0)].astype('U40'); ids[out_idx < 0] = ''
    np.savez_compressed(f'{OUTD}/matched_{an}.npz', pool_idx=out_idx, snp_id=ids, distance=out_dist.astype(np.float16), flipped=out_flip,
                        locus_id=arm.loci.id.to_numpy().astype('U40'), seeds=777 + np.arange(NSET), pool_fraction=FRAC)
    print(an, 'done; mean share of loci with the same SNP as set 0:', round(same, 4), 'distinct SNPs overall', len(np.unique(out_idx[out_idx >= 0])), round(time.time() - t0), flush=True)
    rows[-1]['mean_share_same_snp_as_set0_over_sets'] = float(same)
    for r in rows:
        if r['arm'] == an: r.setdefault('mean_share_same_snp_as_set0_over_sets', float(same))
pd.DataFrame(rows).to_csv(f'{OUTD}/matched_match_quality.tsv', sep='\t', index=False)
