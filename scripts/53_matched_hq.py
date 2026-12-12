#!/usr/bin/env python3
"""Stage 2b task T3 (ii): matched SNP sets for the high-quality TE subset, 100 sets per arm, seeds 777+i.
Same algorithm as scripts/22_matched_sets.py, with two changes: (1) only high-quality TE loci (hq = 1 in locus_quality.tsv) are matched;
(2) eligible SNPs must be tagged and HWE-clean: HWE p >= 1e-3 in every arm population AND best r2 >= 0.8 with another pool SNP within 50 kb
(data/work/stage2b_out/pool_quality_<arm>.npz). Each set draws a seeded random 10% of the ELIGIBLE pool (the pool is the eligible pool).
Output: results/stage2b/matched_hq_<arm>.npz (pool_idx rows = HQ loci in arm locus order, hq_locus_idx = their index in the arm locus table), matched_hq_quality.tsv
TEQ_TIEFIX=1: uniform seeded choice among tied candidates (see scripts/22_matched_sets.py); output to results/stage2c/."""
import os, sys, time
ROOT = os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT + '/src')
import numpy as np, pandas as pd
from stage2 import prep
R2B = f'{ROOT}/results/stage2b'; WK = f'{prep.W}/stage2b_out'
NSET = 100; FRAC = 0.10
TIEFIX = os.environ.get('TEQ_TIEFIX') == '1'
OUTD = f'{ROOT}/results/stage2c' if TIEFIX else R2B
os.makedirs(OUTD, exist_ok=True)
t0 = time.time()
base = prep.Base()
pf = pd.read_csv(f'{prep.W}/pool_freq.tsv.gz', sep='\t', dtype={'chr': str})
pid = pd.read_csv(f'{prep.W}/pool_ids.tsv')['id'].values
Qt = pd.read_csv(f'{R2B}/locus_quality.tsv', sep='\t', dtype={'chr': str})
rows = []
for an in prep.ARMS:
    arm = prep.Arm(base, an); pops = prep.ARM_POPS[an]
    q = np.load(f'{WK}/pool_quality_{an}.npz')
    elig = (q['hwe_min_p'] >= 1e-3) & (q['tag_r2'] >= 0.8)
    t = Qt[(Qt.arm == an) & (Qt.group == 'TE')]
    hq = np.where(t.hq.values == 1)[0]
    F = pf[[f'alt_freq_{p}' for p in pops]].to_numpy(np.float32)
    fa = pf[f'alt_freq_{an}'].to_numpy(np.float32); maf_pool = np.minimum(fa, 1 - fa)
    LF = arm.loci[[f'calc_af_{p}' for p in pops]].to_numpy(np.float32)[hq]
    lmaf = arm.loci.arm_maf.to_numpy()[hq]
    Lc = len(hq); eidx = np.where(elig)[0]
    print(an, 'HQ loci', Lc, 'eligible pool SNPs', len(eidx), 'of', len(elig), flush=True)
    out_idx = np.full((NSET, Lc), -1, np.int32); out_dist = np.full((NSET, Lc), np.nan, np.float32)
    for i in range(NSET):
        rng = np.random.default_rng(777 + i)
        sub = eidx[rng.random(len(eidx)) < FRAC]
        o = np.argsort(maf_pool[sub], kind='stable'); sub = sub[o]
        ms = maf_pool[sub]; Fs = F[sub]; used = np.zeros(len(sub), bool)
        tie_rng = np.random.default_rng([20261211, i])
        for l in rng.permutation(Lc):
            lo = np.searchsorted(ms, lmaf[l] - 0.01 - 1e-9, 'left'); hi = np.searchsorted(ms, lmaf[l] + 0.01 + 1e-9, 'right')
            if hi <= lo: continue
            f = Fs[lo:hi]
            d = np.minimum(np.abs(f - LF[l]).sum(1), np.abs((1 - f) - LF[l]).sum(1))
            d = np.where(used[lo:hi], np.inf, d)
            j = int(np.argmin(d))
            if not np.isfinite(d[j]): continue
            if TIEFIX:
                ties = np.flatnonzero(d <= d[j] + 1e-6); j = int(tie_rng.choice(ties))
            used[lo + j] = True; out_idx[i, l] = sub[lo + j]; out_dist[i, l] = d[j]
        ok = out_idx[i] >= 0
        rows.append(dict(arm=an, set=i, hq_loci=Lc, matched=int(ok.sum()), unmatched=int((~ok).sum()), dist_mean=float(np.nanmean(out_dist[i])), dist_max=float(np.nanmax(out_dist[i]))))
    np.savez_compressed(f'{OUTD}/matched_hq_{an}.npz', pool_idx=out_idx, snp_id=np.where(out_idx >= 0, pid[np.maximum(out_idx, 0)], '').astype('U40'), distance=out_dist.astype(np.float16),
                        hq_locus_idx=hq, locus_id=arm.loci.id.to_numpy()[hq].astype('U40'), seeds=777 + np.arange(NSET), pool_fraction=FRAC, n_eligible_pool=len(eidx))
    print(an, 'done', round(time.time() - t0), flush=True)
pd.DataFrame(rows).to_csv(f'{OUTD}/matched_hq_quality.tsv', sep='\t', index=False)
