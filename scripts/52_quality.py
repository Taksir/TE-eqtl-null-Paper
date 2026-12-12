#!/usr/bin/env python3
"""Stage 2b task T3 (i): genotype-quality facts for TE loci and for matched SNPs of sets 0-9, per arm; pool-wide tagging and HWE arrays.
Usage: 52_quality.py
Writes results/stage2b/locus_quality.tsv, locus_quality_summary.tsv, data/work/stage2b_out/pool_quality_<arm>.npz.
Definitions (arm samples, hard-called dosage 0/1/2):
  obs_exp_het = sum over arm populations n_p*Hobs_p / sum n_p*2 p_p (1-p_p)  (p_p = ALT frequency in population p)
  var_over_2pq = sum n_p*var_p / sum n_p*2 p_p (1-p_p), var_p = within-population variance of dosage (ddof 0)
  hwe_min_p = smallest exact HWE p (Wigginton) over the arm populations; TE loci: values of results/stage1/mei_loci.tsv; pool SNPs: same function
  best_r2_50kb = maximum squared Pearson correlation of dosage (arm samples) with a pool SNP within 50 kb on the same chromosome, excluding the SNP itself;
                 the pool is a 15% thin sample of the 1000 Genomes SNPs, so this is a lower bound of the value with the full panel.
  hq (TE and matched, same rule) = hwe_min_p >= 1e-3 and best_r2_50kb >= 0.8.
TEQ_TIEFIX=1: matched SNPs of sets 0-9 come from the tie-fixed sets in results/stage2c/, and both tables go to results/stage2c/."""
import os, sys, time
ROOT = os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT + '/src')
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np, pandas as pd
from stage2 import prep
R2B = f'{ROOT}/results/stage2b'; WK = f'{prep.W}/stage2b_out'; os.makedirs(R2B, exist_ok=True); os.makedirs(WK, exist_ok=True)
TIEFIX = os.environ.get('TEQ_TIEFIX') == '1'
OUTD = f'{ROOT}/results/stage2c' if TIEFIX else R2B; os.makedirs(OUTD, exist_ok=True)
MD = OUTD if TIEFIX else prep.R2D
WIN = 50_000; NSETS = 10
t0 = time.time()
def hwe(n_aa, n_ab, n_bb):
    n = n_aa + n_ab + n_bb
    if n == 0: return np.nan
    nA = 2 * n_aa + n_ab; nB = 2 * n_bb + n_ab; rare = min(nA, nB)
    mid = int(rare * (2 * n - rare) / (2 * n))
    if (mid % 2) != (rare % 2): mid += 1
    probs = np.zeros(rare + 1); probs[mid] = 1.0
    hom_r = (rare - mid) // 2; hom_c = n - mid - hom_r
    for h in range(mid, 1, -2):
        probs[h - 2] = probs[h] * h * (h - 1) / (4.0 * (hom_r + 1) * (hom_c + 1)); hom_r += 1; hom_c += 1
    hom_r = (rare - mid) // 2; hom_c = n - mid - hom_r
    for h in range(mid, rare - 1, 2):
        probs[h + 2] = probs[h] * 4.0 * hom_r * hom_c / ((h + 2.0) * (h + 1.0)); hom_r -= 1; hom_c -= 1
    probs /= probs.sum()
    return float(min(1.0, probs[probs <= probs[n_ab] * (1 + 1e-12)].sum()))

base = prep.Base()
S = base.S; POPS = ['CEU', 'FIN', 'GBR', 'TSI', 'YRI']
pool = np.load(f'{prep.W}/pool_dosage.npy', mmap_mode='r')
pf = pd.read_csv(f'{prep.W}/pool_freq.tsv.gz', sep='\t', dtype={'chr': str})
N = len(pf); key = pf.chr.astype(np.int64).values * 10**9 + pf.pos.values.astype(np.int64)
assert (np.diff(key) > 0).all()
pidx_pop = {p: np.where(S['pop'].values == p)[0] for p in POPS}
# ---- pool HWE per population from genotype counts (unique count triples)
cnt = np.zeros((N, 5, 3), np.int16)
for a in range(0, N, 200_000):
    X = np.asarray(pool[a:a + 200_000])
    assert X.min() >= 0
    for j, p in enumerate(POPS):
        Xp = X[:, pidx_pop[p]]
        cnt[a:a + 200_000, j, 1] = (Xp == 1).sum(1); cnt[a:a + 200_000, j, 2] = (Xp == 2).sum(1); cnt[a:a + 200_000, j, 0] = (Xp == 0).sum(1)
hwe_pool = np.ones((N, 5), np.float32)
for j in range(5):
    tr = cnt[:, j, :]
    u, inv = np.unique(tr, axis=0, return_inverse=True)
    pv = np.array([hwe(*[int(x) for x in t]) for t in u], np.float32)
    hwe_pool[:, j] = pv[inv.ravel()]
print('pool HWE done', len(u), round(time.time() - t0), flush=True)

def het_stats(D, pop, pops):
    num_h = 0.0; num_v = 0.0; den = 0.0
    for p in pops:
        m = pop == p; x = D[:, m].astype(np.float64); n = m.sum()
        pa = x.mean(1) / 2
        num_h = num_h + n * (x == 1).mean(1); num_v = num_v + n * x.var(1); den = den + n * 2 * pa * (1 - pa)
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.where(den > 0, num_h / den, np.nan), np.where(den > 0, num_v / den, np.nan)

def zscore(X):
    X = X.astype(np.float32); mu = X.mean(1, keepdims=True); sd = X.std(1, keepdims=True)
    return np.where(sd > 0, (X - mu) / np.maximum(sd, 1e-12), 0).astype(np.float32)

def pool_best_r2(sidx, B=2000):
    n = len(sidx); out = np.zeros(N, np.float32); nn = np.zeros(N, np.int32)
    for a in range(0, N, B):
        b = min(N, a + B)
        lo = np.searchsorted(key, key[a] - WIN, 'left'); hi = np.searchsorted(key, key[b - 1] + WIN, 'right')
        Z = zscore(np.asarray(pool[lo:hi])[:, sidx])
        R = (Z[a - lo:b - lo] @ Z.T) / n
        np.multiply(R, R, out=R)
        d = np.abs(key[lo:hi][None, :] - key[a:b][:, None])
        ok = (d <= WIN)
        ok[np.arange(b - a), np.arange(a, b) - lo] = False   # itself
        R[~ok] = -1
        out[a:b] = R.max(1); nn[a:b] = ok.sum(1)
    out[out < 0] = np.nan
    return out, nn

def te_best_r2(Gte, tchr, tpos, sidx):
    n = len(sidx); out = np.full(len(tpos), np.nan, np.float32); nn = np.zeros(len(tpos), np.int32)
    tk = np.array([int(c) for c in tchr], np.int64) * 10**9 + np.asarray(tpos, np.int64)
    Zt = zscore(Gte)
    for i in range(len(tk)):
        lo = np.searchsorted(key, tk[i] - WIN, 'left'); hi = np.searchsorted(key, tk[i] + WIN, 'right')
        if hi <= lo: continue
        Z = zscore(np.asarray(pool[lo:hi])[:, sidx])
        r = (Z @ Zt[i]) / n
        out[i] = (r * r).max(); nn[i] = hi - lo
    return out, nn

rows = []
for an in prep.ARMS:
    arm = prep.Arm(base, an); pops = prep.ARM_POPS[an]; pj = [POPS.index(p) for p in pops]
    pool_hwe_min = hwe_pool[:, pj].min(1)
    tag, nnb = pool_best_r2(arm.sidx)
    np.savez_compressed(f'{WK}/pool_quality_{an}.npz', tag_r2=tag, n_nb=nnb, hwe_min_p=pool_hwe_min)
    print(an, 'pool tagging done', round(time.time() - t0), flush=True)
    L = arm.loci
    oe, v2 = het_stats(arm.G_raw, arm.pop, pops)
    tr2, tnn = te_best_r2(arm.G_raw, L.chr.values, L.pos.values, arm.sidx)
    te = pd.DataFrame(dict(arm=an, group='TE', set=-1, locus_idx=np.arange(arm.L), locus_id=L.id.values, snp_id='', chr=L.chr.values, pos=L.pos.values,
                           family=L.family.values, kind=L.kind.values, maf=L.arm_maf.values, obs_exp_het=oe, var_over_2pq=v2, hwe_min_p=L.hwe_min_p.values,
                           best_r2_50kb=tr2, n_pool_nb_50kb=tnn))
    rows.append(te)
    Z = np.load(f'{MD}/matched_{an}.npz'); pidx = Z['pool_idx']
    for i in range(NSETS):
        ix = pidx[i]; ok = ix >= 0
        o = np.argsort(ix[ok]); D = np.empty((ok.sum(), arm.n), np.int8)
        D[o] = np.asarray(pool[ix[ok][o]][:, arm.sidx])
        oe, v2 = het_stats(D, arm.pop, pops)
        rows.append(pd.DataFrame(dict(arm=an, group='matched', set=i, locus_idx=np.where(ok)[0], locus_id=L.id.values[ok], snp_id=pf.id.values[ix[ok]], chr=pf.chr.values[ix[ok]],
                                      pos=pf.pos.values[ix[ok]], family=L.family.values[ok], kind=L.kind.values[ok], maf=L.arm_maf.values[ok], obs_exp_het=oe, var_over_2pq=v2,
                                      hwe_min_p=pool_hwe_min[ix[ok]], best_r2_50kb=tag[ix[ok]], n_pool_nb_50kb=nnb[ix[ok]])))
    print(an, 'quality rows done', round(time.time() - t0), flush=True)
Q = pd.concat(rows, ignore_index=True)
Q['hq'] = ((Q.hwe_min_p >= 1e-3) & (Q.best_r2_50kb >= 0.8)).astype(int)
Q.to_csv(f'{OUTD}/locus_quality.tsv', sep='\t', index=False, float_format='%.6g')
# ---- summary
def summ(g):
    return pd.Series(dict(n=len(g), median_obs_exp_het=g.obs_exp_het.median(), share_obs_exp_het_gt_1p2=(g.obs_exp_het > 1.2).mean(), median_var_over_2pq=g.var_over_2pq.median(),
                          share_hwe_fail_1e3=(g.hwe_min_p < 1e-3).mean(), median_best_r2_50kb=g.best_r2_50kb.median(), share_best_r2_ge_0p8=(g.best_r2_50kb >= 0.8).mean(),
                          share_no_pool_neighbour=g.best_r2_50kb.isna().mean(), share_hq=g.hq.mean(), n_hq=int(g.hq.sum())))
rows = []
for an, g in Q.groupby('arm', sort=False):
    t = g[g.group == 'TE']; m = g[g.group == 'matched']
    rows.append(dict(arm=an, group='TE', **summ(t)))
    rows.append(dict(arm=an, group='matched_sets0-9_pooled', **summ(m)))
    per = pd.DataFrame([summ(x) for _, x in m.groupby('set')])
    rows.append(dict(arm=an, group='matched_per_set_min', **per.min())); rows.append(dict(arm=an, group='matched_per_set_max', **per.max()))
pd.DataFrame(rows).to_csv(f'{OUTD}/locus_quality_summary.tsv', sep='\t', index=False, float_format='%.4g')
print(pd.DataFrame(rows).to_string())
