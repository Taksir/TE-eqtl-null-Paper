#!/usr/bin/env python3
"""Stage 2 step 23: run scans. One output file per scan in data/work/stage2_out/<arm>/<kind>/; existing files are skipped.
Usage: 23_run_scans.py ARM KIND WORKER NWORKERS [NREP]
  KIND observed (main + sensitivity), perm (seed 20261210+i), matched (set i, seed 777+i)"""
import os, sys, time, json
ROOT = os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT + '/src')
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np, pandas as pd
from stage2 import prep, engine, crossmap

arm_name, kind_, wk, nw = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
NREP = int(sys.argv[5]) if len(sys.argv) > 5 else (200 if (arm_name == 'EUR' and kind_ == 'perm') else 100)
OUT = f'{prep.W}/stage2_out/{arm_name}/{kind_}'; os.makedirs(OUT, exist_ok=True)
t00 = time.time()
base = prep.Base(); arm = prep.Arm(base, arm_name)
K = int(pd.read_csv(f'{prep.R2D}/expression_pcs_{arm_name}.tsv', sep='\t').K_used.iloc[0])
EP = {'log': np.load(f'{prep.W}/stage2_epcs_{arm_name}_log.npy'), 'rint': np.load(f'{prep.W}/stage2_epcs_{arm_name}_rint.npy')}
RUNGS = prep.rungs_for(arm_name)
keepg = arm.genes.keep_R6a.values.astype(bool)
gchr = np.asarray(arm.genes.chr, dtype=object); gs = arm.genes.start.to_numpy(); ge = arm.genes.end.to_numpy()
excl = crossmap.Excl(base, arm.genes)
gcols = arm.genes

def rung_cov(rung, anc=10, k=None):
    ep = EP['rint'] if rung in ('R5', 'R6a', 'R6b') else EP['log']
    return prep.covariates(arm, rung, anc, K if k is None else k, ep)

def rung_Yn(rung, C):
    Yres = prep.residualise(prep.expr_for(arm, rung), C)
    return engine.normalise_rows(Yres)[0]

# cache of main rung data
RD = {}
for r in RUNGS:
    if r in ('R6a', 'R6b'): continue
    C = rung_cov(r); Q, _ = np.linalg.qr(C)
    RD[r] = dict(C=C, Q=Q, Yn=rung_Yn(r, C))
RD['R6a'] = dict(C=RD['R5']['C'], Q=RD['R5']['Q'], Yn=RD['R5']['Yn'][keepg])
RD['R6b'] = RD['R6a']
if kind_ != 'observed':
    arm.raw = arm.logx = arm.peerm = arm.rint = None
import gc; gc.collect()
fam = np.asarray(arm.loci.family); knd = np.asarray(arm.loci.kind)

class MaskCache:
    """Masks depend on loci positions and the rung family (R0-R5 / R6a / R6b)."""
    def __init__(self, lchr, lpos):
        self.lchr, self.lpos = np.asarray(lchr, dtype=object), np.asarray(lpos)
        self.cis = engine.cis_mask(self.lchr, self.lpos, gchr, gs, ge)
        self.inter = self.lchr[:, None] != gchr[None, :]
        self.xm = None
    def get(self, rung):
        tr = ~self.cis
        if rung == 'R6b':
            if self.xm is None: self.xm = excl.mask(self.lchr, self.lpos)
            tr &= ~self.xm
        it = self.inter
        if rung in ('R6a', 'R6b'): return tr[:, keepg], it[:, keepg]
        return tr, it

def save_scan(path, res, extra, locus_idx, pairs_cap=None):
    meta = {k: v for k, v in res.items() if not k.startswith('_')}
    meta.update(extra)
    arrs = {'hist': res['_hist'], 'locus_idx': np.asarray(locus_idx, np.int32)}
    for k, v in res['_perlocus'].items(): arrs['pl_' + k] = v
    if '_pairs' in res:
        rows, cols, rr, lp, kb = res['_pairs']
        meta['n_bh_pairs'] = int(kb)
        c = min(kb, pairs_cap or kb)
        arrs.update(pairs_rows=rows[:c], pairs_cols=cols[:c], pairs_r=rr[:c].astype(np.float32), pairs_log10p=lp[:c].astype(np.float32))
    np.savez_compressed(path + '.tmp.npz', meta=np.array(json.dumps(meta)), **arrs)
    os.replace(path + '.tmp.npz', path)

def run(Gres, Yn, df, masks_, fam_, knd_, path, extra, locus_idx, pairs=False):
    t0 = time.time()
    tr, it = masks_
    sc = engine.Scan(Gres, Yn, df, tr, it, fam_, knd_, return_pairs=pairs)
    res = sc.run()
    extra = dict(extra, seconds=round(time.time() - t0, 2))
    save_scan(path, res, extra, locus_idx, 200000 if pairs else None)
    return res

def dfq(C): return C.shape[0] - C.shape[1] - 1, C.shape[1] - 1   # df = n-2-q, q = ncol-1

jobs_done = 0
def log(msg): print(f'[{arm_name} {kind_} w{wk}] {msg} t={time.time() - t00:.0f}s', flush=True)

if kind_ == 'observed':
    lchr = arm.loci.chr.to_numpy(); lpos = arm.loci.pos.to_numpy()
    MC = MaskCache(lchr, lpos)
    jobs = [('main', r, 'main') for r in RUNGS]
    jobs += [(f'ancpc{k}', 'R3', k) for k in (2, 5, 20)] + [(f'K{k}', 'R4', k) for k in (5, 10, 20, 30, 40, 50)]
    jobs += [('hwe', r, 'hwe') for r in RUNGS] + [('ins', r, 'ins') for r in RUNGS]
    for ji, (var, rung, spec) in enumerate(jobs):
        if ji % nw != wk: continue
        path = f'{OUT}/{var}__{rung}__000.npz'
        if os.path.exists(path): continue
        sel = np.arange(arm.L)
        if var.startswith('ancpc') or var.startswith('K'):
            kk = int(var.lstrip('ancpcK'))
            C = rung_cov(rung, anc=kk if var.startswith('ancpc') else 10, k=kk if var.startswith('K') else None)
            Yn = rung_Yn(rung, C)
        else:
            C = RD[rung]['C']; Yn = RD[rung]['Yn']
        if var == 'hwe': sel = np.where(arm.loci.hwe_fail.values == 0)[0]
        if var == 'ins': sel = np.where(knd == 'INS')[0]
        Gres = prep.residualise(arm.G_raw[sel], C)
        df, q = dfq(C)
        tr, it = MC.get(rung)
        tr, it = tr[sel], it[sel]
        res = run(Gres, Yn, df, (tr, it), fam[sel], knd[sel], path, dict(arm=arm_name, kind='observed', variant=var, rung=rung, rep=0, n=C.shape[0], q=q, L=len(sel)), sel, pairs=(var == 'main'))
        log(f'{var} {rung} hits_bh={res["all_hits_bh"]} lam={res["lambda_gc"]:.3f} cand={res["n_candidates"]}')
elif kind_ == 'perm':
    pops = arm.pop
    for i in range(NREP):
        if i % nw != wk: continue
        paths = {r: f'{OUT}/main__{r}__{i:03d}.npz' for r in RUNGS}
        if all(os.path.exists(p) for p in paths.values()): continue
        rng = np.random.default_rng(20261210 + i)
        perm = np.arange(arm.n)
        for p in prep.ARM_POPS[arm_name]:
            ix = np.where(pops == p)[0]; perm[ix] = rng.permutation(ix)
        Gp = arm.G_raw[:, perm]
        MC = MaskCache(arm.loci.chr.to_numpy(), arm.loci.pos.to_numpy())
        Gres5 = None
        for r in RUNGS:
            if os.path.exists(paths[r]): continue
            if r in ('R6a', 'R6b'):
                if Gres5 is None: Gres5 = Gp - (Gp @ RD['R5']['Q']) @ RD['R5']['Q'].T
                Gres = Gres5
            else:
                Gres = Gp - (Gp @ RD[r]['Q']) @ RD[r]['Q'].T
                if r == 'R5': Gres5 = Gres
            df, q = dfq(RD[r]['C'])
            res = run(Gres, RD[r]['Yn'], df, MC.get(r), fam, knd, paths[r], dict(arm=arm_name, kind='perm', variant='main', rung=r, rep=i, n=arm.n, q=q, L=arm.L), np.arange(arm.L))
        log(f'perm {i} done (last rung hits_bh={res["all_hits_bh"]})')
else:
    Z = np.load(f'{prep.R2D}/matched_{arm_name}.npz')
    pidx = Z['pool_idx']
    pool = np.load(f'{prep.W}/pool_dosage.npy', mmap_mode='r')
    pf = pd.read_csv(f'{prep.W}/pool_freq.tsv.gz', sep='\t', dtype={'chr': str}, usecols=['chr', 'pos'])
    pchr = pf.chr.to_numpy(); ppos = pf.pos.to_numpy()
    for i in range(NREP):
        if i % nw != wk: continue
        paths = {r: f'{OUT}/main__{r}__{i:03d}.npz' for r in RUNGS}
        if all(os.path.exists(p) for p in paths.values()): continue
        ix = pidx[i]
        assert (ix >= 0).all()
        o = np.argsort(ix); Graw = np.empty((arm.L, arm.n)); Graw[o] = np.asarray(pool[ix[o]][:, arm.sidx]).astype(np.float64)
        MC = MaskCache(pchr[ix], ppos[ix])
        Gres5 = None
        for r in RUNGS:
            if os.path.exists(paths[r]): continue
            if r in ('R6a', 'R6b'):
                if Gres5 is None: Gres5 = Graw - (Graw @ RD['R5']['Q']) @ RD['R5']['Q'].T
                Gres = Gres5
            else:
                Gres = Graw - (Graw @ RD[r]['Q']) @ RD[r]['Q'].T
                if r == 'R5': Gres5 = Gres
            df, q = dfq(RD[r]['C'])
            res = run(Gres, RD[r]['Yn'], df, MC.get(r), fam, knd, paths[r], dict(arm=arm_name, kind='matched', variant='main', rung=r, rep=i, n=arm.n, q=q, L=arm.L), np.arange(arm.L))
        log(f'matched {i} done (last rung hits_bh={res["all_hits_bh"]})')
log('finished')
