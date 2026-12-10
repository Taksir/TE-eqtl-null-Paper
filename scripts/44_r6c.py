#!/usr/bin/env python3
"""Stage 4a task D: rung R6c = R6b plus dropping pairs where the gene has exonic bases (>0) of the locus's own family.
Usage: 44_r6c.py ARM KIND WORKER NWORKERS [NREP]    KIND: observed | check | perm | matched
Uses src/stage2 (imported, not edited). Same seeds as stage 2: perm 20261210+i (within population), matched sets from results/stage2/matched_<arm>.npz.
'check' re-runs R6b with the same code and compares with results/stage2/scan_summary.tsv.
Output: data/work/stage4a_out/<arm>/<kind>/<rung>__<rep>.json (one per scan, finished ones skipped); observed also writes hit pairs."""
import os, sys, time, json
ROOT = os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT + '/src')
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np, pandas as pd
from stage2 import prep, engine, crossmap

arm_name, kind_, wk, nw = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
NREP = int(sys.argv[5]) if len(sys.argv) > 5 else (200 if (arm_name == 'EUR' and kind_ == 'perm') else 100)
OUT = f'{ROOT}/data/work/stage4a_out/{arm_name}/{kind_}'; os.makedirs(OUT, exist_ok=True)
t00 = time.time()
base = prep.Base(); arm = prep.Arm(base, arm_name)
INP = f'{prep.INP}/{arm_name}/R5'
C = np.load(f'{INP}/C.npy').astype(np.float64); Q, _ = np.linalg.qr(C)
df = C.shape[0] - C.shape[1] - 1
genes = pd.read_csv(f'{INP}/genes.tsv', sep='\t'); loci = pd.read_csv(f'{INP}/loci.tsv', sep='\t', dtype={'chr': str})
assert (genes.gene_id.values == arm.genes.gene_id.values).all() and (loci.id.values == arm.loci.id.values).all()
keepg = genes.keep_R6a.values.astype(bool)
Y = np.load(f'{INP}/Y.npy').astype(np.float64)
Yn = engine.normalise_rows(Y)[0][keepg]
del Y
fam = np.asarray(arm.loci.family); knd = np.asarray(arm.loci.kind)
T = pd.read_csv(f'{ROOT}/results/stage4a/gene_te_content.tsv', sep='\t', dtype={'chr': str}).set_index('gene_id')
own_cols = {f: (T.loc[genes.gene_id.values[keepg], f'exon_{f}'].values > 0) for f in ('ALU', 'L1', 'SVA')}  # gene has exonic bases of family f
OWN = np.zeros((arm.L, int(keepg.sum())), bool)
for f in ('ALU', 'L1', 'SVA'): OWN[fam == f] = own_cols[f][None, :]
excl = crossmap.Excl(base, arm.genes)
gchr = np.asarray(arm.genes.chr, dtype=object); gs = arm.genes.start.to_numpy(); ge = arm.genes.end.to_numpy()
def log(m): print(f'[{arm_name} {kind_} w{wk}] {m} t={time.time()-t00:.0f}s', flush=True)

def masks(lchr, lpos, rung):
    lchr = np.asarray(lchr, dtype=object); lpos = np.asarray(lpos)
    tr = ~engine.cis_mask(lchr, lpos, gchr, gs, ge)
    it = lchr[:, None] != gchr[None, :]
    tr &= ~excl.mask(lchr, lpos)
    tr, it = tr[:, keepg], it[:, keepg]
    if rung == 'R6c': tr = tr & ~OWN
    return tr, it

def scan(Graw, lchr, lpos, rung, path, extra, pairs=False):
    if os.path.exists(path): return None
    Gres = Graw - (Graw @ Q) @ Q.T
    tr, it = masks(lchr, lpos, rung)
    t0 = time.time()
    res = engine.Scan(Gres, Yn, df, tr, it, fam, knd, return_pairs=pairs).run()
    meta = {k: v for k, v in res.items() if not k.startswith('_')}
    meta.update(extra, rung=rung, arm=arm_name, seconds=round(time.time() - t0, 2))
    if pairs:
        rows, cols, rr, lp, kb = res['_pairs']
        gid = genes.gene_id.values[keepg]
        pd.DataFrame(dict(locus_id=arm.loci.id.values[rows[:kb]], gene_id=gid[cols[:kb]], r=rr[:kb], log10p=lp[:kb])).to_csv(path.replace('.json', '_bh_pairs.tsv'), sep='\t', index=False)
        # also pairs passing Bonferroni or p<1e-6 among candidates (for the table of near-threshold pairs)
        sel = lp <= -6
        pd.DataFrame(dict(locus_id=arm.loci.id.values[rows[sel]], gene_id=gid[cols[sel]], r=rr[sel], log10p=lp[sel])).to_csv(path.replace('.json', '_p1e6_pairs.tsv'), sep='\t', index=False)
    json.dump(meta, open(path, 'w'), default=float)
    return res

if kind_ in ('observed', 'check'):
    for rung in (('R6b', 'R6c') if kind_ == 'check' else ('R6c',)):
        r = scan(arm.G_raw, arm.loci.chr.to_numpy(), arm.loci.pos.to_numpy(), rung, f'{OUT}/{rung}__000.json', dict(kind=kind_, rep=0), pairs=True)
        if r: log(f'{rung} tests={r["n_tests"]} bh={r["all_hits_bh"]} bonf={r["all_hits_bonf"]} p1e6={r["all_hits_p1e6"]}')
elif kind_ == 'perm':
    MCpos = (arm.loci.chr.to_numpy(), arm.loci.pos.to_numpy())
    for i in range(NREP):
        if i % nw != wk: continue
        rng = np.random.default_rng(20261210 + i)
        perm = np.arange(arm.n)
        for p in prep.ARM_POPS[arm_name]:
            ix = np.where(arm.pop == p)[0]; perm[ix] = rng.permutation(ix)
        r = scan(arm.G_raw[:, perm], *MCpos, 'R6c', f'{OUT}/R6c__{i:03d}.json', dict(kind='perm', rep=i))
        if r and i % 10 == 0: log(f'perm {i} bh={r["all_hits_bh"]}')
else:
    Z = np.load(f'{prep.R2D}/matched_{arm_name}.npz'); pidx = Z['pool_idx']
    pool = np.load(f'{prep.W}/pool_dosage.npy', mmap_mode='r')
    pf = pd.read_csv(f'{prep.W}/pool_freq.tsv.gz', sep='\t', dtype={'chr': str}, usecols=['chr', 'pos'])
    pchr = pf.chr.to_numpy(); ppos = pf.pos.to_numpy()
    for i in range(NREP):
        if i % nw != wk: continue
        path = f'{OUT}/R6c__{i:03d}.json'
        if os.path.exists(path): continue
        ix = pidx[i]; o = np.argsort(ix)
        Graw = np.empty((arm.L, arm.n)); Graw[o] = np.asarray(pool[ix[o]][:, arm.sidx]).astype(np.float64)
        r = scan(Graw, pchr[ix], ppos[ix], 'R6c', path, dict(kind='matched', rep=i))
        if r and i % 10 == 0: log(f'matched {i} bh={r["all_hits_bh"]}')
log('finished')
