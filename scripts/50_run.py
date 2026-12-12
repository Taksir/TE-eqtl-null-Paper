#!/usr/bin/env python3
"""Stage 2b scan runner (imports src/stage2; same engine, seeds, masks as scripts/23_run_scans.py).
Usage: 50_run.py ARM KIND VARIANT REP_LO REP_HI
  KIND     observed | perm (seed 20261210+i) | matched (set i of results/stage2/matched_<arm>.npz, seed 777+i)
  VARIANT  main     all loci, all genes; stores min p, top 20 pairs, BH hit pairs (if < 200,000), hit counts split inter-chromosomal / same chromosome
           noreg    loci/SNPs and genes in three hg19 regions excluded (own test family)
           hq       high-quality TE set (results/stage2b/locus_quality.tsv); matched SNPs from results/stage2b/matched_hq_<arm>.npz
           ins, hwe INS-only / HWE-filtered locus sets (observed and perm only)
           kfix     K from results/stage2b/expression_pcs_fixed_<arm>.tsv, rungs R4,R5,R6a,R6b only
Output: data/work/stage2b_out/<arm>/<kind>/<variant>__<rung>__<rep>.npz (existing files are skipped).
TEQ_TIEFIX=1: matched runs read the tie-fixed sets in results/stage2c/ and write to data/work/stage2c_out/."""
import os, sys, time, json
ROOT = os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT + '/src')
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np, pandas as pd
from stage2 import prep, engine, crossmap

arm_name, kind_, variant, lo, hi = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
R2B = f'{ROOT}/results/stage2b'
TIEFIX = os.environ.get('TEQ_TIEFIX') == '1'
R2C = f'{ROOT}/results/stage2c'
OUT = f'{prep.W}/{"stage2c_out" if TIEFIX else "stage2b_out"}/{arm_name}/{kind_}'; os.makedirs(OUT, exist_ok=True)
REGIONS = {'MHC': ('6', 25_000_000, 34_000_000), '8p23.1': ('8', 7_000_000, 13_000_000), '17q21.31': ('17', 43_000_000, 45_500_000)}
t00 = time.time()
def log(m): print(f'[{arm_name} {kind_} {variant} {lo}-{hi}] {m} t={time.time() - t00:.0f}s', flush=True)
base = prep.Base(); arm = prep.Arm(base, arm_name)
K = int(pd.read_csv(f'{prep.R2D}/expression_pcs_{arm_name}.tsv', sep='\t').K_used.iloc[0])
RUNGS = prep.rungs_for(arm_name)
if variant == 'kfix':
    K = int(pd.read_csv(f'{R2B}/expression_pcs_fixed_{arm_name}.tsv', sep='\t').K_used.iloc[0])
    RUNGS = [r for r in RUNGS if r in ('R4', 'R5', 'R6a', 'R6b')]
if variant in ('ins', 'hwe') and kind_ == 'matched': sys.exit('no matched runs for ins/hwe')
EP = {'log': np.load(f'{prep.W}/stage2_epcs_{arm_name}_log.npy'), 'rint': np.load(f'{prep.W}/stage2_epcs_{arm_name}_rint.npy')}
keepg = arm.genes.keep_R6a.values.astype(bool)
gchr = np.asarray(arm.genes.chr, dtype=object); gs = arm.genes.start.to_numpy(); ge = arm.genes.end.to_numpy()
excl = crossmap.Excl(base, arm.genes)
fam_all = np.asarray(arm.loci.family); knd_all = np.asarray(arm.loci.kind)

def in_regions(chrs, start, end=None):
    chrs = np.asarray(chrs, dtype=object); start = np.asarray(start); end = start if end is None else np.asarray(end)
    m = np.zeros(len(chrs), bool)
    for c, a, b in REGIONS.values(): m |= (chrs == c) & (start <= b) & (end >= a)
    return m
gok = ~in_regions(gchr, gs, ge) if variant == 'noreg' else np.ones(arm.G, bool)

# ---- rung data (expression residualised on rung covariates, rows normalised)
RD = {}
for r in RUNGS:
    if r in ('R6a', 'R6b'): continue
    ep = EP['rint'] if r == 'R5' else EP['log']
    C = prep.covariates(arm, r, 10, K, ep); Q, _ = np.linalg.qr(C)
    Yn = engine.normalise_rows(prep.residualise(prep.expr_for(arm, r), C))[0]
    RD[r] = dict(C=C, Q=Q, Yn=Yn)
for r in ('R6a', 'R6b'):
    if r in RUNGS: RD[r] = RD['R5']
arm.raw = arm.logx = arm.peerm = arm.rint = None
import gc; gc.collect()
GS = {}
YN = {}
for r in RUNGS:
    m = gok & (keepg if r in ('R6a', 'R6b') else True)
    GS[r] = np.where(m)[0]
    YN[r] = RD[r]['Yn'] if m.all() else RD[r]['Yn'][GS[r]]

class Masks:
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
        if len(GS[rung]) == arm.G: return tr, it
        return tr[:, GS[rung]], it[:, GS[rung]]

def scan_and_save(Gres, locidx, mk, rung, path, extra, observed_main):
    t0 = time.time()
    tr, it = mk.get(rung)
    sc = engine.Scan(Gres, YN[rung], RD[rung]['C'].shape[0] - RD[rung]['C'].shape[1] - 1, tr, it, fam_all[locidx], knd_all[locidx], return_pairs=True)
    res = sc.run()
    rows, cols, rr, lp, kb = res['_pairs']
    meta = {k: v for k, v in res.items() if not k.startswith('_')}
    isint = it[rows, cols]
    bonf = res['all_bonf_log10p']
    masks = {'bh': np.arange(len(lp)) < kb, 'bonf': lp <= bonf + 1e-12, 'p1e6': lp <= -6 + 1e-12, 'p1e8': lp <= -8 + 1e-12}
    for t, mk_ in masks.items():
        meta[f'split_{t}_inter'] = int((mk_ & isint).sum()); meta[f'split_{t}_same'] = int((mk_ & ~isint).sum())
        assert meta[f'split_{t}_inter'] + meta[f'split_{t}_same'] == meta[f'all_hits_{t}']
    meta['min_log10p'] = float(lp[0]) if len(lp) else float('nan')
    meta['n_loci_scan'] = int(len(locidx)); meta['n_genes_scan'] = int(len(GS[rung]))
    meta.update(extra); meta['seconds'] = round(time.time() - t0, 2); meta['K'] = K
    arrs = {'locus_idx_scan': np.asarray(locidx, np.int32)}
    top = slice(0, 20)
    arrs.update(top_rows=locidx[rows[top]].astype(np.int32), top_cols=GS[rung][cols[top]].astype(np.int32), top_log10p=lp[top].astype(np.float32), top_r=rr[top].astype(np.float32))
    if kb < 200000:
        arrs.update(bh_rows=locidx[rows[:kb]].astype(np.int32), bh_cols=GS[rung][cols[:kb]].astype(np.int32), bh_log10p=lp[:kb].astype(np.float32), bh_r=rr[:kb].astype(np.float32))
    if observed_main:
        s6 = lp <= -6 + 1e-12
        arrs.update(cand_rows=locidx[rows[s6]].astype(np.int32), cand_cols=GS[rung][cols[s6]].astype(np.int32), cand_log10p=lp[s6].astype(np.float32), cand_r=rr[s6].astype(np.float32))
    np.savez_compressed(path + '.tmp.npz', meta=np.array(json.dumps(meta, default=float)), hist=res['_hist'], **arrs)
    os.replace(path + '.tmp.npz', path)
    return meta

def rung_loop(Gfull, locidx, mk, rep, extra, observed_main=False):
    """Gfull: rows of the loci in the scan (n_scan x n), raw dosage."""
    paths = {r: f'{OUT}/{variant}__{r}__{rep:03d}.npz' for r in RUNGS}
    Gres5 = None; last = None
    for r in RUNGS:
        if os.path.exists(paths[r]): continue
        Q = RD[r]['Q']
        if r in ('R6a', 'R6b'):
            if Gres5 is None: Gres5 = Gfull - (Gfull @ Q) @ Q.T
            Gres = Gres5
        else:
            Gres = Gfull - (Gfull @ Q) @ Q.T
            if r == 'R5': Gres5 = Gres
        last = scan_and_save(Gres, locidx, mk, r, paths[r], dict(extra, arm=arm_name, kind=kind_, variant=variant, rung=r, rep=rep, n=arm.n), observed_main)
    return last

def all_done(rep): return all(os.path.exists(f'{OUT}/{variant}__{r}__{rep:03d}.npz') for r in RUNGS)

# ---- locus subsets (TE side; indices into arm.loci)
if variant == 'noreg': sel = np.where(~in_regions(arm.loci.chr.to_numpy(), arm.loci.pos.to_numpy()))[0]
elif variant == 'ins': sel = np.where(knd_all == 'INS')[0]
elif variant == 'hwe': sel = np.where(arm.loci.hwe_fail.values == 0)[0]
elif variant == 'hq':
    Qt = pd.read_csv(f'{R2B}/locus_quality.tsv', sep='\t', dtype={'chr': str})
    Qt = Qt[(Qt.arm == arm_name) & (Qt.group == 'TE')]
    assert (Qt.locus_idx.values == np.arange(arm.L)).all()
    sel = np.where(Qt.hq.values == 1)[0]
else: sel = np.arange(arm.L)
log(f'loci in scan {len(sel)} of {arm.L}; genes {[len(GS[r]) for r in RUNGS]}; K {K}')

if kind_ == 'observed':
    mk = Masks(arm.loci.chr.to_numpy()[sel], arm.loci.pos.to_numpy()[sel])
    m = rung_loop(arm.G_raw[sel], sel, mk, 0, dict(L=len(sel)), observed_main=(variant == 'main'))
    log(f'observed done; last hits_bh={m["all_hits_bh"] if m else None}')
elif kind_ == 'perm':
    mk = Masks(arm.loci.chr.to_numpy()[sel], arm.loci.pos.to_numpy()[sel])
    Gs = arm.G_raw[sel]
    for i in range(lo, hi):
        if all_done(i): continue
        rng = np.random.default_rng(20261210 + i)
        perm = np.arange(arm.n)
        for p in prep.ARM_POPS[arm_name]:
            ix = np.where(arm.pop == p)[0]; perm[ix] = rng.permutation(ix)
        m = rung_loop(Gs[:, perm], sel, mk, i, dict(L=len(sel)))
        if i % 10 == 0 and m: log(f'perm {i} last hits_bh={m["all_hits_bh"]}')
else:
    MD, MDH = (R2C, R2C) if TIEFIX else (prep.R2D, R2B)
    zf = f'{MDH}/matched_hq_{arm_name}.npz' if variant == 'hq' else f'{MD}/matched_{arm_name}.npz'
    Z = np.load(zf); pidx = Z['pool_idx']
    pool = np.load(f'{prep.W}/pool_dosage.npy', mmap_mode='r')
    pf = pd.read_csv(f'{prep.W}/pool_freq.tsv.gz', sep='\t', dtype={'chr': str}, usecols=['chr', 'pos'])
    pchr = pf.chr.to_numpy(); ppos = pf.pos.to_numpy()
    for i in range(lo, hi):
        if all_done(i): continue
        ix_all = pidx[i]
        if variant == 'hq':
            rows_i = np.where(ix_all >= 0)[0]           # rows of the HQ subset that found a SNP; locus index = sel[row]
            locidx = sel[rows_i]; ix = ix_all[rows_i]
        else:
            assert (ix_all >= 0).all()
            rows_i = np.arange(arm.L); locidx = rows_i; ix = ix_all
        if variant == 'noreg':
            keep = ~in_regions(pchr[ix], ppos[ix]); locidx = locidx[keep]; ix = ix[keep]
        o = np.argsort(ix); G = np.empty((len(ix), arm.n)); G[o] = np.asarray(pool[ix[o]][:, arm.sidx]).astype(np.float64)
        assert G.min() >= 0
        mk = Masks(pchr[ix], ppos[ix])
        m = rung_loop(G, locidx, mk, i, dict(L=len(ix)))
        if i % 10 == 0 and m: log(f'matched {i} last hits_bh={m["all_hits_bh"]}')
log('finished')
