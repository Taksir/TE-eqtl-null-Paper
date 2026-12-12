"""Stage 2 data preparation: arms, loci, genes, rung covariates and expression matrices.
Everything here follows docs/stage2_design.md. Pure numpy/pandas/scipy."""
import os, json
import numpy as np, pandas as pd
from scipy import stats

ROOT = os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
W = f'{ROOT}/data/work'
R1D = f'{ROOT}/results/stage1'
R2D = f'{ROOT}/results/stage2'
INP = f'{W}/stage2_inputs'

ARM_POPS = {'EUR': ['CEU', 'FIN', 'GBR', 'TSI'], 'ALL': ['CEU', 'FIN', 'GBR', 'TSI', 'YRI'], 'YRI': ['YRI']}
ARMS = ['EUR', 'ALL', 'YRI']
RUNGS = ['R0', 'R1', 'R2', 'R3', 'R4', 'R5', 'R6a', 'R6b']
def rungs_for(arm): return [r for r in RUNGS if not (r == 'R2' and arm == 'YRI')]
CHROMS_G = [str(i) for i in range(1, 23)] + ['X']
CIS_WIN = 1_000_000
BE_SEED = 20261210
BE_PERMS = 200
K_CAP = 60


class Base:
    """Loads shared tables once."""
    def __init__(self):
        S = pd.read_csv(f'{R1D}/samples.tsv', sep='\t')
        self.S = S
        self.mei = pd.read_csv(f'{R1D}/mei_loci.tsv', sep='\t', dtype={'chr': str})
        self.mei_dos = np.load(f'{W}/mei_dosage.npy', mmap_mode='r')
        ann = pd.read_csv(f'{R1D}/gene_annotation.tsv', sep='\t', dtype={'chr': str})
        self.ann_all = ann
        P = ann[ann.peer_row >= 0].sort_values('peer_row').reset_index(drop=True)
        gl = pd.read_csv(f'{W}/expr_peer_genes.tsv')['gene_id'].values
        assert (P.gene_id.values == gl).all()
        self.genes = P  # 23,722 published genes, row order of expr_peer.npy
        self.peer = np.load(f'{W}/expr_peer.npy', mmap_mode='r')
        self.rpkm = np.load(f'{W}/expr_rpkm.npy', mmap_mode='r')
        self.pcs = {a: pd.read_csv(f'{R1D}/pcs_{a}.eigenvec', sep='\t').set_index('#IID') for a in ARMS}


class Arm:
    def __init__(self, base, arm):
        self.base = base; self.arm = arm
        S = base.S
        sel = np.where(S['pop'].isin(ARM_POPS[arm]).values)[0]
        self.sidx = sel
        self.samples = S['sample'].values[sel]
        self.pop = S['pop'].values[sel]
        self.sex = (S['sex'].values[sel] == 'male').astype(float)
        self.n = len(sel)
        self.pcs = base.pcs[arm].loc[self.samples].values.astype(float)  # n x 20
        # ---- loci
        M = base.mei
        dos = np.asarray(base.mei_dos[:, sel]).astype(np.int8)
        assert dos.min() >= 0, 'missing dosage (-1) in MEI genotypes: would enter allele frequency and regression as a value'  # stage 2b fix 7
        af = dos.mean(1) / 2.0
        maf = np.minimum(af, 1 - af)
        ok = (M.family.isin(['ALU', 'L1', 'SVA']) & M.kind.isin(['INS', 'DEL']) & M.chr.isin([str(i) for i in range(1, 23)]) & M.polymorphic).values & (maf >= 0.05)
        self.lidx = np.where(ok)[0]
        L = M.iloc[self.lidx].reset_index(drop=True).copy()
        L['arm_alt_af'] = af[self.lidx]; L['arm_maf'] = maf[self.lidx]
        hw = np.stack([L[f'hwe_p_{p}'].fillna(1.0).values for p in ARM_POPS[arm]], 1)
        L['hwe_fail'] = (hw < 1e-3).any(1).astype(int)
        L['hwe_min_p'] = hw.min(1)
        for p in ARM_POPS[arm]:
            pm = (S['pop'].values == p)
            L[f'calc_af_{p}'] = np.asarray(base.mei_dos[self.lidx][:, pm]).mean(1) / 2.0
        self.loci = L
        self.G_raw = dos[self.lidx].astype(np.float64)  # L x n
        self.L = len(L)
        # ---- genes: published genes, chr1-22,X, non-zero variance in arm in raw, log and peer
        P = base.genes
        rp = np.asarray(base.rpkm[P.all_row.values][:, sel]).astype(np.float64)
        pe = np.asarray(base.peer[:, sel]).astype(np.float64)
        v = (rp.var(1) > 0) & (np.log2(rp + 1).var(1) > 0) & (pe.var(1) > 0) & P.chr.isin(CHROMS_G).values
        self.gsel = np.where(v)[0]
        gg = P.iloc[self.gsel].reset_index(drop=True).copy()
        mp = gg.crossmap_gene_mappability
        gg['keep_R6a'] = ((mp >= 0.8) & mp.notna()).astype(int)
        self.genes = gg
        self.raw = rp[self.gsel]
        self.logx = np.log2(self.raw + 1)
        self.peerm = pe[self.gsel]
        self.rint = None
        self.G = len(gg)

    def rint_matrix(self):
        if self.rint is None:
            r = stats.rankdata(self.logx, axis=1, method='average')
            self.rint = stats.norm.ppf((r - 0.5) / self.n)
        return self.rint

    def pop_dummies(self):
        ps = ARM_POPS[self.arm]
        return np.stack([(self.pop == p).astype(float) for p in ps[1:]], 1)


def residualise(X, C):
    """Rows of X (m x n) residualised on columns of C (n x p, with intercept)."""
    Q, _ = np.linalg.qr(C)
    return X - (X @ Q) @ Q.T


def expr_pcs(Y, C, seed=BE_SEED, B=BE_PERMS, kmax=100, reresid=False):  # B=0: PCs only
    """Y genes x n. Residualise on C, standardise genes, PCs = eigenvectors of the n x n Gram matrix.
    Buja-Eyuboglu: each gene permuted independently over samples; PC k kept while (1+#perm eig_k >= obs eig_k)/(B+1) < 0.05
    for all PCs 1..k. Returns scores (n x kmax), table, K_rule.
    reresid=False: stage 2 behaviour (permuted matrix is not projected on C again). reresid=True (stage 2b, review finding 5): each permuted
    matrix is residualised on C and each gene standardised again before the eigen decomposition. Same random draws in both cases."""
    Yr = residualise(Y, C)
    sd = Yr.std(1)
    Ys = (Yr / sd[:, None]).astype(np.float32)
    n = Ys.shape[1]
    def eig(Z):
        Gm = (Z.T @ Z).astype(np.float64)
        w, V = np.linalg.eigh(Gm)
        return w[::-1], V[:, ::-1]
    w, V = eig(Ys)
    rng = np.random.default_rng(seed)
    nk = min(kmax, n - C.shape[1])
    if B == 0:
        return V[:, :kmax] * np.sqrt(n), None, None
    pw = np.zeros((B, nk))
    for b in range(B):
        Z = rng.permuted(Ys, axis=1)
        if reresid:
            Z = residualise(Z, C)
            Z = (Z / Z.std(1)[:, None]).astype(np.float32)
        pw[b] = eig(Z)[0][:nk]
    ge = (pw >= w[None, :nk]).sum(0)
    p = (1 + ge) / (B + 1)
    sig = p < 0.05
    K = int(np.argmin(sig)) if not sig.all() else nk  # first non-significant index == number of leading significant PCs
    tab = pd.DataFrame({'pc': np.arange(1, nk + 1), 'eigenvalue': w[:nk], 'var_fraction': w[:nk] / w.sum(),
                        'perm_mean': pw.mean(0), 'perm_q95': np.quantile(pw, 0.95, axis=0), 'perm_max': pw.max(0),
                        'n_perm_ge': ge, 'p': p, 'significant': sig})
    return V[:, :kmax] * np.sqrt(n), tab, K


def covariates(arm: Arm, rung, anc_pcs=10, K=None, epcs=None):
    """Returns covariate matrix with intercept (n x (1+q))."""
    cols = [np.ones(arm.n), arm.sex]
    if rung == 'R2':
        cols += list(arm.pop_dummies().T)
    if rung in ('R3', 'R4', 'R5', 'R6a', 'R6b'):
        cols += list(arm.pcs[:, :anc_pcs].T)
    if rung in ('R4', 'R5', 'R6a', 'R6b'):
        cols += list(epcs[:, :K].T)
    return np.stack(cols, 1)


def expr_for(arm: Arm, rung):
    if rung == 'R0': return arm.raw
    if rung in ('R1', 'R3', 'R4'): return arm.logx
    if rung == 'R2': return arm.peerm
    if rung in ('R5', 'R6a', 'R6b'): return arm.rint_matrix()
    raise ValueError(rung)


def be_for(arm: Arm, which, reresid=False):
    """Expression PCs for R4 (which='log') or R5 (which='rint'): matrix after sex + 10 ancestry PCs regressed out."""
    C0 = np.stack([np.ones(arm.n), arm.sex] + list(arm.pcs[:, :10].T), 1)
    Y = arm.logx if which == 'log' else arm.rint_matrix()
    return expr_pcs(Y, C0, B=BE_PERMS if which == 'log' else 0, reresid=reresid)
