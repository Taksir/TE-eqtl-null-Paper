"""Cross-mappability adjacency (Saha and Battle resource, GENCODE v19 ids matched to v12 by version-stripped id) and the R6b exclusion mask."""
import os, numpy as np, pandas as pd, scipy.sparse as sp
from . import prep

PAIRS = f'{prep.W}/crossmap_pairs.npz'
FILE = f'{prep.ROOT}/data/raw/crossmap/hg19_gencode19_75merExon_36merUTR_2mismatch_cross_mappability.txt.gz'


def load_pairs(ann_all):
    """Symmetric 0/1 adjacency over all 53,934 v12 genes (row order of gene_annotation.tsv): 1 if nonzero cross-mappability in either direction."""
    if not os.path.exists(PAIRS):
        idx = {g: i for i, g in enumerate(ann_all.gene_id_nover.values)}
        A, B = [], []
        for ch in pd.read_csv(FILE, sep='\t', header=None, names=['a', 'b', 'v'], chunksize=4_000_000):
            a = ch.a.str.split('.').str[0].map(idx); b = ch.b.str.split('.').str[0].map(idx)
            ok = a.notna() & b.notna() & (ch.v > 0)
            A.append(a[ok].values.astype(np.int32)); B.append(b[ok].values.astype(np.int32))
        np.savez(PAIRS, a=np.concatenate(A), b=np.concatenate(B))
    z = np.load(PAIRS)
    n = len(ann_all)
    M = sp.coo_matrix((np.ones(len(z['a']), np.int8), (z['a'], z['b'])), shape=(n, n)).tocsr()
    M.data[:] = 1
    S = (M + M.T).tocsr(); S.data[:] = 1
    return S, int(len(z['a']))


def near_matrix(ann_all, lchr, lpos):
    """Sparse loci x all-genes: gene body within 1 Mb of the locus position, same chromosome (any v12 gene)."""
    gchr = np.asarray(ann_all.chr, dtype=object); gs = ann_all.start.to_numpy(); ge = ann_all.end.to_numpy()
    rows, cols = [], []
    byc = {c: np.where(gchr == c)[0] for c in np.unique(gchr)}
    for i, (c, p) in enumerate(zip(lchr, lpos)):
        ix = byc.get(c)
        if ix is None: continue
        d = np.maximum(gs[ix] - p, 0) + np.maximum(p - ge[ix], 0)
        hit = ix[d <= prep.CIS_WIN]
        rows.append(np.full(len(hit), i, np.int32)); cols.append(hit.astype(np.int32))
    r = np.concatenate(rows); c = np.concatenate(cols)
    return sp.csr_matrix((np.ones(len(r), np.int8), (r, c)), shape=(len(lchr), len(ann_all)))


class Excl:
    def __init__(self, base, arm_genes):
        """arm_genes: the arm's gene table (rows of the matrix); we need their row index in ann_all."""
        self.ann = base.ann_all
        self.S, self.npairs = load_pairs(self.ann)
        pos = {g: i for i, g in enumerate(self.ann.gene_id.values)}
        self.gcols = np.array([pos[g] for g in arm_genes.gene_id.values])
        self.Scols = self.S[:, self.gcols].tocsr().astype(np.int32)
        self.S = None

    def mask(self, lchr, lpos):
        """bool L x Gcols: True = pair dropped (gene has nonzero cross-mappability with a gene within 1 Mb of the locus)."""
        N = near_matrix(self.ann, lchr, lpos)
        X = (N.astype(np.int32) @ self.Scols).tocsr()
        out = np.zeros(X.shape, bool)
        X.data = (X.data > 0)
        out[X.nonzero()] = True
        return out
