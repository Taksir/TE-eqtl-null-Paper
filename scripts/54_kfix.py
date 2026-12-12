#!/usr/bin/env python3
"""Stage 2b task T4 (review finding 5): Buja-Eyuboglu K with each permuted matrix residualised on the covariates again.
Usage: 54_kfix.py ARM...    Writes results/stage2b/expression_pcs_fixed_<arm>.tsv (same seed 20261210, same 200 permutations as stage 2).
If K differs from stage 2, writes bundles for R4, R5, R6a, R6b with the new K to data/work/stage2b_inputs/<arm>/<rung>/ (as scripts/20_inputs.py)."""
import os, sys, json, time
ROOT = os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT + '/src')
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(v, '1')
import numpy as np, pandas as pd
from stage2 import prep, engine, crossmap
OUT = f'{ROOT}/results/stage2b'; INP2 = f'{prep.W}/stage2b_inputs'
os.makedirs(OUT, exist_ok=True)
t0 = time.time()
base = prep.Base()
for an in sys.argv[1:]:
    arm = prep.Arm(base, an)
    old = pd.read_csv(f'{prep.R2D}/expression_pcs_{an}.tsv', sep='\t')
    K_old = int(old.K_used.iloc[0])
    sc, tab, Krule = prep.be_for(arm, 'log', reresid=True)
    K = min(Krule, prep.K_CAP)
    tab['K_rule'] = Krule; tab['K_used'] = K; tab['K_stage2'] = K_old
    tab['stage2_perm_mean'] = old.perm_mean.values[:len(tab)]; tab['stage2_p'] = old.p.values[:len(tab)]
    tab.to_csv(f'{OUT}/expression_pcs_fixed_{an}.tsv', sep='\t', index=False)
    # the observed PCs do not depend on the permutations
    sc0 = np.load(f'{prep.W}/stage2_epcs_{an}_log.npy')
    assert np.allclose(np.abs(sc[:, :K_old]), np.abs(sc0[:, :K_old]), atol=1e-6)
    print(an, 'K stage2', K_old, 'K fixed', K, round(time.time() - t0), flush=True)
    if K == K_old: continue
    rint0 = np.load(f'{prep.W}/stage2_epcs_{an}_rint.npy')
    excl = crossmap.Excl(base, arm.genes)
    lc = np.asarray(arm.loci.chr, dtype=object); lp_ = arm.loci.pos.to_numpy()
    gcols = arm.genes
    cis = engine.cis_mask(lc, lp_, np.asarray(gcols.chr, dtype=object), gcols.start.to_numpy(), gcols.end.to_numpy())
    xm = excl.mask(lc, lp_)
    inter = lc[:, None] != np.asarray(gcols.chr, dtype=object)[None, :]
    for rung in ('R4', 'R5', 'R6a', 'R6b'):
        d = f'{INP2}/{an}/{rung}'; os.makedirs(d, exist_ok=True)
        if rung in ('R6a', 'R6b'):
            src = f'{INP2}/{an}/R5'
            for f in ('G.npy', 'Y.npy', 'C.npy'):
                if os.path.exists(f'{d}/{f}'): os.remove(f'{d}/{f}')
                os.link(f'{src}/{f}', f'{d}/{f}')
            C = np.load(f'{d}/C.npy')
        else:
            ep = rint0 if rung == 'R5' else sc0
            C = prep.covariates(arm, rung, 10, K, ep)
            np.save(f'{d}/Y.npy', prep.residualise(prep.expr_for(arm, rung), C).astype(np.float32))
            np.save(f'{d}/G.npy', prep.residualise(arm.G_raw, C).astype(np.float32))
            np.save(f'{d}/C.npy', C)
        n, q = C.shape[0], C.shape[1] - 1
        L = arm.loci[['id', 'chr', 'pos', 'family', 'kind', 'subfamily', 'arm_maf', 'arm_alt_af', 'hwe_fail', 'hwe_min_p']].copy()
        L.insert(0, 'locus_idx', np.arange(len(L))); L.to_csv(f'{d}/loci.tsv', sep='\t', index=False)
        Gd = arm.genes[['gene_id', 'gene_symbol', 'chr', 'start', 'end', 'strand', 'tss', 'gene_type', 'crossmap_gene_mappability', 'keep_R6a']].copy()
        Gd.insert(0, 'gene_idx', np.arange(len(Gd))); Gd.to_csv(f'{d}/genes.tsv', sep='\t', index=False)
        keepg = np.ones(arm.G, bool) if rung not in ('R6a', 'R6b') else arm.genes.keep_R6a.values.astype(bool)
        trans = ~cis
        if rung == 'R6b':
            trans = trans & ~xm
            np.savez_compressed(f'{d}/excluded_pairs_R6b.npz', packed_mask=np.packbits(xm, axis=1), shape=np.array(xm.shape))
        tt = trans[:, keepg]
        meta = dict(arm=an, rung=rung, n=int(n), q=int(q), df=int(n - 2 - q), n_loci=int(arm.L), n_genes_tested=int(keepg.sum()),
                    n_trans_tests=int(tt.sum()), n_trans_tests_interchr=int((tt & inter[:, keepg]).sum()), G_Y_residualised_on_C=True,
                    K_expr_pcs=int(K), note='stage 2b bundle with K from the re-residualised Buja-Eyuboglu rule', sample_order=list(arm.samples), dtype='float32')
        json.dump(meta, open(f'{d}/meta.json', 'w'), indent=1)
        print(' wrote', an, rung, meta['df'], meta['n_trans_tests'], round(time.time() - t0), flush=True)
