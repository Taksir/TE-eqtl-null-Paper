#!/usr/bin/env python3
"""Stage 2 step 20: shared input bundles for every arm and rung, BE expression-PC counts, inputs manifest.
Usage: python3 -I 20_inputs.py   (run from anywhere; paths from TEQ_ROOT or default)"""
import os, sys, json, time
sys.path.insert(0, os.environ.get('TEQ_ROOT', os.path.dirname(os.path.dirname(os.path.abspath(__file__)))) + '/src')
os.environ.setdefault('OMP_NUM_THREADS', '3'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '3')
import numpy as np, pandas as pd
from stage2 import prep, engine, crossmap

t0 = time.time()
base = prep.Base()
os.makedirs(prep.INP, exist_ok=True); os.makedirs(prep.R2D, exist_ok=True)
man = []
for arm_name in prep.ARMS:
    arm = prep.Arm(base, arm_name)
    print(arm_name, 'n', arm.n, 'loci', arm.L, 'genes', arm.G, round(time.time() - t0), flush=True)
    sc_log, tab, Krule = prep.be_for(arm, 'log')
    K = min(Krule, prep.K_CAP)
    sc_rint, _, _ = prep.be_for(arm, 'rint')
    tab['K_rule'] = Krule; tab['K_used'] = K
    tab.to_csv(f'{prep.R2D}/expression_pcs_{arm_name}.tsv', sep='\t', index=False)
    print(' K rule', Krule, 'used', K, round(time.time() - t0), flush=True)
    np.save(f'{prep.W}/stage2_epcs_{arm_name}_log.npy', sc_log); np.save(f'{prep.W}/stage2_epcs_{arm_name}_rint.npy', sc_rint)
    excl = crossmap.Excl(base, arm.genes)
    lc = np.asarray(arm.loci.chr, dtype=object); lp_ = arm.loci.pos.to_numpy()
    gcols = arm.genes
    cis = engine.cis_mask(lc, lp_, np.asarray(gcols.chr, dtype=object), gcols.start.to_numpy(), gcols.end.to_numpy())
    xm = excl.mask(lc, lp_)
    inter = lc[:, None] != np.asarray(gcols.chr, dtype=object)[None, :]
    print(' crossmap excl pairs', int(xm.sum()), 'cis pairs', int(cis.sum()), round(time.time() - t0), flush=True)
    for rung in prep.rungs_for(arm_name):
        d = f'{prep.INP}/{arm_name}/{rung}'; os.makedirs(d, exist_ok=True)
        if rung in ('R6a', 'R6b'):
            src = f'{prep.INP}/{arm_name}/R5'
            for f in ('G.npy', 'Y.npy', 'C.npy'):
                if os.path.exists(f'{d}/{f}'): os.remove(f'{d}/{f}')
                os.link(f'{src}/{f}', f'{d}/{f}')
            C = np.load(f'{d}/C.npy')
        else:
            ep = sc_rint if rung == 'R5' else sc_log
            C = prep.covariates(arm, rung, 10, K, ep)
            Y = prep.expr_for(arm, rung)
            np.save(f'{d}/Y.npy', prep.residualise(Y, C).astype(np.float32))
            np.save(f'{d}/G.npy', prep.residualise(arm.G_raw, C).astype(np.float32))
            np.save(f'{d}/C.npy', C)
        n, q = C.shape[0], C.shape[1] - 1
        df = n - 2 - q
        L = arm.loci[['id', 'chr', 'pos', 'family', 'kind', 'subfamily', 'arm_maf', 'arm_alt_af', 'hwe_fail', 'hwe_min_p']].copy()
        L.insert(0, 'locus_idx', np.arange(len(L))); L.to_csv(f'{d}/loci.tsv', sep='\t', index=False)
        Gd = arm.genes[['gene_id', 'gene_symbol', 'chr', 'start', 'end', 'strand', 'tss', 'gene_type', 'crossmap_gene_mappability', 'keep_R6a']].copy()
        Gd.insert(0, 'gene_idx', np.arange(len(Gd))); Gd.to_csv(f'{d}/genes.tsv', sep='\t', index=False)
        keepg = np.ones(arm.G, bool) if rung not in ('R6a', 'R6b') else arm.genes.keep_R6a.values.astype(bool)
        trans = ~cis
        extra = {}
        if rung == 'R6b':
            trans = trans & ~xm
            np.savez_compressed(f'{d}/excluded_pairs_R6b.npz', packed_mask=np.packbits(xm, axis=1), shape=np.array(xm.shape),
                                note=np.array('np.unpackbits(packed_mask,axis=1)[:, :shape[1]].astype(bool); True = pair dropped by R6b; rows=loci.tsv, cols=genes.tsv (all arm genes, before the R6a keep flag)'))
            extra['n_excluded_pairs_R6b_all_genes'] = int(xm.sum())
        tt = trans[:, keepg]
        meta = dict(arm=arm_name, rung=rung, n=int(n), q=int(q), df=int(df), n_loci=int(arm.L), n_genes_file=int(arm.G), n_genes_tested=int(keepg.sum()),
                    n_trans_tests=int(tt.sum()), n_trans_tests_interchr=int((tt & inter[:, keepg]).sum()),
                    G_Y_residualised_on_C=True, standardised=False, covariate_columns_with_intercept=int(C.shape[1]),
                    trans_rule='same chromosome and distance from locus pos to gene interval <= 1 Mb is NOT trans; rebuild from chr/pos/start/end in loci.tsv and genes.tsv',
                    gene_keep_column='keep_R6a in genes.tsv (applies to R6a and R6b only)',
                    ancestry_pcs=10 if rung not in ('R0', 'R1', 'R2') else 0, K_expr_pcs=int(K) if rung in ('R4', 'R5', 'R6a', 'R6b') else 0,
                    sample_order=list(arm.samples), dtype='float32', **extra)
        json.dump(meta, open(f'{d}/meta.json', 'w'), indent=1)
        man.append(dict(arm=arm_name, rung=rung, n=n, q=q, df=df, loci=arm.L, genes=int(keepg.sum()), trans_tests=meta['n_trans_tests'],
                        trans_tests_interchr=meta['n_trans_tests_interchr'], K=meta['K_expr_pcs']))
        print(' wrote', arm_name, rung, df, meta['n_trans_tests'], round(time.time() - t0), flush=True)
pd.DataFrame(man).to_csv(f'{prep.R2D}/inputs_manifest.tsv', sep='\t', index=False)
open(f'{prep.INP}/DONE', 'w').write('done\n')
print('DONE', round(time.time() - t0))
