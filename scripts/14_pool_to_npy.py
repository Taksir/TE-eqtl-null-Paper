#!/usr/bin/env python3
"""Stage 1 step 14: read data/work/snp/pool.pgen with Pgenlib and write pool_dosage.npy (SNPs x 445, int8 ALT dosage, -9->-1).
Sample order = pool.psam = samples.tsv order (checked). Usage: 14_pool_to_npy.py WORK_DIR RESULTS_DIR"""
import sys, os
import numpy as np, pandas as pd, pgenlib as pg
work, res = sys.argv[1:3]
out = f'{work}/pool_dosage.npy'
if os.path.exists(out): sys.exit(0)
psam = pd.read_csv(f'{work}/snp/pool.psam', sep='\t')['#IID'].tolist()
assert psam == pd.read_csv(f'{res}/samples.tsv', sep='\t')['sample'].tolist()
ids = pd.read_csv(f'{work}/pool_ids.tsv', sep='\t')['id'].tolist()
pv = pg.PgenReader(f'{work}/snp/pool.pgen'.encode())
n = pv.get_variant_ct(); assert n == len(ids), (n, len(ids))
M = np.lib.format.open_memmap(out + '.tmp.npy', mode='w+', dtype=np.int8, shape=(n, len(psam)))
a = np.empty(len(psam), dtype=np.int8)
for i in range(n):
    pv.read(i, a); M[i] = a
M.flush(); del M; os.replace(out + '.tmp.npy', out)
