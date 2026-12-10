#!/usr/bin/env python3
"""Stage 1 step 12: variance explained by PCs (independent numpy check of plink2 --pca) and PC-vs-population summary.
Usage: 12_pc_variance.py WORK_DIR RESULTS_DIR"""
import sys, os, subprocess
import numpy as np, pandas as pd
work, res = sys.argv[1:3]
raw = f'{work}/snp/common_pruned_A'
if not os.path.exists(raw + '.raw'):
    subprocess.run(['plink2','--pfile',f'{work}/snp/common_pruned','--export','A','--memory','3000','--out',raw], check=True, capture_output=True)
X = pd.read_csv(raw + '.raw', sep='\t', usecols=lambda c: True)
iid = X['IID'].values; G = X.iloc[:, 6:].values.astype(np.float32)
S = pd.read_csv(f'{res}/samples.tsv', sep='\t').set_index('sample').loc[iid]
out = []
sets = {'ALL': np.ones(len(iid), bool), 'EUR': (S.superpop=='EUR').values, 'YRI': (S['pop']=='YRI').values}
tab = []
for k, m in sets.items():
    g = G[m]; p = np.nanmean(g, 0)/2; keep = (np.minimum(p, 1-p) >= 0.05)
    g = g[:, keep]; p = p[keep]; g = np.where(np.isnan(g), 2*p, g)
    z = (g - 2*p) / np.sqrt(2*p*(1-p))
    s = np.linalg.svd(z, compute_uv=False); ev = s**2; frac = ev/ev.sum()
    pl = pd.read_csv(f'{res}/pcs_{k}.eigenval', header=None)[0].values
    ev_p = pd.read_csv(f'{res}/pcs_{k}.eigenvec', sep='\t')
    out.append(f'[{k}] samples {m.sum()}, SNPs used {keep.sum()}; plink2 eigenval[1:3]={pl[:3].round(3).tolist()}; numpy eigenval[1:3]/M*N ratio check: {(ev[:3]/pl[:3]).round(3).tolist()} (constant ratio expected)')
    out.append(f'  variance fraction PC1..PC10 (numpy, full spectrum of standardised genotype matrix): ' + ', '.join(f'{x:.4f}' for x in frac[:10]))
    out.append(f'  cumulative PC1-5: {frac[:5].sum():.4f}; PC1-10: {frac[:10].sum():.4f}; PC1-20: {frac[:20].sum():.4f}')
    for i, f in enumerate(frac[:20]): tab.append(dict(set=k, pc=i+1, eigenvalue_plink2=pl[i], variance_fraction=f))
    pc = ev_p.set_index('#IID'); pc = pc.loc[S.index[m]]
    pc['pop'] = S['pop'].values[m]
    out.append(f'  mean PC1/PC2 by population:\n' + pc.groupby('pop')[['PC1','PC2']].mean().round(4).to_string())
pd.DataFrame(tab).to_csv(f'{res}/pc_variance_explained.tsv', sep='\t', index=False, float_format='%.6g')
open(f'{res}/pc_summary.txt','w').write('\n'.join(out)+'\n'); print('\n'.join(out))
