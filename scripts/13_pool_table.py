#!/usr/bin/env python3
"""Stage 1 step 13: per-population ALT allele frequency table for the SNP pool, and SNP count summary.
Usage: 13_pool_table.py WORK_DIR RESULTS_DIR"""
import sys, glob, re
import numpy as np, pandas as pd
work, res = sys.argv[1:3]; W = f'{work}/snp'
pops = ['ALL','EUR','CEU','FIN','GBR','TSI','YRI']
T = None
for p in pops:
    a = pd.read_csv(f'{W}/pool_freq_{p}.afreq', sep='\t')
    a = a.rename(columns={'#CHROM':'chr','ALT_FREQS':f'alt_freq_{p}','OBS_CT':f'n_alleles_{p}'})
    keep = ['chr','ID','REF','ALT',f'alt_freq_{p}',f'n_alleles_{p}'] if T is None else ['ID',f'alt_freq_{p}']
    T = a[keep] if T is None else T.merge(a[keep], on='ID')
T['pos'] = T.ID.str.split(':').str[1].astype(int)
T = T.rename(columns={'ID':'id'})
T.to_csv(f'{work}/pool_freq.tsv.gz', sep='\t', index=False, float_format='%.5g')
T[['id']].to_csv(f'{work}/pool_ids.tsv', sep='\t', index=False)
m = np.minimum(T.alt_freq_ALL, 1-T.alt_freq_ALL)
tot = 0; per = {}
for f in glob.glob(f'{W}/chr*.import.log'):
    txt = open(f).read().replace('\r','\n'); c = int(re.search(r'chr(\d+)\.import', f).group(1))
    per[c] = int(re.search(r'(\d+) variants remaining after main filters', txt).group(1))
npruned = sum(sum(1 for _ in open(f)) for f in glob.glob(f'{W}/chr*.prune.prune.in'))
L = [f'Biallelic ACGT SNPs with minor allele count >= 5 in the 445 overlap samples (all chromosomes, step 4 output chrN.all): {sum(per.values())}',
     'per chromosome: ' + ', '.join(f'chr{c}={per[c]}' for c in sorted(per)),
     f'Pool (random thin, keep prob 0.15, seed 20261210): {len(T)} SNPs; chromosomes: {T.chr.nunique()}',
     f'Pool MAF (445) bins: <1%: {int((m<0.01).sum())}; 1-5%: {int(((m>=0.01)&(m<0.05)).sum())}; 5-10%: {int(((m>=0.05)&(m<0.1)).sum())}; 10-30%: {int(((m>=0.1)&(m<0.3)).sum())}; 30-50%: {int((m>=0.3).sum())}',
     f'Pool SNPs with MAF>=5% (445): {int((m>=0.05).sum())}; >=1%: {int((m>=0.01).sum())}',
     f'LD-pruned common SNPs (MAF>=5% in 445, excl. long-range LD regions, indep-pairwise 200kb 1 0.1), sum over chr prune.in: {npruned}']
open(f'{res}/snp_summary.txt','w').write('\n'.join(L)+'\n'); print('\n'.join(L))
