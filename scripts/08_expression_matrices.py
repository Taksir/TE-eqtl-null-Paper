#!/usr/bin/env python3
"""Stage 1 step 8: build expression matrices (overlap samples) and gene annotation.
Usage: 08_expression_matrices.py RAW_DIR RESULTS_DIR WORK_DIR
Outputs (work): expr_peer.npy (genes x 445, float32; Geuvadis PEER-normalised), expr_peer_genes.tsv,
  expr_rpkm.npy / expr_count.npy (53934 genes x 445, selected run per sample, float32), expr_all_genes.tsv, expr_samples.tsv
Outputs (results): gene_annotation.tsv, expression_qc.txt, run_choice_check.tsv; adds gene_count_total to samples.tsv"""
import sys, re, gzip
import numpy as np, pandas as pd
from scipy.stats import spearmanr
raw, res, work = sys.argv[1:4]
S = pd.read_csv(f'{res}/samples.tsv', sep='\t'); ids = S['sample'].tolist()
S0 = pd.read_csv(f'{res}/samples_all462.tsv', sep='\t')
out = []
# --- GENCODE v12 genes
recs = []
for l in gzip.open(f'{raw}/gencode/gencode.v12.annotation.gtf.gz','rt'):
    if l[0]=='#': continue
    f = l.rstrip('\n').split('\t')
    if f[2] != 'gene': continue
    at = dict(re.findall(r'(\w+) "([^"]*)"', f[8]))
    recs.append(dict(gene_id=at['gene_id'], gene_symbol=at.get('gene_name'), chr=f[0].replace('chr',''), start=int(f[3]), end=int(f[4]),
                     strand=f[6], gene_type=at.get('gene_type'), gene_status=at.get('gene_status')))
ga = pd.DataFrame(recs); ga['tss'] = np.where(ga.strand=='+', ga.start, ga.end); ga['gene_id_nover'] = ga.gene_id.str.split('.').str[0]
out.append(f'GENCODE v12 gene records: {len(ga)}; unique ids {ga.gene_id.nunique()}; unique unversioned ids {ga.gene_id_nover.nunique()}')
# --- matrices
P = pd.read_csv(f'{raw}/geuvadis/GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz', sep='\t')
R = pd.read_csv(f'{raw}/geuvadis/GD660.GeneQuantRPKM.txt.gz', sep='\t').set_index('TargetID')
C = pd.read_csv(f'{raw}/geuvadis/GD660.GeneQuantCount.txt.gz', sep='\t').set_index('TargetID')
assert (R.index == C.index).all() and list(R.columns) == list(C.columns); R = R.drop(columns=['Gene_Symbol','Chr','Coord']); C = C.drop(columns=['Gene_Symbol','Chr','Coord'])
# run choice: sdrf run (assay) per individual; check against the replicate whose RPKM correlates best with the PEER matrix
Pi = P.set_index('TargetID'); cols = [c for c in R.columns if c not in ('Gene_Symbol','Chr','Coord')]; indiv = pd.Series([c.split('.')[0] for c in cols], index=cols)
chk = []
Rp = R.loc[Pi.index]
for i, g in indiv.groupby(indiv):
    cs = list(g.index)
    if len(cs) < 2 or i not in Pi.columns: continue
    r = [spearmanr(Rp[c].values, Pi[i].values)[0] for c in cs]
    sd = S0.set_index('sample').loc[i, 'assay_name']
    chk.append(dict(sample=i, n_runs=len(cs), sdrf_run=sd, best_corr_run=cs[int(np.argmax(r))], sdrf_rho=r[cs.index(sd)], max_rho=max(r)))
chk = pd.DataFrame(chk); chk.to_csv(f'{res}/run_choice_check.tsv', sep='\t', index=False, float_format='%.4f')
out.append(f'GD660 columns: {len(cols)} runs of {indiv.nunique()} individuals; individuals with >1 run: {len(chk)}')
out.append(f'Of those, sdrf run == run with highest Spearman rho to the GD462 PEER column: {int((chk.sdrf_run==chk.best_corr_run).sum())} of {len(chk)}')
runs = S['assay_name'].tolist(); assert all(r in R.columns for r in runs)
Rm = R[runs].values.astype(np.float32); Cm = C[runs].values.astype(np.float32)
np.save(f'{work}/expr_rpkm.npy', Rm); np.save(f'{work}/expr_count.npy', Cm)
pd.DataFrame({'gene_id': R.index}).to_csv(f'{work}/expr_all_genes.tsv', sep='\t', index=False)
S['gene_count_total'] = np.round(Cm.sum(0)).astype('int64')
S.to_csv(f'{res}/samples.tsv', sep='\t', index=False)
S[['sample','assay_name']].to_csv(f'{work}/expr_samples.tsv', sep='\t', index=False)
Pm = Pi[ids].values.astype(np.float32); np.save(f'{work}/expr_peer.npy', Pm)
pd.DataFrame({'gene_id': Pi.index}).to_csv(f'{work}/expr_peer_genes.tsv', sep='\t', index=False)
# --- Geuvadis expression filter: 0 counts in >50% of samples removed (README). Reproduce on the 462 unique runs and on the 445.
runs462 = S0['assay_name'].tolist()
C462 = C[runs462].values
zero462 = (C462 == 0).mean(1) > 0.5
zero445 = (Cm == 0).mean(1) > 0.5
inP = R.index.isin(Pi.index)
out.append(f'Genes in GD660 (all GENCODE v12): {len(R)}; in published PEER matrix GD462: {int(inP.sum())}')
out.append(f'Genes with zero count in >50% of the 462 sdrf runs (README rule): kept {int((~zero462).sum())}; removed {int(zero462.sum())}')
out.append(f'  of the published GD462 genes, passing that rule on 462 runs: {int((~zero462 & inP).sum())}; published genes failing: {int((zero462 & inP).sum())}; non-published passing: {int((~zero462 & ~inP).sum())}')
out.append(f'Genes with zero count in >50% of the 445 overlap runs: kept {int((~zero445).sum())}')
out.append(f'  published GD462 genes that pass in the 445: {int((~zero445 & inP).sum())}')
# --- annotation
A = pd.DataFrame({'gene_id': R.index}).merge(ga, on='gene_id', how='left')
A['gene_symbol'] = A.gene_symbol
A['in_GD462_peer'] = A.gene_id.isin(Pi.index)
A['pass_geuvadis_filter_462'] = ~zero462
A['pass_geuvadis_filter_445'] = ~zero445
A['peer_row'] = -1; A.loc[A.in_GD462_peer, 'peer_row'] = [Pi.index.get_loc(g) for g in A.gene_id[A.in_GD462_peer]]
A['all_row'] = np.arange(len(A))
A['mean_rpkm_445'] = Rm.mean(1)
# coordinate check against the Coord column of the matrix
Pc = P[['TargetID','Chr','Coord']].rename(columns={'TargetID':'gene_id','Chr':'chr_matrix','Coord':'coord_matrix'})
A = A.merge(Pc, on='gene_id', how='left')
sub = A[A.in_GD462_peer]
out.append(f'Genes missing from GTF join: {int(A.gene_type.isna().sum())}')
out.append(f'GD462 genes: matrix Coord == GTF TSS: {int((sub.coord_matrix==sub.tss).sum())} of {len(sub)}; chr agrees: {int((sub.chr_matrix.astype(str)==sub.chr.astype(str)).sum())}')
A.to_csv(f'{res}/gene_annotation.tsv', sep='\t', index=False)
out.append('Gene type, all GENCODE v12 genes in GD660:\n' + A.gene_type.value_counts().to_string())
out.append('Gene type, GD462 published (PEER) genes:\n' + A[A.in_GD462_peer].gene_type.value_counts().to_string())
out.append('Gene chromosome, GD462 genes:\n' + A[A.in_GD462_peer].chr.value_counts().to_string())
out.append('PEER matrix value summary (445 samples): min %.3f max %.3f; negative entries %d of %d' % (Pm.min(), Pm.max(), int((Pm<0).sum()), Pm.size))
out.append('Gene count total per sample (445): min %.0f median %.0f max %.0f' % (S.gene_count_total.min(), S.gene_count_total.median(), S.gene_count_total.max()))
open(f'{res}/expression_qc.txt','w').write('\n\n'.join(out)+'\n'); print('\n\n'.join(out))
