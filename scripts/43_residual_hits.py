#!/usr/bin/env python3
"""Stage 4a task C: characterise BH hits of the observed TE scans at R3, R4, R5, R6a (each arm).
Usage: 43_residual_hits.py ROOT. Output results/stage4a/residual_hits.tsv and residual_hits_summary.txt
removed_by_mappability: gene has keep_R6a == 0 (mappability < 0.8 or missing), i.e. the pair is outside R6a/R6b.
removed_by_crossmap: pair is in the R6b exclusion mask (gene has nonzero cross-mappability, either direction, with a v12 gene whose
body lies within 1 Mb of the locus position); computed here from the stage 2 resource with the same definition as src/stage2/crossmap.py.
removed_R6b = either. crossmap_via_genes lists the nearby genes (symbol) that carry the cross-mappability link."""
import sys, os
ROOT = sys.argv[1]
sys.path.insert(0, ROOT + '/src')
import numpy as np, pandas as pd
from stage2 import prep, crossmap
A = pd.read_csv(f'{ROOT}/results/stage1/gene_annotation.tsv', sep='\t', dtype={'chr': str})
S, npairs = crossmap.load_pairs(A)
S = S.tocsr()
gidx = {g: i for i, g in enumerate(A.gene_id)}
gchr = A.chr.to_numpy(); gs = A.start.to_numpy(); ge = A.end.to_numpy(); gsym = A.gene_symbol.to_numpy()
T = pd.read_csv(f'{ROOT}/results/stage4a/gene_te_content.tsv', sep='\t', dtype={'chr': str}).set_index('gene_id')
rows = []
for arm in ('EUR', 'ALL', 'YRI'):
    loci = pd.read_csv(f'{ROOT}/data/work/stage2_inputs/{arm}/R5/loci.tsv', sep='\t', dtype={'chr': str}).set_index('id')
    genes = pd.read_csv(f'{ROOT}/data/work/stage2_inputs/{arm}/R5/genes.tsv', sep='\t').set_index('gene_id')
    for rung in ('R3', 'R4', 'R5', 'R6a'):
        H = pd.read_csv(f'{ROOT}/results/stage2/hits_{arm}_{rung}.tsv.gz', sep='\t', dtype={'locus_chr': str, 'gene_chr': str})
        for h in H.itertuples():
            L = loci.loc[h.locus_id]; g = genes.loc[h.gene_id]; t = T.loc[h.gene_id]
            same = h.locus_chr == h.gene_chr
            dist = max(g.start - h.locus_pos, 0, h.locus_pos - g.end) if same else np.nan
            # cross-mappability exclusion
            gi = gidx[h.gene_id]
            via = []
            nb = set(S.indices[S.indptr[gi]:S.indptr[gi + 1]])
            c = np.where(gchr == h.locus_chr)[0]
            d = np.maximum(gs[c] - h.locus_pos, 0) + np.maximum(h.locus_pos - ge[c], 0)
            near = c[d <= prep.CIS_WIN]
            via = [gsym[j] for j in near if j in nb]
            fam = h.family
            col = {'ALU': 'exon_ALU', 'L1': 'exon_L1', 'SVA': 'exon_SVA'}[fam]
            ycol = {'ALU': 'exon_YALU', 'L1': 'exon_YL1', 'SVA': 'exon_YSVA'}[fam]
            rows.append(dict(arm=arm, rung=rung, locus_id=h.locus_id, family=fam, kind=h.kind, subfamily=L.subfamily, locus_chr=h.locus_chr, locus_pos=h.locus_pos,
                             arm_maf=L.arm_maf, hwe_fail=int(L.hwe_fail), gene_id=h.gene_id, gene_symbol=h.gene_symbol, gene_type=g.gene_type, gene_chr=h.gene_chr,
                             same_chr=bool(same), dist_to_gene=dist, gene_mappability=g.crossmap_gene_mappability, r=h.r, log10p=h.log10p,
                             removed_by_mappability=bool(g.keep_R6a == 0), removed_by_crossmap=bool(len(via) > 0), removed_R6b=bool(g.keep_R6a == 0 or len(via) > 0),
                             crossmap_via_genes=';'.join(via),
                             gene_exon_len=t.exon_len, gene_exon_ALU=t.exon_ALU, gene_exon_L1=t.exon_L1, gene_exon_SVA=t.exon_SVA, gene_exon_any_TE=t.exon_ANY,
                             gene_exon_own_family=t[col], gene_exon_own_family_young=t[ycol], gene_exon_own_family_frac=t[col] / t.exon_len))
R = pd.DataFrame(rows)
R['hits_of_locus_in_arm_rung'] = R.groupby(['arm', 'rung', 'locus_id']).gene_id.transform('size')
R['hits_of_gene_in_arm_rung'] = R.groupby(['arm', 'rung', 'gene_id']).locus_id.transform('size')
pairs_arms = R.groupby(['rung', 'locus_id', 'gene_id']).arm.agg(lambda s: ','.join(sorted(set(s))))
R['arms_with_same_pair_at_rung'] = [pairs_arms[(r, l, g)] for r, l, g in zip(R.rung, R.locus_id, R.gene_id)]
R['n_arms_same_pair_at_rung'] = R.arms_with_same_pair_at_rung.str.count(',') + 1
R['same_chr_within_5Mb'] = R.same_chr & (R.dist_to_gene <= 5_000_000)
R.to_csv(f'{ROOT}/results/stage4a/residual_hits.tsv', sep='\t', index=False, float_format='%.6g')
o = []
for (arm, rung), d in R.groupby(['arm', 'rung']):
    o.append(f'{arm} {rung}: pairs={len(d)} loci={d.locus_id.nunique()} genes={d.gene_id.nunique()} INS={int((d.kind=="INS").sum())} DEL={int((d.kind=="DEL").sum())} '
             f'ALU={int((d.family=="ALU").sum())} L1={int((d.family=="L1").sum())} SVA={int((d.family=="SVA").sum())} hwe_fail_pairs={int(d.hwe_fail.sum())} '
             f'same_chr={int(d.same_chr.sum())} same_chr_within5Mb={int(d.same_chr_within_5Mb.sum())} '
             f'removed_by_mappability={int(d.removed_by_mappability.sum())} removed_by_crossmap={int(d.removed_by_crossmap.sum())} '
             f'removed_by_both={int((d.removed_by_mappability & d.removed_by_crossmap).sum())} removed_R6b_any={int(d.removed_R6b.sum())} '
             f'max_hits_per_locus={d.hits_of_locus_in_arm_rung.max()} max_hits_per_gene={d.hits_of_gene_in_arm_rung.max()} '
             f'own_family_exonic>0={int((d.gene_exon_own_family>0).sum())} pairs_in_>1_arm={int((d.n_arms_same_pair_at_rung>1).sum())} '
             f'maf_median={d.arm_maf.median():.3f}')
o.append('')
o.append(f'distinct across arms and rungs R3-R6a: pairs={R[["locus_id","gene_id"]].drop_duplicates().shape[0]} loci={R.locus_id.nunique()} genes={R.gene_id.nunique()}')
o.append(f'cross-mappability resource: {npairs} nonzero directed gene pairs after id matching')
open(f'{ROOT}/results/stage4a/residual_hits_summary.txt', 'w').write('\n'.join(o) + '\n')
print('\n'.join(o))
