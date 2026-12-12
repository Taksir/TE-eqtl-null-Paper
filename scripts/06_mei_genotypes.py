#!/usr/bin/env python3
"""Stage 1 step 6: extract Alu/LINE1/SVA records from the phase 3 SV VCF (GRCh37), build dosage matrix for overlap samples.
Usage: 06_mei_genotypes.py RAW_1000G_DIR RESULTS_DIR WORK_DIR   (reads results/samples.tsv)
Kept SVTYPE values: ALU, LINE1, SVA (non-reference insertions, ALT=<INS:ME:*>) and
DEL_ALU, DEL_LINE1, DEL_SVA (deletions of reference elements, ALT = deleted allele).
Dosage = number of non-'0' alleles (ALT allele count). For DEL_* records ALT means the element is ABSENT."""
import sys, gzip, re, json
import numpy as np, pandas as pd
raw, res, work = sys.argv[1:4]
samples = pd.read_csv(f'{res}/samples.tsv', sep='\t')
ids = samples['sample'].tolist(); pop = samples['pop'].values
KEEP = {'ALU':('ALU','INS'),'LINE1':('L1','INS'),'SVA':('SVA','INS'),'DEL_ALU':('ALU','DEL'),'DEL_LINE1':('L1','DEL'),'DEL_SVA':('SVA','DEL')}
def hwe(n_aa, n_ab, n_bb):
    """Wigginton 2005 exact HWE p-value."""
    n = n_aa+n_ab+n_bb
    if n == 0: return np.nan
    nA = 2*n_aa+n_ab; nB = 2*n_bb+n_ab; rare = min(nA,nB); 
    mid = int(rare*(2*n-rare)/(2*n)); 
    if (mid % 2) != (rare % 2): mid += 1
    probs = np.zeros(rare+1); probs[mid] = 1.0
    cur = mid; 
    hom_r = (rare-mid)//2; hom_c = n-mid-hom_r
    for h in range(mid, 1, -2):
        probs[h-2] = probs[h]*h*(h-1)/(4.0*(hom_r+1)*(hom_c+1)); hom_r += 1; hom_c += 1
    hom_r = (rare-mid)//2; hom_c = n-mid-hom_r
    for h in range(mid, rare-1, 2):
        probs[h+2] = probs[h]*4.0*hom_r*hom_c/((h+2.0)*(h+1.0)); hom_r -= 1; hom_c -= 1
    probs /= probs.sum()
    obs = n_ab
    return float(min(1.0, probs[probs <= probs[obs]*(1+1e-12)].sum()))
rows = []; G = []
opener = gzip.open(f'{raw}/svs.genotypes.vcf.gz','rt')
col = None; nrec = 0; skipped_multi = 0
for line in opener:
    if line.startswith('##'): continue
    f = line.rstrip('\n').split('\t')
    if line.startswith('#CHROM'):
        hdr = f; idx = {s:i for i,s in enumerate(hdr)}
        missing = [s for s in ids if s not in idx]; assert not missing, missing
        cols = [idx[s] for s in ids]; continue
    nrec += 1
    info = dict(kv.split('=',1) if '=' in kv else (kv,True) for kv in f[7].split(';'))
    st = info.get('SVTYPE')
    if st not in KEEP: continue
    fam, kind = KEEP[st]
    gts = []
    for c in cols:
        g = f[c].split(':')[0].replace('|','/').split('/')
        if '.' in g: gts.append(-1)
        else:
            if any(a not in ('0','1') for a in g): gts.append(-9)  # multiallelic code, flag
            else: gts.append(sum(a=='1' for a in g))
    gts = np.array(gts, dtype=np.int8)
    if (gts == -9).any(): skipped_multi += 1; gts[gts==-9] = -1
    meinfo = info.get('MEINFO','').split(',')[0]
    if 'SVLEN' in info: ln = abs(int(info['SVLEN'].split(',')[0]))
    elif 'END' in info: ln = int(info['END']) - int(f[1])
    else: ln = np.nan
    rows.append(dict(id=f[2], chr=f[0], pos=int(f[1]), svtype=st, family=fam, kind=kind, subfamily=meinfo,
                     length=ln, ref_len=len(f[3]), alt=f[4], filter=f[6], info_AF_all2504=info.get('AF'), cs=info.get('CS')))
    G.append(gts)
G = np.vstack(G); L = pd.DataFrame(rows)
print('records scanned', nrec, 'kept', len(L))
def stats(g):
    g = g[g >= 0]; n = len(g)
    if n == 0: return np.nan, np.nan, n, (0,0,0)
    c = (int((g==0).sum()), int((g==1).sum()), int((g==2).sum()))
    return (g.sum()/(2*n), n, c)
for p in ['CEU','FIN','GBR','TSI','YRI']:
    m = pop == p; af = []; hp = []; nn = []
    for g in G[:, m]:
        a, n, c = stats(g) if False else (None,None,None)
        gg = g[g>=0]; n = len(gg)
        c = ((gg==0).sum(), (gg==1).sum(), (gg==2).sum())
        af.append(gg.sum()/(2*n) if n else np.nan); hp.append(hwe(*[int(x) for x in c])); nn.append(n)
    L[f'af_{p}'] = af; L[f'hwe_p_{p}'] = hp
for name, m in [('EUR', np.isin(pop, ['CEU','FIN','GBR','TSI'])), ('ALL', np.ones(len(pop), bool))]:
    Gm = G[:, m]; called = (Gm >= 0)
    L[f'af_{name}'] = np.where(called.sum(1) > 0, (np.where(called, Gm, 0).sum(1)) / (2*np.maximum(called.sum(1),1)), np.nan)
    L[f'call_rate_{name}'] = called.mean(1)
L['n_alt_alleles_ALL'] = np.where(G >= 0, G, 0).sum(1)
L['polymorphic'] = (L['af_ALL'] > 0) & (L['af_ALL'] < 1)
L['maf_ALL'] = np.minimum(L.af_ALL, 1-L.af_ALL); L['maf_EUR'] = np.minimum(L.af_EUR, 1-L.af_EUR)
L['n_multiallelic_flag'] = 0
L.to_csv(f'{res}/mei_loci.tsv', sep='\t', index=False, float_format='%.6g')
np.save(f'{work}/mei_dosage.npy', G)                      # loci x samples, int8, -1 = missing
samples[['sample']].to_csv(f'{work}/mei_samples.tsv', sep='\t', index=False)
L[['id']].to_csv(f'{work}/mei_loci_ids.tsv', sep='\t', index=False)
# summary
out = []
out.append(f'VCF records scanned: {nrec}; kept: {len(L)}; records with multiallelic genotype codes set missing: {skipped_multi}')
out.append('Records by SVTYPE:\n' + L.svtype.value_counts().to_string())
out.append('Records by family x kind:\n' + pd.crosstab(L.family, L.kind, margins=True).to_string())
out.append(f'Polymorphic in overlap samples (0<AF<1): {int(L.polymorphic.sum())}')
for lab, mcol in [('pooled overlap (445)','maf_ALL'),('EUR only (4 pops pooled)','maf_EUR')]:
    for thr in (0.01, 0.05):
        sub = L[L[mcol] >= thr]
        t = pd.crosstab(sub.family, sub.kind, margins=True)
        out.append(f'Loci with MAF >= {thr} in {lab}:\n' + t.to_string())
out.append('Call rate (pooled) min / median over polymorphic: %.3f / %.3f' % (L[L.polymorphic].call_rate_ALL.min(), L[L.polymorphic].call_rate_ALL.median()))
out.append('Loci with call_rate_ALL < 0.95: %d' % int((L.call_rate_ALL < 0.95).sum()))
for p in ['CEU','FIN','GBR','TSI','YRI']:
    out.append(f'HWE p<1e-3 in {p} among loci with MAF_pop>=5%%: %d of %d' % (int(((L[f'hwe_p_{p}']<1e-3)&(np.minimum(L[f'af_{p}'],1-L[f'af_{p}'])>=0.05)).sum()), int((np.minimum(L[f'af_{p}'],1-L[f'af_{p}'])>=0.05).sum())))
open(f'{res}/mei_summary.txt','w').write('\n\n'.join(out) + '\n'); print('\n\n'.join(out))
