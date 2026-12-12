"""Independent table audit. No raw-data processing or imports of the original analysis code.
From the author's independent check of the result tables. Writes to results/stage4.
Run with 'python3 -I -B scripts/checks/audit_counts.py' from the repository root.
The empirical tail fractions and post hoc model comparisons are descriptive.
"""
from pathlib import Path
from collections import defaultdict, Counter
import csv, gzip, json, math, sys
import numpy as np
from scipy import stats
import scipy

ROOT=Path(__file__).resolve().parents[2]
R=ROOT/'results'
OUT=R/'stage4'
OUT.mkdir(exist_ok=True)
A,B,C,D,F=[R/s for s in ('stage1','stage2','stage2b','stage3','stage3b')]
TH={'bh':'BH0.05','bonf':'bonferroni','p1e6':'1e-06','p1e8':'1e-08'}
ARMS=['EUR','ALL','YRI']

def read(path):
    op=gzip.open if path.suffix=='.gz' else open
    with op(path,'rt',encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')

def save(name,rows):
    with (OUT/(name+'.tsv')).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,delimiter='\t',fieldnames=list(rows[0]))
        w.writeheader()
        for row in rows:
            w.writerow({k:format(x,'.10g') if isinstance(x,(float,np.floating)) else x for k,x in row.items()})

def near(a,b,rtol=1.1e-5):
    assert math.isclose(float(a),float(b),rel_tol=rtol,abs_tol=1e-10),(a,b)

def key(r):
    return r['arm'],r['rung']

def idx(r):
    return (*key(r),r['threshold'])

def tail(x,k):
    return (1+np.sum(x>=k))/(len(x)+1)

def ci(x):
    k=int((x>0).sum())
    c=stats.binomtest(k,len(x)).proportion_ci(method='exact')
    return k,c.low,c.high

def validate_inputs():
    samples=list(read(A/'samples.tsv'))
    assert len({r['sample'] for r in samples})==len(samples)==445
    pops=Counter(r['pop'] for r in samples)
    genes=[r for r in read(A/'gene_annotation.tsv') if int(r['peer_row'])>=0 and r['chr'] in [str(i) for i in range(1,23)]+['X']]
    kept=[r for r in genes if r['crossmap_gene_mappability'] and float(r['crossmap_gene_mappability'])>=.8]
    assert (len(genes),len(kept))==(23633,19710)
    loci=[r for r in read(A/'mei_loci.tsv') if r['chr'].isdigit() and r['kind']=='INS']
    present={r['id'] for r in loci if float(r['af_ALL'])>.05}
    common={r['id'] for r in loci if float(r['maf_ALL'])>=.05}
    assert present==common and len(common)==2611
    print('Samples',dict(pops),'eligible genes',len(genes),len(kept),'pooled autosomal insertions',len(common))
    Q=defaultdict(list)
    for r in read(C/'locus_quality.tsv'):
        if r['group']=='TE': Q[r['arm']].append(r)
    for a in ARMS:
        with np.load(B/f'matched_{a}.npz',allow_pickle=False) as z:
            assert [r['locus_id'] for r in Q[a]]==list(z['locus_id'])
        assert all(int(r['locus_idx'])==i for i,r in enumerate(Q[a]))
    return Q

def get_scans():
    scans=defaultdict(list)
    compare={}
    for r in read(B/'scan_summary.tsv'):
        if r['variant']!='main': continue
        k=(*key(r),r['kind'])
        scans[k].append(r)
        compare[(*k,int(r['replicate']))]=r
    for k,v in scans.items():
        v.sort(key=lambda r:int(r['replicate']))
        m={'observed':1,'matched':100,'perm':200 if k[0]=='EUR' else 100}[k[-1]]
        assert [int(r['replicate']) for r in v]==list(range(m))
    variants=defaultdict(list)
    n=len(compare)
    for r in read(C/'per_scan_stage2b.tsv.gz'):
        a,g=key(r)
        if r['variant']=='main':
            ref=compare.pop((a,g,r['kind'],int(r['rep'])))
            for col in ['n_tests']+['all_hits_'+t for t in TH]:
                assert int(r[col])==int(ref[col])
        if r['kind'] in ('observed','perm'):
            variants[a,g,r['variant'],r['kind']].append(r)
    assert not compare and n==5423
    print(n,'paired main records agree on number of tests and four hit counts')
    return scans,variants

def variants_table(var):
    out=[]
    for (a,g,v,k),rs in sorted(var.items()):
        if k!='observed' or g not in ('R4','R5','R6a','R6b'):continue
        obs=rs[0]
        perms=var[a,g,v,'perm']
        x=np.array([int(r['all_hits_bh']) for r in perms])
        o=int(obs['all_hits_bh'])
        b=np.array([int(r['all_hits_bonf']) for r in perms])
        hits,lo,hi=ci(b)
        out.append(dict(arm=a,step=g,variant=v,tests=obs['n_tests'],obs_bh=o,perm_bh_mean=x.mean(),
            perm_bh_q975=np.quantile(x,.975),perm_bh_ge_obs=(x>=o).sum(),B=len(x),
            descriptive_bh_plus_one=tail(x,o),obs_bonf=obs['all_hits_bonf'],perm_any_bonf=hits,
            bonf_rate=hits/len(b),ci95_low=lo,ci95_high=hi))
    save('variants',out)

def assess():
    Q=validate_inputs()
    scans,var=get_scans()
    variants_table(var)
    man={key(r):r for r in read(B/'inputs_manifest.tsv')}
    ladder={idx(r):r for r in read(B/'ladder_table.tsv') if r['family']=='all_trans'}
    err={key(r):r for r in read(C/'perm_error_rates.tsv')}
    v1={idx(r):r for r in read(D/'predictions.tsv') if (r['null_type'],r['locus_set'],r['pair_set'])==('perm','all','trans')}
    v2={idx(r):r for r in read(F/'predictions_v2.tsv')}
    comp={idx(r):r for r in read(F/'comparison_v2.tsv')}
    out,fit,maf=[],[],[]
    for a in ARMS:
        low=np.array([float(r['maf'])<.1 for r in Q[a]])
        z={s:np.load(B/f'perlocus_{a}_{s}.npz',allow_pickle=False) for s in ['observed','perm','matched']}
        for aa,g in man:
            if a!=aa: continue
            m=man[a,g]
            obs=scans[a,g,'observed'][0]
            N=int(m['trans_tests'])
            df=int(m['df'])
            assert N==int(obs['n_tests']) and df==int(m['n'])-int(m['q'])-2==int(obs['df'])
            assert int(m['loci'])==len(low)
            perm=scans[a,g,'perm']
            n=len(perm)
            er=err[a,g]
            mn=np.sort([float(r['min_log10p']) for r in var[a,g,'main','perm']])
            logp=mn[math.floor(.05*n)-1]
            near(logp,er['emp_thr_log10p'])
            b=np.array([int(r['all_hits_bonf']) for r in perm])
            hits,lo,hi=ci(b)
            near(hits/n,er['share_ge1_bonf'])
            near(lo,er['share_ge1_bonf_ci_lo'])
            near(hi,er['share_ge1_bonf_ci_hi'])
            assert np.sum(mn<=np.log10(.05/N))==hits
            bh=np.array([int(r['all_hits_bh']) for r in perm])
            o=int(obs['all_hits_bh'])
            crit=stats.t.isf(.025/N,df)
            out.append(dict(arm=a,step=g,n=m['n'],q=m['q'],df=df,loci=m['loci'],genes=m['genes'],tests=N,
                obs_bh=o,perm_mean_bh=bh.mean(),perm_lo=np.quantile(bh,.025),perm_hi=np.quantile(bh,.975),
                perm_bh_ge_obs=(bh>=o).sum(),descriptive_bh_plus_one=tail(bh,o),
                obs_bonf=obs['all_hits_bonf'],B=n,perm_any_bonf=hits,rate=hits/n,
                ci95_low=lo,ci95_high=hi,empirical_threshold_rounded=10**logp,
                bonf_threshold=.05/N,min_abs_partial_r_bonf=crit/np.sqrt(crit**2+df),
                obs_BH_max_per_locus=obs['all_maxlocus_bh'],
                perm_max_locus_mean=np.mean([int(r['all_maxlocus_bh']) for r in perm]),
                perm_max_locus_max=max(int(r['all_maxlocus_bh']) for r in perm)))
            for t,thr in TH.items():
                k=(a,g,thr)
                L=ladder[a,g,t]
                field='all_hits_'+t
                assert int(obs[field])==int(L['observed'])
                for s in z:
                    mat=z[s][g+'_'+t]
                    vals=np.array([int(r[field]) for r in scans[a,g,s]])
                    assert np.array_equal(mat.sum(1),vals)
                    assert np.array_equal(mat.max(1),[int(r['all_maxlocus_'+t]) for r in scans[a,g,s]])
                    if s=='observed':continue
                    near(vals.mean(),L[s+'_mean'])
                    for p,lab in [(.025,'q025'),(.975,'q975')]:
                        near(np.quantile(vals,p),L[s+'_'+lab])
                    if s=='perm':
                        x=vals
                        if t in ('bonf','p1e8'):
                            counts=mat.sum(axis=0)
                            maf.append(dict(arm=a,step=g,threshold=t,loci=len(low),loci_maf_lt_10pct=low.sum(),
                                locus_share=low.mean(),perm_hit_events=counts.sum(),low_maf_hit_events=counts[low].sum(),
                                low_maf_event_share=counts[low].sum()/counts.sum(),
                                distinct_hit_loci=(counts>0).sum(),B=n))
                mu=x.mean()
                assert mu>0
                left,right=np.quantile(x,[.025,.975])
                se=x.std(ddof=1)/np.sqrt(n)
                u,w=float(v1[k]['pred_mean']),float(v2[k]['pred_mean'])
                s=float(v2[k]['pred_mean_se'])
                def passed(v):return int(left<=v<=right)
                for version,v in [('v1',u),('v2',w)]:
                    assert bool(passed(v))==(comp[k][version+'_pass']=='True')
                near(mu,comp[k]['perm_mean'])
                near(x.std(ddof=1),comp[k]['perm_sd'])
                base=.05 if t=='bonf' else N*float(thr) if t!='bh' else None
                fit.append(dict(arm=a,step=g,threshold=t,B=n,perm_mean=mu,perm_sd=x.std(ddof=1),perm_mean_se=se,
                    perm_q025=left,perm_q975=right,v1_pred=u,v2_pred=w,v2_reported_mc_se=s,
                    v2_sd=float(v2[k]['pred_sd']),v2_sd_ratio=float(v2[k]['pred_sd'])/x.std(ddof=1),
                    v1_pass=passed(u),v2_pass=passed(w),zero_pass=passed(0),
                    nominal=base,nominal_pass=passed(base) if base is not None else '',
                    v1_ratio=u/mu,v2_ratio=w/mu,v2_minus_perm=w-mu,
                    v2_closer_than_v1=int(abs(w-mu)<abs(u-mu)),
                    v2_abs_rel_err=abs(w/mu-1),v2_sd_term=v2[k]['sd_dependence_term']))
        for arc in z.values():arc.close()
    assert len(out)==23 and len(fit)==92
    save('scan_audit',out)
    save('model_audit',fit)
    save('maf_breakdown',maf)
    summary=[]
    for a in ARMS:
        for group,steps in [('all',set(r['step'] for r in fit)),('plain',{'R0','R1','R2','R3'}),
                            ('adjusted',{'R4','R5','R6a','R6b'}),('rank_and_filters',{'R5','R6a','R6b'})]:
            x=[r for r in fit if r['arm']==a and r['step'] in steps]
            f=[r for r in x if r['threshold']!='bh']
            summary.append(dict(arm=a,group=group,cells=len(x),v1_pass=sum(r['v1_pass'] for r in x),
                v2_pass=sum(r['v2_pass'] for r in x),zero_pass=sum(r['zero_pass'] for r in x),
                v2_closer=sum(r['v2_closer_than_v1'] for r in x),v2_median_abs_rel_err=np.median([r['v2_abs_rel_err'] for r in x]),
                v2_within_20pct=sum(r['v2_abs_rel_err']<=.2 for r in x),
                fixed_cells=len(f),nominal_pass_fixed=sum(r['nominal_pass'] for r in f),
                v2_pass_fixed=sum(r['v2_pass'] for r in f),
                nominal_closer_fixed=sum(abs(r['nominal']-r['perm_mean'])<abs(r['v2_minus_perm']) for r in f)))
    save('model_summary',summary)
    print('23 main designs and 92 model cells checked against raw replicate counts')
    return man

def trace(man):
    trace=[]
    for a in ARMS[:2]:
        rows=[r for r in read(R/'stage4a/residual_hits.tsv') if key(r)==(a,'R5')]
        def pair(r):return r['locus_id'],r['gene_id']
        assert {pair(r) for r in rows}=={pair(r) for r in read(B/f'hits_{a}_R5.tsv.gz')}
        rows.sort(key=lambda r:float(r['log10p']))
        for g in ('R5','R6a','R6b'):
            N=int(man[a,g]['trans_tests'])
            keep=[r for r in rows if g=='R5' or r['removed_by_mappability' if g=='R6a' else 'removed_R6b']=='False']
            p=10**np.array([float(r['log10p']) for r in keep])
            rank=np.arange(1,len(p)+1)
            ok=rank[p<=.05*rank/N]
            k=max(ok,default=0)
            # Replay on R5 hits only. Compare with full-scan outputs to check that
            # no previously non-significant pair entered later BH lists.
            assert {pair(r) for r in keep[:k]}=={pair(r) for r in read(B/f'hits_{a}_{g}.tsv.gz')}
            for r in rows:
                i=keep.index(r)+1 if r in keep else 0
                trace.append(dict(arm=a,step=g,locus=r['locus_id'],gene=r['gene_symbol'],gene_id=r['gene_id'],
                    gene_type=r['gene_type'],same_chr=r['same_chr'],distance_bp=r['dist_to_gene'],p_approx=10**float(r['log10p']),
                    low_map=r['removed_by_mappability'],crossmap=r['removed_by_crossmap'],tests=N,
                    eligible=int(i>0),rank_in_R5_survivors=i or '',BH_rank_line=.05*i/N if i else '',
                    observed_BH=int(0<i<=k),arms_at_R5=r['arms_with_same_pair_at_rung']))
    save('pair_trace',trace)
    print('R5 hit replay agrees with EUR and ALL R5, R6a and R6b hit lists')

if __name__=='__main__':
    print(sys.version.split()[0],np.__version__,scipy.__version__)
    trace(assess())
