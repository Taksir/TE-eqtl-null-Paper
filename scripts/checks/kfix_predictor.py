"""YRI predictor check at the corrected number of expression PCs (K=13 in place of 17).
Compares the analytical predictions from results/stage3b/work_kfix (scripts/66_run_queue.sh with
TEQ_INPUTS=stage2b_inputs TEQ_V2_WORK=work_kfix) with the K=13 permutation counts saved in
results/stage2b/per_scan_stage2b.tsv.gz (variant kfix). The K=17 rows repeat the same comparison
for the saved predictions, so the two can be read side by side. Same rules as model_audit in
audit_counts.py: a prediction passes when it lies inside the central 95% of the permutation counts.
Writes results/stage4/kfix_model.tsv and kfix_model_summary.tsv. Descriptive, post hoc.
Run with 'python3 -I -B scripts/checks/kfix_predictor.py' from the repository root.
"""
from pathlib import Path
import csv, gzip
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / 'results'
OUT = R / 'stage4'
OUT.mkdir(exist_ok=True)
TH = {'bh': 'BH0.05', 'bonf': 'bonferroni', 'p1e6': '1e-06', 'p1e8': '1e-08'}
RUNGS = ['R4', 'R5', 'R6a', 'R6b']


def read(path):
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rt', encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')


def save(name, rows):
    with (OUT / (name + '.tsv')).open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, delimiter='\t', fieldnames=list(rows[0]))
        w.writeheader()
        for row in rows:
            w.writerow({k: format(x, '.10g') if isinstance(x, (float, np.floating)) else x for k, x in row.items()})


perm = {}
for r in read(R / 'stage2b' / 'per_scan_stage2b.tsv.gz'):
    if r['arm'] == 'YRI' and r['kind'] == 'perm' and r['variant'] in ('main', 'kfix') and r['rung'] in RUNGS:
        perm.setdefault((r['variant'], r['rung']), []).append(r)
for k, v in perm.items():
    assert sorted(int(r['rep']) for r in v) == list(range(100)), k
    K = {int(float(r['K'])) for r in v if r['K'] not in ('', 'nan')}
    print(k, 'permutations', len(v), 'K', K)

pred = {'main': {}, 'kfix': {}}
for r in read(R / 'stage3b' / 'predictions_v2.tsv'):
    if r['arm'] == 'YRI' and r['rung'] in RUNGS:
        pred['main'][r['rung'], r['threshold']] = r
for g in RUNGS:
    for r in read(R / 'stage3b' / 'work_kfix' / f'YRI_{g}_pred.tsv'):
        pred['kfix'][g, r['threshold']] = r

rows = []
for variant, K in (('main', 17), ('kfix', 13)):
    for g in RUNGS:
        ps = perm[variant, g]
        N = int(ps[0]['n_tests'])
        assert all(int(r['n_tests']) == N for r in ps)
        for t, thr in TH.items():
            x = np.array([int(r['all_hits_' + t]) for r in ps])
            mu = x.mean()
            lo, hi = np.quantile(x, [.025, .975])
            p = pred[variant][g, thr]
            assert int(p['n_tests']) == N, (variant, g, t, p['n_tests'], N)
            w = float(p['pred_mean'])
            base = .05 if t == 'bonf' else (N * float(thr) if t != 'bh' else None)
            inside = lambda v: int(lo <= v <= hi)
            rows.append(dict(K=K, step=g, threshold=t, B=len(x), tests=N, perm_mean=mu,
                             perm_sd=x.std(ddof=1), perm_q025=lo, perm_q975=hi,
                             pred=w, pred_mc_se=float(p['pred_mean_se']), pred_sd=float(p['pred_sd']),
                             ratio=w / mu if mu > 0 else '', abs_rel_err=abs(w / mu - 1) if mu > 0 else '',
                             pred_pass=inside(w), zero_pass=inside(0),
                             nominal=base if base is not None else '',
                             nominal_pass=inside(base) if base is not None else '',
                             nominal_closer=int(abs(base - mu) < abs(w - mu)) if base is not None else ''))
save('kfix_model', rows)

summary = []
for K in (17, 13):
    x = [r for r in rows if r['K'] == K]
    f = [r for r in x if r['threshold'] != 'bh']
    e = [r['abs_rel_err'] for r in x if r['abs_rel_err'] != '']
    summary.append(dict(K=K, cells=len(x), pred_pass=sum(r['pred_pass'] for r in x),
                        zero_pass=sum(r['zero_pass'] for r in x),
                        median_abs_rel_err=float(np.median(e)), within_20pct=sum(v <= .2 for v in e),
                        fixed_cells=len(f), nominal_pass_fixed=sum(r['nominal_pass'] for r in f),
                        pred_pass_fixed=sum(r['pred_pass'] for r in f),
                        nominal_closer_fixed=sum(r['nominal_closer'] for r in f)))
save('kfix_model_summary', summary)
for s in summary:
    print(s)
