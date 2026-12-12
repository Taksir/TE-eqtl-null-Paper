"""Run time of the revised predictor against the permutation scans, per sample and step.
Predictor: seconds of the mean step (last line of results/stage3b/work/logs/<arm>_<rung>_mean.log, 'seconds N')
plus seconds of the distribution step (results/stage3b/work/<arm>_<rung>_info.json, 'seconds').
Permutations: sum of the per-scan 'seconds' of the main-variant permutation scans in
results/stage2b/per_scan_stage2b.tsv.gz (scan time only, one core; genotype residualisation is not included).
Steps whose mean log has no seconds line (European R0 and R1) are left out.
Writes results/stage4/timing.tsv. Run with 'python3 -I -B scripts/checks/timing.py' from the repository root."""
from pathlib import Path
import json, re
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
R = ROOT/'results'; OUT = R/'stage4'; OUT.mkdir(exist_ok=True)
S = pd.read_csv(R/'stage2b/per_scan_stage2b.tsv.gz', sep='\t')
P = S[(S.kind == 'perm') & (S.variant == 'main')]
rows = []
for info in sorted((R/'stage3b/work').glob('*_info.json')):
    arm, rung = info.name.split('_')[:2]
    log = R/'stage3b/work/logs'/f'{arm}_{rung}_mean.log'
    m = re.match(r'seconds (\d+(?:\.\d+)?)', log.read_text().strip().splitlines()[-1]) if log.exists() else None
    if not m:
        continue
    dist = float(json.loads(info.read_text())['seconds'])
    g = P[(P.arm == arm) & (P.rung == rung)]
    rows.append(dict(arm=arm, rung=rung, predictor_mean_s=float(m.group(1)), predictor_dist_s=round(dist, 1),
                     predictor_total_s=round(float(m.group(1)) + dist, 1), n_perm=len(g),
                     perm_scan_s_per_rep=round(g.seconds.mean(), 2), perm_scan_s_total=round(g.seconds.sum(), 1),
                     ratio_predictor_over_perm=round((float(m.group(1)) + dist) / g.seconds.sum(), 3)))
T = pd.DataFrame(rows)
T.to_csv(OUT/'timing.tsv', sep='\t', index=False)
print(T.to_string())
print('ratio range', T.ratio_predictor_over_perm.min(), T.ratio_predictor_over_perm.max())
