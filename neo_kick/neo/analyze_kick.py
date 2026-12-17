"""Threshold, flags, gates and sensitivity from res/*.json (PREREG_kick.md)."""
import json, glob, os, math
import numpy as np
from scipy.stats import binom

HERE = os.path.dirname(os.path.abspath(__file__))
R = [json.load(open(f)) for f in glob.glob(f'{HERE}/res/*.json')]
ok = [r for r in R if r.get('status') == 'ok']
cal = [r for r in ok if r['split'] == 'cal']; test = [r for r in ok if r['split'] == 'test']
out = {}
out['n_total'] = len(R); out['n_ok'] = len(ok)
out['status_counts'] = {s: sum(r.get('status') == s for r in R) for s in sorted({r.get('status') for r in R})}
out['G2_fit_success'] = len(ok) / len(R)
g1 = [e for r in R for e in r.get('g1_relerr', [])]
out['G1_relerr'] = g1; out['G1_pass'] = bool(g1) and max(g1) < 0.05
T = float(np.percentile([r['D'] for r in cal], 99))
out['T'] = T
flags = sorted([r for r in test if r['D'] > T], key=lambda r: -r['D'])
out['n_test'] = len(test); out['n_flag'] = len(flags); out['expected'] = 0.01 * len(test)
out['p_excess'] = float(binom.sf(len(flags) - 1, len(test), 0.01))
out['flags'] = [dict(pdes=r['pdes'], spkid=r['spkid'], D=r['D'], tb_jd=r['tb'] + 2451545, dv_cms=r['dv_cms'],
                     earthlike=r['earthlike'], nobs=r['nobs'], rchi2=r['rchi2']) for r in flags]
sizes = sorted({float(k) for r in ok for k in r['inj']})


def dv90(r):
    for s in sizes:
        v = r['inj'][repr(s) if repr(s) in r['inj'] else str(s)]
        if np.mean(np.array(v) > T) >= 0.9:
            return s
    return math.inf


for r in test:
    r['dv90'] = dv90(r)
for grp, sel in (('all', test), ('earthlike', [r for r in test if r['earthlike']]),
                 ('other', [r for r in test if not r['earthlike']])):
    d = np.array([r['dv90'] for r in sel])
    out[f'dv90_{grp}'] = dict(n=len(sel), median=float(np.median(d)),
                              frac={str(s): float(np.mean(d <= s)) for s in sizes})
out['D_cal_percentiles'] = {p: float(np.percentile([r['D'] for r in cal], p)) for p in (50, 90, 95, 99)}
out['D_test_percentiles'] = {p: float(np.percentile([r['D'] for r in test], p)) for p in (50, 90, 95, 99)}
json.dump(out, open(f'{HERE}/../results/kick_summary.json', 'w'), indent=1)
with open(f'{HERE}/../results/kick_objects.csv', 'w') as f:
    f.write('pdes,spkid,split,earthlike,nobs,rchi2,A2,D,tb_jd,dv_cms,dv90_cms\n')
    for r in sorted(ok, key=lambda r: -r['D']):
        f.write(f"{r['pdes']},{r['spkid']},{r['split']},{r['earthlike']},{r['nobs']},{r['rchi2']:.3f},"
                f"{r['A2']:.3e},{r['D']:.2f},{r['tb'] + 2451545:.1f},{r['dv_cms']:.4g},{r.get('dv90', '')}\n")
print(json.dumps({k: v for k, v in out.items() if k not in ('G1_relerr',)}, indent=1))
