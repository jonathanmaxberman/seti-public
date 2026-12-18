"""Apply the frozen PREREG_ETZ.md criteria to the target search output.
Usage: analyze_etz.py data/etz_tierB.jsonl data/controls_tierB.jsonl out.json"""
import sys, json, math
from collections import defaultdict
import numpy as np

tgt, ctl, out = sys.argv[1:4]
R, ALPHA = 0.005817, 4.13          # frozen control-tail fit
EXP_SCALE = 1.6


def load(p):
    S, P = [], []
    for l in open(p):
        d = json.loads(l); S.append(d['summary']); P += d['peaks']
    return S, P


St, Pt = load(tgt); Sc, Pc = load(ctl)
n_spec = sum(s['n_good'] for s in St if not s.get('skipped'))
T = 5 * (R * n_spec) ** (1 / ALPHA)
T_exp = 5 + EXP_SCALE * math.log(R * n_spec)


def c12(p):
    return p['sign'] == 1 and 2.0 <= p['fwhm'] <= 5.0 and p['nccd'] == 3


pool = [p for p in Pt + Pc if c12(p)]
by_wl = defaultdict(set)
for p in pool:
    by_wl[round(p['wl'] / 0.025)].add(p['source_id'])


def instrumental(p):
    k = round(p['wl'] / 0.025); others = set()
    for dk in (-2, -1, 0, 1, 2):            # +-0.05 nm
        others |= by_wl.get(k + dk, set())
    others.discard(p['source_id'])
    return len(others) >= 3


cand = [p for p in Pt if c12(p)]
passing = [p for p in cand if p['z'] > T and not instrumental(p)]
between = [p for p in cand if T_exp < p['z'] <= T and not instrumental(p)]
rej_instr = [p for p in cand if p['z'] > T_exp and instrumental(p)]

# repeats: same star, >= 2 distinct visits, same wavelength +-0.05 nm, each passing 1, 2, 4 (any z >= 4.5)
reps = []
bystar = defaultdict(list)
for p in cand:
    if not instrumental(p):
        bystar[p['source_id']].append(p)
for sid, ps in bystar.items():
    ps.sort(key=lambda p: p['wl'])
    for i, a in enumerate(ps):
        grp = [b for b in ps if abs(b['wl'] - a['wl']) <= 0.05]
        if len({b['transit_id'] for b in grp}) >= 2 and a is grp[0]:
            reps.append(dict(source_id=sid, wl=a['wl'], visits=sorted({b['transit_id'] for b in grp}),
                             z=[b['z'] for b in grp], fwhm=[b['fwhm'] for b in grp]))

# chance repeat rate from controls at the same (any z >= 4.5) level, scaled to target stars
cc = defaultdict(list)
for p in Pc:
    if c12(p) and not instrumental(p):     # same filter as the target repeats
        cc[p['source_id']].append(p)
nctl = sum(1 for s in Sc if not s.get('skipped')); ntgt = sum(1 for s in St if not s.get('skipped'))
pairs = sum(len(v) * (len(v) - 1) / 2 for v in cc.values())
ctl_reps = 0
for v in cc.values():
    v.sort(key=lambda p: p['wl'])
    for i in range(len(v)):
        for j in range(i + 1, len(v)):
            if abs(v[i]['wl'] - v[j]['wl']) <= 0.05 and v[i]['transit_id'] != v[j]['transit_id']:
                ctl_reps += 1
res = dict(n_target_stars=len(St), n_processed=ntgt, n_skipped=len(St) - ntgt, n_target_spectra=n_spec,
           T=round(T, 2), T_exp=round(T_exp, 2),
           n_c12=len(cand), n_c12_above_Texp=sum(p['z'] > T_exp for p in cand),
           n_rejected_instrumental=len(rej_instr), passing=passing, between_Texp_and_T=between,
           repeats=reps, n_repeats=len(reps),
           control_repeat_pairs=ctl_reps, expected_chance_repeats=round(ctl_reps * ntgt / nctl, 2),
           top_c12=sorted(cand, key=lambda p: -p['z'])[:15])
json.dump(res, open(out, 'w'), indent=1)
print({k: v for k, v in res.items() if not isinstance(v, list)})
print('passing', len(passing), 'between', len(between), 'repeats', len(reps))
