"""Vet flagged objects (PREREG_kick.md, steps 1-4). Usage: vet.py  (reads results/kick_summary.json)"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from fitorb import load, Model, EPH
from kick import analyze, elements_to_state, states

summ = json.load(open(f'{HERE}/../results/kick_summary.json'))
T = summ['T']


def setup(sp):
    orb = json.load(open(f'{HERE}/el/{sp}.json'))
    el = {e['name']: float(e['value']) for e in orb['elements']}
    t0 = float(orb['epoch']) - 2451545.0
    x0 = elements_to_state(el['a'], el['e'], el['i'], el['om'], el['w'], el['ma'], t0)
    obs = load(f'{HERE}/obs/{sp}.json')
    tm = float(np.round(np.median(obs['tdb'])))
    x0 = list(states(Model(obs, t0, ()), np.array(x0), np.array([tm]))[0])
    return obs, x0, tm


def apparitions(t, gap=120):
    order = np.argsort(t); lab = np.zeros(len(t), int); k = 0
    for a, b in zip(order[:-1], order[1:]):
        if t[b] - t[a] > gap:
            k += 1
        lab[b] = k
    return lab


report = []
for f in summ['flags']:
    sp = f['spkid']; obs, x0, tm = setup(sp)
    base, ctx = analyze(obs, x0, tm)
    tb = base['tb']; t = obs['tdb']
    v = dict(pdes=f['pdes'], D=base['D'], tb_jd=tb + 2451545, dv_cms=base['dv_cms'], steps={})
    lab = apparitions(t)
    far = (t - tb) * (tm - tb) <= 0
    far_apps = sorted(set(lab[far])); napp = lab.max() + 1
    v['n_apparitions'] = int(napp); v['far_side_apparitions'] = [int(a) for a in far_apps]
    # 1 edge apparition
    explained = None
    if len(far_apps) == 1 and far_apps[0] in (0, napp - 1):
        use = lab != far_apps[0]
        r1, _ = analyze(obs, x0, tm, use=use)
        v['steps']['1_drop_edge_apparition'] = r1['D']
        if r1['D'] is None or r1['D'] <= T:
            explained = 'edge apparition (possible mislinkage or catalogue bias)'
    # 2 single station
    if not explained:
        drops = {}
        for st in sorted(set(obs['stn'])):
            use = obs['stn'] != st
            if use.sum() < 20:
                continue
            r2, _ = analyze(obs, x0, tm, use=use)
            drops[st] = r2['D']
        v['steps']['2_drop_station'] = drops
        bad = [st for st, d in drops.items() if d is None or d <= T]
        if bad:
            explained = f'single station {bad}'
    # 3 close approach within 30 d of tb
    if not explained:
        m = ctx['m']; tt = np.arange(tb - 30, tb + 31, 1.0)
        S = states(m, ctx['res']['x'], tt)
        E = np.array([[EPH.get_particle('earth', x).x, EPH.get_particle('earth', x).y, EPH.get_particle('earth', x).z]
                      for x in tt])
        dmin = float(np.linalg.norm(S[:, :3] - E, axis=1).min())
        v['steps']['3_min_earth_dist_au'] = dmin
        if dmin < 0.05:
            explained = f'close approach {dmin:.3f} au'
    # 4 natural push A1, A2, A3
    if not explained:
        r4, _ = analyze(obs, x0, tm, ng=('A1', 'A2', 'A3'))
        v['steps']['4_A1A2A3'] = r4['D']
        if r4['D'] is None or r4['D'] <= T:
            explained = 'natural push (A1/A3)'
    v['verdict'] = explained or 'UNEXPLAINED'
    print(json.dumps(v, default=float), flush=True)
    report.append(v)
json.dump(report, open(f'{HERE}/../results/kick_vetting.json', 'w'), indent=1, default=float)
