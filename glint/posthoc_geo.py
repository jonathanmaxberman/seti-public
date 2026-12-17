"""POST HOC (not pre-registered; written after the pre-registered null calibration failed).

Same shadow statistic as analysis.py, but the expected umbra share f_p comes from points spread
uniformly over the solution footprints (dist from centre limited to the same radius as the
candidates' 99th percentile on that plate, a stand-in for annular_bin <= 8), classified at
start/mid/end exactly like the candidates. Also reports the artefact-control check and the
+/-12 h placebo under this f_p.
Usage: posthoc_geo.py data/cand_A_shadow.parquet"""
import json
import sys

import numpy as np
import pandas as pd

sys.argv = [sys.argv[0], sys.argv[1], 'none']
import analysis as A   # noqa: E402

rng = np.random.default_rng(7)
SO = pd.read_parquet('data/meta_solution.parquet')


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


def footprint_points(pid, n=3000):
    from matplotlib.path import Path
    out_ra, out_dec = [], []
    for r in SO[SO.plate_id == pid].itertuples():
        v = np.array(r.stc_polygon.split()[2:], float).reshape(-1, 2)
        ra0 = v[0, 0]
        cd = np.cos(np.radians(v[:, 1].mean()))
        X = ((v[:, 0] - ra0 + 180) % 360 - 180) * cd
        Y = v[:, 1]
        px = rng.uniform(X.min(), X.max(), n * 3)
        py = rng.uniform(Y.min(), Y.max(), n * 3)
        ins = Path(np.c_[X, Y]).contains_points(np.c_[px, py])
        px, py = px[ins][:n], py[ins][:n]
        out_ra.append((ra0 + px / cd) % 360)
        out_dec.append(py)
    return np.concatenate(out_ra), np.concatenate(out_dec)


def terms(sub, maps, **kw):
    rows = []
    for pid, g in sub.groupby('plate_id'):
        if pid not in maps:
            continue
        um, sl = A.classify3(pid, g.ra_icrs.values, g.dec_icrs.values, **kw)
        mra, mdec = maps[pid]
        su, ss = A.classify3(pid, mra, mdec, **kw)
        if su.sum() + ss.sum() == 0:
            continue
        rows.append(dict(plate_id=pid, n=int(um.sum() + sl.sum()), k=int(um.sum()),
                         f=su.sum() / (su.sum() + ss.sum()), n_cand_plate=len(g)))
    return pd.DataFrame(rows)


D = A.D
sp = A.PL[A.PL.eligible & (A.PL.window == 'A') & (A.PL.f_geo_umbra >= 0.01)].index
maps = {}
for pid in sp:
    ra, dec = footprint_points(pid)
    g = D[(D.plate_id == pid) & (D.cand | D.ctrl)]
    if len(g):   # restrict to the radius occupied by real sources (proxy for annular_bin <= 8)
        c = unit(SO[SO.plate_id == pid].ra_icrs.mean(), SO[SO.plate_id == pid].dec_icrs.mean())[0]
        rmax = np.percentile(np.degrees(np.arccos(np.clip(unit(g.ra_icrs.values, g.dec_icrs.values) @ c, -1, 1))), 99)
        keep = np.degrees(np.arccos(np.clip(unit(ra, dec) @ c, -1, 1))) <= rmax
        ra, dec = ra[keep], dec[keep]
    maps[pid] = (ra, dec)
C = D[D.cand & D.plate_id.isin(sp)]
K = D[D.ctrl & D.plate_id.isin(sp)]
ta = terms(C, maps)
low = set(ta[ta.n_cand_plate <= 50].plate_id)
out = {'NOTE': 'post hoc, not pre-registered',
       'cand_S_all': A.shadow_stat(ta, boot=2000),
       'cand_S_low': A.shadow_stat(ta[ta.plate_id.isin(low)], boot=2000),
       'ctrl_all': A.shadow_stat(terms(K, maps), boot=2000)}
for sh in (12.0, -12.0):
    out[f'placebo_{sh:+.0f}h_S_all'] = A.shadow_stat(terms(C, maps, shift_h=sh), boot=1000)
    out[f'placebo_{sh:+.0f}h_S_low'] = A.shadow_stat(terms(C[C.plate_id.isin(low)], maps, shift_h=sh), boot=1000)
    out[f'placebo_{sh:+.0f}h_ctrl'] = A.shadow_stat(terms(K, maps, shift_h=sh), boot=1000)
for R in (20000.0, 80000.0):
    out[f'R_{int(R)}km_S_low'] = A.shadow_stat(terms(C[C.plate_id.isin(low)], maps, R=R), boot=1000)
    out[f'R_{int(R)}km_ctrl'] = A.shadow_stat(terms(K, maps, R=R), boot=1000)
json.dump(out, open('results/shadow_posthoc_geo.json', 'w'), indent=1, default=float)
for k, v in out.items():
    if isinstance(v, dict):
        print(k, {x: v.get(x) for x in ('n_plates', 'N_secure', 'N_umbra_obs', 'E_umbra', 'R', 'R_ci95', 'p_two_sided')})
