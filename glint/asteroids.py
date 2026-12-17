"""PREREG §4 asteroid removal (method per deviation D1): flag candidates within 2' of any of the
890 bright asteroids (H < 10.5, q < 4 AU) predicted at V < 13, using daily geocentric Horizons
ephemerides interpolated to mid-exposure. Topocentric parallax (< 1' for these objects) and trailing
during the exposure (< 1') fit inside the 2' radius.
Usage: asteroids.py cand.parquet   (adds column 'asteroid' and 'asteroid_ctrl' in place)"""
import glob
import sys

import numpy as np
import pandas as pd

path = sys.argv[1]
D = pd.read_parquet(path)
PL = pd.read_parquet('data/plates.parquet').set_index('plate_id')
files = sorted(glob.glob('data/ast_ephem/*.npz'))
E = [np.load(f) for f in files]
jd0 = E[0]['jd']
assert all(len(e['jd']) == len(jd0) for e in E)
RA = np.stack([e['ra'] for e in E]).astype(float)
DEC = np.stack([e['dec'] for e in E]).astype(float)
V = np.stack([e['V'] for e in E]).astype(float)
print('asteroids', len(E), 'days', len(jd0))


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)


U = unit(RA, DEC)                          # (n_ast, n_days, 3)
cos2 = np.cos(np.radians(2 / 60))
for col in ('asteroid', 'asteroid_ctrl'):
    D[col] = False
sel = D.cand | D.ctrl
for pid, g in D[sel].groupby('plate_id'):
    t = PL.loc[pid, 'jd_mid']
    i = int(np.searchsorted(jd0, t)) - 1
    if i < 0 or i + 1 >= len(jd0):
        continue
    w = (t - jd0[i]) / (jd0[i + 1] - jd0[i])
    u = U[:, i] * (1 - w) + U[:, i + 1] * w
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    vis = (V[:, i] < 13) | (V[:, i + 1] < 13)
    if not vis.any():
        continue
    cu = unit(g.ra_icrs.values, g.dec_icrs.values)
    hit = (cu @ u[vis].T > cos2).any(1)
    D.loc[g.index[hit & g.cand.values], 'asteroid'] = True
    D.loc[g.index[hit & g.ctrl.values], 'asteroid_ctrl'] = True
D.to_parquet(path, index=False)
print('asteroid-flagged: cand', int(D.asteroid.sum()), 'ctrl', int(D.asteroid_ctrl.sum()))
