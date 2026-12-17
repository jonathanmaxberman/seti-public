"""Post-hoc vetting step 5: moving blends (not in PREREG.md; added 2026-12-10 after seeing that survivors
brighten gradually and lie at low Galactic latitude). Rule fixed before running on any star:
- CatWISE2020 sources within 20" of the star's 2015.4 position (CatWISE epoch). The star itself is the
  nearest CatWISE source within 3"; it is excluded.
- A neighbour counts if W1_nb <= W1_star + 3 (>= 6% of the star's flux).
- The star moves (Gaia proper motion); neighbours are taken as fixed. At each NEOWISE visit epoch the
  star-neighbour separation is computed.
- Moving blend (approaching) if some counted neighbour has min separation <= 8" over 2014-2024 and the
  separation shrinks by >= 1" between the first and last visit. 'Receding' is the mirror case.
Applied to all flagged stars and to two control sets of unflagged test stars: random, and matched to the
flags in |b| and W1. Usage: movblend.py   Writes results/movblend.csv.
"""
import os
import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(7)
S = pd.read_parquet(f'{HERE}/results/stats.parquet')
F = pd.read_csv(f'{HERE}/results/flags.csv', index_col=0)
t = Table.read(f'{HERE}/data/gcns_w1.ecsv').to_pandas()
v = pd.read_parquet(f'{HERE}/data/visits.parquet')

test = S[(S['split'] == 'test') & ~S.index.isin(F.index)].copy()
test['absb'] = np.abs(SkyCoord(test['ra'].values * u.deg, test['dec'].values * u.deg).galactic.b.deg)
fl = S.loc[F.index].copy()
fl['absb'] = np.abs(SkyCoord(fl['ra'].values * u.deg, fl['dec'].values * u.deg).galactic.b.deg)
rand = test.sample(1000, random_state=7)
# matched: for each flag, 5 unflagged test stars nearest in (|b|/5 deg, W1/0.5 mag)
X = np.c_[test['absb'] / 5, test['w1mpro_pm_wise'] / 0.5]
used, match = set(), []
for _, r in fl.iterrows():
    d = np.hypot(X[:, 0] - r['absb'] / 5, X[:, 1] - r['w1mpro_pm_wise'] / 0.5)
    k = 0
    for i in np.argsort(d):
        if test.index[i] not in used:
            used.add(test.index[i]); match.append(test.index[i]); k += 1
            if k == 5:
                break
groups = [('flag', fl.index), ('random', rand.index), ('matched', pd.Index(match))]
ids = np.unique(np.concatenate([g[1].values for g in groups]))

dt = 2015.4 - 2016.0
ra0, de0 = t['ra'].values[ids], t['dec'].values[ids]
pmra, pmde = np.nan_to_num(t['pmra'].values[ids]), np.nan_to_num(t['pmdec'].values[ids])
up = Table(dict(gidx=ids.astype(np.int64), ra=ra0 + pmra / 3.6e6 * dt / np.cos(np.radians(de0)),
                dec=de0 + pmde / 3.6e6 * dt))
irsa = pyvo.dal.TAPService('https://irsa.ipac.caltech.edu/TAP')
job = irsa.submit_job("SELECT u.gidx, p.ra, p.dec, p.w1mpro, p.w2mpro FROM TAP_UPLOAD.up AS u, catwise_2020 AS p "
                      f"WHERE CONTAINS(POINT('ICRS', p.ra, p.dec), CIRCLE('ICRS', u.ra, u.dec, {20 / 3600})) = 1",
                      uploads={'up': up}, maxrec=5_000_000)
job.run(); job.wait(phases=['COMPLETED', 'ERROR', 'ABORTED'], timeout=7200)
cw = job.fetch_result().to_table().to_pandas()
print(len(ids), 'stars,', len(cw), 'CatWISE rows', flush=True)

upd = up.to_pandas().set_index('gidx')
out = []
for gi in ids:
    c = cw[cw['gidx'] == gi]
    r0 = upd.loc[gi]
    dx = (c['ra'].values - r0['ra']) * np.cos(np.radians(r0['dec'])) * 3600
    dy = (c['dec'].values - r0['dec']) * 3600
    d0 = np.hypot(dx, dy)
    rec = dict(gidx=int(gi), n_cw=len(c))
    if len(c) == 0 or d0.min() > 3:
        rec['self'] = False; out.append(rec); continue
    me = np.argmin(d0); w1s = c['w1mpro'].values[me]
    nb = np.ones(len(c), bool); nb[me] = False
    nb &= np.nan_to_num(c['w1mpro'].values, nan=99) <= w1s + 3
    mj = v.loc[v['gidx'] == gi, 'mjd'].values
    yrs = (np.sort(mj) - 57170.0) / 365.25
    i = int(np.searchsorted(ids, gi))
    sx = pmra[i] / 1000 * yrs; sy = pmde[i] / 1000 * yrs          # star offset from 2015.4 position, arcsec
    best = None
    for j in np.where(nb)[0]:
        sep = np.hypot(dx[j] - sx, dy[j] - sy)
        cand = dict(dmin=float(sep.min()), dfirst=float(sep[0]), dlast=float(sep[-1]),
                    dw1=float(c['w1mpro'].values[j] - w1s))
        if best is None or cand['dmin'] < best['dmin']:
            best = cand
    rec.update(self=True, w1_cw=float(w1s), pm=float(np.hypot(pmra[i], pmde[i])), n_nb=int(nb.sum()))
    if best:
        rec.update(best)
        ch = best['dlast'] - best['dfirst']
        rec['movblend'] = ('approaching' if best['dmin'] <= 8 and ch <= -1 else
                           'receding' if best['dmin'] <= 8 and ch >= 1 else
                           'static' if best['dmin'] <= 8 else 'none')
    else:
        rec['movblend'] = 'none'
    out.append(rec)
M = pd.DataFrame(out).set_index('gidx')
for name, idx in groups:
    M.loc[M.index.isin(idx), 'g_' + name] = True
M.to_csv(f'{HERE}/results/movblend.csv')
for name, idx in groups:
    sub = M.loc[M.index.intersection(idx)]
    print(name, len(sub), sub['movblend'].value_counts(normalize=True).round(3).to_dict())
