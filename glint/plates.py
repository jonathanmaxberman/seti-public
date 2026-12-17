"""Eligible-plate table and secure-umbra geometric fraction per plate (metadata only).

Writes data/plates.parquet. Columns include window (A/C), eligible flag + reason,
maglim (max plate_mag_lim over solutions, if phot_calib available), and f_geo_umbra /
f_geo_sunlit (fraction of uniform footprint points in secure umbra / secure sunlit at
start, mid and end of exposure)."""
import os
import warnings

import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import get_body
from astropy.time import Time
from matplotlib.path import Path

import shadow

warnings.filterwarnings('ignore')
A0, A1 = 2433239.5, 2435956.5          # 1949-11-19 .. 1957-04-28 (inclusive of that day)
C0, C1 = 2436115.5, 2438030.5          # 1957-10-04 .. 1962-12-31
NPTS = 600
rng = np.random.default_rng(20261211)

e = pd.read_parquet('data/meta_exposure.parquet')
p = pd.read_parquet('data/meta_plate.parquet')
s = pd.read_parquet('data/meta_solution.parquet')

e1 = e.sort_values('exposure_num').groupby('plate_id').first().reset_index()
d = p.merge(e1, on='plate_id', how='left')
d['window'] = np.where(d.jd_start.between(A0, A1 + 1), 'A', np.where(d.jd_start.between(C0, C1 + 1), 'C', '-'))

reason = pd.Series('', index=d.index)
def flag(mask, why):
    global reason
    reason = reason.where(~(mask & (reason == '')), why)
flag(d.window == '-', 'window')
flag(d.numexp != 1, 'multi-exposure')
flag(~d.prism.isin(['', 'None', 'nan']) & d.prism.notna(), 'prism')
flag(~d.plate_id.isin(s.plate_id), 'no-solution')
flag(d.plate_id.map(s.groupby('plate_id').pixel_scale.max()).fillna(99) > 5.0, 'pixel>5"')
flag(d.exptime.isna() | (d.exptime <= 0), 'no-exptime')
flag(d.flag_time.isin(['U', 'M']) | d.ut_start.str.endswith('00:00:00'), 'no-time')
flag(~np.isfinite(d.jd_end) | ~np.isfinite(d.jd_mid) | (d.jd_end <= d.jd_start), 'no-end-time')
if os.path.exists('data/meta_photcalib.parquet'):
    pc = pd.read_parquet('data/meta_photcalib.parquet')
    ml = pc.groupby('plate_id').plate_mag_lim.max().rename('maglim')
    d = d.merge(ml, on='plate_id', how='left')
    flag(~np.isfinite(d.maglim), 'no-maglim')
d['reason'] = reason
d['eligible'] = d.reason == ''
print(d.groupby('window').eligible.sum(), '\n', d.reason.value_counts())


def footprint_points(poly_str, n):
    v = np.array(poly_str.split()[2:], float).reshape(-1, 2)
    vv = shadow._unit(v[:, 0], v[:, 1]).mean(0)
    ra0, dec0 = np.arctan2(vv[1], vv[0]), np.arcsin(vv[2] / np.linalg.norm(vv))
    ra, dec = np.radians(v[:, 0]), np.radians(v[:, 1])
    # gnomonic projection about (ra0, dec0)
    cosc = np.sin(dec0) * np.sin(dec) + np.cos(dec0) * np.cos(dec) * np.cos(ra - ra0)
    x = np.cos(dec) * np.sin(ra - ra0) / cosc
    y = (np.cos(dec0) * np.sin(dec) - np.sin(dec0) * np.cos(dec) * np.cos(ra - ra0)) / cosc
    path = Path(np.c_[x, y])
    m = n * 3
    px = rng.uniform(x.min(), x.max(), m)
    py = rng.uniform(y.min(), y.max(), m)
    ins = path.contains_points(np.c_[px, py])
    px, py = px[ins][:n], py[ins][:n]
    rho = np.hypot(px, py)
    c = np.arctan(rho)
    dec_p = np.arcsin(np.cos(c) * np.sin(dec0) + np.where(rho > 0, py * np.sin(c) * np.cos(dec0) / np.where(rho > 0, rho, 1), 0))
    ra_p = ra0 + np.arctan2(px * np.sin(c), rho * np.cos(dec0) * np.cos(c) - py * np.sin(dec0) * np.sin(c))
    return np.degrees(ra_p) % 360, np.degrees(dec_p)


# coarse prefilter: plate centre within 30 deg of the geocentric antisolar point at mid-exposure
el = d[d.eligible].copy()
tm = Time(el.jd_mid.values, format='jd', scale='utc')
sun = get_body('sun', tm)
anti_ra = (sun.ra.deg + 180) % 360
anti_dec = -sun.dec.deg
cen = s.groupby('plate_id')[['ra_icrs', 'dec_icrs']].first()
c = cen.loc[el.plate_id]
cosd = (np.sin(np.radians(c.dec_icrs.values)) * np.sin(np.radians(anti_dec)) +
        np.cos(np.radians(c.dec_icrs.values)) * np.cos(np.radians(anti_dec)) * np.cos(np.radians(c.ra_icrs.values - anti_ra)))
el['sep_anti'] = np.degrees(np.arccos(np.clip(cosd, -1, 1)))
near = el[el.sep_anti < 30]
print('eligible', len(el), 'within 30 deg of antisolar point', len(near))

rows = []
sol_by_plate = s.groupby('plate_id')
for r in near.itertuples():
    pts = [footprint_points(ps, NPTS // max(1, len(g))) for ps in sol_by_plate.get_group(r.plate_id).stc_polygon
           for g in [sol_by_plate.get_group(r.plate_id)]]
    ra = np.concatenate([q[0] for q in pts]); dec = np.concatenate([q[1] for q in pts])
    states = []
    for col in ('jd_start', 'jd_mid', 'jd_end'):
        o, sv = shadow.site_and_sun(r.site_longitude, r.site_latitude, r.site_elevation, Time(getattr(r, col), format='jd', scale='utc'))
        states.append(shadow.classify(ra, dec, o, sv)[0])
    st = np.array(states)
    rows.append(dict(plate_id=r.plate_id, n_pts=len(ra), f_geo_umbra=np.mean((st == 2).all(0)),
                     f_geo_sunlit=np.mean((st == 0).all(0)), f_mid_umbra=np.mean(st[1] == 2)))
g = pd.DataFrame(rows)
d = d.merge(el[['plate_id', 'sep_anti']], on='plate_id', how='left').merge(g, on='plate_id', how='left')
for c_ in ('f_geo_umbra', 'f_mid_umbra'):
    d[c_] = d[c_].where(d[c_].notna() | ~d.eligible, 0.0)
for c_ in d.columns:
    if d[c_].dtype == object:
        d[c_] = d[c_].astype(str)
d.to_parquet('data/plates.parquet', index=False)
for w in 'AC':
    x = d[(d.window == w) & d.eligible]
    print(w, 'eligible', len(x), 'with >=1% secure umbra', (x.f_geo_umbra >= 0.01).sum(),
          'sum f_umbra', round(x.f_geo_umbra.sum(), 1))
