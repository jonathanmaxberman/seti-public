"""Turn per-plate unmatched-source files into a candidate table.

Usage: candidates.py srcdir out.parquet
- natmag_est for multi-solution plates: assign each source to the solution whose footprint
  polygon contains it (nearest centre if none) and apply that solution's curve.
- Own Gaia DR3 check (data/gaia_g14, propagated to the window's mean epoch): a source is
  'gaia_clear' if no Gaia star with G < natmag_est + GDM lies within RMATCH arcsec, and
  'bright_clear' if no Gaia star with G < 6 lies within 10 arcmin.
- Quality cuts as in PREREG §4. All rows are kept with boolean columns; 'cand' is the AND."""
import glob
import os
import sys

import numpy as np
import pandas as pd
from matplotlib.path import Path
from scipy.spatial import cKDTree

RMATCH = 20.0       # arcsec
GDM = 2.5
MAGCAP = 12.0
DM = 1.0


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


def chord(arcsec):
    return 2 * np.sin(np.radians(arcsec / 3600) / 2)


_gaia = {}


def gaia_tree(epoch):
    if epoch not in _gaia:
        g = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob('data/gaia_g14/*.parquet'))], ignore_index=True)
        dt = epoch - 2016.0
        pmra = np.nan_to_num(g.pmra.values.astype(float)) / 3.6e6   # deg/yr (pmra includes cos dec)
        pmdec = np.nan_to_num(g.pmdec.values.astype(float)) / 3.6e6
        dec = g.dec.values + pmdec * dt
        ra = g.ra.values + pmra * dt / np.cos(np.radians(g.dec.values))
        _gaia[epoch] = (cKDTree(unit(ra, dec)), g.phot_g_mean_mag.values.astype(float))
    return _gaia[epoch]


def assign_solution(d, sol):
    if len(sol) == 1:
        return np.full(len(d), sol.solution_num.iloc[0])
    out = np.full(len(d), -1)
    for r in sol.itertuples():
        v = np.array(r.stc_polygon.split()[2:], float).reshape(-1, 2)
        ra0 = v[0, 0]
        x = ((v[:, 0] - ra0 + 180) % 360 - 180) * np.cos(np.radians(v[:, 1].mean()))
        px = ((d.ra_icrs.values - ra0 + 180) % 360 - 180) * np.cos(np.radians(v[:, 1].mean()))
        ins = Path(np.c_[x, v[:, 1]]).contains_points(np.c_[px, d.dec_icrs.values]) & (out < 0)
        out[ins] = r.solution_num
    miss = out < 0
    if miss.any():
        cu = unit(sol.ra_icrs.values, sol.dec_icrs.values)
        du = unit(d.ra_icrs.values[miss], d.dec_icrs.values[miss])
        out[miss] = sol.solution_num.values[np.argmax(du @ cu.T, axis=1)]
    return out


def main():
    srcdir, outp = sys.argv[1], sys.argv[2]
    pl = pd.read_parquet('data/plates.parquet').set_index('plate_id')
    so = pd.read_parquet('data/meta_solution.parquet')
    sog = so.groupby('plate_id')
    parts = []
    for f in sorted(glob.glob(f'{srcdir}/*.parquet')):
        pid = int(os.path.basename(f)[:-8])
        d = pd.read_parquet(f)
        if d.empty:
            continue
        cfile = f'{srcdir}/curves/{pid}.csv'
        if d.natmag_est.isna().all() and os.path.exists(cfile) and pid in sog.groups:
            cc = pd.read_csv(cfile)
            sn = assign_solution(d, sog.get_group(pid))
            est = np.full(len(d), np.nan)
            for s_, c in cc.groupby('solution_num'):
                c = c.sort_values('plate_mag')
                m = sn == s_
                est[m] = np.interp(d.mag_auto.values[m], c.plate_mag.values, np.maximum.accumulate(c.natmag.values))
            d['natmag_est'] = est
        p = pl.loc[pid]
        d['window'] = p.window
        d['maglim'] = p.maglim
        d['year'] = 2000.0 + (p.jd_mid - 2451545.0) / 365.25
        parts.append(d)
    d = pd.concat(parts, ignore_index=True)
    d['c_bright'] = d.natmag_est <= np.minimum(d.maglim - DM, MAGCAP)
    d['c_quality'] = (d.sextractor_flags == 0) & (d.annular_bin <= 8) & (d.flag_clean == 1)
    d['is_ctrl'] = (d.model_prediction < 0.8) & (d.source_id % 10 == 0)   # artefact control set (PREREG §4b)
    d['gaia_clear'] = False
    d['bright_clear'] = False
    d['gaia_nearest'] = np.nan
    for w, ep in (('A', 1953.5), ('C', 1960.0)):
        idx = np.where((d.window == w) & d.c_bright & d.c_quality)[0]
        if not len(idx):
            continue
        tree, G = gaia_tree(ep)
        u = unit(d.ra_icrs.values[idx], d.dec_icrs.values[idx])
        hits = tree.query_ball_point(u, chord(RMATCH))
        bh = tree.query_ball_point(u, chord(600.0))
        dist, _ = tree.query(u, k=1)
        clear = np.array([not np.any(G[h] < m + GDM) for h, m in zip(hits, d.natmag_est.values[idx])])
        bclear = np.array([not np.any(G[h] < 6) for h in bh])
        d.loc[d.index[idx], 'gaia_clear'] = clear
        d.loc[d.index[idx], 'bright_clear'] = bclear
        d.loc[d.index[idx], 'gaia_nearest'] = np.degrees(2 * np.arcsin(dist / 2)) * 3600
    d['stage1'] = d.c_bright & d.c_quality & d.gaia_clear & d.bright_clear
    d['cand1'] = d.stage1 & (d.model_prediction >= 0.8)
    d['ctrl1'] = d.stage1 & d.is_ctrl
    d.to_parquet(outp, index=False)
    print('rows', len(d), 'bright', int(d.c_bright.sum()), '+quality', int((d.c_bright & d.c_quality).sum()),
          'stage1 cand', int(d.cand1.sum()), 'stage1 ctrl', int(d.ctrl1.sum()),
          'plates', d.plate_id.nunique())


if __name__ == '__main__':
    main()
