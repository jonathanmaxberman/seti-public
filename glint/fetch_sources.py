"""Plate-by-plate pull of Gaia-unmatched sources brighter than (plate limit - 1).

APPLAUSE leaves natmag empty for unmatched sources, so each plate's phot_calib_curve
(final iteration per solution: mag_auto -> natmag, verified to reproduce natmag_plate to
0.001 mag) is used to turn the brightness cut into a mag_auto threshold, applied server-side
via a join to applause_dr4.source. natmag_est is then computed locally per solution.

Usage: fetch_sources.py plates.csv outdir [workers]
plates.csv needs columns plate_id, maglim. One parquet per plate in outdir/ (resumable);
outdir/curves/ keeps the curves; failures go to outdir/failed.txt; per-plate counts of all
sources and of Gaia-matched sources with natmag < maglim-1 go to outdir/counts.csv."""
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import pandas as pd
import requests

import aq

DM = 1.0          # brightness cut: natmag <= min(maglim - DM, MAGCAP)
MAGCAP = 12.0
# main run: server-side quality cuts; artefact-like rows (model_prediction < 0.8) kept 1 in 10
SLIM = os.environ.get('GLINT_SLIM', '0') == '1'
SLIM_SQL = (' AND sc.sextractor_flags = 0 AND sc.annular_bin <= 8 AND s.flag_clean = 1'
            ' AND (sc.model_prediction >= 0.8 OR MOD(sc.source_id, 10) = 0)')
PAD = 0.3         # extra server-side margin in mag_auto so the local cut is exact
SC = ('sc.source_id, sc.plate_id, sc.process_id, sc.solution_num, sc.ra_icrs, sc.dec_icrs, '
      'sc.model_prediction, sc.sextractor_flags, sc.dist_edge, sc.dist_center, sc.annular_bin, sc.nn_dist, '
      'sc.gaiaedr3_neighbors, sc.ecl_lat, sc.gal_lat')
S = 's.mag_auto, s.magerr_auto, s.flux_max, s.elongation, s.flux_radius, s.isoarea, s.flag_clean, s.flag_rim, s.background'


def one(pid, lim, outdir):
    out = f'{outdir}/{pid}.parquet'
    if os.path.exists(out):
        return pid, 'skip', 0
    s = requests.Session()
    err = ''
    for attempt in range(4):
        try:
            cc = aq.query('SELECT solution_num, iteration, plate_mag, natmag FROM applause_dr4.phot_calib_curve '
                          f'WHERE plate_id = {pid}', session=s)
            cc = cc[cc.iteration == cc.groupby('solution_num').iteration.transform('max')]
            if cc.empty:
                raise RuntimeError('no calibration curve')
            thr = {}
            for sn, c in cc.groupby('solution_num'):
                c = c.sort_values('plate_mag')
                nm = np.maximum.accumulate(c.natmag.values)     # enforce monotonic
                thr[sn] = float(np.interp(min(lim - DM, MAGCAP) if SLIM else lim - DM, nm, c.plate_mag.values))
            tmax = max(thr.values()) + PAD
            d = aq.query(f'SELECT {SC}, {S} FROM applause_dr4.source_calib AS sc '
                         'JOIN applause_dr4.source AS s ON s.source_id = sc.source_id '
                         f'WHERE sc.plate_id = {pid} AND s.plate_id = {pid} AND sc.gaiaedr3_id IS NULL '
                         f'AND s.mag_auto < {tmax:.3f}' + (SLIM_SQL if SLIM else ''), session=s)
            # unmatched sources carry solution_num 0; single-solution plates use that curve,
            # multi-solution plates are resolved later by footprint (analysis step)
            est = np.full(len(d), np.nan)
            if cc.solution_num.nunique() == 1:
                c = cc.sort_values('plate_mag')
                est = np.interp(d.mag_auto.values, c.plate_mag.values, np.maximum.accumulate(c.natmag.values))
            d['natmag_est'] = est
            c1 = aq.query(f'SELECT COUNT(*) AS n FROM applause_dr4.source_calib WHERE plate_id = {pid}', session=s)
            c2 = aq.query('SELECT COUNT(*) AS n FROM applause_dr4.source_calib '
                          f'WHERE plate_id = {pid} AND gaiaedr3_id IS NOT NULL AND natmag < {lim - DM:.3f}', session=s)
            os.makedirs(f'{outdir}/curves', exist_ok=True)
            cc.to_csv(f'{outdir}/curves/{pid}.csv', index=False)
            d.attrs = {}
            d.to_parquet(out + '.tmp', index=False)
            os.replace(out + '.tmp', out)
            with open(f'{outdir}/counts.csv', 'a') as f:
                f.write(f'{pid},{int(c1.n[0])},{int(c2.n[0])}\n')
            return pid, 'ok', len(d)
        except Exception as e:  # noqa: BLE001
            err = str(e).replace('\n', ' ')[:200]
            time.sleep(10 * (attempt + 1))
    with open(f'{outdir}/failed.txt', 'a') as f:
        f.write(f'{pid}\t{err}\n')
    return pid, 'fail', 0


def main():
    plates, outdir = sys.argv[1], sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    os.makedirs(outdir, exist_ok=True)
    p = pd.read_csv(plates)
    t0, done, rows = time.time(), 0, 0
    with ThreadPoolExecutor(workers) as ex:
        futs = [ex.submit(one, int(r.plate_id), float(r.maglim), outdir) for r in p.itertuples()]
        for f in as_completed(futs):
            pid, st, n = f.result()
            done += 1
            rows += n
            if done % 50 == 0 or st == 'fail':
                el = time.time() - t0
                print(f'{done}/{len(p)} plates, {rows} rows, {el/60:.1f} min, last {pid} {st}', flush=True)
    print('finished', done, rows, flush=True)


if __name__ == '__main__':
    main()
