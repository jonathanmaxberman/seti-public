"""Sensitivity-map sample for shadow plates (PREREG §5): Gaia-matched source_calib rows with
MOD(source_id, 20) = 0, annular_bin <= 8, sextractor_flags = 0. Output data/sensmap/<plate>.parquet.
Usage: sensmap.py [window]   (default A)"""
import os
import sys

import pandas as pd

import aq

w = sys.argv[1] if len(sys.argv) > 1 else 'A'
d = pd.read_parquet('data/plates.parquet')
sp = d[d.eligible & (d.window == w) & (d.f_geo_umbra >= 0.01)]
os.makedirs('data/sensmap', exist_ok=True)
for pid in sp.plate_id:
    out = f'data/sensmap/{pid}.parquet'
    if os.path.exists(out):
        continue
    for attempt in range(3):
        try:
            x = aq.query('SELECT source_id, ra_icrs, dec_icrs, natmag, annular_bin FROM applause_dr4.source_calib '
                         f'WHERE plate_id = {pid} AND gaiaedr3_id IS NOT NULL AND MOD(source_id, 20) = 0 '
                         'AND annular_bin <= 8 AND sextractor_flags = 0')
            break
        except aq.QueryError as e:
            print(pid, 'retry', str(e)[:120], flush=True)
    else:
        print(pid, 'FAILED', flush=True)
        continue
    x.to_parquet(out, index=False)
    print(pid, len(x), flush=True)
print('done')
