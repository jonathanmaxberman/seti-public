"""Stage 2 (PREREG §4e): full Gaia DR3 check via IRSA TAP upload.
Reject if any Gaia DR3 source with G < natmag_est + 5 lies within 10".
Usage: xmatch_deep.py cand.parquet  (adds deep_clear, cand, ctrl columns in place; resumable cache)"""
import os
import sys
import time

import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table

R_DEG = 10.0 / 3600
GDM2 = 5.0
CHUNK = 5000

path = sys.argv[1]
cache = path.replace('.parquet', '_deepcache')
os.makedirs(cache, exist_ok=True)
d = pd.read_parquet(path)
todo = d[d.cand1 | d.ctrl1][['source_id', 'ra_icrs', 'dec_icrs']].reset_index(drop=True)
svc = pyvo.dal.TAPService('https://irsa.ipac.caltech.edu/TAP')
Q = ("SELECT u.sid, g.phot_g_mean_mag AS g FROM TAP_UPLOAD.u AS u, gaia_dr3_source AS g "
     f"WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',u.ra,u.dec,{R_DEG:.7f}))")
for i in range(0, len(todo), CHUNK):
    out = f'{cache}/{i:08d}.parquet'
    if os.path.exists(out):
        continue
    t = Table.from_pandas(todo.iloc[i:i + CHUNK].rename(columns={'source_id': 'sid', 'ra_icrs': 'ra', 'dec_icrs': 'dec'}))
    for attempt in range(4):
        try:
            r = svc.run_async(Q, uploads={'u': t}).to_table().to_pandas()
            break
        except Exception as e:  # noqa: BLE001
            print(i, 'retry', str(e)[:120], flush=True)
            time.sleep(30 * (attempt + 1))
    else:
        sys.exit(f'chunk {i} failed')
    r.to_parquet(out, index=False)
    print(f'{i + len(t)}/{len(todo)} matched rows {len(r)}', flush=True)

m = pd.concat([pd.read_parquet(f'{cache}/{f}') for f in sorted(os.listdir(cache))], ignore_index=True) \
    if os.listdir(cache) else pd.DataFrame(columns=['sid', 'g'])
gmin = m.groupby('sid').g.min()
d['deep_gmin'] = d.source_id.map(gmin)
d['deep_clear'] = ~(d.deep_gmin < d.natmag_est + GDM2)
d.loc[~(d.cand1 | d.ctrl1), 'deep_clear'] = False
d['cand'] = d.cand1 & d.deep_clear
d['ctrl'] = d.ctrl1 & d.deep_clear
d.to_parquet(path, index=False)
print('stage2: cand', int(d.cand.sum()), 'of', int(d.cand1.sum()), '| ctrl', int(d.ctrl.sum()), 'of', int(d.ctrl1.sum()))
