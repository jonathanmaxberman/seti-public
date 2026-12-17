"""Local Gaia DR3 catalogue, G < 14, in RA slices (ESA TAP sync with MAXREC; the default
row cap silently truncates at 50,000). Columns: source_id, ra, dec (epoch 2016.0), pmra,
pmdec, phot_g_mean_mag. Output data/gaia_g14/ra###.##.parquet. Slices that fail are split."""
import io
import os
import time

import numpy as np
import pandas as pd
import requests

URL = 'https://gea.esac.esa.int/tap-server/tap/sync'
os.makedirs('data/gaia_g14', exist_ok=True)


def fetch(a, b):
    q = ('SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag FROM gaiadr3.gaia_source '
         f'WHERE phot_g_mean_mag < 14 AND ra >= {a} AND ra < {b}')
    r = requests.post(URL, data={'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'MAXREC': 5000000,
                                 'QUERY': q}, timeout=900)
    r.raise_for_status()
    df = pd.read_csv(io.BytesIO(r.content))
    if 'ra' not in df.columns:
        raise RuntimeError(r.text[:200])
    return df


def do(a, b, depth=0):
    out = f'data/gaia_g14/ra{a:07.3f}.parquet'
    if os.path.exists(out):
        return
    for attempt in range(2):
        try:
            df = fetch(a, b)
            break
        except Exception as e:  # noqa: BLE001
            print(f'{a}-{b} attempt {attempt} failed: {str(e)[:120]}', flush=True)
            time.sleep(20)
    else:
        if depth > 4:
            raise SystemExit(f'slice {a}-{b} failed')
        m = (a + b) / 2
        do(a, m, depth + 1)
        do(m, b, depth + 1)
        return
    for c in ('pmra', 'pmdec', 'phot_g_mean_mag'):
        df[c] = df[c].astype(np.float32)
    df.to_parquet(out + '.tmp', index=False)
    os.replace(out + '.tmp', out)
    print(f'{a} {len(df)}', flush=True)


for ra0 in np.arange(0, 360, 5.0):
    do(float(ra0), float(ra0 + 5))
print('done', flush=True)
