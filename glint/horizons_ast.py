"""Daily geocentric astrometric RA/Dec and V for the 890 asteroids with H < 10.5 and q < 4 AU,
1949-11-01 .. 1963-01-10, from JPL Horizons. Output data/ast_ephem/<spkid>.npz (jd, ra, dec, V).
(Replaces sb_ident, whose second pass returns nothing for 1950s epochs: deviation D1.)"""
import io
import json
import os
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests

os.makedirs('data/ast_ephem', exist_ok=True)
objs = json.load(open('data/bright_asteroids.json'))['data']


def one(row):
    spk = row[0]
    out = f'data/ast_ephem/{spk}.npz'
    if os.path.exists(out):
        return spk, 'skip'
    prm = {'format': 'text', 'COMMAND': f"'DES={spk};'", 'OBJ_DATA': 'NO', 'MAKE_EPHEM': 'YES', 'EPHEM_TYPE': 'OBSERVER',
           'CENTER': "'500@399'", 'START_TIME': "'1949-11-01'", 'STOP_TIME': "'1963-01-10'", 'STEP_SIZE': "'1d'",
           'QUANTITIES': "'1,9'", 'ANG_FORMAT': 'DEG', 'CSV_FORMAT': 'YES', 'CAL_FORMAT': 'JD'}
    for attempt in range(4):
        try:
            r = requests.get('https://ssd.jpl.nasa.gov/api/horizons.api', params=prm, timeout=300)
            txt = r.text
            body = txt.split('$$SOE')[1].split('$$EOE')[0]
            df = pd.read_csv(io.StringIO(body), header=None)
            jd = df[0].astype(float).values
            ra = df[3].astype(float).values
            dec = df[4].astype(float).values
            V = pd.to_numeric(df[5], errors='coerce').values
            np.savez_compressed(out, jd=jd, ra=ra.astype(np.float32), dec=dec.astype(np.float32), V=V.astype(np.float32))
            return spk, 'ok'
        except Exception as e:  # noqa: BLE001
            err = str(e)[:120]
            time.sleep(10 * (attempt + 1))
    return spk, 'FAIL ' + err


n = 0
with ThreadPoolExecutor(3) as ex:
    for spk, st in ex.map(one, objs):
        n += 1
        if st.startswith('FAIL') or n % 100 == 0:
            print(n, spk, st, flush=True)
print('done', n)
