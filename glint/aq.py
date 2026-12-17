"""Minimal APPLAUSE DR4 TAP client (async jobs, token from env APPLAUSE_TOKEN).

Sync TAP stops at ~5 s and async at ~60 s even with a token, so callers should keep
each query small (one plate at a time)."""
import io
import os
import time

import pandas as pd
import requests
from astropy.io.votable import parse_single_table

TAP = 'https://www.plate-archive.org/tap'


def _hdr():
    tok = os.environ.get('APPLAUSE_TOKEN')
    if not tok:
        raise RuntimeError('APPLAUSE_TOKEN not set: export your APPLAUSE API token in the environment')
    return {'Authorization': f'Token {tok}'}


class QueryError(RuntimeError):
    pass


def query(adql, poll=2.0, max_wait=180, session=None):
    s = session or requests.Session()
    h = _hdr()
    r = s.post(f'{TAP}/async', headers=h, allow_redirects=False, timeout=60,
               data={'REQUEST': 'doQuery', 'LANG': 'ADQL', 'QUERY': adql, 'PHASE': 'RUN'})
    loc = r.headers.get('Location')
    if not loc:
        raise QueryError(f'no job location (HTTP {r.status_code}): {r.text[:300]}')
    t0 = time.time()
    while True:
        ph = s.get(f'{loc}/phase', headers=h, timeout=30).text.strip()
        if ph in ('COMPLETED', 'ERROR', 'ABORTED'):
            break
        if time.time() - t0 > max_wait:
            raise QueryError(f'timeout waiting, phase {ph}')
        time.sleep(poll)
    if ph != 'COMPLETED':
        err = s.get(f'{loc}/error', headers=h, timeout=30).text
        raise QueryError(f'{ph}: {err[-300:]}')
    res = s.get(f'{loc}/results/result', headers=h, timeout=300)
    t = parse_single_table(io.BytesIO(res.content), verify='ignore')
    df = t.to_table().to_pandas()
    try:
        s.delete(loc, headers=h, timeout=30)  # don't leave jobs/tables in the user's space
    except Exception:
        pass
    return df


if __name__ == '__main__':
    import sys
    print(query(sys.argv[1]).to_string())
