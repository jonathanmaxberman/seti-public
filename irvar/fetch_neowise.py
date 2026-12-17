"""Download NEOWISE-R single-exposure rows for the GCNS sample in chunks (PREREG.md). Resumable, parallel.
Usage: fetch_neowise.py [n_parallel_jobs]"""
import os, sys, time, json
import numpy as np
import pyvo
from astropy.table import Table
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
CHUNK = 1000
COLS = ('p.ra, p.dec, p.mjd, p.w1mpro, p.w1sigmpro, p.w2mpro, p.w2sigmpro, p.qual_frame, p.qi_fact, '
        'p.saa_sep, p.moon_masked, p.cc_flags, p.ph_qual, p.nb, p.na, p.w1sat, p.w2sat')


def chunk_job(k, t):
    out = f'{HERE}/data/raw/chunk_{k:04d}.parquet'
    if os.path.exists(out):
        return k, 'done'
    s = t[k * CHUNK:(k + 1) * CHUNK]
    dt = 3.0  # Gaia EDR3 epoch 2016.0 -> 2019.0
    dec = s['dec'] + s['pmdec'] / 3.6e6 * dt
    ra = s['ra'] + s['pmra'] / 3.6e6 * dt / np.cos(np.radians(s['dec']))
    pm = np.hypot(s['pmra'], s['pmdec']) / 1000
    up = Table(dict(gidx=np.arange(k * CHUNK, k * CHUNK + len(s)).astype(np.int64), ra=np.array(ra),
                    dec=np.array(dec), r=np.array((3.0 + pm * 5.5) / 3600)))
    irsa = pyvo.dal.TAPService('https://irsa.ipac.caltech.edu/TAP')
    q = (f"SELECT u.gidx, {COLS} FROM TAP_UPLOAD.up AS u, neowiser_p1bs_psd AS p "
         "WHERE CONTAINS(POINT('ICRS', p.ra, p.dec), CIRCLE('ICRS', u.ra, u.dec, u.r)) = 1")
    for attempt in range(4):
        try:
            job = irsa.submit_job(q, uploads={'up': up}, maxrec=10_000_000)
            job.run(); job.wait(phases=['COMPLETED', 'ERROR', 'ABORTED'], timeout=6 * 3600)
            if job.phase != 'COMPLETED':
                raise RuntimeError(job.phase)
            r = job.fetch_result().to_table()
            for c in r.colnames:
                if r[c].dtype.kind == 'f' and r[c].dtype.itemsize == 8 and c not in ('ra', 'dec', 'mjd'):
                    r[c] = r[c].astype(np.float32)
            tmp = out + '.tmp'
            df = r.to_pandas()
            for c in df.columns:
                if df[c].dtype == object:
                    df[c] = df[c].astype(str)
            df.to_parquet(tmp, index=False, compression='zstd')
            os.replace(tmp, out)
            try:
                job.delete()
            except Exception:
                pass
            return k, f'{len(r)} rows'
        except Exception as e:
            err = repr(e)[:150]; time.sleep(60 * (attempt + 1))
    return k, 'FAIL ' + err


def main():
    npar = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    os.makedirs(f'{HERE}/data/raw', exist_ok=True)
    t = Table.read(f'{HERE}/data/gcns_w1.ecsv')
    n = (len(t) + CHUNK - 1) // CHUNK
    print(len(t), 'stars,', n, 'chunks', flush=True)
    with ThreadPoolExecutor(npar) as ex:
        for k, msg in ex.map(lambda k: chunk_job(k, t), range(n)):
            print(time.strftime('%H:%M:%S'), k, msg, flush=True)


if __name__ == '__main__':
    main()
