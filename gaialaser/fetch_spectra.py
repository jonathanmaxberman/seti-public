"""Download DR4 epoch RVS spectra for a list of stars, one request at a time, resumable.
Saves one compressed .npz per star: transit_id, flux, flux_error, combined_ccds_used (float32/int8).
Usage: fetch_spectra.py ids.csv outdir [batch]   (ids.csv needs a column source_id)"""
import csv, sys, os, re, time, warnings, logging
import numpy as np
warnings.filterwarnings('ignore')
from astroquery.gaia import Gaia
logging.getLogger('astroquery').setLevel(logging.ERROR)

src, outdir = sys.argv[1], sys.argv[2]; batch = int(sys.argv[3]) if len(sys.argv) > 3 else 10
os.makedirs(outdir, exist_ok=True)
ids = [r['source_id'] for r in csv.DictReader(open(src))]
todo = [i for i in ids if not os.path.exists(f'{outdir}/{i}.npz') and not os.path.exists(f'{outdir}/{i}.none')]
print(len(ids), 'stars,', len(todo), 'to fetch', flush=True)
for k in range(0, len(todo), batch):
    ch = todo[k:k + batch]
    for attempt in range(4):
        try:
            r = Gaia.load_data(ids=[int(x) for x in ch], data_release='Gaia DR4', retrieval_type='EPOCH_SPECTRUM_RVS',
                               format='votable', data_structure='DATAMODEL_STANDARD', verbose=False)
            break
        except Exception as e:
            msg = str(e).splitlines()[0][:120]
            print('retry', k, attempt, msg, flush=True); time.sleep(20)
    else:
        print('failed batch', k, flush=True); continue
    per = {}
    for key, v in r.items():
        m = re.search(r'DR4_(\d+)-(\d+)', key)
        if not m: continue
        t = v[0].to_table()
        per.setdefault(m.group(1), []).append((int(m.group(2)), t['flux'].filled(np.nan).astype('f4'),
                                               t['flux_error'].filled(np.nan).astype('f4'),
                                               np.asarray(t['combined_ccds_used']).astype('i1')))
    for sid in ch:
        L = per.get(sid)
        if not L:
            open(f'{outdir}/{sid}.none', 'w').close(); continue
        np.savez_compressed(f'{outdir}/{sid}.npz', transit_id=np.array([a[0] for a in L], dtype='i8'),
                            flux=np.array([a[1] for a in L]), flux_error=np.array([a[2] for a in L]),
                            nccd=np.array([a[3] for a in L]))
    print(k + len(ch), 'done', flush=True)
