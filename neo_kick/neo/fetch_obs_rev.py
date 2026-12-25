"""C-00100 revision: re-download the MPC astrometry of the 1,200-object sample (the 2026-12-10 files were not kept).
Same request and slimming as fetch_sample.py, plus a cutoff: observations before 2026-12-10T00:00 UTC only, to match
the original download date. Elements in el/ are reused (no SBDB calls). Writes obs/<spkid>.json and obs_sha256.csv."""
import json, os, time, hashlib, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__)); import sys; sys.path.insert(0, HERE)
from fetch_sample import KEEP, get
CUT = '2026-12-10T00:00'
sample = json.load(open(f'{HERE}/sample.json')); os.makedirs(f'{HERE}/obs', exist_ok=True)
for n, r in enumerate(sample):
    sp = str(r['spkid']); fo = f'{HERE}/obs/{sp}.json'
    if os.path.exists(fo):
        continue
    for a in range(4):
        try:
            o = get('https://data.minorplanetcenter.net/api/get-obs', json.dumps({'desigs': [r['pdes']], 'output_format': ['ADES_DF']}).encode())
            rows = o[0]['ADES_DF']
            slim = [{k: x.get(k) for k in KEEP} for x in rows if x.get('Obstype') == 'optical' and '1995-01-01' <= x['obstime'] < CUT]
            json.dump(slim, open(fo, 'w')); break
        except Exception as ex:
            print('retry', sp, r['pdes'], repr(ex)[:100], flush=True); time.sleep(20 * (a + 1))
    if n % 100 == 0:
        print(n, time.strftime('%H:%M:%S'), flush=True)
with open(f'{HERE}/obs_sha256.csv', 'w') as f:
    f.write('spkid,pdes,n_obs,sha256\n')
    for r in sample:
        p = f'{HERE}/obs/{r["spkid"]}.json'
        if os.path.exists(p):
            b = open(p, 'rb').read(); f.write(f'{r["spkid"]},{r["pdes"]},{len(json.loads(b))},{hashlib.sha256(b).hexdigest()}\n')
print('DONE', flush=True)
