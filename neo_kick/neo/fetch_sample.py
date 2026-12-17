"""Draw the sample (PREREG_kick.md) and download elements + slimmed MPC astrometry. Resumable."""
import json, os, sys, time, urllib.request, urllib.parse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KEEP = ('Obstype', 'obstime', 'ra', 'dec', 'stn', 'rmsra', 'rmsdec', 'sys', 'pos1', 'pos2', 'pos3',
        'deprecated', 'mode', 'astcat')


def draw():
    d = json.load(open(f'{HERE}/neo_pool.json')); F = d['fields']
    rows = [dict(zip(F, r)) for r in d['data']]
    rows = [r for r in rows if int(r['n_obs_used']) <= 2000 and r['pdes'] not in ('523599', '2010 LU108')]
    el = [r for r in rows if 0.8 <= float(r['a']) <= 1.25 and float(r['e']) <= 0.3]
    other = [r for r in rows if r not in el]
    rng = np.random.default_rng(2026)
    pick = rng.choice(len(other), 1200 - len(el), replace=False)
    sample = [dict(r, earthlike=True) for r in el] + [dict(other[i], earthlike=False) for i in sorted(pick)]
    rng2 = np.random.default_rng(2027)
    for grp in (True, False):
        idx = [i for i, r in enumerate(sample) if r['earthlike'] == grp]
        cal = set(rng2.choice(idx, int(round(0.3 * len(idx))), replace=False).tolist())
        for i in idx:
            sample[i]['split'] = 'cal' if i in cal else 'test'
    json.dump(sample, open(f'{HERE}/sample.json', 'w'), indent=0)
    return sample


def get(url, data=None, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, method='GET',
                                         headers={'Content-Type': 'application/json'} if data else {})
            with urllib.request.urlopen(req, timeout=60) as f:
                return json.loads(f.read())
        except Exception as e:
            time.sleep(5 * (k + 1)); err = e
    raise err


def main():
    sample = json.load(open(f'{HERE}/sample.json')) if os.path.exists(f'{HERE}/sample.json') else draw()
    os.makedirs(f'{HERE}/obs', exist_ok=True); os.makedirs(f'{HERE}/el', exist_ok=True)
    print(len(sample), 'objects;', sum(r['earthlike'] for r in sample), 'Earth-like;',
          sum(r['split'] == 'cal' for r in sample), 'calibration', flush=True)
    for n, r in enumerate(sample):
        sp = str(r['spkid'])
        fe, fo = f'{HERE}/el/{sp}.json', f'{HERE}/obs/{sp}.json'
        try:
            if not os.path.exists(fe):
                e = get('https://ssd-api.jpl.nasa.gov/sbdb.api?' + urllib.parse.urlencode(
                    {'sstr': sp, 'full-prec': 1}))
                json.dump(e['orbit'], open(fe, 'w'))
            if not os.path.exists(fo):
                desig = r['pdes']
                o = get('https://data.minorplanetcenter.net/api/get-obs',
                        json.dumps({'desigs': [desig], 'output_format': ['ADES_DF']}).encode())
                rows = o[0]['ADES_DF']
                slim = [{k: x.get(k) for k in KEEP} for x in rows
                        if x.get('Obstype') == 'optical' and x['obstime'] >= '1995-01-01']
                json.dump(slim, open(fo, 'w'))
        except Exception as ex:
            print('FAIL', sp, r['pdes'], repr(ex)[:120], flush=True)
        if n % 50 == 0:
            print(n, time.strftime('%H:%M:%S'), flush=True)


if __name__ == '__main__':
    main()
