"""PREREG §5: resolve extracted identifiers with SIMBAD sim-id (CDS down 2026-12-11 -> Harvard mirror).
Tries the identifier, then pieces split on '=', '(' , ')' and ','. Cache: data/resolve_cache.json
{identifier: {main_id, otype, ra, dec} | null}. Usage: resolve.py [records.jsonl]"""
import json
import os
import re
import sys
import time
import urllib.parse

import requests

REC = sys.argv[1] if len(sys.argv) > 1 else 'data/records.jsonl'
CACHE = 'data/resolve_cache.json'
cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
MIRRORS = ['https://simbad.harvard.edu/simbad/sim-id', 'https://simbad.cds.unistra.fr/simbad/sim-id']
OPTS = '&output.format=ASCII&obj.coo1=on' + ''.join(f'&obj.{k}sel=off' for k in
                                                    ['bib', 'mes', 'note', 'id', 'flux', 'size', 'mt', 'sp', 'rv', 'pm', 'plx'])
S = requests.Session()


def clean(s):
    for a, b in (('−', '-'), ('–', '-'), ('—', '-'), ('⋆', '*'), ('∗', '*'), ('\xa0', ' ')):
        s = s.replace(a, b)
    return re.sub(r'\s+', ' ', s).strip(' .;:')


def candidates(ident):
    c = [clean(ident)]
    for part in re.split(r'[=(),]|\bor\b|/', ident):
        p = clean(part)
        if len(p) >= 3 and p not in c:
            c.append(p)
    return c[:4]


def sim_id(name):
    for base in MIRRORS:
        try:
            t = S.get(base + '?Ident=' + urllib.parse.quote(name) + OPTS, timeout=60).text
        except Exception:  # noqa: BLE001
            continue
        m = re.search(r'^Object (.+?)\s+---\s+(\S+)\s+---', t, re.M)
        c = re.search(r'^Coordinates\(ICRS[^:]*:\s*(\d+ \d+ [\d.]+)\s+([+-]\d+ \d+ [\d.]+)', t, re.M)
        if m:
            ra = dec = None
            if c:
                h, mi, s = map(float, c.group(1).split())
                sg = -1 if c.group(2).startswith('-') else 1
                d, dm, ds = map(float, c.group(2).lstrip('+-').split())
                ra, dec = 15 * (h + mi / 60 + s / 3600), sg * (d + dm / 60 + ds / 3600)
            return dict(main_id=m.group(1).strip(), otype=m.group(2), ra=ra, dec=dec, via=name)
        if 'not found' in t.lower() or 'No known catalog' in t or 'error' in t.lower():
            return None
    return None


ids = sorted({json.loads(line)['identifier'] for line in open(REC)})
todo = [i for i in ids if i not in cache]
print('identifiers', len(ids), 'to resolve', len(todo), flush=True)
for k, ident in enumerate(todo):
    res = None
    for cnd in candidates(ident):
        res = sim_id(cnd)
        time.sleep(0.3)
        if res:
            break
    cache[ident] = res
    if k % 100 == 0:
        json.dump(cache, open(CACHE, 'w'))
        print(k, ident, '->', res and res['main_id'], flush=True)
json.dump(cache, open(CACHE, 'w'))
print('resolved', sum(1 for i in ids if cache.get(i)), 'of', len(ids))
