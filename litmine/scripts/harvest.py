"""Corpus A harvest (PREREG §2-3): ADS exact-phrase body search, with highlights.
Writes data/ads_docs.jsonl: one line per (bibcode, phrase) with metadata and highlight snippets.
Usage: harvest.py [phrase ...]  (default: all PREREG phrases). Resumable per phrase."""
import json
import os
import sys
import time

import requests

PHRASES = ["unexplained brightening", "unexplained dimming", "defies classification", "origin remains mysterious",
           "nature remains mysterious", "puzzling source", "mysterious source", "unexplained variability",
           "anomalous object", "true nature remains", "puzzling object", "mysterious object", "unidentified object",
           "unexplained excess", "nature remains unclear", "origin remains unknown", "enigmatic object",
           "enigmatic source", "nature remains unknown", "origin remains unclear", "unclassifiable", "unusual object",
           "remains enigmatic", "peculiar object", "unknown nature", "remains unexplained"]
H = {'Authorization': 'Bearer ' + os.environ['ADS_API_TOKEN']}
OUT = 'data/ads_docs.jsonl'
HL_PASSES = [{'hl.snippets': 1}, {'hl.snippets': 3}, {'hl.snippets': 1, 'hl.fragsize': 400}, {'hl.snippets': 5}]
done = set()
if os.path.exists(OUT):
    for line in open(OUT):
        done.add(json.loads(line)['phrase'])
phrases = sys.argv[1:] or PHRASES
f = open(OUT, 'a')
for p in phrases:
    if p in done:
        continue
    start, n_tot, n_hl = 0, None, 0
    while True:
        base = {'q': f'=body:"{p}" database:astronomy', 'fl': 'id,bibcode,title,year,first_author,identifier,doctype',
                'rows': 200, 'start': start, 'sort': 'bibcode asc', 'hl': 'true', 'hl.fl': 'body'}
        # ADS returns highlights for an erratic subset of docs depending on the snippet settings,
        # so query each page with several settings and take the union (logged in PREREG §9, D1).
        docs, snip = {}, {}
        for hlp in HL_PASSES:
            for a in range(5):
                try:
                    r = requests.get('https://api.adsabs.harvard.edu/v1/search/query', headers=H,
                                     params={**base, **hlp}, timeout=120)
                    r.raise_for_status()
                    r = r.json()
                    break
                except Exception as e:  # noqa: BLE001
                    print('retry', p, start, str(e)[:100], flush=True)
                    time.sleep(20 * (a + 1))
            else:
                sys.exit(f'failed {p} {start}')
            n_tot = r['response']['numFound']
            hl = r.get('highlighting', {})
            for d in r['response']['docs']:
                docs[d['id']] = d
                for s_ in hl.get(str(d['id']), {}).get('body', []):
                    snip.setdefault(d['id'], [])
                    if s_ not in snip[d['id']]:
                        snip[d['id']].append(s_)
            time.sleep(1)
        for i, d in docs.items():
            snips = snip.get(i, [])
            n_hl += bool(snips)
            arx = [x[6:] for x in d.get('identifier', []) if x.startswith('arXiv:')]
            f.write(json.dumps(dict(phrase=p, bibcode=d['bibcode'], title=(d.get('title') or [''])[0],
                                    year=d.get('year'), first_author=d.get('first_author', ''),
                                    doctype=d.get('doctype', ''), arxiv=arx[0] if arx else '',
                                    snippets=snips)) + '\n')
        f.flush()
        start += 200
        if start >= n_tot:
            break
    print(f'{p}: {n_tot} docs, {n_hl} with highlights', flush=True)
