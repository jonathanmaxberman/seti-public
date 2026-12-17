"""PREREG §3 fallback: for ADS docs with no highlight but an arXiv ID, fetch the arXiv PDF (1 request / 3 s),
pdftotext it, keep ±600 chars around each phrase match, delete the PDF.
Writes data/arxiv_snips.jsonl {bibcode, phrase, arxiv, status, snippets}. Resumable."""
import json
import os
import re
import subprocess
import sys
import tempfile
import time

import requests

IN, OUT = 'data/ads_docs.jsonl', 'data/arxiv_snips.jsonl'
W = 600
only = set(sys.argv[1:])
done = set()
if os.path.exists(OUT):
    for line in open(OUT):
        r = json.loads(line)
        done.add((r['bibcode'], r['phrase']))
todo = []
for line in open(IN):
    d = json.loads(line)
    if d['snippets'] or not d['arxiv'] or (d['bibcode'], d['phrase']) in done:
        continue
    if only and d['phrase'] not in only:
        continue
    todo.append(d)
print('todo', len(todo), flush=True)
S = requests.Session()
S.headers['User-Agent'] = 'seti-litmine research script (python-requests)'
cache = {}
f = open(OUT, 'a')
tmp = tempfile.mkdtemp(prefix='litmine_')
for k, d in enumerate(todo):
    ax = d['arxiv']
    if ax not in cache:
        pdf = os.path.join(tmp, 'p.pdf')
        status, text = 'ok', ''
        try:
            r = S.get(f'https://export.arxiv.org/pdf/{ax}', timeout=120)
            if r.status_code != 200 or not r.content.startswith(b'%PDF'):
                status = f'http{r.status_code}'
            else:
                open(pdf, 'wb').write(r.content)
                text = subprocess.run(['pdftotext', '-q', pdf, '-'], capture_output=True, text=True, timeout=120).stdout
                os.remove(pdf)
        except Exception as e:  # noqa: BLE001
            status = 'err:' + str(e)[:60]
        text = re.sub(r'-\n(?=[a-z])', '', text)
        text = re.sub(r'\s+', ' ', text)
        cache = {ax: (status, text)}  # keep only the current paper in memory
        time.sleep(3)
    status, text = cache[ax]
    pat = re.compile(r'\s+'.join(map(re.escape, d['phrase'].split())), re.I)
    spans = []
    for m in pat.finditer(text):
        a, b = max(0, m.start() - W), min(len(text), m.end() + W)
        if spans and a <= spans[-1][1]:
            spans[-1][1] = b
        else:
            spans.append([a, b])
    snips = [text[a:b] for a, b in spans][:5]
    if status == 'ok' and not snips:
        status = 'nomatch'
    f.write(json.dumps(dict(bibcode=d['bibcode'], phrase=d['phrase'], arxiv=ax, status=status, snippets=snips)) + '\n')
    f.flush()
    if k % 100 == 0:
        print(k, ax, status, len(snips), flush=True)
os.rmdir(tmp)
print('finished', flush=True)
