"""PREREG §4: LLM extraction of object records from passages (gpt-oss:20b via Ollama, temperature 0).
Inputs: data/ads_docs.jsonl (+ data/arxiv_snips.jsonl) [+ data/gcn_snips.jsonl]. Output: data/records.jsonl.
Each passage -> records {identifier, quote, status, category}; records failing the verbatim guards are kept
in data/rejected.jsonl. Usage: extract.py [phrase ...] (default all). Resumable per passage id."""
import hashlib
import json
import os
import re
import sys
import time

import requests

MODEL = 'gpt-oss:20b'
THINK = os.environ.get('LITMINE_THINK', 'low')  # gpt-oss reasoning effort: low|medium|high
PFX = os.environ.get('LITMINE_OUT', 'data/')
CATS = ['stellar dimming/variability', 'IR excess', 'radio', 'high-energy', 'transient', 'spectral peculiarity',
        'motion/astrometry', 'solar-system', 'extragalactic/galaxy', 'instrumental', 'other']
PROMPT = """You read one passage from an astronomy paper or circular and list the SPECIFIC astronomical objects that the passage itself describes as unexplained, of unknown or unclear nature, enigmatic, mysterious, puzzling, peculiar or unclassifiable.

Rules:
- A specific object has a proper name or catalogue designation written in the passage (e.g. "KIC 8462852", "SS 433", "GRB 080319B", "IRAS 16293-2422", "Geminga", "source 12", "J1234+5678"). Generic classes ("these sources", "FRBs", "the excess") are NOT specific objects.
- "identifier": copy the designation EXACTLY as written in the passage.
- "quote": copy EXACTLY, character for character, the shortest sentence or clause from the passage that says the object is unexplained/unknown/enigmatic etc. Do not paraphrase.
- "status": "unexplained" if the passage says its nature/origin/behaviour is unknown or unexplained; "explained_here" if the passage says it WAS enigmatic but is now explained; "other" otherwise.
- "category": one of %s. Use "instrumental" if the oddity is a detector/data artefact.
- If no specific object qualifies, return {"records": []}.

Paper: %s (%s)
Passage:
<<<%s>>>

Return JSON only: {"records": [{"identifier": "...", "quote": "...", "status": "...", "category": "..."}]}"""
SCHEMA = {'type': 'object', 'properties': {'records': {'type': 'array', 'items': {'type': 'object', 'properties': {
    'identifier': {'type': 'string'}, 'quote': {'type': 'string'},
    'status': {'type': 'string', 'enum': ['unexplained', 'explained_here', 'other']},
    'category': {'type': 'string', 'enum': CATS}}, 'required': ['identifier', 'quote', 'status', 'category']}}},
    'required': ['records']}


def norm(s):
    s = re.sub(r'<[^>]+>', '', s)
    for a, b in (('\u2212', '-'), ('\u2013', '-'), ('\u2014', '-'), ('\u22c6', '*'), ('\u2217', '*'), ('\u2009', ' '),
                 ('\xa0', ' '), ('\u2019', "'"), ('\u2018', "'"), ('\u201c', '"'), ('\u201d', '"')):
        s = s.replace(a, b)
    return re.sub(r'\s+', ' ', s).strip().lower()


def nid(s):
    """identifier comparison: also ignore spaces (catalogue names are often spaced differently)."""
    return norm(s).replace(' ', '')


def passages(only):
    ax = {}
    if os.path.exists('data/arxiv_snips.jsonl'):
        for line in open('data/arxiv_snips.jsonl'):
            r = json.loads(line)
            ax[(r['bibcode'], r['phrase'])] = r['snippets']
    for line in open('data/ads_docs.jsonl'):
        d = json.loads(line)
        if only and d['phrase'] not in only:
            continue
        src, sn = ('ads_hl', d['snippets']) if d['snippets'] else ('arxiv', ax.get((d['bibcode'], d['phrase']), []))
        for s in sn:
            yield dict(corpus='ADS', source=src, bibcode=d['bibcode'], phrase=d['phrase'], year=d['year'],
                       first_author=d['first_author'], title=d['title'], text=re.sub(r'</?em>', '', s))
    if os.path.exists('data/gcn_snips.jsonl') and not only:
        for line in open('data/gcn_snips.jsonl'):
            g = json.loads(line)
            for s in g['snippets']:
                yield dict(corpus='GCN', source='gcn', bibcode=f"GCN{g['id']}", phrase=g['phrase'], year=g['year'],
                           first_author=g.get('submitter', ''), title=g['subject'], text=s)


def call(p):
    body = {'model': MODEL, 'stream': False, 'format': SCHEMA, 'options': {'temperature': 0, 'num_ctx': 4096},
            'messages': [{'role': 'user', 'content': PROMPT % (', '.join(CATS), p['title'][:200], p['year'], p['text'][:2600])}]}
    if THINK:
        body['think'] = THINK
    for a in range(3):
        try:
            r = requests.post('http://localhost:11434/api/chat', json=body, timeout=600).json()
            return json.loads(r['message']['content']).get('records', [])
        except Exception as e:  # noqa: BLE001
            err = str(e)[:100]
            time.sleep(5)
    return [{'error': err}]


if __name__ == '__main__':
    only = set(sys.argv[1:])
    done = set()
    if os.path.exists(PFX + 'done_passages.txt'):
        done = set(open(PFX + 'done_passages.txt').read().split())
    fo, fr, fd = open(PFX + 'records.jsonl', 'a'), open(PFX + 'rejected.jsonl', 'a'), open(PFX + 'done_passages.txt', 'a')
    n = 0
    t0 = time.time()
    for p in passages(only):
        pid = hashlib.sha1((p['bibcode'] + p['phrase'] + p['text']).encode()).hexdigest()[:16]
        if pid in done:
            continue
        done.add(pid)
        tn = norm(p['text'])
        for rec in call(p):
            meta = {k: p[k] for k in ('corpus', 'source', 'bibcode', 'phrase', 'year', 'first_author')}
            rec = {**meta, 'pid': pid, **rec}
            if 'error' in rec:
                fr.write(json.dumps({**rec, 'why': 'llm_error'}) + '\n')
                continue
            ok_q = norm(rec['quote']) in tn and len(rec['quote']) >= 10
            ok_i = len(rec['identifier']) >= 2 and (nid(rec['identifier']) in tn.replace(' ', '') or nid(rec['identifier']) in nid(p['title']))
            (fo if ok_q and ok_i else fr).write(json.dumps({**rec, **({} if ok_q and ok_i else {'why': f'quote_ok={ok_q} id_ok={ok_i}'})}) + '\n')
        fd.write(pid + '\n')
        n += 1
        if n % 50 == 0:
            for h in (fo, fr, fd):
                h.flush()
            print(n, 'passages', f'{(time.time() - t0) / n:.1f}s each', flush=True)
    print('finished', n, flush=True)
