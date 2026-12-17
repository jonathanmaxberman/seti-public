"""Corpus B (PREREG §2-3): regex the PREREG phrases over all GCN circulars; keep ±600 chars per match.
Writes data/gcn_snips.jsonl {id, subject, year, phrase, snippets}. Submitter/email fields are not kept."""
import glob, json, re, sys, datetime
sys.path.insert(0, 'scripts')
from harvest_phrases import PHRASES
W = 600
pats = {p: re.compile(r'\s+'.join(map(re.escape, p.split())), re.I) for p in PHRASES}
n = 0
with open('data/gcn_snips.jsonl', 'w') as f:
    for fn in glob.glob('data/raw/gcn/archive.json/*.json'):
        d = json.load(open(fn))
        text = re.sub(r'\s+', ' ', d.get('body', ''))
        yr = datetime.datetime.utcfromtimestamp(int(d['createdOn']) / 1000).year
        for p, pat in pats.items():
            spans = []
            for m in pat.finditer(text):
                a, b = max(0, m.start() - W), min(len(text), m.end() + W)
                if spans and a <= spans[-1][1]: spans[-1][1] = b
                else: spans.append([a, b])
            if spans:
                n += 1
                f.write(json.dumps(dict(id=d['circularId'], subject=d.get('subject', ''), year=yr, phrase=p,
                                        snippets=[text[a:b] for a, b in spans][:5])) + '\n')
print('gcn circular-phrase hits', n)
