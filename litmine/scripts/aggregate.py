"""PREREG §5, §7, §8: aggregate records into an object catalogue, apply the signal-of-interest rule,
score positive-control recall, draw the precision sample and cross-match the census channels.
Usage: aggregate.py [records.jsonl] -> results/catalogue.csv, results/soi.csv, results/controls.csv,
results/precision_sample.csv, results/census_overlap.csv, results/summary.json"""
import json
import re
import sys
import unicodedata

import numpy as np
import pandas as pd

REC = sys.argv[1] if len(sys.argv) > 1 else 'data/records.jsonl'
PILOT = 'enigmatic source'
SOI_CATS = {'stellar dimming/variability', 'IR excess', 'radio', 'spectral peculiarity', 'motion/astrometry', 'transient'}
CONTROLS = {'KIC 8462852': ['kic8462852', "boyajian'sstar", 'tabby', 'tyc3162-665-1'],
            'VVV-WIT-08': ['vvv-wit-08'], 'EPIC 204278916': ['epic204278916'], 'HD 139139': ['hd139139'],
            'ASASSN-21qj': ['asassn-21qj'], 'HD 101065': ['hd101065', "przybylski"], 'SS 433': ['ss433'],
            'Geminga': ['geminga'], 'FRB 20121102A': ['frb121102', 'frb20121102'], "'Oumuamua": ['oumuamua', '1i/2017u1']}


def nid(s):
    s = unicodedata.normalize('NFKD', s)
    for a, b in (('−', '-'), ('–', '-'), ('—', '-'), ('’', "'")):
        s = s.replace(a, b)
    return re.sub(r'\s+', '', s).lower()


def surname(a):
    return nid(a.split(',')[0]) if a else ''


R = pd.DataFrame([json.loads(line) for line in open(REC)])
cache = json.load(open('data/resolve_cache.json'))
R['main_id'] = [(cache.get(i) or {}).get('main_id') for i in R.identifier]
R['otype'] = [(cache.get(i) or {}).get('otype') for i in R.identifier]
R['ra'] = [(cache.get(i) or {}).get('ra') for i in R.identifier]
R['dec'] = [(cache.get(i) or {}).get('dec') for i in R.identifier]
R['key'] = np.where(R.main_id.notna(), R.main_id.astype(str), 'name:' + R.identifier.map(nid))
R['fa'] = R.first_author.map(surname)
R['year'] = pd.to_numeric(R.year, errors='coerce')

rows = []
for k, g in R.groupby('key'):
    u = g[g.status == 'unexplained']
    cat = g.category.value_counts().index[0]
    rows.append(dict(key=k, resolved=not k.startswith('name:'), otype=g.otype.iloc[0], ra=g.ra.iloc[0], dec=g.dec.iloc[0],
                     names='; '.join(sorted(set(g.identifier))[:5]), n_papers=g.bibcode.nunique(),
                     n_papers_unexpl=u.bibcode.nunique(), n_authors_unexpl=u.fa.nunique(),
                     first_year=g.year.min(), last_year=g.year.max(),
                     last_year_unexpl=u.year.max() if len(u) else np.nan, category=cat,
                     categories='; '.join(sorted(set(g.category))), n_instrumental=(g.category == 'instrumental').sum(),
                     example_quote=u.quote.iloc[-1] if len(u) else g.quote.iloc[-1],
                     example_bibcode=u.bibcode.iloc[-1] if len(u) else g.bibcode.iloc[-1]))
C = pd.DataFrame(rows).sort_values(['n_authors_unexpl', 'n_papers'], ascending=False)
C['soi'] = ((C.n_authors_unexpl >= 2) & (C.last_year_unexpl >= 2015) & C.category.isin(SOI_CATS)
            & (C.n_instrumental == 0))
C.to_csv('results/catalogue.csv', index=False)
C[C.soi].to_csv('results/soi.csv', index=False)

# controls (§7): in catalogue? and was the name in any retrieved passage?
allnames = set(R.identifier.map(nid)) | set(R.main_id.dropna().map(nid))
ptext = []
for line in open('data/ads_docs.jsonl'):
    ptext.extend(json.loads(line)['snippets'])
try:
    for line in open('data/arxiv_snips.jsonl'):
        ptext.extend(json.loads(line)['snippets'])
except FileNotFoundError:
    pass
blob = nid(' '.join(ptext))
ctl = []
for c, keys in CONTROLS.items():
    in_cat = any(any(k in n for n in allnames) for k in keys)
    in_text = any(k in blob for k in keys)
    ctl.append(dict(control=c, in_passages=in_text, in_catalogue=in_cat))
ctl = pd.DataFrame(ctl)
ctl.to_csv('results/controls.csv', index=False)

# precision sample (§7)
P = R[R.phrase != PILOT].sample(n=min(100, (R.phrase != PILOT).sum()), random_state=20261211)
P[['bibcode', 'phrase', 'identifier', 'status', 'category', 'quote', 'pid']].to_csv('results/precision_sample.csv', index=False)

# census merge (§8)
ov = []
cr = C[C.ra.notna()]
for f in ['D', 'E', 'G', 'H', 'I', 'K']:
    ch = pd.read_csv(f'../census/data/channels/{f}.csv')
    for _, s in ch.iterrows():
        rad = max(5 / 3600, float(s.a95) if pd.notna(s.get('a95')) and f == 'G' else 0)
        d = np.hypot((cr.ra - s.ra) * np.cos(np.radians(s.dec)), cr.dec - s.dec)
        for i in np.where(d.values < rad)[0]:
            ov.append(dict(channel=f, census_name=s['name'], lit_key=cr.key.iloc[i], sep_arcsec=d.values[i] * 3600,
                           lit_n_authors=cr.n_authors_unexpl.iloc[i], lit_soi=cr.soi.iloc[i]))
pd.DataFrame(ov).to_csv('results/census_overlap.csv', index=False)
summ = dict(records=len(R), objects=len(C), resolved=int(C.resolved.sum()), soi=int(C.soi.sum()),
            controls_in_passages=int(ctl.in_passages.sum()), controls_in_catalogue=int(ctl.in_catalogue.sum()),
            census_overlaps=len(ov))
json.dump(summ, open('results/summary.json', 'w'), indent=1)
print(json.dumps(summ, indent=1))
print(ctl.to_string())
