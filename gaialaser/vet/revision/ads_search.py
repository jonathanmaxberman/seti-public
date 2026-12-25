"""C-00099 revision: the ADS full-text literature check named in acceptance criterion 1 (run 2026-12-25).
Token from the environment (ADS_API_TOKEN), never written out. Writes vet/revision/ads_search.json."""
import os, json, urllib.request, urllib.parse
HERE = os.path.dirname(os.path.abspath(__file__)); tok = os.environ['ADS_API_TOKEN']
Q = ['full:"RVS" AND full:"laser" AND full:"Gaia"',
     'full:"RVS" AND full:"technosignature"',
     'full:"Gaia" AND full:"RVS" AND (full:"SETI" OR full:"extraterrestrial intelligence")',
     'full:"epoch spectra" AND full:"Gaia" AND (full:"laser" OR full:"technosignature")',
     'abs:"laser" AND abs:"SETI" AND year:2015-2026']
out = []
for q in Q:
    u = 'https://api.adsabs.harvard.edu/v1/search/query?' + urllib.parse.urlencode({'q': q, 'fl': 'bibcode,title,year', 'rows': 200, 'sort': 'date desc'})
    r = json.loads(urllib.request.urlopen(urllib.request.Request(u, headers={'Authorization': 'Bearer ' + tok}), timeout=60).read())
    docs = r['response']['docs']; out.append(dict(query=q, numFound=r['response']['numFound'], docs=[dict(bibcode=d['bibcode'], year=d.get('year'), title=(d.get('title') or [''])[0]) for d in docs]))
    print(q, r['response']['numFound'])
json.dump(dict(date='2026-12-25', queries=out), open(f'{HERE}/ads_search.json', 'w'), indent=1)
