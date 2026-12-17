"""Count ADS full-text hits per candidate phrase (database:astronomy) and the fraction with returned highlights.
Writes pilot/phrase_counts_exact.csv. Metadata only (counts + 50-doc highlight availability); no passages are saved."""
import os, requests, csv, time
H = {'Authorization': 'Bearer ' + os.environ['ADS_API_TOKEN']}
P = ["remains unexplained", "unexplained dimming", "unexplained variability", "unexplained brightening", "unexplained excess",
     "unknown nature", "nature remains unclear", "nature remains unknown", "nature remains mysterious", "remains enigmatic",
     "enigmatic object", "enigmatic source", "mysterious object", "mysterious source", "puzzling object", "puzzling source",
     "peculiar object", "defies classification", "unclassifiable", "unidentified object", "anomalous object", "unusual object",
     "origin remains unclear", "origin remains unknown", "origin remains mysterious", "no satisfactory explanation",
     "no plausible explanation", "excluded from further analysis", "unexplained", "true nature remains"]
w = csv.writer(open('pilot/phrase_counts_exact.csv', 'w')); w.writerow(['phrase', 'n', 'hl_frac50'])
for p in P:
    r = requests.get('https://api.adsabs.harvard.edu/v1/search/query', headers=H, params={'q': f'=body:"{p}" database:astronomy', 'fl': 'id', 'rows': 50, 'hl': 'true', 'hl.fl': 'body', 'hl.snippets': 1}).json()
    n = r['response']['numFound']; hl = r.get('highlighting', {})
    f = sum(1 for v in hl.values() if v.get('body')) / max(1, len(hl))
    w.writerow([p, n, round(f, 2)]); print(f'{n:8d} {f:.2f} {p}', flush=True); time.sleep(0.5)
