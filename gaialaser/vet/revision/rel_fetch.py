"""C-00099 revision: unreliable_astrometry, ruwe, parallax_over_error for all 44,112 tier-A stars (sync TAP, 400 ids per
request, resumable). Writes vet/revision/reliability.csv."""
import sys, os, csv
HERE = os.path.dirname(os.path.abspath(__file__)); G = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, G)
from taputil import tap
ids = [r['source_id'] for r in csv.DictReader(open(f'{G}/data/sampleA.csv'))]
out = f'{HERE}/reliability.csv'; done = set()
if os.path.exists(out):
    done = {r['source_id'] for r in csv.DictReader(open(out))}
new = not os.path.exists(out); fh = open(out, 'a', newline=''); w = csv.writer(fh)
if new: w.writerow(['source_id', 'unreliable_astrometry', 'ruwe', 'parallax_over_error'])
todo = [i for i in ids if i not in done]
for k in range(0, len(todo), 400):
    ch = todo[k:k + 400]
    for r in tap(f"SELECT source_id, unreliable_astrometry, ruwe, parallax_over_error FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(ch)})"):
        w.writerow([r['source_id'], r['unreliable_astrometry'], r['ruwe'], r['parallax_over_error']])
    fh.flush(); print(k + len(ch), len(todo), flush=True)
print('DONE', flush=True)
