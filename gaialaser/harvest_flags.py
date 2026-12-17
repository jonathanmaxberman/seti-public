"""Harvest per-CCD transit flags (rvs_transit_description) for a list of stars, in chunks.
Usage: harvest_flags.py stars.csv out.csv [max_stars]"""
import csv, sys, subprocess, io, time, os
src, out = sys.argv[1], sys.argv[2]; nmax = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9
ids = [r['source_id'] for r in csv.DictReader(open(src))][:nmax]
done = set()
if os.path.exists(out):
    done = {r['source_id'] for r in csv.DictReader(open(out))}
todo = [i for i in ids if i not in done]
fh = open(out, 'a'); w = None
if not done: fh.write('source_id,transit_id,ccd_invalid_reason,ccd_used_in_combine\n')
for k in range(0, len(todo), 400):
    ch = todo[k:k + 400]
    q = ("SELECT source_id, transit_id, ccd_invalid_reason, ccd_used_in_combine FROM gaiadr4.rvs_transit_description "
         f"WHERE source_id IN ({','.join(ch)})")
    for attempt in range(4):
        r = subprocess.run(['curl', '-s', '-m', '300', 'https://gea.esac.esa.int/tap-server/tap/sync',
                            '--data-urlencode', 'REQUEST=doQuery', '--data-urlencode', 'LANG=ADQL', '--data-urlencode', 'FORMAT=csv',
                            '--data-urlencode', 'MAXREC=1000000', '--data-urlencode', 'QUERY=' + q], capture_output=True, text=True)
        if r.stdout.startswith('source_id'): break
        time.sleep(20)
    else:
        print('chunk failed', k, flush=True); continue
    lines = r.stdout.splitlines()[1:]
    fh.write('\n'.join(lines) + '\n'); fh.flush()
    print(k + len(ch), 'stars,', len(lines), 'transits', flush=True)
