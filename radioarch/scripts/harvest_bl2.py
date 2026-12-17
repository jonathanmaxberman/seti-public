"""Harvest the BL Open Data Archive file index for one MJD range, appending rows as each window completes.

Usage: harvest_bl2.py T0 T1 OUT.csv
Same rules as harvest_bl.py (regex target '/.', bisect windows that hit the 10,000-row cap) but writes
compact rows incrementally (no full URL; 'prod' = the product suffix of the file name, 'dir' = the session dir).
Parallel ranges are concatenated and de-duplicated on id by build_scans.py.
"""
import csv, json, os, re, sys, time, urllib.parse, urllib.request

CAP = 10000
API = "http://seti.berkeley.edu/opendata/api/query-files?"
FIELDS = ["id", "target", "telescope", "file_type", "mjd", "ra", "decl", "center_freq", "size", "dir", "prod"]
t0, t1, out = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]


def q(a, b):
    u = API + urllib.parse.urlencode({"target": "/.", "time-start": f"{a:.6f}", "time-end": f"{b:.6f}"})
    for k in range(5):
        try:
            return json.load(urllib.request.urlopen(u, timeout=900)).get("data", [])
        except Exception as e:  # noqa
            print("retry", a, b, e, flush=True)
            time.sleep(10 * (k + 1))
    raise RuntimeError(f"failed {a} {b}")


new = not os.path.exists(out)
fh = open(out, "a", newline="")
w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
if new:
    w.writeheader()
stack, nq, tot = [(t0, t1)], 0, 0
while stack:
    a, b = stack.pop()
    x = q(a, b)
    nq += 1
    if len(x) >= CAP:
        m = 0.5 * (a + b)
        stack += [(m, b), (a, m)]
        continue
    for r in x:
        url = r.get("url", "")
        parts = url.split("/")
        r["dir"] = parts[-3] if len(parts) >= 3 else ""
        mm = re.search(r"(\.[0-9]{4}|\.[0-9]\.[0-9]{4}|\.[0-9]+)?\.(h5|fil|raw|dat|log)$", url)
        r["prod"] = mm.group(0) if mm else os.path.splitext(url)[1]
        w.writerow(r)
    fh.flush()
    tot += len(x)
    print(f"{a:.3f}-{b:.3f}: {len(x)} (total {tot}, queries {nq})", flush=True)
print("done", tot, nq, flush=True)
