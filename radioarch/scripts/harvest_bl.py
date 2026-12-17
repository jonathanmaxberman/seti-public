"""Harvest the full Breakthrough Listen Open Data Archive file index (metadata only).

The API (seti.berkeley.edu/opendata/api/query-files) needs a target; '/.' is a regex matching every
name. Results are capped at 10,000 rows per query, so time windows are bisected until each window
returns fewer than the cap. Output: data/bl_files.csv (one row per archived file).
"""
import csv, json, time, urllib.parse, urllib.request, sys

CAP = 10000
API = "http://seti.berkeley.edu/opendata/api/query-files?"
FIELDS = ["id", "target", "telescope", "file_type", "mjd", "utc", "ra", "decl", "center_freq", "size", "url", "quality"]


def q(t0, t1):
    u = API + urllib.parse.urlencode({"target": "/.", "time-start": f"{t0:.6f}", "time-end": f"{t1:.6f}"})
    for k in range(4):
        try:
            return json.load(urllib.request.urlopen(u, timeout=600)).get("data", [])
        except Exception as e:  # noqa
            print("retry", t0, t1, e, file=sys.stderr)
            time.sleep(5 * (k + 1))
    raise RuntimeError(f"failed {t0} {t1}")


rows = {}
stack = [(50000.0, 62000.0)]
nq = 0
while stack:
    a, b = stack.pop()
    x = q(a, b)
    nq += 1
    if len(x) >= CAP:
        m = 0.5 * (a + b)
        stack += [(m, b), (a, m)]
        continue
    for r in x:
        rows[r["id"]] = r
    print(f"{a:.3f}-{b:.3f}: {len(x)} (total {len(rows)}, queries {nq})", flush=True)

with open("data/bl_files.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS, extrasaction="ignore")
    w.writeheader()
    for k in sorted(rows):
        w.writerow(rows[k])
print("done", len(rows), "files", nq, "queries")
