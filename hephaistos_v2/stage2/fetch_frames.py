"""Download 2010 WISE L1b cutouts (W1/W3/W4 int, unc, msk; 90") for candidates, 5 controls each, and refs."""
import io, sys, time, requests, pandas as pd
from astropy.time import Time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
OUT = Path("stage2/cutouts"); OUT.mkdir(parents=True, exist_ok=True)
SETS = {"allsky/4band_p1bm_frm": [1, 3, 4], "cryo_3band/3band_p1bm_frm": [1, 3]}
S = requests.Session()
def targets():
    c = pd.read_csv("data/gaia_candidates.csv").rename(columns={"cand": "name"}).assign(kind="cand", group=lambda d: d.name)
    k = pd.read_csv("data/controls.csv"); k = k[k.name.str[-2:].astype(int) < 5].assign(kind="ctrl", group=lambda d: d.cand)
    r = pd.read_csv("stage2/refs.csv").rename(columns={"ra": "wra", "dec": "wdec", "gra": "ra", "gdec": "dec"}).assign(kind="ref", group=lambda d: d.cand)
    cols = ["name", "kind", "group", "ra", "dec", "pmra", "pmdec", "parallax"]
    return pd.concat([c[cols], k[cols], r[cols]], ignore_index=True)
def search(ds, ra, dec, bands):
    url = f"https://irsa.ipac.caltech.edu/ibe/search/wise/{ds}"
    for a in range(4):
        try:
            t = S.get(url, params={"POS": f"{ra},{dec}", "columns": "scan_id,frame_num,band,date_obs", "ct": "csv"}, timeout=120)
            t.raise_for_status(); d = pd.read_csv(io.StringIO(t.text))
            if len(d) == 0: return d.assign(mjd=[])
            d["mjd"] = Time(list(d.date_obs.str.strip()), format="iso", scale="utc").mjd; return d[d.band.isin(bands)]
        except Exception as e:
            time.sleep(5)
    raise RuntimeError(f"search failed {ds} {ra} {dec}")
def get(job):
    url, path = job
    if path.exists(): return 0
    for a in range(4):
        try:
            r = S.get(url, timeout=120); r.raise_for_status(); path.write_bytes(r.content); return len(r.content)
        except Exception:
            time.sleep(3)
    print("FAIL", url, file=sys.stderr); return 0
if __name__ == "__main__":
    T = targets(); T.to_csv("stage2/targets.csv", index=False)
    jobs, frames = [], []
    for _, t in T.iterrows():
        # search at the 2010.5 position (Gaia J2016 minus 5.5 yr of motion is < 0.5", irrelevant for coverage)
        for ds, bands in SETS.items():
            fr = search(ds, t.ra, t.dec, bands)
            for _, f in fr.iterrows():
                sid, fn, b = f.scan_id, int(f.frame_num), int(f.band)
                frames.append(dict(name=t["name"], ds=ds, scan_id=sid, frame_num=fn, band=b, mjd=f.mjd))
                d = OUT / t["name"]; d.mkdir(exist_ok=True)
                for typ in ["int", "unc", "msk"]:
                    ext = ".fits" if typ == "int" else ".fits.gz"
                    url = (f"https://irsa.ipac.caltech.edu/ibe/data/wise/{ds}/{sid[-2:]}/{sid}/{fn:03d}/"
                           f"{sid}{fn:03d}-w{b}-{typ}-1b{ext}?center={t.ra},{t.dec}&size=90arcsec")
                    jobs.append((url, d / f"{sid}{fn:03d}-w{b}-{typ}.fits"))
        print(t["name"], len(jobs), file=sys.stderr, flush=True) if len(frames) % 50 == 0 else None
    pd.DataFrame(frames).to_csv("stage2/frames.csv", index=False)
    print("files to fetch:", len(jobs), file=sys.stderr, flush=True)
    with ThreadPoolExecutor(8) as ex:
        n = sum(ex.map(get, jobs))
    print("bytes:", n, file=sys.stderr)
