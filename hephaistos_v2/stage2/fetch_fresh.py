"""Stage 2b: W3/W4 cutouts for fresh controls c05-c14 (PREREG_2b). Appends to targets.csv and frames.csv."""
import sys, pandas as pd
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, "stage2")
import fetch_frames as ff
SETS = {"allsky/4band_p1bm_frm": [3, 4], "cryo_3band/3band_p1bm_frm": [3]}
if __name__ == "__main__":
    k = pd.read_csv("data/controls.csv"); k = k[k.name.str[-2:].astype(int) >= 5].assign(kind="ctrl_fresh", group=lambda d: d.cand)
    T = k[["name", "kind", "group", "ra", "dec", "pmra", "pmdec", "parallax"]]
    old = pd.read_csv("stage2/targets.csv"); old = old[~old.name.isin(T.name)]
    pd.concat([old, T]).to_csv("stage2/targets.csv", index=False)
    def one(t):
        jobs, frames = [], []
        for ds, bands in SETS.items():
            fr = ff.search(ds, t.ra, t.dec, bands)
            for _, f in fr.iterrows():
                sid, fn, b = f.scan_id, int(f.frame_num), int(f.band)
                frames.append(dict(name=t["name"], ds=ds, scan_id=sid, frame_num=fn, band=b, mjd=f.mjd))
                d = ff.OUT / t["name"]; d.mkdir(exist_ok=True)
                for typ in ["int", "unc", "msk"]:
                    ext = ".fits" if typ == "int" else ".fits.gz"
                    jobs.append((f"https://irsa.ipac.caltech.edu/ibe/data/wise/{ds}/{sid[-2:]}/{sid}/{fn:03d}/"
                                 f"{sid}{fn:03d}-w{b}-{typ}-1b{ext}?center={t.ra},{t.dec}&size=90arcsec", d / f"{sid}{fn:03d}-w{b}-{typ}.fits"))
        return jobs, frames
    with ThreadPoolExecutor(6) as ex:
        res = list(ex.map(one, [t for _, t in T.iterrows()]))
    jobs = [j for r in res for j in r[0]]; frames = [f for r in res for f in r[1]]
    F = pd.read_csv("stage2/frames.csv"); F = F[~F.name.isin(T.name)]
    pd.concat([F, pd.DataFrame(frames)]).to_csv("stage2/frames.csv", index=False)
    print("files to fetch:", len(jobs), flush=True)
    with ThreadPoolExecutor(8) as ex:
        n = sum(ex.map(ff.get, jobs))
    print("bytes:", n, flush=True)
