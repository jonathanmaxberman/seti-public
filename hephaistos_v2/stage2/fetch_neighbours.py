"""CatWISE2020 neighbours of each candidate/control, for modelling in the image fit (deviation 5).

Every CatWISE2020 source within 35" of the star's 2010.4 position is kept, except
those within 4" of the star at 2010.4 or at the CatWISE epoch (2015.4). Those are
the star itself or the hypothesis region, and must not be absorbed by a fixed component.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, pyvo
from astropy.table import Table

sys.path.insert(0, str(Path(__file__).parent))
from fitlib import star_radec

ROOT = Path(__file__).parent
T = pd.read_csv(ROOT / "targets.csv").set_index("name")
T = T[T.kind.isin(["cand", "ctrl", "ctrl_fresh"])]
R_OUT, R_PROTECT = 35.0, 4.0

up = Table(dict(idx=np.arange(len(T)), ra=T.ra.values, dec=T.dec.values))
s = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
q = f"""SELECT u.idx, c.ra, c.dec, c.w1mpro, c.w2mpro FROM catwise_2020 c, TAP_UPLOAD.t u
WHERE CONTAINS(POINT('ICRS', c.ra, c.dec), CIRCLE('ICRS', u.ra, u.dec, {(R_OUT + 15) / 3600})) = 1"""
d = s.run_sync(q, uploads={"t": up}).to_table().to_pandas()
rows = []
for i, (name, t) in enumerate(T.iterrows()):
    x = d[d.idx == i]
    a10, d10 = star_radec(t, 55300.0); a15, d15 = star_radec(t, 57130.0)
    cd = np.cos(np.radians(d10))
    E = (x.ra - a10) * cd * 3600; N = (x.dec - d10) * 3600
    s10 = np.hypot(E, N); s15 = np.hypot((x.ra - a15) * cd * 3600, (x.dec - d15) * 3600)
    keep = (s10 < R_OUT) & (s10 > R_PROTECT) & (s15 > R_PROTECT)
    for (_, r), ok in zip(x.iterrows(), keep):
        if ok:
            rows.append(dict(name=name, ra=r.ra, dec=r.dec, w1=r.w1mpro, w2=r.w2mpro))
out = pd.DataFrame(rows); out.to_csv(ROOT / "neighbours.csv", index=False)
print(out.groupby("name").size().describe())
print(out[out.name.str.len() == 1].groupby("name").size())
