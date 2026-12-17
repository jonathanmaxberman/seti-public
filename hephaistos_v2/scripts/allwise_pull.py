"""AllWISE photometry for candidates + controls (nearest within 3" of Gaia position propagated to 2010.5)."""
import pandas as pd, numpy as np, pyvo
from astropy.table import Table
svc = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
c = pd.read_csv("data/gaia_candidates.csv").rename(columns={"cand": "name"})
k = pd.read_csv("data/controls.csv")
t = pd.concat([c[["name","ra","dec","pmra","pmdec"]], k[["name","ra","dec","pmra","pmdec"]]], ignore_index=True)
dt = 2010.5 - 2016.0
t["ra10"] = t.ra + t.pmra*dt/3.6e6/np.cos(np.radians(t.dec)); t["dec10"] = t.dec + t.pmdec*dt/3.6e6
up = Table({"idx": t.index.values.astype(int), "ra0": t.ra10.values, "dec0": t.dec10.values})
q = """SELECT u.idx, a.ra, a.dec, a.w1mpro, a.w2mpro, a.w3mpro, a.w3sigmpro, a.w3snr, a.w4mpro, a.w4snr, a.cc_flags, a.ext_flg
FROM allwise_p3as_psd a, TAP_UPLOAD.u u WHERE CONTAINS(POINT('ICRS',a.ra,a.dec), CIRCLE('ICRS',u.ra0,u.dec0,0.000833))=1"""
r = svc.run_sync(q, uploads={"u": up}).to_table().to_pandas()
r["sep"] = 3600*np.hypot((r.ra - t.loc[r.idx, "ra10"].values)*np.cos(np.radians(r.dec)), r.dec - t.loc[r.idx, "dec10"].values)
r = r.sort_values("sep").drop_duplicates("idx")
r["name"] = t.loc[r.idx, "name"].values
r.drop(columns="idx").to_csv("data/allwise.csv", index=False)
print(len(r), "of", len(t), "matched")
