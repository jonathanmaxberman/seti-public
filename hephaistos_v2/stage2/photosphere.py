"""Empirical M-dwarf photospheric colours W1-W3, W1-W4 versus BP-RP, from bright nearby Gaia stars matched to AllWISE
(well detected, so no Malmquist bias from faint W3). Output: results/photosphere.csv (one row per candidate)."""
import numpy as np, pandas as pd, pyvo
from astropy.table import Table
from astroquery.gaia import Gaia
g = pd.read_csv("data/gaia_candidates.csv")
lo, hi = g.bp_rp.min() - 0.2, g.bp_rp.max() + 0.2
s = Gaia.launch_job_async(f"""SELECT source_id, ra, dec, pmra, pmdec, bp_rp FROM gaiadr3.gaia_source
  WHERE parallax > 40 AND ruwe < 1.4 AND phot_g_mean_mag < 13.5 AND bp_rp BETWEEN {lo} AND {hi}""").get_results().to_pandas()
dt = 2010.5 - 2016.0
s["ra0"] = s.ra + s.pmra * dt / 3.6e6 / np.cos(np.radians(s.dec)); s["dec0"] = s.dec + s.pmdec * dt / 3.6e6
print("Gaia stars:", len(s))
irsa = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
up = Table({"idx": np.arange(len(s)), "ra0": s.ra0.values, "dec0": s.dec0.values})
a = irsa.run_sync("""SELECT u.idx, a.w1mpro, a.w3mpro, a.w4mpro, a.w3sigmpro, a.w4sigmpro, a.cc_flags, a.ext_flg
  FROM allwise_p3as_psd a, TAP_UPLOAD.u u WHERE CONTAINS(POINT('ICRS',a.ra,a.dec), CIRCLE('ICRS',u.ra0,u.dec0,0.000833))=1""",
  uploads={"u": up}).to_table().to_pandas()
a = a.drop_duplicates("idx", keep=False)
a["bp_rp"] = s.bp_rp.values[a.idx]
a = a[(a.ext_flg == 0) & (a.cc_flags == "0000") & (a.w1mpro.between(5.5, 9.5)) & (a.w3sigmpro < 0.05) & (a.w4sigmpro < 0.2)]
print("clean AllWISE matches:", len(a))
rows = []
for _, c in g.iterrows():
    r = a[(a.bp_rp - c.bp_rp).abs() < 0.15]
    w13, w14 = r.w1mpro - r.w3mpro, r.w1mpro - r.w4mpro
    mad = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))
    rows.append(dict(cand=c.cand, bp_rp=c.bp_rp, n=len(r), w1w3=np.median(w13), w1w3_sd=mad(w13), w1w4=np.median(w14), w1w4_sd=mad(w14)))
p = pd.DataFrame(rows); p.to_csv("stage2/results/photosphere.csv", index=False); print(p.round(3).to_string())
