"""Verify candidate Gaia DR3 IDs and pull astrometry. Output: data/gaia_candidates.csv"""
import sys, pandas as pd
from pathlib import Path
from astroquery.gaia import Gaia
D = Path(__file__).resolve().parents[1] / "data"
c = pd.read_csv(D / "candidates.csv", dtype={"gaia_dr3_source_id": str})
ids = ",".join(c.gaia_dr3_source_id)
q = f"""SELECT source_id, ra, dec, ref_epoch, parallax, pmra, pmdec, pmra_error, pmdec_error,
 phot_g_mean_mag, bp_rp, ruwe FROM gaiadr3.gaia_source WHERE source_id IN ({ids})"""
g = Gaia.launch_job(q).get_results().to_pandas()
g["source_id"] = g.source_id.astype(str)
m = c.merge(g, left_on="gaia_dr3_source_id", right_on="source_id", how="left")
m["pm_tot_masyr"] = (m.pmra**2 + m.pmdec**2) ** 0.5
m["move_2010_2024_arcsec"] = m.pm_tot_masyr * 14.1 / 1000
m.to_csv(D / "gaia_candidates.csv", index=False)
print(m[["cand","source_id","ra_deg","ra","dec_deg","dec","plx_mas","parallax","pm_tot_masyr","move_2010_2024_arcsec","phot_g_mean_mag","ruwe"]].to_string())
