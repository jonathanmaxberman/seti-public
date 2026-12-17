"""Pick up to 8 bright, isolated W3 reference stars (Gaia-matched) within 1.5 deg of each candidate."""
import numpy as np, pandas as pd, pyvo
from astropy.table import Table
from astroquery.gaia import Gaia
irsa = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
g = pd.read_csv("data/gaia_candidates.csv")
rows = []
for _, c in g.iterrows():
    q = f"""SELECT designation, ra, dec, w1mpro, w3mpro, w3snr, w4mpro, w4snr FROM allwise_p3as_psd
    WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{c.ra},{c.dec},1.5))=1
    AND w3mpro BETWEEN 6.5 AND 8.5 AND ext_flg=0 AND cc_flags='0000' AND nb=1 AND w1mpro > 6.5"""
    r = irsa.run_sync(q).to_table().to_pandas(); r["cand"] = c.cand; rows.append(r)
ref = pd.concat(rows, ignore_index=True)
# isolation: no other AllWISE source within 30"
up = Table({"idx": ref.index.values.astype(int), "ra0": ref.ra.values, "dec0": ref.dec.values})
nq = """SELECT u.idx, COUNT(*) AS n FROM allwise_p3as_psd a, TAP_UPLOAD.u u
WHERE CONTAINS(POINT('ICRS',a.ra,a.dec), CIRCLE('ICRS',u.ra0,u.dec0,0.008333))=1 GROUP BY u.idx"""
n = irsa.run_sync(nq, uploads={"u": up}).to_table().to_pandas().set_index("idx").n
ref["n30"] = n.reindex(ref.index).values
ref = ref[ref.n30 == 1]
# Gaia counterparts via the Gaia archive's AllWISE crossmatch
des = ",".join("'" + d.strip() + "'" for d in ref.designation)
gq = f"""SELECT x.original_ext_source_id AS des, s.source_id, s.ra AS gra, s.dec AS gdec, s.pmra, s.pmdec, s.parallax, s.phot_g_mean_mag
FROM gaiadr3.allwise_best_neighbour x JOIN gaiadr3.gaia_source s ON s.source_id=x.source_id
WHERE x.original_ext_source_id IN ({des}) AND s.pmra IS NOT NULL AND s.ruwe < 1.4"""
gm = Gaia.launch_job(gq).get_results().to_pandas()
ref["des"] = ref.designation.str.strip()
ref = ref.merge(gm, on="des")
ref = ref.sort_values("w3snr", ascending=False).groupby("cand").head(8).sort_values(["cand","w3snr"], ascending=[True,False])
ref["name"] = [f"{c}_r{i}" for c, i in zip(ref.cand, ref.groupby("cand").cumcount())]
ref.to_csv("stage2/refs.csv", index=False)
print(ref.groupby("cand").size().to_string()); print(ref[["name","w3mpro","w3snr","w4snr","phot_g_mean_mag"]].head(10).to_string())
