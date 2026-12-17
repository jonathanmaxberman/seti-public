"""Pull WISE/NEOWISE single-exposure detections within 8" of each target, via IRSA TAP upload joins.
Tables: allsky_4band_p1bs_psd (2010 cryo), allsky_3band_p1bs_psd, allsky_2band_p1bs_psd, neowiser_p1bs_psd (2013-2024).
Usage: neowise_pull.py <input csv with name,ra,dec> <out csv>"""
import sys, time, pandas as pd, pyvo
from astropy.table import Table
svc = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")
TABLES = {"allsky_4band_p1bs_psd": "w1mpro,w1sigmpro,w2mpro,w2sigmpro,w3mpro,w3sigmpro,w4mpro,w4sigmpro",
          "allsky_3band_p1bs_psd": "w1mpro,w1sigmpro,w2mpro,w2sigmpro,w3mpro,w3sigmpro",
          "allsky_2band_p1bs_psd": "w1mpro,w1sigmpro,w2mpro,w2sigmpro",
          "neowiser_p1bs_psd": "w1mpro,w1sigmpro,w2mpro,w2sigmpro"}
R = 8 / 3600
def run(q, up):
    for attempt in range(4):
        try:
            return svc.run_sync(q, uploads={"u": up}).to_table().to_pandas()
        except Exception as e:
            print("retry", e, file=sys.stderr); time.sleep(10)
    raise RuntimeError("query failed")
if __name__ == "__main__":
    tgt = pd.read_csv(sys.argv[1]).reset_index(drop=True)
    res = []
    for start in range(0, len(tgt), 25):
        chunk = tgt.iloc[start:start + 25]
        up = Table({"idx": chunk.index.values.astype(int), "ra0": chunk.ra.values, "dec0": chunk.dec.values})
        for t, cols in TABLES.items():
            cl = ",".join("n." + x for x in cols.split(","))
            q = (f"SELECT u.idx, n.ra, n.dec, n.sigra, n.sigdec, n.mjd, n.qual_frame, n.cc_flags, n.nb, n.na, "
                 f"n.saa_sep, n.moon_masked, {cl} FROM {t} n, TAP_UPLOAD.u u "
                 f"WHERE CONTAINS(POINT('ICRS',n.ra,n.dec), CIRCLE('ICRS',u.ra0,u.dec0,{R}))=1")
            df = run(q, up); df["table"] = t; res.append(df)
            print(start, t, len(df), file=sys.stderr)
    out = pd.concat(res, ignore_index=True)
    out["name"] = tgt.loc[out.idx, "name"].values
    out.to_csv(sys.argv[2], index=False)
    print(out.groupby(["name", "table"]).size().unstack(fill_value=0).to_string(), file=sys.stderr)
