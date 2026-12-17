"""Pick up to 15 matched Gaia DR3 control M dwarfs per candidate (PREREG.md). Gaia only; no WISE data looked at."""
import pandas as pd
from pathlib import Path
from astroquery.gaia import Gaia
D = Path(__file__).resolve().parents[1] / "data"
g = pd.read_csv(D / "gaia_candidates.csv", dtype={"source_id": str})
out = []
for _, c in g.iterrows():
    q = f"""SELECT TOP 200 source_id, ra, dec, parallax, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe,
      random_index FROM gaiadr3.gaia_source
      WHERE 1=CONTAINS(POINT(ra,dec), CIRCLE({c.ra},{c.dec},3))
      AND phot_g_mean_mag BETWEEN {c.phot_g_mean_mag-0.5} AND {c.phot_g_mean_mag+0.5}
      AND bp_rp BETWEEN {c.bp_rp-0.3} AND {c.bp_rp+0.3}
      AND parallax BETWEEN 3 AND 8 AND ruwe < 1.4
      AND SQRT(pmra*pmra+pmdec*pmdec) BETWEEN 10 AND 120
      AND source_id != {c.source_id}
      ORDER BY random_index"""
    r = Gaia.launch_job(q).get_results().to_pandas().head(15)
    r["cand"] = c.cand; r["name"] = [f"{c.cand}_c{i:02d}" for i in range(len(r))]
    print(c.cand, len(r)); out.append(r)
pd.concat(out).to_csv(D / "controls.csv", index=False)
