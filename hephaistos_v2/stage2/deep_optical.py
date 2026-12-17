"""Legacy Survey DR10 check around each candidate and control (Stage 2, step 5).

For each target, list every DR10 Tractor source within 15" of the star's
cryogenic-WISE (2010.4) position. Report:
  - the star's own forced unWISE W1/W3/W4 photometry (Tractor fits the star and
    neighbours jointly at optical positions, so this is an independent deblend);
  - non-stellar neighbours: separation from the 2010 star position, type, r mag,
    and forced W3 flux.
Controls give the base rate of neighbours for comparison.
"""
import sys, concurrent.futures as cf
from pathlib import Path
import numpy as np, pandas as pd, pyvo

sys.path.insert(0, str(Path(__file__).parent))
from fitlib import star_radec

ROOT = Path(__file__).parent
T = pd.read_csv(ROOT / "targets.csv").set_index("name")
T = T[T.kind.isin(["cand", "ctrl"])]
gid = pd.read_csv(ROOT.parent / "data" / "gaia_candidates.csv").set_index("cand").source_id
cid = pd.read_csv(ROOT.parent / "data" / "controls.csv").set_index("name").source_id
SRC = pd.concat([gid, cid])
MJD_CRYO = 55300.0  # 2010 Apr, middle of the cryogenic survey
AB_MINUS_VEGA = {1: 2.699, 2: 3.339, 3: 5.174, 4: 6.620}
tap = pyvo.dal.TAPService("https://datalab.noirlab.edu/tap")
COLS = ("ra,dec,type,ref_cat,ref_id,mag_g,mag_r,mag_z,shape_r,"
        "flux_w1,flux_ivar_w1,flux_w3,flux_ivar_w3,flux_w4,flux_ivar_w4")


def vega(f, b):
    return np.where(f > 0, 22.5 - 2.5 * np.log10(np.clip(f, 1e-9, None)) - AB_MINUS_VEGA[b], np.nan)


def one(name):
    t = T.loc[name]
    ra10, de10 = star_radec(t, MJD_CRYO)
    for _ in range(3):
        try:
            d = tap.run_sync(f"SELECT {COLS} FROM ls_dr10.tractor WHERE 't'=q3c_radial_query(ra,dec,{ra10},{de10},{15/3600})").to_table().to_pandas()
            break
        except Exception as e:
            err = e
    else:
        return name, None, str(err)
    d["sep10"] = 3600 * np.hypot((d.ra - ra10) * np.cos(np.radians(de10)), d.dec - de10)
    d["dE"] = 3600 * (d.ra - ra10) * np.cos(np.radians(de10)); d["dN"] = 3600 * (d.dec - de10)
    d["is_star"] = d.ref_id.astype("int64") == int(SRC[name])
    return name, d, None


def main():
    rows, nb = [], []
    with cf.ThreadPoolExecutor(6) as ex:
        for name, d, err in ex.map(one, T.index):
            t = T.loc[name]
            if d is None:
                rows.append(dict(name=name, kind=t.kind, group=t.group, status=f"query failed: {err}")); continue
            if len(d) == 0:
                rows.append(dict(name=name, kind=t.kind, group=t.group, status="no DR10 coverage")); continue
            s = d[d.is_star]
            r = dict(name=name, kind=t.kind, group=t.group, status="ok" if len(s) else "star not matched", n_src_15=len(d))
            if len(s):
                s = s.iloc[0]
                for b in (1, 3, 4):
                    f, iv = s[f"flux_w{b}"], s[f"flux_ivar_w{b}"]
                    r[f"star_w{b}"] = float(vega(f, b)); r[f"star_w{b}_snr"] = float(f * np.sqrt(iv)) if iv > 0 else np.nan
                r["star_w1_w3"] = r["star_w1"] - r["star_w3"]
            o = d[~d.is_star].sort_values("sep10")
            for R in (2, 3, 5, 8):
                r[f"n_nb_{R}"] = int((o.sep10 < R).sum())
                r[f"n_ext_{R}"] = int(((o.sep10 < R) & (o.type != "PSF")).sum())
            if len(o):
                n = o.iloc[0]
                r.update(nn_sep=n.sep10, nn_dE=n.dE, nn_dN=n.dN, nn_type=n.type, nn_r=n.mag_r, nn_w3=float(vega(n.flux_w3, 3)),
                         nn_w3_snr=float(n.flux_w3 * np.sqrt(n.flux_ivar_w3)) if n.flux_ivar_w3 > 0 else np.nan)
            rows.append(r)
            o = o[o.sep10 < 8].assign(name=name, kind=t.kind)
            nb.append(o)
    out = pd.DataFrame(rows); out.to_csv(ROOT / "results" / "deep_optical.csv", index=False)
    pd.concat(nb).to_csv(ROOT / "results" / "deep_optical_neighbours.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
    c = out[out.kind == "cand"]
    print(c[["name", "status", "star_w1_w3", "star_w3_snr", "n_ext_3", "n_ext_5", "nn_sep", "nn_dE", "nn_dN", "nn_type", "nn_r", "nn_w3", "nn_w3_snr"]].round(2).to_string())
    k = out[(out.kind == "ctrl") & (out.status == "ok")]
    print(f"\ncontrols with coverage: {len(k)}")
    for R in (3, 5):
        print(f"  frac with >=1 non-star source within {R}\": cand {(c[f'n_nb_{R}'] > 0).mean():.2f}  ctrl {(k[f'n_nb_{R}'] > 0).mean():.2f}")
    print(f"  median star W1-W3 (forced): cand {c.star_w1_w3.median():.2f}  ctrl {k.star_w1_w3.median():.2f}")


if __name__ == "__main__":
    main()
