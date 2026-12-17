"""Identify BL targets in Gaia DR3.

Why two routes: the archive's per-file RA/Dec is sometimes not the target position (e.g. HIP2 is listed at
Dec -19.179 in four sessions and at its true -19.499 in a fifth), so names are more reliable than coordinates
for Hipparcos targets, which are most of the BL star sample.
1. Names 'HIP<n>' -> Gaia DR3 source via gaiadr3.hipparcos2_best_neighbour (ESA Gaia TAP, fetched whole,
   data/raw/gaia_hip2_best_neighbour.csv). tkey = target name.
2. Other names (and HIP names without a best neighbour) -> cone match of the BL position (IRSA TAP gaia_dr3_source upload join, 30" cone, Gaia moved to
   J2000 with its proper motion, brightest source within 5"). tkey = 'pos:' + pid.
Astrometry for route 1 from IRSA (upload join on source_id). ESA TAP rejected upload jobs (overload) 2026-12-11.
Outputs: data/targets_gaia.csv (one row per tkey with Gaia astrometry), data/raw/gaia_cone30.csv.gz,
         data/target_keys.csv (scan -> tkey, with offset of the BL position from the star).
"""
import numpy as np
import pandas as pd
import pyvo
from astropy.table import Table

COLS = ("g.source_id, g.ra, g.dec, g.parallax, g.parallax_error, g.pmra, g.pmra_error, g.pmdec, g.pmdec_error, "
        "g.radial_velocity, g.radial_velocity_error, g.phot_g_mean_mag, g.ruwe")
svc = pyvo.dal.TAPService("https://irsa.ipac.caltech.edu/TAP")

s = pd.read_csv("data/scans.csv")
s = s[~s["is_diag"].to_numpy()].copy()
names = s["target"].astype(str)
s["hip"] = pd.to_numeric(names.str.extract(r"^HIP\s?(\d+)$")[0], errors="coerce")

# ---- route 1: Hipparcos names
bn = pd.read_csv("data/raw/gaia_hip2_best_neighbour.csv")
hips = pd.DataFrame({"hip": np.unique(s["hip"].dropna().astype(int))})
n_hip_names = len(hips)
hips = hips.merge(bn, on="hip", how="inner")  # inner: keeps source_id int64 (NaN would force float and corrupt IDs)
print("HIP targets", n_hip_names, "with Gaia best neighbour", len(hips))
ids = hips["source_id"].astype(np.int64).to_numpy()
res = []
for i in range(0, len(ids), 3000):
    up = Table({"sid": ids[i:i + 3000]})
    q = f"SELECT {COLS} FROM gaia_dr3_source g, TAP_UPLOAD.tt u WHERE g.source_id = u.sid"
    res.append(svc.run_async(q, uploads={"tt": up}, maxrec=100000).to_table().to_pandas())
gh = pd.concat(res, ignore_index=True)
gh = hips.merge(gh, on="source_id", how="inner")
gh["tkey"] = "HIP" + gh["hip"].astype(int).astype(str)
gh["route"] = "hip_name"

# ---- route 2: positions for non-HIP names
# (also HIP names that have no Gaia best neighbour, e.g. very bright stars: fall back to their BL position)
s["hip_ok"] = s["hip"].isin(hips["hip"]).to_numpy()
o = s[~s["hip_ok"].to_numpy() & ~s["bad_coords"].to_numpy()]
pts = o.groupby("pid").agg(ra=("ra", "first"), dec=("decl", "first"), target=("target", "first"),
                           n_scans=("scan_id", "size")).reset_index()
pts["k"] = np.arange(len(pts))
res = []
for i in range(0, len(pts), 2000):
    up = Table.from_pandas(pts.iloc[i:i + 2000][["k", "ra", "dec"]].rename(columns={"k": "kid", "ra": "ra0", "dec": "de0"}))
    q = (f"SELECT u.kid AS k, {COLS} FROM gaia_dr3_source g, TAP_UPLOAD.tt u "
         "WHERE CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.ra0, u.de0, 30.0/3600.0)) = 1")
    res.append(svc.run_async(q, uploads={"tt": up}, maxrec=2000000).to_table().to_pandas())
    print("cone", i, len(res[-1]), flush=True)
g = pd.concat(res, ignore_index=True)
g.to_csv("data/raw/gaia_cone30.csv.gz", index=False, compression="gzip")
k = g["k"].to_numpy()
pmra, pmdec = np.nan_to_num(g["pmra"].to_numpy()), np.nan_to_num(g["pmdec"].to_numpy())
dec0 = g["dec"].to_numpy() - pmdec * 16 / 3.6e6
ra0 = g["ra"].to_numpy() - pmra * 16 / 3.6e6 / np.cos(np.radians(g["dec"].to_numpy()))
pra, pdec = pts["ra"].to_numpy()[k], pts["dec"].to_numpy()[k]
g["sep2000"] = np.hypot((ra0 - pra) * np.cos(np.radians(pdec)) * 3600, (dec0 - pdec) * 3600)
g = g[g["sep2000"].to_numpy() <= 5.0].copy()
g["gsort"] = np.nan_to_num(g["phot_g_mean_mag"].to_numpy(), nan=99.0)
g = g.sort_values(["k", "gsort", "sep2000"]).drop_duplicates("k").drop(columns=["gsort"])
gp = pts.drop(columns=["ra", "dec"]).merge(g, on="k", how="inner")
gp["tkey"] = "pos:" + gp["pid"]
gp["route"] = "cone"
print("cone pointings", len(pts), "matched", len(gp))

cols = ["tkey", "route", "source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmra_error", "pmdec",
        "pmdec_error", "radial_velocity", "radial_velocity_error", "phot_g_mean_mag", "ruwe"]
tg = pd.concat([gh[cols], gp[cols]], ignore_index=True)
tg.to_csv("data/targets_gaia.csv", index=False)

# ---- key map for scans, with offset of BL position from the star (metadata check)
s["tkey"] = np.where(s["hip_ok"].to_numpy(), "HIP" + s["hip"].fillna(0).astype(int).astype(str), "pos:" + s["pid"])
km = s[["scan_id", "tkey", "ra", "decl"]].merge(
    tg[["tkey", "ra", "dec", "pmra", "pmdec"]].drop_duplicates("tkey").rename(columns={"ra": "ra_g", "dec": "dec_g"}),
    on="tkey", how="left")
dd = km["dec_g"].to_numpy() - np.nan_to_num(km["pmdec"].to_numpy()) * 16 / 3.6e6
rr = km["ra_g"].to_numpy() - np.nan_to_num(km["pmra"].to_numpy()) * 16 / 3.6e6 / np.cos(np.radians(km["dec_g"].to_numpy()))
dra = ((km["ra"].to_numpy() - rr + 180) % 360 - 180) * np.cos(np.radians(dd))
km["bl_offset_arcsec"] = np.hypot(dra, km["decl"].to_numpy() - dd) * 3600
km[["scan_id", "tkey", "bl_offset_arcsec"]].to_csv("data/target_keys.csv", index=False)
print("targets with Gaia", len(tg), "(HIP route", len(gh), ", cone", len(gp), ")")
print("scans keyed to a Gaia star:", int(km["ra_g"].notna().sum()), "of", len(km),
      "; BL position > 60\" from star:", int((km["bl_offset_arcsec"] > 60).sum()))
