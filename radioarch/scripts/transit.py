"""In-transit screen: for every radio scan of a known transiting-planet host (NASA Exoplanet Archive pscomppars)
or TESS planet candidate (TOI table, PC/APC), propagate the transit ephemeris to the scan epoch.

Scan epoch: BL MJD (UTC, scan start) + half the assumed scan length, converted to BJD_TDB toward the target.
n = round((t - T0)/P); Tn = T0 + n P; sigma_Tn = sqrt(sigma_T0^2 + n^2 sigma_P^2) (symmetrised errors).
Classes (PREREG.md):
  secure   : |t_mid - Tn| <= D/2 - 2 sigma_Tn  and sigma_Tn <= D/4
  possible : |t_mid - Tn| <= D/2 + 2 sigma_Tn  and not secure (includes all sigma_Tn > D/4 overlaps)
  out      : otherwise. Missing P/T0 errors -> class 'no_error' if formally in transit, else out.
Also P(in transit) = Phi((D/2 - x)/s) - Phi((-D/2 - x)/s), x = t_mid - Tn, s = sigma_Tn.
Input : data/scans.csv, data/pscomppars_transiting.csv, data/toi.csv
Output: results/transit_scans.csv (every scan x planet pair with a host match)
"""
import os
# RADIOARCH_RULE=prereg (default): exclude 'offset_excluded' and 'header_dec_other' (frozen rule);
# RADIOARCH_RULE=broad (deviation 1, 2026-12-11): accept 'header_dec_other' too. Outputs to results/ or results/broad/.
RULE = os.environ.get("RADIOARCH_RULE", "prereg")
OUT = "results" if RULE == "prereg" else "results/broad"
os.makedirs(OUT, exist_ok=True)
EXCL = ["offset_excluded"] + (["header_dec_other"] if RULE == "prereg" else [])

import numpy as np
import pandas as pd
from scipy.stats import norm
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
import astropy.units as u

SCAN_S = 300.0
MATCH_ARCSEC = 20.0
SITES = {
    "GBT": EarthLocation.from_geodetic(-79.8398 * u.deg, 38.4331 * u.deg, 807 * u.m),
    "Parkes": EarthLocation.from_geodetic(148.2635 * u.deg, -32.9984 * u.deg, 415 * u.m),
}


def load_planets():
    p = pd.read_csv("data/pscomppars_transiting.csv")
    p = pd.DataFrame({
        "planet": p["pl_name"], "host": p["hostname"], "src": "pscomppars",
        "ra": p["ra"], "dec": p["dec"], "pmra": p["sy_pmra"], "pmdec": p["sy_pmdec"],
        "P": p["pl_orbper"], "eP": 0.5 * (p["pl_orbpererr1"].abs() + p["pl_orbpererr2"].abs()),
        "T0": p["pl_tranmid"], "eT0": 0.5 * (p["pl_tranmiderr1"].abs() + p["pl_tranmiderr2"].abs()),
        "dur_h": p["pl_trandur"], "a_au": p["pl_orbsmax"], "rstar": p["st_rad"], "tic": p["tic_id"],
    })
    # duration fallback: central-transit estimate P/pi * R*/a
    miss = p["dur_h"].isna() & p["a_au"].notna() & p["rstar"].notna()
    p.loc[miss, "dur_h"] = (p["P"] * 24 / np.pi * (p["rstar"] * 0.00465047 / p["a_au"]))[miss]
    p["dur_src"] = np.where(miss, "estimated", "archive")
    t = pd.read_csv("data/toi.csv")
    t = t[t["tfopwg_disp"].isin(["PC", "APC"])]
    t = pd.DataFrame({
        "planet": "TOI-" + t["toi"].astype(str), "host": "TIC " + t["tid"].astype(str), "src": "toi_" + t["tfopwg_disp"],
        "ra": t["ra"], "dec": t["dec"], "pmra": t["st_pmra"], "pmdec": t["st_pmdec"],
        "P": t["pl_orbper"], "eP": 0.5 * (t["pl_orbpererr1"].abs() + t["pl_orbpererr2"].abs()),
        "T0": t["pl_tranmid"], "eT0": 0.5 * (t["pl_tranmiderr1"].abs() + t["pl_tranmiderr2"].abs()),
        "dur_h": t["pl_trandurh"], "tic": "TIC " + t["tid"].astype(str), "dur_src": "archive",
    })
    allp = pd.concat([p, t], ignore_index=True)
    allp = allp[allp["P"].notna() & allp["T0"].notna() & (allp["P"] > 0)].reset_index(drop=True)
    return allp


def main():
    s = pd.read_csv("data/scans.csv")
    s = s[~s["is_diag"].to_numpy()]
    # use the Gaia position of the identified star where available (archive RA/Dec is sometimes wrong)
    tk = pd.read_csv("data/target_keys.csv")
    tg = pd.read_csv("data/targets_gaia.csv")[["tkey", "ra", "dec"]].rename(columns={"ra": "g_ra", "dec": "g_dec"})
    s = s.merge(tk, on="scan_id", how="left").merge(tg, on="tkey", how="left").reset_index(drop=True)
    s = s[~s["pointing_flag"].isin(EXCL).to_numpy()].reset_index(drop=True)
    s["pos_src"] = np.where(s["g_ra"].notna(), "gaia", "bl_header")
    s["ra"] = s["g_ra"].fillna(s["ra"])
    s["decl"] = s["g_dec"].fillna(s["decl"])
    s = s[np.isfinite(s["ra"].to_numpy()) & (np.abs(s["decl"].to_numpy()) <= 90)].reset_index(drop=True)
    pl = load_planets()
    # host positions moved to J2000 (BL coordinates are J2000 catalogue positions); archive positions are
    # mostly Gaia-epoch, so back-propagate by 16 yr using proper motion (missing pm -> 0).
    pmra = pl["pmra"].fillna(0).to_numpy()
    pmdec = pl["pmdec"].fillna(0).to_numpy()
    dec0 = pl["dec"].to_numpy() - pmdec * 16 / 3.6e6
    ra0 = pl["ra"].to_numpy() - pmra * 16 / 3.6e6 / np.cos(np.radians(pl["dec"].to_numpy()))
    cp = SkyCoord(ra0 * u.deg, dec0 * u.deg)
    cp_now = SkyCoord(pl["ra"].to_numpy() * u.deg, pl["dec"].to_numpy() * u.deg)
    cs = SkyCoord(s["ra"].to_numpy() * u.deg, s["decl"].to_numpy() * u.deg)
    rows = []
    for cat in (cp, cp_now):
        idx_p, idx_s, sep, _ = cs.search_around_sky(cat, MATCH_ARCSEC * u.arcsec)
        rows.append(pd.DataFrame({"si": idx_s, "pi": idx_p, "sep": sep.arcsec}))
    m = pd.concat(rows).sort_values("sep").drop_duplicates(["si", "pi"]).reset_index(drop=True)
    si, pi = m["si"].to_numpy(), m["pi"].to_numpy()
    print("scan-planet pairs", len(m), "scans", len(np.unique(si)), "planets", len(np.unique(pi)))
    # BJD_TDB of scan midpoints
    bjd = np.empty(len(m))
    for site, loc in SITES.items():
        k = (s["telescope"].to_numpy()[si] == site)
        if not k.any():
            continue
        tt = Time(s["mjd"].to_numpy()[si][k] + SCAN_S / 2 / 86400, format="mjd", scale="utc", location=loc)
        tgt = SkyCoord(pl["ra"].to_numpy()[pi][k] * u.deg, pl["dec"].to_numpy()[pi][k] * u.deg)
        ltt = tt.light_travel_time(tgt, kind="barycentric")
        bjd[k] = (tt.tdb + ltt).jd
    P, eP = pl["P"].to_numpy()[pi], pl["eP"].to_numpy()[pi]
    T0, eT0 = pl["T0"].to_numpy()[pi], pl["eT0"].to_numpy()[pi]
    D = pl["dur_h"].to_numpy()[pi] / 24.0
    n = np.round((bjd - T0) / P)
    Tn = T0 + n * P
    sig = np.sqrt(eT0 ** 2 + (n * eP) ** 2)
    x = bjd - Tn
    half = D / 2
    has_err = np.isfinite(sig) & np.isfinite(D)
    secure = has_err & (np.abs(x) <= half - 2 * sig) & (sig <= D / 4)
    possible = has_err & ~secure & (np.abs(x) <= half + 2 * sig)
    noerr = ~has_err & np.isfinite(D) & (np.abs(x) <= half)
    cls = np.where(secure, "secure", np.where(possible, "possible", np.where(noerr, "no_error", "out")))
    with np.errstate(invalid="ignore", divide="ignore"):
        pin = norm.cdf((half - x) / sig) - norm.cdf((-half - x) / sig)
    out = s.iloc[si].reset_index(drop=True).copy()
    for c in ["planet", "host", "src", "tic", "P", "eP", "T0", "eT0", "dur_h", "dur_src"]:
        out[c] = pl[c].to_numpy()[pi]
    out["match_sep_arcsec"] = m["sep"].to_numpy()
    out["bjd_mid"] = bjd
    out["epoch_n"] = n
    out["Tn_bjd"] = Tn
    out["sigma_Tn_min"] = sig * 1440
    out["x_from_mid_min"] = x * 1440
    out["sigma_over_dur"] = sig / D
    out["P_in_transit"] = pin
    out["transit_class"] = cls
    out.to_csv(f"{OUT}/transit_scans.csv", index=False)
    print(pd.crosstab(out["transit_class"], out["is_on"]))


if __name__ == "__main__":
    main()
