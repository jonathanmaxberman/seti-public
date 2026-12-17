"""Was the identified star inside the beam? Adds pointing flags to data/target_keys.csv.

The BL header RA/Dec (archive index) is compared with the Gaia position of the identified star (moved to J2000).
Findings before freezing (metadata only):
  * 286 scans carry RA = Dec = 0 or invalid Dec (missing)        -> 'header_missing', accepted (name identity).
  * 4,103 scans at negative Dec have the right RA (|dRA| < 1') but a Dec that is too close to zero by up to ~1.5 deg;
    2,516 of them match exactly the classic sign bug  dec_hdr = -D + (m/60 + s/3600)  for true dec -(D + m/60 + s/3600).
    A real mis-pointing would not keep RA exact, so this is probably a header-writing bug. Exact sign-bug matches ->
    'header_dec_signbug' (accepted); the rest -> 'header_dec_unexplained' (accepted in the primary analysis, but
    the pointing is unverified; results are also given without them).
  * otherwise the scan counts only if the offset <= 0.5 x FWHM at the scan's centre frequency
    (GBT FWHM = 12.6'/f_GHz; Parkes 64 m FWHM = 19.7'/f_GHz)                 -> 'ok' or 'offset_excluded'.
  * Deviation 1 (2026-12-11): scans with RA right (< 1') but any other Dec mismatch (e.g. sign flips, Dec pushed
    away from zero) are flagged 'header_dec_other'. The frozen rule excludes them; the 'broad' run accepts them.
"""
import numpy as np
import pandas as pd

k = pd.read_csv("data/target_keys.csv")
s = pd.read_csv("data/scans.csv")[["scan_id", "telescope", "ra", "decl", "center_freqs"]]
tg = pd.read_csv("data/targets_gaia.csv").drop_duplicates("tkey")[["tkey", "ra", "dec", "pmra", "pmdec"]]
k = k.drop(columns=[c for c in k.columns if c in ("pointing_flag", "beam_halfwidth_arcsec")])
m = k.merge(s, on="scan_id", how="left").merge(tg.rename(columns={"ra": "ra_g", "dec": "dec_g"}), on="tkey", how="left")
dec0 = m["dec_g"].to_numpy() - np.nan_to_num(m["pmdec"].to_numpy()) * 16 / 3.6e6
ra0 = m["ra_g"].to_numpy() - np.nan_to_num(m["pmra"].to_numpy()) * 16 / 3.6e6 / np.cos(np.radians(m["dec_g"].to_numpy()))
dra = ((m["ra"].to_numpy() - ra0 + 180) % 360 - 180) * np.cos(np.radians(dec0)) * 60
hd = m["decl"].to_numpy()
fmid = np.array([np.median([float(v) for v in str(x).split("|")]) for x in m["center_freqs"]]) / 1000.0
fwhm = np.where(m["telescope"].to_numpy() == "GBT", 12.6, 19.7) / fmid  # arcmin
half = 0.5 * fwhm * 60
off = m["bl_offset_arcsec"].to_numpy()
missing = (m["ra"].to_numpy() == 0) & (hd == 0) | ~np.isfinite(hd) | (np.abs(hd) > 90)
decbug = ~missing & (np.abs(dra) < 1) & (dec0 < 0) & (hd > dec0) & (hd <= 0.5)
# deviation 1 (2026-12-11, after the event mapping): any other Dec mismatch with RA right to < 1'
decother = ~missing & ~decbug & (np.abs(dra) < 1)
# exact sign-bug model, evaluated on the star's J2000 declination (tolerance 1 arcmin)
D = np.floor(-dec0)
signbug = decbug & (np.abs((-D + (-dec0 - D)) - hd) * 60 < 1.0)
flag = np.where(~np.isfinite(m["ra_g"].to_numpy()), "no_star",
                np.where(missing, "header_missing",
                         np.where(off <= half, "ok",
                                  np.where(signbug, "header_dec_signbug",
                                           np.where(decbug, "header_dec_unexplained",
                                                    np.where(decother, "header_dec_other", "offset_excluded"))))))
k["beam_halfwidth_arcsec"] = half
k["pointing_flag"] = flag
k.to_csv("data/target_keys.csv", index=False)
print(pd.Series(flag).value_counts().to_dict())
