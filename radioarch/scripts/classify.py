"""Join geometry to scans; build per-scan ellipsoid classes, Earth Transit Zone flags, test and control cadences.

Inputs : data/scans.csv, data/pointings.csv, data/targets_gaia.csv, data/ellipsoid_times.csv,
         results/transit_scans.csv
Outputs: results/ellipsoid_scans.csv, results/etz_targets.csv, results/cadences.csv,
         results/test_cadences.csv, results/control_cadences.csv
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
from astropy.coordinates import SkyCoord, GeocentricTrueEcliptic, BarycentricMeanEcliptic
import astropy.units as u

DAY = 1 / 365.25


def year(mjd):
    return 2000.0 + (mjd - 51544.5) / 365.25


s = pd.read_csv("data/scans.csv")
tk = pd.read_csv("data/target_keys.csv")
tg = pd.read_csv("data/targets_gaia.csv")
el = pd.read_csv("data/ellipsoid_times.csv")
s = s[~s["is_diag"].to_numpy()].merge(tk, on="scan_id", how="inner")
s = s[~s["pointing_flag"].isin(EXCL).to_numpy()]  # star outside the beam (pointing_check.py)
s = s.merge(tg[["tkey", "source_id", "route", "phot_g_mean_mag", "ruwe"]], on="tkey", how="inner")
s = s.merge(el, on="source_id", how="inner")
tg = tg.merge(el[["source_id", "dist_pc"]], on="source_id", how="inner")
tg["target"] = tg["tkey"]
ty = year(s["mjd"].to_numpy() + 150 / 86400)
for sn in ["SN1987A", "SN2023ixf"]:
    sig = s[f"{sn}_sigT_yr"].to_numpy()
    dT = ty - s[f"{sn}_Tcross_yr"].to_numpy()
    win = np.maximum(2 * sig, 1 * DAY)
    good = s["plx_over_err"].to_numpy() >= 5
    on = good & (np.abs(dT) <= win)
    cls = np.where(~good | (sig > 1.0), "unconstrained",
                   np.where(on & (sig <= 30 * DAY), "secure",
                            np.where(on, "possible", "off")))
    s[f"{sn}_dT_days"] = dT * 365.25
    s[f"{sn}_sigT_days"] = sig * 365.25
    s[f"{sn}_nsig"] = dT / sig
    s[f"{sn}_class"] = cls
s.to_csv(f"{OUT}/ellipsoid_scans.csv", index=False)
print("Gaia-matched non-diag scans", len(s), "stars", s["source_id"].nunique(),
      "with plx/err>=5:", int((s["plx_over_err"] >= 5).sum()))
for sn in ["SN1987A", "SN2023ixf"]:
    print(sn, s.groupby(f"{sn}_class").size().to_dict(),
          "ON scans:", s[s["is_on"]].groupby(f"{sn}_class").size().to_dict())

# Earth Transit Zone (ecliptic latitude, J2000 mean ecliptic)
tgt = tg.drop_duplicates("source_id")
c = SkyCoord(tgt["ra"].to_numpy() * u.deg, tgt["dec"].to_numpy() * u.deg).transform_to(BarycentricMeanEcliptic())
beta = c.lat.deg
etz = pd.DataFrame({"source_id": tgt["source_id"].to_numpy(), "target": tgt["target"].to_numpy(),
                    "dist_pc": tgt["dist_pc"].to_numpy(), "ecl_lat_deg": beta,
                    "ETZ": np.abs(beta) <= 0.2665, "near_ETZ": np.abs(beta) <= 0.7665})
etz = etz[etz["near_ETZ"].to_numpy()]
etz.to_csv(f"{OUT}/etz_targets.csv", index=False)
print("ETZ stars", int(etz["ETZ"].sum()), "near-ETZ", len(etz))

# ---------------- cadences, test and control sets ----------------
allscans = pd.read_csv("data/scans.csv")
allscans = allscans[allscans["is_on"].to_numpy() & ~allscans["is_diag"].to_numpy()]
allscans = allscans.merge(tk[["scan_id", "pointing_flag"]], on="scan_id", how="left")
allscans = allscans[~allscans["pointing_flag"].isin(EXCL).to_numpy()]
key = ["session_id", "target", "band", "telescope"]
cad = allscans.groupby(key).agg(mjd_start=("mjd", "min"), mjd_end=("mjd", "max"), n_on_scans=("scan_id", "size"),
                                ra=("ra", "first"), decl=("decl", "first"), dir=("dir", "first")).reset_index()
cad["cadence_id"] = np.arange(len(cad))
# session-level total bytes (whole ABACAD cadence incl. OFF pointings)
sess_bytes = pd.read_csv("data/scans.csv").groupby("session_id").agg(
    session_bytes=("total_bytes", "sum"), session_maxfile=("max_file_bytes", "max"),
    session_scans=("scan_id", "size")).reset_index()
cad = cad.merge(sess_bytes, on="session_id", how="left")

rank = {"secure": 3, "possible": 2, "no_error": 1, "unconstrained": 0, "off": 0, "out": 0}
# ellipsoid per cadence: best class over its ON scans; control if all ON scans |dT| > 5 sigma and > 30 d
e = s[s["is_on"].to_numpy()]
for sn in ["SN1987A", "SN2023ixf"]:
    r = e[f"{sn}_class"].map(rank).to_numpy()
    far = (np.abs(e[f"{sn}_nsig"].to_numpy()) > 5) & (np.abs(e[f"{sn}_dT_days"].to_numpy()) > 30) & \
          (e[f"{sn}_class"].to_numpy() != "unconstrained")
    tmp = pd.DataFrame({"session_id": e["session_id"].to_numpy(), "target": e["target"].to_numpy(),
                        "band": e["band"].to_numpy(), "telescope": e["telescope"].to_numpy(), "r": r, "far": far,
                        "absdT": np.abs(e[f"{sn}_dT_days"].to_numpy()), "sig": e[f"{sn}_sigT_days"].to_numpy(),
                        "src": e["source_id"].to_numpy()})
    agg = tmp.groupby(key).agg(r=("r", "max"), far=("far", "all"), absdT=("absdT", "min"), sig=("sig", "first"),
                               source_id=("src", "first")).reset_index()
    inv = {3: "secure", 2: "possible", 0: "off"}
    agg[f"{sn}_class"] = agg["r"].map(inv)
    agg[f"{sn}_ctrl"] = agg["far"]
    agg[f"{sn}_min_absdT_d"] = agg["absdT"]
    agg[f"{sn}_sigT_d"] = agg["sig"]
    cad = cad.merge(agg[key + ["source_id", f"{sn}_class", f"{sn}_ctrl", f"{sn}_min_absdT_d", f"{sn}_sigT_d"]]
                    if sn == "SN1987A" else agg[key + [f"{sn}_class", f"{sn}_ctrl", f"{sn}_min_absdT_d", f"{sn}_sigT_d"]],
                    on=key, how="left")
# transit per cadence (ON scans), confirmed and TOI separately
t = pd.read_csv(f"{OUT}/transit_scans.csv")
t = t[t["is_on"].to_numpy()]
for lab, m in [("conf", t["src"].to_numpy() == "pscomppars"), ("toi", t["src"].to_numpy() != "pscomppars")]:
    tt = t[m]
    tmp = pd.DataFrame({"session_id": tt["session_id"].to_numpy(), "target": tt["target"].to_numpy(),
                        "band": tt["band"].to_numpy(), "telescope": tt["telescope"].to_numpy(),
                        "r": tt["transit_class"].map(rank).to_numpy(), "pin": tt["P_in_transit"].fillna(1).to_numpy(),
                        "planet": tt["planet"].to_numpy()})
    tmp["pl_hit"] = np.where(tmp["r"] >= 2, tmp["planet"], "")
    agg = tmp.groupby(key).agg(r=("r", "max"), pmax=("pin", "max"),
                               planets=("planet", lambda x: "|".join(sorted(set(x)))),
                               planets_in=("pl_hit", lambda x: "|".join(sorted(set(v for v in x if v))))).reset_index()
    agg[f"tr_{lab}_class"] = agg["r"].map({3: "secure", 2: "possible", 1: "no_error", 0: "out"})
    agg[f"tr_{lab}_ctrl"] = (agg["r"] == 0) & (agg["pmax"] < 0.01)
    agg[f"tr_{lab}_planets"] = agg["planets"]
    agg[f"tr_{lab}_planets_in"] = agg["planets_in"]
    cad = cad.merge(agg[key + [f"tr_{lab}_class", f"tr_{lab}_ctrl", f"tr_{lab}_planets", f"tr_{lab}_planets_in"]],
                    on=key, how="left")
etz_ids = set(etz.loc[etz["ETZ"].to_numpy(), "source_id"])
cad["ETZ"] = cad["source_id"].isin(etz_ids)
cad.to_csv(f"{OUT}/cadences.csv", index=False)

tests = []
for col in ["SN1987A_class", "SN2023ixf_class", "tr_conf_class", "tr_toi_class"]:
    for c in ["secure", "possible", "no_error"]:
        k = (cad[col] == c).to_numpy()
        if k.any():
            d = cad[k].copy()
            d["test_kind"] = col.replace("_class", "")
            d["tier"] = c
            tests.append(d)
tests = pd.concat(tests, ignore_index=True) if tests else pd.DataFrame()
tests.to_csv(f"{OUT}/test_cadences.csv", index=False)

# controls: same target+band (primary), same session other ON targets (secondary)
ctrl = []
for _, r in tests.drop_duplicates(["cadence_id", "test_kind"]).iterrows():
    kind = r["test_kind"]
    ccol = {"SN1987A": "SN1987A_ctrl", "SN2023ixf": "SN2023ixf_ctrl", "tr_conf": "tr_conf_ctrl",
            "tr_toi": "tr_toi_ctrl"}[kind]
    same = cad[(cad["target"] == r["target"]).to_numpy() & (cad["band"] == r["band"]).to_numpy()
               & (cad["telescope"] == r["telescope"]).to_numpy() & (cad[ccol] == True).to_numpy()]
    for _, c in same.iterrows():
        ctrl.append({"test_cadence_id": r["cadence_id"], "test_kind": kind, "control_type": "same_target",
                     "cadence_id": c["cadence_id"]})
    sess = cad[(cad["session_id"] == r["session_id"]).to_numpy() & (cad["target"] != r["target"]).to_numpy()]
    for _, c in sess.iterrows():
        ctrl.append({"test_cadence_id": r["cadence_id"], "test_kind": kind, "control_type": "same_session",
                     "cadence_id": c["cadence_id"]})
ctrl = pd.DataFrame(ctrl)
ctrl.to_csv(f"{OUT}/control_cadences.csv", index=False)
print("ON cadences", len(cad))
if len(tests):
    print(tests.groupby(["test_kind", "tier"]).size())
if len(ctrl):
    print(ctrl.groupby(["test_kind", "control_type"]).size())
