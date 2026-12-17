"""Post-freeze step: map Price et al. 2020 event tables onto cadences, compare test vs control, vet, set limits.

Event tables (data/events/*_events.csv, seti.berkeley.edu/listen2019): one row per event group with Source,
FreqMid (MHz), DriftRates, Freqs, FileID (file name with guppi_<imjd>_<sec>), Nevent, SNR.
Coverage (Price et al. 2020, Sect. 2): GBT L and S, MJD 57388-58565; Parkes 10 cm, MJD 57708-58137.
A cadence is 'covered' if it is an ON cadence of that telescope/band inside that range.
Outputs: results/events_in_cadences.csv, results/event_stats.csv, results/events_vetted.csv, results/limits.csv
"""
import os
# RADIOARCH_RULE=prereg (default): exclude 'offset_excluded' and 'header_dec_other' (frozen rule);
# RADIOARCH_RULE=broad (deviation 1, 2026-12-11): accept 'header_dec_other' too. Outputs to results/ or results/broad/.
RULE = os.environ.get("RADIOARCH_RULE", "prereg")
OUT = "results" if RULE == "prereg" else "results/broad"
os.makedirs(OUT, exist_ok=True)
EXCL = ["offset_excluded"] + (["header_dec_other"] if RULE == "prereg" else [])

import ast
import re
import numpy as np
import pandas as pd
from scipy.stats import binomtest

COVER = {("GBT", "L"): (57388, 58565.99, "lband2019_events.csv"),
         ("GBT", "S"): (57388, 58565.99, "sband2019_events.csv"),
         ("Parkes", "10cm"): (57708, 58137.99, "pks10cm2019_events.csv")}
SEFD = {("GBT", "L"): 10.0, ("GBT", "S"): 12.0, ("GBT", "C"): 10.0, ("GBT", "X"): 15.0, ("Parkes", "10cm"): 35.0}
PC_M = 3.0857e16


def norm(name):
    return re.sub(r"_(S|R|B[0-9]{1,2})$", "", str(name)).upper().replace(" ", "")


cad = pd.read_csv(f"{OUT}/cadences.csv")
cad["tnorm"] = cad["target"].map(norm)
cad["covered"] = False
for (tel, band), (a, b, _) in COVER.items():
    k = (cad["telescope"] == tel).to_numpy() & (cad["band"] == band).to_numpy() & \
        (cad["mjd_start"].to_numpy() >= a) & (cad["mjd_start"].to_numpy() <= b)
    cad.loc[k, "covered"] = True

# ---- events -> cadences
ev = []
for (tel, band), (a, b, fn) in COVER.items():
    e = pd.read_csv(f"data/events/{fn}")
    e["telescope"], e["band"], e["table"] = tel, band, fn
    m = e["FileID"].astype(str).str.extract(r"guppi_(\d{5})_(\d+)_")
    e["mjd_file"] = m[0].astype(float) + m[1].astype(float) / 86400
    e["tnorm"] = e["Source"].map(norm)
    ev.append(e)
ev = pd.concat(ev, ignore_index=True).rename(columns={"Unnamed: 0": "row"})
ev["event_id"] = np.arange(len(ev))
c = cad[cad["covered"].to_numpy()][["cadence_id", "telescope", "band", "tnorm", "mjd_start", "mjd_end"]]
j = ev.merge(c, on=["telescope", "band", "tnorm"], how="left")
ok = (j["mjd_file"].to_numpy() >= j["mjd_start"].to_numpy() - 0.1) & (j["mjd_file"].to_numpy() <= j["mjd_end"].to_numpy() + 0.1)
j = j[ok]
unmapped = len(ev) - j["event_id"].nunique()
print("event groups", len(ev), "mapped to an archive ON cadence", j["event_id"].nunique(), "unmapped", unmapped)
j.to_csv(f"{OUT}/events_in_cadences.csv", index=False)
cnt = j.groupby("cadence_id").agg(n_groups=("event_id", "nunique"), n_events=("Nevent", "sum")).reset_index()
cad = cad.merge(cnt, on="cadence_id", how="left")
cad[["n_groups", "n_events"]] = cad[["n_groups", "n_events"]].fillna(0)

# ---- test vs control statistics
tests = pd.read_csv(f"{OUT}/test_cadences.csv")
ctrl = pd.read_csv(f"{OUT}/control_cadences.csv")
tk = pd.read_csv("data/target_keys.csv")
sc = pd.read_csv("data/scans.csv")[["scan_id", "session_id", "target", "band", "telescope", "is_on"]]
flags = sc.merge(tk[["scan_id", "pointing_flag"]], on="scan_id")
flags = flags[flags["is_on"].to_numpy()].groupby(["session_id", "target", "band", "telescope"])["pointing_flag"] \
    .agg(lambda x: "|".join(sorted(set(x)))).reset_index()
cad = cad.merge(flags, on=["session_id", "target", "band", "telescope"], how="left")
cad.to_csv(f"{OUT}/cadences_with_events.csv", index=False)
cv = cad.set_index("cadence_id")
rows = []
for kind in ["SN1987A", "tr_conf", "tr_toi"]:
    for tiers, tlabel in [(["secure"], "secure"), (["secure", "possible"], "secure+possible")]:
        for excl_unexpl in [False, True]:
            T = tests[(tests["test_kind"] == kind).to_numpy() & tests["tier"].isin(tiers).to_numpy()]["cadence_id"].unique()
            T = [t for t in T if cv.loc[t, "covered"]]
            if excl_unexpl:
                T = [t for t in T if "header_dec_unexplained" not in str(cv.loc[t, "pointing_flag"])]
            for ctype in ["same_target", "same_session"]:
                C = ctrl[(ctrl["test_kind"] == kind).to_numpy() & (ctrl["control_type"] == ctype).to_numpy()
                         & ctrl["test_cadence_id"].isin(T).to_numpy()]["cadence_id"].unique()
                C = [x for x in C if cv.loc[x, "covered"] and x not in T]
                if excl_unexpl:
                    C = [x for x in C if "header_dec_unexplained" not in str(cv.loc[x, "pointing_flag"])]
                kt = int(cv.loc[T, "n_groups"].sum()) if T else 0
                kc = int(cv.loc[C, "n_groups"].sum()) if C else 0
                p = binomtest(kt, kt + kc, len(T) / (len(T) + len(C)), alternative="greater").pvalue \
                    if (len(T) and len(C) and kt + kc > 0) else np.nan
                rows.append({"test_kind": kind, "tier": tlabel, "exclude_unexplained_pointing": excl_unexpl,
                             "control_type": ctype, "n_test_cad": len(T), "n_ctrl_cad": len(C),
                             "groups_test": kt, "groups_ctrl": kc,
                             "rate_test": kt / len(T) if T else np.nan, "rate_ctrl": kc / len(C) if C else np.nan,
                             "p_one_sided": p,
                             "confirmatory": (tlabel == "secure" and ctype == "same_target" and not excl_unexpl
                                              and kind in ("SN1987A", "tr_conf"))})
st = pd.DataFrame(rows)
st.to_csv(f"{OUT}/event_stats.csv", index=False)
print(st.to_string())

# ---- vetting of events in test cadences (secure + possible)
RFI = [(1200, 1341, "GBT notch 1200-1341"), (2300, 2360, "GBT notch 2300-2360"), (1565.42, 1585.42, "GPS L1"),
       (1217.6, 1237.6, "GPS L2"), (1166.45, 1186.45, "GPS L5"), (1598, 1606, "GLONASS L1"),
       (1616, 1626.5, "Iridium"), (1085, 1095, "ADS-B 1090"), (1525, 1559, "Inmarsat/MSS downlink"),
       (2483.5, 2500, "Globalstar"), (2400, 2483.5, "ISM 2.4 GHz")]
tc = tests[tests["tier"].isin(["secure", "possible"]).to_numpy()]
te = j[j["cadence_id"].isin(tc["cadence_id"]).to_numpy()].copy()
allev = ev.copy()
allev["drift0"] = allev["DriftRateMax"].abs()
vet = []
sess_of = cad.set_index("cadence_id")["session_id"]
for _, r in te.iterrows():
    f, d = r["FreqMid"], abs(r["DriftRateMax"])
    verdict, note = None, ""
    for lo, hi, name in RFI:
        if lo <= f <= hi:
            verdict, note = "RFI band", name
            break
    if verdict is None:
        same_sess = j[j["cadence_id"].map(sess_of).to_numpy() == sess_of[r["cadence_id"]]]["event_id"]
        near = allev[(np.abs(allev["FreqMid"] - f) <= 0.002).to_numpy() & (np.abs(allev["drift0"] - d) <= 0.5).to_numpy()
                     & (allev["tnorm"] != r["tnorm"]).to_numpy() & ~allev["event_id"].isin(same_sess).to_numpy()]
        if len(near):
            verdict = "archival recurrence"
            note = f"{len(near)} events within 2 kHz toward {near['tnorm'].nunique()} other targets (e.g. {near['tnorm'].iloc[0]})"
    if verdict is None and d < 0.01:
        verdict, note = "RFI-like (zero drift)", "|drift| < 0.01 Hz/s"
    if verdict is None:
        verdict, note = "survivor: signal of interest", "needs raw-data waterfall"
    tr = tc[tc["cadence_id"] == r["cadence_id"]]
    vet.append({"event_id": r["event_id"], "cadence_id": r["cadence_id"], "target": r["Source"],
                "test_kind": "|".join(sorted(set(tr["test_kind"]))), "tier": "|".join(sorted(set(tr["tier"]))),
                "telescope": r["telescope"], "band": r["band"], "FreqMid_MHz": f, "drift_Hz_s": r["DriftRateMax"],
                "SNR": r["SNR"], "FileID": r["FileID"], "verdict": verdict, "note": note})
vet = pd.DataFrame(vet)
vet.to_csv(f"{OUT}/events_vetted.csv", index=False)
print("events in test cadences:", len(vet))
if len(vet):
    print(vet.groupby(["test_kind", "verdict"]).size())

# ---- limits for covered test targets with no surviving event
el = pd.read_csv("data/ellipsoid_times.csv")[["source_id", "dist_pc"]]
lim = []
surv = set(vet.loc[vet["verdict"].str.startswith("survivor"), "cadence_id"]) if len(vet) else set()
for _, r in tc.drop_duplicates(["cadence_id", "test_kind"]).iterrows():
    sefd = SEFD.get((r["telescope"], r["band"]))
    dist = el.loc[el["source_id"] == r["source_id"], "dist_pc"]
    dist = float(dist.iloc[0]) if len(dist) else np.nan
    smin = 10 * sefd * np.sqrt(2.79 / (2 * 300.0)) * 1e-26 if sefd else np.nan  # W m^-2
    lim.append({"cadence_id": r["cadence_id"], "target": r["target"], "test_kind": r["test_kind"], "tier": r["tier"],
                "telescope": r["telescope"], "band": r["band"], "covered_by_event_table": bool(cv.loc[r["cadence_id"], "covered"]),
                "survivor": r["cadence_id"] in surv, "dist_pc": dist, "Smin_W_m2": smin,
                "EIRP_min_W": 4 * np.pi * (dist * PC_M) ** 2 * smin if np.isfinite(dist) else np.nan})
lim = pd.DataFrame(lim)
lim.to_csv(f"{OUT}/limits.csv", index=False)
print(lim.to_string())
