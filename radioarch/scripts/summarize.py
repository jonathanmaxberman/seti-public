"""Descriptive summaries after the pre-registered steps (prereg rule outputs in results/).

1. Transit-pipeline sanity check: expected number of in-transit ON scans = sum of P(in transit) over all
   ON scan x planet pairs and sum of duty cycles D/P; compared with the observed secure+possible count.
2. Near misses for SN 1987A: Gaia-matched ON scans with sigma_T <= 30 d and |dT| <= 5 sigma (descriptive only).
3. Upcoming SN 1987A crossings (2027-2031) of BL targets with sigma_T <= 30 d: a schedulable list.
4. Earth Transit Zone: ETZ targets with ON cadences, and event-group rate in covered ETZ vs non-ETZ cadences.
5. Fetch list: every test cadence (secure or possible) with the archive files of its ABACAD/ABABAB block
   (ON and interleaved OFF scans: first ON start -1 min to last ON start +7 min), total and high-resolution sizes, and URLs from the archive API.
"""
import json
import urllib.parse
import urllib.request
import numpy as np
import pandas as pd

R = "results"
# ---- 1
t = pd.read_csv(f"{R}/transit_scans.csv")
on = t[t["is_on"].to_numpy()]
for lab, m in [("confirmed", on["src"].to_numpy() == "pscomppars"), ("TOI", on["src"].to_numpy() != "pscomppars")]:
    x = on[m]
    duty = (x["dur_h"] / 24 / x["P"]).sum()
    pin = x["P_in_transit"].fillna(0).sum()
    obs = int(x["transit_class"].isin(["secure", "possible"]).sum())
    print(f"[1] {lab}: ON scan-planet pairs {len(x)}, expected in-transit (sum D/P) {duty:.1f}, sum P_in {pin:.1f}, "
          f"observed secure+possible {obs} (secure {int((x['transit_class'] == 'secure').sum())})")

# ---- 2
e = pd.read_csv(f"{R}/ellipsoid_scans.csv")
c = "SN1987A"
nm = e[e["is_on"].to_numpy() & (e[f"{c}_sigT_days"].to_numpy() <= 30) & (np.abs(e[f"{c}_nsig"].to_numpy()) <= 5)
       & (e["plx_over_err"].to_numpy() >= 5)]
nm = nm.sort_values(f"{c}_nsig", key=np.abs)
cols = ["target", "tkey", "telescope", "band", "mjd", "dist_pc", f"{c}_theta_deg", f"{c}_Tcross_mjd", f"{c}_dT_days",
        f"{c}_sigT_days", f"{c}_nsig", f"{c}_class", "pointing_flag"]
nm[cols].to_csv(f"{R}/sn1987a_near_misses.csv", index=False)
print("[2] near misses (<=5 sigma, sigma<=30 d):", nm["tkey"].nunique(), "stars,", len(nm), "ON scans")
print(nm.drop_duplicates("tkey")[cols].to_string())

# ---- 3
el = pd.read_csv("data/ellipsoid_times.csv")
tg = pd.read_csv("data/targets_gaia.csv")[["tkey", "source_id"]]
up = el.merge(tg, on="source_id")
y0, y1 = 2027.0, 2032.0
fut = up[(up[f"{c}_Tcross_yr"] >= y0) & (up[f"{c}_Tcross_yr"] < y1) & (up[f"{c}_sigT_yr"] * 365.25 <= 30)
         & (up["plx_over_err"] >= 5)].copy()
fut["Tcross_date"] = pd.to_datetime(fut[f"{c}_Tcross_mjd"] - 40587, unit="D").dt.strftime("%Y-%m-%d")
fut["sigT_days"] = fut[f"{c}_sigT_yr"] * 365.25
fut = fut.sort_values(f"{c}_Tcross_mjd")
fut[["tkey", "source_id", "dist_pc", f"{c}_theta_deg", "Tcross_date", "sigT_days", "has_rv"]].to_csv(
    f"{R}/sn1987a_upcoming_crossings_2027_2031.csv", index=False)
print(f"[3] BL targets crossing the SN 1987A ellipsoid {y0:.0f}-{y1 - 1:.0f} with sigma_T <= 30 d:", len(fut))

# ---- 4
cad = pd.read_csv(f"{R}/cadences_with_events.csv")
cv = cad[cad["covered"].to_numpy()]
for flag in [True, False]:
    x = cv[cv["ETZ"].to_numpy() == flag]
    print(f"[4] ETZ={flag}: covered cadences {len(x)}, targets {x['target'].nunique()}, event groups {int(x['n_groups'].sum())}, "
          f"rate {x['n_groups'].mean():.2f}")
etz = cad[cad["ETZ"].to_numpy()].groupby("target").agg(n_cadences=("cadence_id", "size"),
                                                         bands=("band", lambda s: "|".join(sorted(set(s)))),
                                                         event_groups=("n_groups", "sum")).reset_index()
etz.to_csv(f"{R}/etz_cadences.csv", index=False)
print("    ETZ targets with ON cadences:", len(etz))

# ---- 5
tests = pd.read_csv(f"{R}/test_cadences.csv")
sc = pd.read_csv("data/scans.csv")
rows = []
api = "http://seti.berkeley.edu/opendata/api/query-files?"
for _, r in tests.drop_duplicates("cadence_id").iterrows():
    blk = sc[(sc["session_id"] == r["session_id"]).to_numpy() & (sc["mjd"].to_numpy() >= r["mjd_start"] - 1 / 1440)
             & (sc["mjd"].to_numpy() <= r["mjd_end"] + 7 / 1440)]
    tot = int(blk["total_bytes"].sum())
    # high-resolution product = the product type with the largest total size in each scan (turboSETI input)
    hi = 0
    for bb in blk["bytes_by_prod"].astype(str):
        per = {}
        for item in bb.split("|"):
            p, _, b = item.rpartition(":")
            per[p] = per.get(p, 0) + int(b)
        hi += max(per.values())
    urls = []
    for tname in blk["target_raw"].astype(str).unique():
        q = api + urllib.parse.urlencode({"target": "!" + tname, "time-start": f"{r['mjd_start'] - 0.02:.5f}",
                                          "time-end": f"{r['mjd_end'] + 0.02:.5f}"})
        try:
            d = json.load(urllib.request.urlopen(q, timeout=120)).get("data", [])
            urls += [x["url"] for x in d if x.get("telescope") == r["telescope"]]
        except Exception as ex:  # noqa
            urls.append(f"(query failed: {ex})")
    kinds = tests[tests["cadence_id"] == r["cadence_id"]]
    rows.append({"cadence_id": r["cadence_id"], "target": r["target"], "telescope": r["telescope"], "band": r["band"],
                 "mjd_start": r["mjd_start"], "test_kind": "|".join(kinds["test_kind"]), "tier": "|".join(kinds["tier"]),
                 "n_scans_block": len(blk), "block_targets": "|".join(blk["target_raw"].astype(str)),
                 "total_GB": tot / 1e9, "highres_GB": hi / 1e9, "n_urls": len(urls), "urls": " ".join(urls)})
fl = pd.DataFrame(rows)
fl.to_csv(f"{R}/fetch_list.csv", index=False)
print("[5] fetch list:")
print(fl.drop(columns=["urls", "block_targets"]).to_string())
print("    total GB", round(fl["total_GB"].sum(), 1), "high-res GB", round(fl["highres_GB"].sum(), 1))
