"""Collapse the BL file index (data/harv/h_*.csv, saved merged as data/bl_files.csv.gz) into radio scans and cadences.

scan    = one pointing: same telescope, target name and start MJD (to 1e-3 d = 86 s; the products of one scan
          have start times within a few seconds of each other) and same receiver band.
session = consecutive scans of one telescope+band with gaps < 30 min.
is_on   = the target name occurs >= 2 times in its session (ABACAD 'A' target); otherwise an OFF/single pointing.
Excluded from screening (kept in file, flagged): APF (optical), names with OFF/_OFF, DIAG_ calibrators,
non-stellar pointing names that cannot be matched to Gaia are dropped later by the match.
Output: data/scans.csv, data/sessions.csv
"""
import numpy as np
import pandas as pd


def band(tel, f):
    if tel == "GBT":
        if f < 1000: return "P"
        if f < 1900: return "L"
        if f < 3000: return "S"
        if f < 8000: return "C"
        if f < 12000: return "X"
        return "Ku+"
    if tel == "Parkes":
        if 700 < f < 4100 and abs(f / 128 - round(f / 128)) < 1e-3: return "UWL"  # 26 x 128 MHz sub-bands
        if 1150 < f < 1550: return "L(MB)"  # 21-cm multibeam receiver
        if 2700 < f < 3300: return "10cm"
        return "Parkes-other"
    return "other"


def main():
    import glob
    import os
    parts = [x for x in sorted(glob.glob("data/harv/h_*.csv")) if os.path.getsize(x) > 200]
    if parts:  # fresh harvest: merge the parallel ranges, de-duplicate, keep the compressed copy
        f = pd.concat([pd.read_csv(x) for x in parts], ignore_index=True).drop_duplicates("id")
        f.to_csv("data/bl_files.csv.gz", index=False, compression="gzip")
    else:  # the raw range files were deleted to save disk; the merged index is identical
        f = pd.read_csv("data/bl_files.csv.gz")
    print("files", len(f), f["telescope"].value_counts().to_dict())
    f = f[f["telescope"].isin(["GBT", "Parkes"])].copy()
    # naming: Parkes '_S' = source, '_R' = reference (off) pointing, '_B<n>' = multibeam beam n (B1 = on axis)
    raw = f["target"].astype(str)
    f["target_raw"] = raw
    f["target"] = raw.str.replace(r"_(S|R|B[0-9]{1,2})$", "", regex=True)
    up = raw.str.upper()
    f["off_pointing"] = (raw.str.endswith("_R") | up.str.contains("_OFF")
                         | raw.str.contains(r"_B([2-9]|1[0-3])$", regex=True))
    f["band"] = [band(t, c) for t, c in zip(f["telescope"], f["center_freq"])]
    f["mjd3"] = np.floor(f["mjd"].to_numpy() * 1000) / 1000
    # products of one scan can straddle a 1e-3 boundary: merge by sorting and gap < 60 s
    f = f.sort_values(["telescope", "target", "band", "mjd"]).reset_index(drop=True)
    f = f.sort_values(["telescope", "target_raw", "band", "mjd"]).reset_index(drop=True)
    tel, tgt, bnd, mjd = (f[c].to_numpy() for c in ["telescope", "target_raw", "band", "mjd"])
    new = np.ones(len(f), bool)
    new[1:] = (tel[1:] != tel[:-1]) | (tgt[1:] != tgt[:-1]) | (bnd[1:] != bnd[:-1]) | (np.diff(mjd) > 60 / 86400)
    f["scan_id"] = np.cumsum(new)
    big = f["size"].to_numpy()
    g = f.groupby("scan_id")
    s = pd.DataFrame({
        "telescope": g["telescope"].first(), "target": g["target"].first(),
        "target_raw": g["target_raw"].first(), "off_pointing": g["off_pointing"].first(), "band": g["band"].first(),
        "mjd": g["mjd"].min(), "ra": g["ra"].first(), "decl": g["decl"].first(),
        "n_files": g.size(), "total_bytes": g["size"].sum(), "max_file_bytes": g["size"].max(),
        "file_types": g["file_type"].agg(lambda x: "|".join(sorted(set(x)))),
        "center_freqs": g["center_freq"].agg(lambda x: "|".join(f"{v:.1f}" for v in sorted(set(x)))),
        "dir": g["dir"].first(), "prods": g["prod"].agg(lambda x: "|".join(sorted(set(map(str, x))))),
        "bytes_by_prod": g.apply(lambda d: "|".join(f"{p}:{b}" for p, b in zip(d["prod"], d["size"]))),
    }).reset_index()
    name = s["target"].astype(str).str.upper()
    s["is_diag"] = (name.str.startswith("DIAG") | name.str.contains("CAL") | name.str.contains("BIRDIE")
                    | name.str.contains("TEST") | name.str.contains("ZENITH") | s["off_pointing"].to_numpy())
    # sessions
    s = s.sort_values(["telescope", "band", "mjd"]).reset_index(drop=True)
    tel, bnd, mjd = s["telescope"].to_numpy(), s["band"].to_numpy(), s["mjd"].to_numpy()
    new = np.ones(len(s), bool)
    new[1:] = (tel[1:] != tel[:-1]) | (bnd[1:] != bnd[:-1]) | (np.diff(mjd) > 30 / 1440)
    s["session_id"] = np.cumsum(new)
    s["n_in_session"] = s.groupby(["session_id", "target_raw"])["scan_id"].transform("size").to_numpy()
    s["is_on"] = (s["n_in_session"].to_numpy() >= 2) & ~s["off_pointing"].to_numpy()
    ok = np.isfinite(s["ra"].to_numpy()) & (np.abs(s["decl"].to_numpy()) <= 90) & (s["ra"].to_numpy() >= 0) & (s["ra"].to_numpy() <= 360)
    s["bad_coords"] = ~ok
    s["pid"] = np.where(ok, s["ra"].round(3).astype(str) + "_" + s["decl"].round(3).astype(str), "bad")
    s.to_csv("data/scans.csv", index=False)
    print("scans", len(s), "sessions", s["session_id"].nunique(), "ON scans", int(s["is_on"].sum()))
    print(s.groupby(["telescope", "band"]).size())
    print("MJD range", s["mjd"].min(), s["mjd"].max())


if __name__ == "__main__":
    main()
