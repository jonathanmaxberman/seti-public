"""Stage 1 co-motion test (see PREREG.md).

For every target: propagate the Gaia DR3 position (proper motion + parallax) to each WISE/NEOWISE
exposure, take residuals of the single-exposure centroid, average them per visit, and fit
r(t) = a + b (t - 2017). A fixed blended contaminant with flux fraction f gives a slope
b = -f * mu, so the lag fraction is L = -(b . mu_hat) / |mu|.

Controls are projected onto each candidate's own mu_hat and |mu| (the same direction and
normalization), so z compares like with like. Power comes from injecting fixed contaminants
into the control exposures.
"""
import numpy as np, pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
D, OUT = ROOT / "data", ROOT / "results"
OUT.mkdir(exist_ok=True)
REF_MJD = 57388.5            # J2016.0 (Gaia DR3 ref epoch)
T0_MJD = 57754.5             # 2017.0, fit pivot
rng = np.random.default_rng(20261209)

def load():
    gc = pd.read_csv(D / "gaia_candidates.csv").rename(columns={"cand": "name"})
    gk = pd.read_csv(D / "controls.csv")
    gaia = pd.concat([gc.assign(group=gc.name, kind="cand"),
                      gk.assign(group=gk.cand, kind="ctrl")], ignore_index=True)
    gaia = gaia[["name", "group", "kind", "ra", "dec", "parallax", "pmra", "pmdec"]].set_index("name")
    det = pd.concat([pd.read_csv(D / "neowise_cand.csv"), pd.read_csv(D / "neowise_ctrl.csv")],
                    ignore_index=True)
    return gaia, det

def cuts(d):
    cc = d.cc_flags.astype(str).str.pad(2, fillchar="0")
    mm = d.moon_masked.astype(str).str.pad(2, fillchar="0")
    ok = ((d.qual_frame > 0) & (cc.str[:2] == "00") & (d.nb == 1) & (d.saa_sep > 0)
          & (mm.str[:2] == "00") & d.w1mpro.notna() & d.w2mpro.notna())
    return d[ok]

def residuals(det, gaia):
    """Per-exposure residuals (east, north, arcsec) of the nearest detection within 3"."""
    d = cuts(det).copy()
    g = gaia.loc[d.name]
    dt = (d.mjd.values - REF_MJD) / 365.25
    dec0 = np.radians(g.dec.values)
    # Earth barycentric position (au) for the parallax term; WISE is in LEO, so this is close enough
    e = get_body_barycentric("earth", Time(d.mjd.values, format="mjd")).xyz.to_value("au")
    a = np.radians(g.ra.values)
    px = g.parallax.values / 1000
    # Standard parallax factors (east, north), sign convention: observed shift = -plx * Earth projection
    pe = px * (e[0] * np.sin(a) - e[1] * np.cos(a))
    pn = px * (e[0] * np.cos(a) * np.sin(dec0) + e[1] * np.sin(a) * np.sin(dec0) - e[2] * np.cos(dec0))
    east_pred = g.pmra.values / 1000 * dt + pe       # arcsec, relative to J2016 position
    north_pred = g.pmdec.values / 1000 * dt + pn
    d["dx"] = (d.ra.values - g.ra.values) * np.cos(dec0) * 3600 - east_pred
    d["dy"] = (d.dec.values - g.dec.values) * 3600 - north_pred
    d["r"] = np.hypot(d.dx, d.dy)
    d = d[d.r < 3].sort_values("r").drop_duplicates(["name", "mjd"])
    d["t"] = (d.mjd - T0_MJD) / 365.25
    return d.sort_values(["name", "mjd"])

def visits(d):
    """Average exposures into visits (gap > 3 d starts a new visit); require >=3 exposures."""
    out = []
    for name, x in d.groupby("name"):
        vid = np.cumsum(np.r_[0, np.diff(x.mjd.values) > 3])
        for v, y in x.groupby(vid):
            if len(y) < 3:
                continue
            n = len(y)
            # Robust error: scatter/sqrt(n), floored by the catalogue sigra/sigdec
            ex = max(np.std(y.dx, ddof=1), np.median(y.sigra)) / np.sqrt(n)
            ey = max(np.std(y.dy, ddof=1), np.median(y.sigdec)) / np.sqrt(n)
            out.append((name, y.t.mean(), y.dx.mean(), y.dy.mean(), ex, ey, n))
    return pd.DataFrame(out, columns=["name", "t", "x", "y", "ex", "ey", "n"])

def fit(v):
    """WLS slope for x and y; returns slopes, their errors (scaled by sqrt(reduced chi2) if > 1)."""
    res = {}
    for c in "xy":
        w = 1 / v["e" + c] ** 2
        A = np.vstack([np.ones(len(v)), v.t]).T
        cov = np.linalg.inv(A.T @ (A * w.values[:, None]))
        p = cov @ A.T @ (w.values * v[c].values)
        chi2 = np.sum(w * (v[c] - A @ p) ** 2) / max(len(v) - 2, 1)
        res[c] = (p[0], p[1], np.sqrt(cov[1, 1] * max(chi2, 1)), chi2)
    return res

def lag(res, pmra, pmdec):
    mu = np.hypot(pmra, pmdec) / 1000
    uh = np.array([pmra, pmdec]) / 1000 / mu
    S = -(res["x"][1] * uh[0] + res["y"][1] * uh[1])
    sS = np.hypot(res["x"][2] * uh[0], res["y"][2] * uh[1])
    return S / mu, sS / mu

def main():
    gaia, det = load()
    d = residuals(det, gaia)
    v = visits(d)

    # Control excess exclusion (PREREG deviation 2)
    aw = pd.read_csv(D / "allwise.csv").set_index("name")
    aw["w13"] = aw.w1mpro - aw.w3mpro
    ctrl_names = gaia.index[gaia.kind == "ctrl"]
    w13 = aw.w13.reindex(ctrl_names)
    med, mad = np.nanmedian(w13), 1.4826 * np.nanmedian(np.abs(w13 - np.nanmedian(w13)))
    excluded = set(w13.index[(w13 > med + 3 * mad)])

    fits = {n: fit(x) for n, x in v.groupby("name") if len(x) >= 8}
    rows, inj_rows = [], []
    cands = gaia.index[gaia.kind == "cand"]
    for c in cands:
        g = gaia.loc[c]
        L, sL = lag(fits[c], g.pmra, g.pmdec)
        ctrls = [k for k in gaia.index[(gaia.group == c) & (gaia.kind == "ctrl")]
                 if k in fits and k not in excluded]
        Lk = np.array([lag(fits[k], g.pmra, g.pmdec)[0] for k in ctrls])
        m, s = np.median(Lk), 1.4826 * np.median(np.abs(Lk - np.median(Lk)))
        z = (L - m) / s
        p_emp = (1 + np.sum(Lk >= L)) / (1 + len(Lk))
        # constant term (mean offset) direction, descriptive
        ax, ay = fits[c]["x"][0], fits[c]["y"][0]
        rows.append(dict(cand=c, n_visits=int((v.name == c).sum()), pm_masyr=np.hypot(g.pmra, g.pmdec),
                         L=L, L_err_fit=sL, ctrl_median=m, ctrl_robust_sd=s, n_ctrl=len(Lk), z=z, p_emp=p_emp,
                         offset_2017_east=ax, offset_2017_north=ay, offset_2017=np.hypot(ax, ay),
                         chi2r_x=fits[c]["x"][3], chi2r_y=fits[c]["y"][3]))
        # Injection-recovery on this candidate's controls, using the candidate's own proper motion
        mu = np.array([g.pmra, g.pmdec]) / 1000
        for f in [0.05, 0.1, 0.2, 0.4, 0.8]:
            hits = 0; ntr = 0
            for k in ctrls:
                for _ in range(10):
                    sep = rng.uniform(1, 4); pa = rng.uniform(0, 2 * np.pi)
                    x = d[d.name == k].copy()
                    tt = (x.mjd.values - REF_MJD) / 365.25
                    # shift = f*(g - s(t)) relative to the control's own track, with the candidate's motion
                    x["dx"] += f * (sep * np.sin(pa) - mu[0] * tt)
                    x["dy"] += f * (sep * np.cos(pa) - mu[1] * tt)
                    vv = visits(x)
                    if len(vv) < 8:
                        continue
                    Li = lag(fit(vv), g.pmra, g.pmdec)[0]
                    hits += (Li - m) / s > 3; ntr += 1
            inj_rows.append(dict(cand=c, f=f, det_frac=hits / max(ntr, 1), n_trials=ntr))
    res = pd.DataFrame(rows)
    inj = pd.DataFrame(inj_rows)
    # f50: smallest injected f with detection fraction >= 0.5
    f50 = inj[inj.det_frac >= 0.5].groupby("cand").f.min()
    res["f50"] = res.cand.map(f50)
    res["verdict"] = np.where(res.z > 3, "fixed contaminant detected",
                     np.where(res.f50 <= 0.3, "no detectable contaminant (f < f50)", "uninformative (f50 > 0.3)"))
    res.to_csv(OUT / "stage1_results.csv", index=False)
    inj.to_csv(OUT / "stage1_injection.csv", index=False)
    v.to_csv(OUT / "stage1_visits.csv", index=False)
    pd.Series(sorted(excluded), dtype=str).to_csv(OUT / "excluded_controls.csv", index=False, header=["name"])
    print(f"controls excluded for W1-W3 excess: {len(excluded)}")
    print(inj.pivot(index="cand", columns="f", values="det_frac").round(2).to_string())
    pd.set_option("display.width", 200)
    print(res[["cand", "n_visits", "pm_masyr", "L", "L_err_fit", "ctrl_median", "ctrl_robust_sd", "n_ctrl",
               "z", "p_emp", "offset_2017", "f50", "verdict"]].round(3).to_string())

if __name__ == "__main__":
    main()
