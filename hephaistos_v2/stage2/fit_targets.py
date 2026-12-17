"""Stage 2 fits: validation gates G1 (injection), G2 (controls), G3 (external truth), then candidates.

usage: fit_targets.py validate | candidates | sensitivity
"""
import sys, json, numpy as np, pandas as pd
from fitlib import Frame, PSF, R_FIT, fit_offset, star_radec, ROOT

T = pd.read_csv(ROOT / "targets.csv").set_index("name")
F = pd.read_csv(ROOT / "frames.csv")
REG = json.load(open(ROOT / "results" / "registration.json"))
PHOT = pd.read_csv(ROOT / "results" / "photosphere.csv").set_index("cand")
AW = pd.read_csv(ROOT.parent / "data" / "allwise.csv").set_index("name")
PSFS = {b: PSF(np.load(ROOT / "psf" / f"psf_w{b}.npy"), R_FIT[b]) for b in [1, 3, 4]}
K = {int(b): v for b, v in REG["k_flux"].items()}
SIG_SYS = REG["W3"][REG["choice"]]["star_mean_scatter"]
rng = np.random.default_rng(20261209)
NB = pd.read_csv(ROOT / "neighbours.csv")
SPAN = 5.0  # deviation 5: search region |dE|,|dN| <= 5" (published contaminant offsets <= 3.5")
ERR_SCALE = json.load(open(ROOT / "results" / "err_scale.json"))["scale"] if (ROOT / "results" / "err_scale.json").exists() else 1.0


def neighbours(name):
    """Fixed CatWISE neighbour offsets (arcsec E, N) from the star at 2010.4."""
    x = NB[NB.name == name]
    if len(x) == 0:
        return None
    a, d = star_radec(T.loc[name], 55300.0)
    return (((x.ra - a) * np.cos(np.radians(d)) * 3600).values, ((x.dec - d) * 3600).values)


def load(name, bands=(3, 4)):
    """Frames for one target, with the pre-chosen registration. Returns {band: [Frame]}."""
    t = T.loc[name]; ff = F[F.name == name]
    shift = {}
    if REG["choice"] == "w1_registered":
        for _, r in ff[ff.band == 1].iterrows():
            try:
                f = Frame(name, r.scan_id, r.frame_num, 1, r.mjd, t)
            except FileNotFoundError:
                continue
            if not f.ok:
                continue
            fr = fit_offset([([f], PSFS[1], [0.0])], span=2.0, step=0.2, fine=0.04, Fe_min=-np.inf)
            if np.isfinite(fr["cov"]).all() and fr["Fe"][0] > 5 * fr["sFe"][0]:
                shift[f.key] = (fr["dE"], fr["dN"])
    out = {}
    for b in bands:
        fl = []
        for _, r in ff[ff.band == b].iterrows():
            key = f"{r.scan_id}{int(r.frame_num):03d}"
            if REG["choice"] == "w1_registered" and key not in shift:
                continue
            try:
                f = Frame(name, r.scan_id, r.frame_num, b, r.mjd, t, shift=shift.get(key, (0.0, 0.0)))
            except FileNotFoundError:
                continue
            if f.ok and len(f.d) > 0.7 * np.pi * R_FIT[b] ** 2:
                fl.append(f)
        out[b] = fl
    return out


def fstar(name, frames, band, scale=1.0):
    """Predicted photospheric flux (DN) per frame from AllWISE W1 and the empirical colour."""
    grp = T.loc[name, "group"]
    col = PHOT.loc[grp, "w1w3" if band == 3 else "w1w4"]
    m = AW.loc[name, "w1mpro"] - col
    return np.array([scale * K[band] * f.dn(m) for f in frames])


def fit_target(fr, name, scale=1.0, inject=None):
    bands = []
    for b in (3, 4):
        if len(fr.get(b, [])) == 0:
            continue
        frames = fr[b]
        if inject is not None:  # (dE, dN, flux_mag_by_band)
            dE, dN, mags = inject
            for f in frames:
                sx = dE * f.JE[0] + dN * f.JN[0]; sy = dE * f.JE[1] + dN * f.JN[1]
                f.d = f.d + K[b] * f.dn(mags[b]) * PSFS[b](f.x - f.p0[0] - sx, f.y - f.p0[1] - sy)
        bands.append((frames, PSFS[b], fstar(name, frames, b, scale), neighbours(name)))
    r = fit_offset(bands, span=SPAN)
    r["cov_raw"] = r["cov"] + np.eye(2) * SIG_SYS ** 2
    cov = r["cov"] * ERR_SCALE ** 2 + np.eye(2) * SIG_SYS ** 2
    d = np.array([r["dE"], r["dN"]])
    r["chi2_off"] = float(d @ np.linalg.inv(cov) @ d) if np.isfinite(cov).all() else np.nan
    r["sE"], r["sN"] = np.sqrt(np.diag(cov))
    r["cov"] = cov
    return r


def excess_mags():
    """Median candidate excess magnitude per band (total AllWISE minus predicted photosphere)."""
    out = {}
    for b, col, pc in [(3, "w3mpro", "w1w3"), (4, "w4mpro", "w1w4")]:
        ex = []
        for c in PHOT.index:
            tot = 10 ** (-0.4 * AW.loc[c, col]); ph = 10 ** (-0.4 * (AW.loc[c, "w1mpro"] - PHOT.loc[c, pc]))
            if tot > ph:
                ex.append(-2.5 * np.log10(tot - ph))
        out[b] = float(np.median(ex))
    return out


def truth_offsets():
    """External truth positions (fixed on the sky) as offsets from each star at its 2010 WISE epoch."""
    tr = {"C": (74.0135417, -74.1696278, "VMC J045603.25-741010.66 (Ren 2026)"),
          "D": (351.9638365, 5.1074600, "JWST MIRI galaxy (arXiv:2607.09460 Table 4, from summary, unverified)")}
    out = {}
    for c, (ra, dec, lab) in tr.items():
        mjd = F[(F.name == c) & (F.band == 3)].mjd.median()
        sra, sdec = star_radec(T.loc[c], mjd)
        out[c] = ((ra - sra) * np.cos(np.radians(dec)) * 3600, (dec - sdec) * 3600, lab)
    return out


def row(name, r, **kw):
    return dict(name=name, dE=r["dE"], dN=r["dN"], sE=r["sE"], sN=r["sN"], sep=np.hypot(r["dE"], r["dN"]),
                chi2_off=r["chi2_off"], Fe3=r["Fe"][0], sFe3=r["sFe"][0],
                Fe4=r["Fe"][1] if len(r["Fe"]) > 1 else np.nan, sFe4=r["sFe"][1] if len(r["sFe"]) > 1 else np.nan,
                dchi2_vs_onstar=r["chi2_on_star"] - r["chi2"], chi2_off_raw=chi2(r, "cov_raw"),
                cEE=r["cov_raw"][0, 0] - SIG_SYS ** 2, cNN=r["cov_raw"][1, 1] - SIG_SYS ** 2, cEN=r["cov_raw"][0, 1], red_chi2=r["red_chi2"], n_frames=r["n_frames"],
                edge=r["edge"], **kw)


def validate():
    """Deviation 5 validation. Controls ending c00/c02/c04 calibrate the error scale; c01/c03 test it (G1/G2)."""
    mags = excess_mags()
    print("injected excess mags:", mags, "sigma_sys:", SIG_SYS, "span:", SPAN, flush=True)
    g2, g1 = [], []
    for k in T.index[T.kind == "ctrl"]:
        base = load(k)
        if len(base.get(3, [])) < 4 or k not in AW.index:
            print(k, "skipped", flush=True); continue
        half = "cal" if int(k[-2:]) % 2 == 0 else "test"
        r = fit_target(base, k); g2.append(row(k, r, half=half))
        for sep, npa in [(0, 1), (1, 3), (2, 3), (3, 3)]:
            for _ in range(npa):
                pa = rng.uniform(0, 2 * np.pi); dE, dN = sep * np.sin(pa), sep * np.cos(pa)
                r = fit_target(load(k), k, inject=(dE, dN, mags))
                cr = r["cov_raw"]
                g1.append(row(k, r, half=half, inj_sep=sep, inj_dE=dE, inj_dN=dN,
                              pullE=(r["dE"] - dE) / np.sqrt(cr[0, 0]), pullN=(r["dN"] - dN) / np.sqrt(cr[1, 1]),
                              chi2_err_raw=float(np.subtract([r["dE"], r["dN"]], [dE, dN]) @ np.linalg.inv(cr) @ np.subtract([r["dE"], r["dN"]], [dE, dN]))))
        print(k, half, "done", flush=True)
    g1, g2 = pd.DataFrame(g1), pd.DataFrame(g2)
    g1.to_csv(ROOT / "results" / "G1_injection.csv", index=False); g2.to_csv(ROOT / "results" / "G2_controls.csv", index=False)
    # error scale from the calibration half: 95th percentile of |pull| -> 1.96
    cal = g1[g1.half == "cal"]; pc = np.abs(np.r_[cal.pullE, cal.pullN]); pc = pc[np.isfinite(pc)]
    scale = max(1.0, float(np.percentile(pc, 95) / 1.96))
    json.dump(dict(scale=scale, n_cal=int(len(cal)), rule="95th pct |pull| of cal-half injections / 1.96, floor 1"),
              open(ROOT / "results" / "err_scale.json", "w"), indent=1)
    rep = dict(err_scale=scale)
    def chi2s(x, dE, dN):
        """chi2 of (dE, dN) with scaled curvature cov + sys, row-wise."""
        a_, c_, b_ = x.cEE * scale ** 2 + SIG_SYS ** 2, x.cNN * scale ** 2 + SIG_SYS ** 2, x.cEN * scale ** 2
        det = a_ * c_ - b_ ** 2
        return (c_ * dE ** 2 - 2 * b_ * dE * dN + a_ * dN ** 2) / det
    te = g1[g1.half == "test"].copy()
    te["pEs"] = (te.dE - te.inj_dE) / np.sqrt(te.cEE * scale ** 2 + SIG_SYS ** 2)
    te["pNs"] = (te.dN - te.inj_dN) / np.sqrt(te.cNN * scale ** 2 + SIG_SYS ** 2)
    for sep, x in te.groupby("inj_sep"):
        p = np.r_[x.pEs, x.pNs]; p = p[np.isfinite(p)]
        rep[int(sep)] = dict(n=len(x), bias_pull=float(np.median(p)), pull_sd=float(1.4826 * np.median(np.abs(p - np.median(p)))),
                             pull_sd_std=float(np.std(p)), frac_abs_pull_gt3=float((np.abs(p) > 3).mean()),
                             median_sep_err=float(np.median(np.hypot(x.dE - x.inj_dE, x.dN - x.inj_dN))),
                             frac_chi2_err_gt_11p8=float((chi2s(x, x.dE - x.inj_dE, x.dN - x.inj_dN) > 11.8).mean()))
    x0 = te[te.inj_sep == 0]
    rep["G1_fp_test_half"] = float((chi2s(x0, x0.dE, x0.dN) > 11.8).mean())
    rep["G1_fp_test_half_unscaled"] = float((x0.chi2_off_raw > 11.8).mean())
    t2 = g2[g2.half == "test"]
    rep["G2_median_abs_Fe3_over_sigma_all"] = float(np.median(np.abs(g2.Fe3 / g2.sFe3)))
    rep["G2_frac_chi2_raw_gt_11p8_all"] = float((g2.chi2_off_raw > 11.8).mean())
    rep["G1_pass"] = bool(all(abs(rep[s]["bias_pull"]) < 0.3 and 0.75 <= rep[s]["pull_sd"] <= 1.33 for s in [1, 2, 3])
                          and rep["G1_fp_test_half"] < 0.02)
    rep["G2_frac_chi2_scaled_gt_11p8_test"] = float((chi2s(t2, t2.dE, t2.dN) > 11.8).mean())
    rep["G2_pass"] = rep["G2_median_abs_Fe3_over_sigma_all"] < 1.5
    print(json.dumps(rep, indent=1))
    json.dump(rep, open(ROOT / "results" / "G1_G2.json", "w"), indent=1)


def chi2(r, key):
    c = r[key]; d = np.array([r["dE"], r["dN"]])
    return float(d @ np.linalg.inv(c) @ d) if np.isfinite(c).all() else np.nan


def candidates(scale=1.0, tag=""):
    tr = truth_offsets(); rows = []
    for c in T.index[T.kind == "cand"]:
        fr = load(c)
        r = fit_target(fr, c, scale=scale)
        extra = {}
        if c in tr:
            tE, tN, lab = tr[c]; d = np.array([r["dE"] - tE, r["dN"] - tN])
            extra = dict(truth=lab, truth_dE=tE, truth_dN=tN, chi2_vs_truth=float(d @ np.linalg.inv(r["cov"]) @ d))
        rows.append(row(c, r, **extra))
        print(c, f"dE={r['dE']:.2f} dN={r['dN']:.2f} +/- {r['sE']:.2f},{r['sN']:.2f} chi2_off={r['chi2_off']:.1f}", flush=True)
    out = pd.DataFrame(rows); out.to_csv(ROOT / "results" / f"candidates{tag}.csv", index=False)
    pd.set_option("display.width", 250); print(out.round(3).to_string())


def bootstrap(n=200):
    """Resample exposures (with replacement) for each candidate; report bootstrap SD of Delta."""
    rows = []
    for c in T.index[T.kind == "cand"]:
        base = load(c); keys = sorted({f.key for b in base for f in base[b]})
        est = []
        for _ in range(n):
            pick = rng.choice(keys, len(keys), replace=True)
            fr = {b: [f for k in pick for f in base[b] if f.key == k] for b in base}
            r = fit_target(fr, c); est.append((r["dE"], r["dN"]))
        e = np.array(est)
        rows.append(dict(name=c, boot_sE=e[:, 0].std(ddof=1), boot_sN=e[:, 1].std(ddof=1), n_boot=n))
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(ROOT / "results" / "candidates_bootstrap.csv", index=False)


S2B = json.load(open(ROOT / "results" / "err_scale_2b.json"))["scale"] if (ROOT / "results" / "err_scale_2b.json").exists() else None
RED_MAX = 2.0  # PREREG_2b field-quality cut


def scaled_cov(cEE, cNN, cEN, s):
    return np.array([[cEE, cEN], [cEN, cNN]]) * s ** 2 + np.eye(2) * SIG_SYS ** 2


def validate_2b():
    """PREREG_2b gates on fresh controls c05-c14 with the frozen scale S2B."""
    mags = excess_mags(); print("s =", S2B, "mags", mags, flush=True)
    g1, g2, skipped = [], [], []
    for k in T.index[T.kind == "ctrl_fresh"]:
        base = load(k)
        if len(base.get(3, [])) < 4 or k not in AW.index:
            skipped.append((k, "too few W3 frames or no AllWISE")); continue
        r = fit_target(base, k); g2.append(row(k, r))
        if not (r["red_chi2"] <= RED_MAX):
            skipped.append((k, f"red_chi2 {r['red_chi2']:.2f}")); print(k, "unusable", flush=True); continue
        for sep, npa in [(0, 1), (1, 3), (2, 3), (3, 3)]:
            for _ in range(npa):
                pa = rng.uniform(0, 2 * np.pi); dE, dN = sep * np.sin(pa), sep * np.cos(pa)
                r = fit_target(load(k), k, inject=(dE, dN, mags))
                g1.append(row(k, r, inj_sep=sep, inj_dE=dE, inj_dN=dN))
        print(k, "done", flush=True)
    g1, g2 = pd.DataFrame(g1), pd.DataFrame(g2)
    g1.to_csv(ROOT / "results" / "G1_2b_injection.csv", index=False); g2.to_csv(ROOT / "results" / "G2_2b_controls.csv", index=False)
    rep = dict(scale=S2B, n_fields_used=int(g1.name.nunique()), skipped=skipped)
    ok = True
    for sep, x in g1.groupby("inj_sep"):
        C = [scaled_cov(a, b, c, S2B) for a, b, c in zip(x.cEE, x.cNN, x.cEN)]
        eE, eN = (x.dE - x.inj_dE).values, (x.dN - x.inj_dN).values
        p = np.r_[eE / [np.sqrt(c[0, 0]) for c in C], eN / [np.sqrt(c[1, 1]) for c in C]]; p = p[np.isfinite(p)]
        ch = np.array([np.r_[a, b] @ np.linalg.inv(c) @ np.r_[a, b] if np.isfinite(c).all() else np.nan for a, b, c in zip(eE, eN, C)])
        d = dict(n=len(x), bias_pull=float(np.median(p)), pull_sd=float(1.4826 * np.median(np.abs(p - np.median(p)))),
                 pull_std=float(np.std(p)), frac_abs_pull_gt3=float((np.abs(p) > 3).mean()),
                 n_chi2_gt_11p8=int(np.nansum(ch > 11.8)), n_nan=int(np.isnan(ch).sum()),
                 median_sep_err=float(np.median(np.hypot(eE, eN))))
        if sep > 0:
            d["pass"] = bool(abs(d["bias_pull"]) < 0.3 and 0.75 <= d["pull_sd"] <= 1.33); ok &= d["pass"]
        rep[int(sep)] = d
    x0 = rep[0]; fp = (x0["n_chi2_gt_11p8"] + x0["n_nan"]) / x0["n"]  # NaN fits counted as failures
    rep["G1b_false_pos_frac"] = fp; rep["G1b_pass"] = bool(fp < 0.02); rep["G1_pass"] = bool(ok)
    rep["G2_median_abs_Fe3_over_sigma"] = float(np.median(np.abs(g2.Fe3 / g2.sFe3)))
    print(json.dumps(rep, indent=1)); json.dump(rep, open(ROOT / "results" / "G1_G2_2b.json", "w"), indent=1)


def candidates_2b():
    """Frozen 2b method on candidates: quality cut, scale S2B, then the larger of bootstrap and scaled curvature per axis."""
    B = pd.read_csv(ROOT / "results" / "candidates_bootstrap.csv").set_index("name")
    Dn = pd.read_csv(ROOT / "results" / "w3_density.csv").set_index("cand")
    rows = []
    for c in T.index[T.kind == "cand"]:
        r = fit_target(load(c), c); d = np.array([r["dE"], r["dN"]])
        o = dict(name=c, dE=r["dE"], dN=r["dN"], sep=float(np.hypot(*d)), red_chi2=r["red_chi2"], W3_snr=r["Fe"][0] / r["sFe"][0])
        if not (r["red_chi2"] <= RED_MAX) or not np.isfinite(r["cov_raw"]).all():
            o["verdict"] = "no result (field unusable)"; rows.append(o); continue
        cv = r["cov_raw"] - np.eye(2) * SIG_SYS ** 2
        C = scaled_cov(cv[0, 0], cv[1, 1], cv[0, 1], S2B)
        f = np.array([max(1.0, B.loc[c, "boot_sE"] / np.sqrt(C[0, 0])), max(1.0, B.loc[c, "boot_sN"] / np.sqrt(C[1, 1]))])
        C = C * np.outer(f, f)
        x2 = float(d @ np.linalg.inv(C) @ d); ul = float(o["sep"] + np.sqrt(5.991 * np.linalg.eigvalsh(C).max()))
        o.update(sE=np.sqrt(C[0, 0]), sN=np.sqrt(C[1, 1]), boot_inflated=bool((f > 1).any()), chi2_off=x2,
                 ul95=ul if x2 <= 11.8 else np.nan,
                 p_chance=1 - np.exp(-Dn.loc[c, "dens_per_arcsec2"] * np.pi * ul ** 2) if x2 <= 11.8 else np.nan,
                 verdict="excess off-star" if x2 > 11.8 else "consistent with star")
        rows.append(o)
    out = pd.DataFrame(rows); out.to_csv(ROOT / "results" / "candidates_2b.csv", index=False)
    pd.set_option("display.width", 250); print(out.round(3).to_string())


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "validate":
        validate()
    elif cmd == "validate_2b":
        validate_2b()
    elif cmd == "candidates_2b":
        candidates_2b()
    elif cmd == "candidates":
        candidates()
    elif cmd == "sensitivity":
        candidates(0.8, "_fstar0.8"); candidates(1.2, "_fstar1.2")
    elif cmd == "bootstrap":
        bootstrap(int(sys.argv[2]) if len(sys.argv) > 2 else 200)
