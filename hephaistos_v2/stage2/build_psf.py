"""Build empirical PSFs (W1, W3, W4) from the reference stars, measure each reference frame's position offset
from Gaia, choose the registration scheme, and calibrate PSF flux against AllWISE mpro.

Outputs: psf/psf_w{b}.npy, results/ref_offsets.csv, results/registration.json
"""
import json, numpy as np, pandas as pd
from fitlib import Frame, PSF, R_FIT, fit_offset, ROOT

T = pd.read_csv(ROOT / "targets.csv").set_index("name")
F = pd.read_csv(ROOT / "frames.csv")
refs = pd.read_csv(ROOT / "refs.csv").set_index("name")
F = F[F.name.isin(T.index[T.kind == "ref"])]

def frames_for(band):
    out = []
    for _, r in F[F.band == band].iterrows():
        try:
            f = Frame(r["name"], r.scan_id, r.frame_num, band, r.mjd, T.loc[r["name"]])
        except FileNotFoundError:
            continue
        if f.ok and len(f.d) > 0.7 * np.pi * R_FIT[band] ** 2:
            f.name = r["name"]; out.append(f)
    return out

def samples(frames, centers, fluxes):
    s = []
    for f, c, fl in zip(frames, centers, fluxes):
        if not (fl > 0):
            continue
        s.append((f.x - c[0], f.y - c[1], (f.d - f.sky_ann) / fl))
    return s

def fit_each(frames, psf):
    rows = []
    for f in frames:
        r = fit_offset([([f], psf, [0.0])], span=2.0, step=0.2, fine=0.04, Fe_min=-np.inf)
        rows.append(dict(name=f.name, key=f.key, band=f.band, mjd=f.mjd, dE=r["dE"], dN=r["dN"],
                         sE=np.sqrt(r["cov"][0, 0]), sN=np.sqrt(r["cov"][1, 1]), Fe=r["Fe"][0], sFe=r["sFe"][0],
                         magzp=f.magzp, red_chi2=r["red_chi2"]))
    return pd.DataFrame(rows)

all_rows = []
for band in [1, 3, 4]:
    fr = frames_for(band); R = R_FIT[band]
    # iteration 1: Gaia centres, aperture fluxes
    cen = [f.p0 for f in fr]
    flux = [((f.d - f.sky_ann)).sum() for f in fr]
    psf = PSF.build(samples(fr, cen, flux), R)
    # iterations 2-3: fitted centres and PSF fluxes
    for it in range(2):
        off = fit_each(fr, psf)
        cen = [f.p0 + r.dE * f.JE + r.dN * f.JN for f, (_, r) in zip(fr, off.iterrows())]
        psf = PSF.build(samples(fr, cen, off.Fe.values), R)
    off = fit_each(fr, psf)
    np.save(ROOT / "psf" / f"psf_w{band}.npy", psf.g)
    all_rows.append(off)
    print(f"W{band}: {len(fr)} frames from {off.name.nunique()} refs; median per-frame |offset| "
          f"{np.median(np.hypot(off.dE, off.dN)):.3f}\"")

off = pd.concat(all_rows, ignore_index=True)
mp = {1: "w1mpro", 3: "w3mpro", 4: "w4mpro"}
off["F_allwise"] = [10 ** (-0.4 * (refs.loc[n, mp[b]] - zp)) for n, b, zp in zip(off.name, off.band, off.magzp)]
off["k"] = off.Fe / off.F_allwise
off.to_csv(ROOT / "results" / "ref_offsets.csv", index=False)

# Registration choice: raw WCS vs shifting by the same-exposure W1 offset of the star itself
w1 = off[off.band == 1].set_index(["name", "key"])[["dE", "dN"]]
rep = {"k_flux": {int(b): float(off[off.band == b].k.median()) for b in [1, 3, 4]}}
for b in [3, 4]:
    x = off[off.band == b].set_index(["name", "key"])[["dE", "dN", "sE", "sN"]].join(w1, rsuffix="_w1", how="inner")
    raw = x[["dE", "dN"]].values; reg = raw - x[["dE_w1", "dN_w1"]].values
    def summ(v):
        per_frame = 1.4826 * np.median(np.abs(v - np.median(v, 0)), 0)
        star_means = pd.DataFrame(v, index=x.index).groupby(level=0).mean()
        return dict(frame_scatter_E=float(per_frame[0]), frame_scatter_N=float(per_frame[1]),
                    star_mean_scatter=float(np.sqrt(np.mean(star_means.var(ddof=1)))),
                    mean_offset_E=float(np.median(v[:, 0])), mean_offset_N=float(np.median(v[:, 1])))
    rep[f"W{b}"] = dict(raw=summ(raw), w1_registered=summ(reg), n=len(x))
    print(f"W{b}", json.dumps(rep[f'W{b}'], indent=1))
# decision per PREREG: smaller W3 per-frame scatter (quadrature mean of E,N)
q = lambda d: np.hypot(d["frame_scatter_E"], d["frame_scatter_N"])
rep["choice"] = "w1_registered" if q(rep["W3"]["w1_registered"]) < q(rep["W3"]["raw"]) else "raw"
print("k_flux:", rep["k_flux"], "registration choice:", rep["choice"])
json.dump(rep, open(ROOT / "results" / "registration.json", "w"), indent=1)
