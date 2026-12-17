"""Shared machinery for Stage 2: frame loading, empirical PSFs (ePSF), and the two-source profile-likelihood fit.

Conventions
- Pixel coords are 0-based (x = column, y = row); image[y, x].
- Offsets on the sky (dE, dN) are in arcsec, East and North, relative to the star's predicted position.
- Each frame has its own WCS; an on-sky offset maps to pixels through the local Jacobian at the star.
"""
import warnings
import numpy as np, pandas as pd
from pathlib import Path
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from scipy.ndimage import map_coordinates, gaussian_filter

warnings.simplefilter("ignore", FITSFixedWarning)
ROOT = Path(__file__).resolve().parent
CUT = ROOT / "cutouts"
REF_MJD = 57388.5  # Gaia DR3 epoch J2016.0
# L1b mask bits treated as bad: static bad pixels (0-8), glitches / cosmic rays and latents (18, 21, 26-28)
BAD_BITS = sum(1 << b for b in [0, 1, 2, 3, 4, 5, 6, 7, 8, 18, 21, 26, 27, 28])
R_FIT = {1: 8, 3: 10, 4: 6}          # fit radius in native pixels (W1/W3 2.75"/px, W4 5.5"/px)
OS = 4                               # PSF oversampling


def star_radec(t, mjd):
    """Gaia position propagated to mjd, with parallax (arcsec-accurate far beyond what we need)."""
    dt = (mjd - REF_MJD) / 365.25
    dec0 = np.radians(t.dec); a = np.radians(t.ra)
    e = get_body_barycentric("earth", Time(mjd, format="mjd")).xyz.to_value("au")
    px = (t.parallax if np.isfinite(t.parallax) else 0) / 1000
    pe = px * (e[0] * np.sin(a) - e[1] * np.cos(a))
    pn = px * (e[0] * np.cos(a) * np.sin(dec0) + e[1] * np.sin(a) * np.sin(dec0) - e[2] * np.cos(dec0))
    dE = t.pmra / 1000 * dt + pe; dN = t.pmdec / 1000 * dt + pn
    return t.ra + dE / 3600 / np.cos(dec0), t.dec + dN / 3600


class Frame:
    """One band of one exposure, cut around one target."""

    def __init__(self, name, scan_id, frame_num, band, mjd, target, shift=(0.0, 0.0)):
        stem = CUT / name / f"{scan_id}{int(frame_num):03d}-w{band}"
        hi = fits.open(f"{stem}-int.fits")[0]
        self.img = hi.data.astype(float)
        self.unc = fits.open(f"{stem}-unc.fits")[0].data.astype(float)
        msk = fits.open(f"{stem}-msk.fits")[0].data.astype(np.int64)
        self.hdr = hi.header; self.band = band; self.mjd = mjd
        self.key = f"{scan_id}{int(frame_num):03d}"
        self.magzp = hi.header["MAGZP"]
        w = WCS(hi.header)
        ra, dec = star_radec(target, mjd)
        # optional registration shift (arcsec E, N) applied to the predicted star position
        ra = ra + shift[0] / 3600 / np.cos(np.radians(dec)); dec = dec + shift[1] / 3600
        x0, y0 = w.world_to_pixel_values(ra, dec)
        xe, ye = w.world_to_pixel_values(ra + 1 / 3600 / np.cos(np.radians(dec)), dec)
        xn, yn = w.world_to_pixel_values(ra, dec + 1 / 3600)
        self.p0 = np.array([float(x0), float(y0)])
        self.JE = np.array([xe - x0, ye - y0]); self.JN = np.array([xn - x0, yn - y0])  # px per arcsec
        R = R_FIT[band]
        ny, nx = self.img.shape
        Y, X = np.mgrid[0:ny, 0:nx]
        rr = np.hypot(X - x0, Y - y0)
        good = (np.isfinite(self.img) & np.isfinite(self.unc) & (self.unc > 0) & ((msk & BAD_BITS) == 0))
        self.ok = (x0 > R and y0 > R and x0 < nx - 1 - R and y0 < ny - 1 - R)
        sel = good & (rr <= R)
        self.x, self.y = X[sel].astype(float), Y[sel].astype(float)
        self.d = self.img[sel]; self.w = 1 / self.unc[sel] ** 2
        ann = good & (rr > R)
        self.sky_ann = np.median(self.img[ann]) if ann.sum() > 10 else np.median(self.d)

    def dn(self, mag):
        return 10 ** (-0.4 * (mag - self.magzp))


class PSF:
    def __init__(self, grid, R):
        self.g = grid; self.R = R  # grid covers [-R-1, R+1] native px at OS sampling

    def __call__(self, dx, dy):
        c = (dx + self.R + 1) * OS; r = (dy + self.R + 1) * OS
        return map_coordinates(self.g, [r, c], order=1, mode="constant", cval=0.0)

    @staticmethod
    def build(samples, R):
        """samples: list of (dx, dy, normalized value). Median per oversampled bin, then light smoothing."""
        dx = np.concatenate([s[0] for s in samples]); dy = np.concatenate([s[1] for s in samples])
        v = np.concatenate([s[2] for s in samples])
        n = 2 * (R + 1) * OS + 1
        ix = np.round((dx + R + 1) * OS).astype(int); iy = np.round((dy + R + 1) * OS).astype(int)
        keep = (ix >= 0) & (ix < n) & (iy >= 0) & (iy < n)
        df = pd.DataFrame(dict(i=iy[keep] * n + ix[keep], v=v[keep]))
        med = df.groupby("i").v.median()
        g = np.full(n * n, np.nan); g[med.index.values] = med.values; g = g.reshape(n, n)
        # fill holes by smoothing a weighted version
        m = np.isfinite(g).astype(float); gz = np.nan_to_num(g)
        s = gaussian_filter(gz, 1.0) / np.maximum(gaussian_filter(m, 1.0), 1e-6)
        g = np.where(np.isfinite(g), gaussian_filter(np.nan_to_num(g, nan=0) * m + (1 - m) * s, 0.6), s)
        Y, X = np.mgrid[0:n, 0:n]
        g[np.hypot(X - n // 2, Y - n // 2) > (R + 0.5) * OS] = 0.0
        # normalize so the sum over native pixels within R is 1 (ePSF sampled at integer px offsets)
        P = PSF(g, R)
        yy, xx = np.mgrid[-R:R + 1, -R:R + 1]; inside = np.hypot(xx, yy) <= R
        return PSF(g / P(xx[inside].astype(float), yy[inside].astype(float)).sum(), R)


def profile_chi2(frames, psf, Fstar, grid_E, grid_N, Fe_min=0.0, nbr=None):
    """Profile chi2 over a grid of excess offsets (arcsec).

    Model per frame: sky_i + Fstar_i * PSF(star) + Fe * PSF(star + Delta) + sum_k F_k * PSF(nbr_k);
    sky_i, Fe and the neighbour fluxes F_k (shared across frames) are profiled out (Fe >= Fe_min).
    nbr: (E, N) arrays of fixed neighbour offsets in arcsec from the star, or None.
    Returns chi2[G], Fe[G], sigma_Fe[G], npix, nframes.
    """
    G = len(grid_E)
    K = 0 if nbr is None else len(nbr[0])
    S_dP = np.zeros(G); S_PP = np.zeros(G); S_dd = 0.0; npix = 0
    S_PN = np.zeros((G, K)); S_NN = np.zeros((K, K)); S_dN = np.zeros(K)
    for f, Fs in zip(frames, Fstar):
        dx0, dy0 = f.x - f.p0[0], f.y - f.p0[1]
        dprime = f.d - Fs * psf(dx0, dy0)
        w = f.w; W = w.sum()
        dt = dprime - (w * dprime).sum() / W
        sx = grid_E[:, None] * f.JE[0] + grid_N[:, None] * f.JN[0]
        sy = grid_E[:, None] * f.JE[1] + grid_N[:, None] * f.JN[1]
        Pe = psf((dx0[None, :] - sx).ravel(), (dy0[None, :] - sy).ravel()).reshape(G, -1)
        Pt = Pe - (Pe * w).sum(1, keepdims=True) / W
        S_dP += (Pt * (w * dt)).sum(1); S_PP += (Pt ** 2 * w).sum(1); S_dd += (w * dt ** 2).sum()
        if K:
            nx = nbr[0][:, None] * f.JE[0] + nbr[1][:, None] * f.JN[0]
            ny = nbr[0][:, None] * f.JE[1] + nbr[1][:, None] * f.JN[1]
            Pn = psf((dx0[None, :] - nx).ravel(), (dy0[None, :] - ny).ravel()).reshape(K, -1)
            Pn = Pn - (Pn * w).sum(1, keepdims=True) / W
            S_PN += (Pt * w) @ Pn.T; S_NN += (Pn * w) @ Pn.T; S_dN += Pn @ (w * dt)
        npix += len(dt)
    if K == 0:
        Fe = np.maximum(S_dP / np.maximum(S_PP, 1e-30), Fe_min)
        chi2 = S_dd - 2 * Fe * S_dP + Fe ** 2 * S_PP
        return chi2, Fe, 1 / np.sqrt(np.maximum(S_PP, 1e-30)), npix, len(frames)
    reg = 1e-9 * np.trace(S_NN) / K * np.eye(K)  # guards against neighbours with no pixels in the aperture
    A = np.zeros((G, K + 1, K + 1)); A[:, 0, 0] = S_PP; A[:, 0, 1:] = S_PN; A[:, 1:, 0] = S_PN; A[:, 1:, 1:] = S_NN + reg
    A[:, 0, 0] += 1e-30
    b = np.concatenate([S_dP[:, None], np.broadcast_to(S_dN, (G, K))], 1)
    x = np.linalg.solve(A, b[..., None])[..., 0]
    low = x[:, 0] < Fe_min
    if low.any():  # Fe fixed at Fe_min, neighbours re-solved
        xn = np.linalg.solve(S_NN + reg, (S_dN[None, :] - S_PN[low] * Fe_min).T).T
        x[low, 0] = Fe_min; x[low, 1:] = xn
    chi2 = S_dd - 2 * np.einsum("gi,gi->g", x, b) + np.einsum("gi,gij,gj->g", x, A, x)
    sFe = np.sqrt(np.maximum(np.linalg.inv(A)[:, 0, 0], 1e-30))
    return chi2, x[:, 0], sFe, npix, len(frames)


def fit_offset(bands, span=8.0, step=0.4, fine=0.08, Fe_min=0.0):
    """bands: list of (frames, psf, Fstar). Shared Delta across bands, separate Fe per band.
    Coarse grid then fine grid; returns best offset, covariance from the Delta-chi2 surface (scaled by reduced chi2),
    excess fluxes and the chi2 surface."""
    def surface(gE, gN):
        tot = np.zeros(len(gE)); Fes, sFes, npx, nfr = [], [], 0, 0
        for bd in bands:
            frames, psf, Fs = bd[:3]; nbr = bd[3] if len(bd) > 3 else None
            c, Fe, sFe, n, m = profile_chi2(frames, psf, Fs, gE, gN, Fe_min, nbr)
            tot += c; Fes.append(Fe); sFes.append(sFe); npx += n; nfr += m
        return tot, Fes, sFes, npx, nfr
    a = np.arange(-span, span + 1e-9, step)
    E, N = np.meshgrid(a, a); E, N = E.ravel(), N.ravel()
    c, _, _, _, _ = surface(E, N)
    i = np.argmin(c)
    b = np.arange(-4 * step, 4 * step + 1e-9, fine)
    E2, N2 = np.meshgrid(b + E[i], b + N[i]); E2, N2 = E2.ravel(), N2.ravel()
    c2, Fes, sFes, npx, nfr = surface(E2, N2)
    j = np.argmin(c2)
    dof = npx - nfr - 2 - sum(1 + (len(bd[3][0]) if len(bd) > 3 and bd[3] is not None else 0) for bd in bands)
    red = c2[j] / dof
    # quadratic fit of the chi2 surface near the minimum for the covariance
    near = (c2 - c2[j]) < 9
    A = np.vstack([np.ones(near.sum()), E2[near], N2[near], E2[near] ** 2, E2[near] * N2[near], N2[near] ** 2]).T
    coef, *_ = np.linalg.lstsq(A, c2[near], rcond=None)
    H = np.array([[2 * coef[3], coef[4]], [coef[4], 2 * coef[5]]]) / 2  # chi2 = const + x^T H x
    try:
        cov = np.linalg.inv(H) * max(red, 1.0)
        if np.any(np.linalg.eigvalsh(cov) <= 0):
            raise np.linalg.LinAlgError
    except np.linalg.LinAlgError:
        cov = np.full((2, 2), np.nan)
    on = surface(np.array([0.0]), np.array([0.0]))[0][0]  # chi2 with the excess fixed on the star
    return dict(dE=E2[j], dN=N2[j], cov=cov, Fe=[f[j] for f in Fes], sFe=[s[j] for s in sFes],
                chi2=c2[j], chi2_on_star=on, red_chi2=red, n_frames=nfr,
                edge=bool(abs(E[i]) >= span - step or abs(N[i]) >= span - step))
