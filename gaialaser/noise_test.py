"""Pilot: residual noise and spike-statistic distribution in DR4 epoch RVS spectra (20 stars, 746 files).
Residual = epoch - per-star median template (spectra are in the star's rest frame). Matched filter with a
Gaussian line-spread function, FWHM 3 px (0.075 nm, R ~ 11 500)."""
import pickle, re, numpy as np
d = pickle.load(open('data/test20.pkl', 'rb'))
stars = {}
for k, (f, e, n) in d.items():
    sid = re.search(r'DR4_(\d+)-(\d+)', k).group(1)
    stars.setdefault(sid, []).append((np.array(f, float), np.array(e, float), np.array(n)))
sig = 3 / 2.355
x = np.arange(-6, 7); k = np.exp(-x**2 / (2 * sig**2)); k /= k.sum()
allz, peaks = [], []
nvalid = 0
for sid, L in stars.items():
    F = np.array([a[0] for a in L]); E = np.array([a[1] for a in L])
    good = np.isfinite(F).sum(1) > 800
    F, E = F[good], E[good]; nvalid += len(F)
    if len(F) < 5: continue
    T = np.nanmedian(F, 0)
    for f, e in zip(F, E):
        r = f - T
        w = 1 / e**2; w[~np.isfinite(w)] = 0; r = np.where(np.isfinite(r), r, 0)
        num = np.convolve(r * w, k[::-1], 'same'); den = np.convolve(w, k[::-1]**2, 'same')
        z = np.where(den > 0, num / np.sqrt(den), np.nan)
        z = z[10:-10]; z = z[np.isfinite(z)]
        # empirical rescale: robust sigma of z per spectrum
        s = 1.4826 * np.median(np.abs(z - np.median(z)))
        allz.append(z); peaks.append((z.max(), z.max() / s, s))
z = np.concatenate(allz)
P = np.array(peaks)
print('stars', len(stars), 'usable epoch spectra', nvalid, 'with template', len(P))
print('raw z: median', np.median(z).round(3), 'robust sd', (1.4826 * np.median(np.abs(z - np.median(z)))).round(3), 'sd', z.std().round(3))
print('per-spectrum robust sd of z: median', np.median(P[:, 2]).round(2), 'range', P[:, 2].min().round(2), P[:, 2].max().round(2))
zs = P[:, 1]
for t in [4, 5, 6, 7, 8]:
    print(f'spectra with max rescaled z > {t}: {np.sum(zs > t)}')
