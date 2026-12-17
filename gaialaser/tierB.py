"""Tier B: unresolved emission-line search in a star's DR4 epoch RVS spectra.
For each star (one .npz from fetch_spectra.py):
  1. keep spectra with > 800 finite points; skip stars with < 5 such spectra;
  2. per-visit velocity shift (px) against the median template, two iterations, search +-40 px in 0.25 px steps;
  3. residual = flux - shifted template; matched filter with a Gaussian, FWHM 3 px; z rescaled by the
     spectrum's robust spread;
  4. masks: 45 px at each end (edges plus maximum shift); +-0.3 nm round the Ca II triplet cores;
  5. record every local maximum of +z and of -z (the empirical null) above 4.5, with: wavelength, z, the
     Gaussian-fit FWHM (px) of the unsmoothed residual, combined_ccds_used at the peak.
Usage: tierB.py indir out.jsonl"""
import sys, os, glob, json
import numpy as np

WL = 846 + 0.025 * np.arange(961); PX = np.arange(961.)
CA = (849.80, 854.21, 866.21)
MASK = np.zeros(961, bool); MASK[:45] = MASK[-45:] = True
for c in CA:
    MASK |= np.abs(WL - c) <= 0.3
SIG = 3 / 2.355; X = np.arange(-6, 7); K = np.exp(-X**2 / (2 * SIG**2)); K /= K.sum()


def shifted(T, s):
    ok = np.isfinite(T)
    return np.interp(PX - s, PX[ok], T[ok], left=np.nan, right=np.nan)


def fit_shift(f, e, T):
    best = (np.inf, 0.0)
    for s in np.arange(-40, 40.01, 0.25):
        r = (f - shifted(T, s)) / e
        c = np.nanmean(r[45:-45] ** 2)
        if c < best[0]:
            best = (c, s)
    return best[1]


def zstat(r, e):
    w = 1 / e**2; w[~np.isfinite(w)] = 0; r = np.where(np.isfinite(r), r, 0)
    num = np.convolve(r * w, K, 'same'); den = np.convolve(w, K**2, 'same')
    with np.errstate(all='ignore'):
        z = num / np.sqrt(den)
    z[MASK] = np.nan
    return z


def width_px(r, j):
    """FWHM (px) of a Gaussian fitted to the unsmoothed residual around pixel j (amplitude, centre, sigma free)."""
    lo, hi = max(j - 8, 0), min(j + 9, 961)
    x = PX[lo:hi]; y = r[lo:hi]
    if np.sum(np.isfinite(y)) < 8:
        return np.nan
    y = np.where(np.isfinite(y), y, 0)
    best = (np.inf, np.nan)
    for s in np.arange(0.4, 6.01, 0.1):
        for c in np.arange(j - 1.5, j + 1.51, 0.25):
            g = np.exp(-(x - c) ** 2 / (2 * s**2))
            a = np.dot(g, y) / np.dot(g, g)
            chi = np.sum((y - a * g) ** 2)
            if chi < best[0]:
                best = (chi, 2.355 * s)
    return best[1]


def peaks(zz, thr=4.5):
    out = []
    for j in range(1, 960):
        if np.isfinite(zz[j]) and zz[j] > thr and zz[j] >= np.nan_to_num(zz[j - 1], nan=-1e9) and zz[j] >= np.nan_to_num(zz[j + 1], nan=-1e9):
            out.append(j)
    return out


def process(path):
    d = np.load(path); F = d['flux'].astype(float); E = d['flux_error'].astype(float); N = d['nccd']; T_ID = d['transit_id']
    sid = os.path.basename(path)[:-4]
    good = np.where(np.isfinite(F).sum(1) > 800)[0]
    if len(good) < 5:
        return [], dict(source_id=sid, n_good=int(len(good)), skipped=True)
    S = np.zeros(len(F)); T = np.nanmedian(F[good], 0)
    for _ in range(2):
        for i in good:
            S[i] = fit_shift(F[i], E[i], T)
        with np.errstate(all='ignore'):
            T = np.nanmedian([shifted(F[i], -S[i]) for i in good], 0)
    rows = []; rsd = []
    for i in good:
        r = F[i] - shifted(T, S[i]); z = zstat(r, E[i])
        s = 1.4826 * np.nanmedian(np.abs(z - np.nanmedian(z))); rsd.append(s)
        for sign in (1, -1):
            zz = sign * z / s
            for j in peaks(zz):
                rows.append(dict(source_id=sid, transit_id=int(T_ID[i]), sign=sign, wl=round(float(WL[j]), 3),
                                 z=round(float(zz[j]), 2), fwhm=round(float(width_px(sign * r, j)), 2),
                                 nccd=int(N[i][j]), rsd=round(float(s), 3), shift_px=float(S[i])))
    summ = dict(source_id=sid, n_good=int(len(good)), skipped=False, rv_ptp_kms=round(float(np.ptp(S[good]) * 0.025 / 858 * 3e5), 1),
                median_rsd=round(float(np.median(rsd)), 3))
    return rows, summ


if __name__ == '__main__':
    indir, out = sys.argv[1], sys.argv[2]
    done = set()
    if os.path.exists(out):
        for l in open(out):
            done.add(json.loads(l)['summary']['source_id'])
    fh = open(out, 'a')
    files = sorted(glob.glob(f'{indir}/*.npz'))
    for n, p in enumerate(files):
        if os.path.basename(p)[:-4] in done:
            continue
        rows, summ = process(p)
        fh.write(json.dumps(dict(summary=summ, peaks=rows)) + '\n'); fh.flush()
        if n % 50 == 0:
            print(n, len(files), flush=True)
