"""Pilot v2: per-epoch velocity shift fitted against the star's median template (two iterations), then
matched-filter spike statistic. Reports the false-spike rate and what the remaining peaks look like."""
import pickle, re, numpy as np, collections, json
d = pickle.load(open('data/test20.pkl', 'rb'))
wl = 846 + 0.025 * np.arange(961); px = np.arange(961.)
stars = {}
for k, (f, e, n) in d.items():
    m = re.search(r'DR4_(\d+)-(\d+)', k)
    stars.setdefault(m.group(1), []).append((m.group(2), np.array(f, float), np.array(e, float), np.array(n)))
sig = 3 / 2.355; x = np.arange(-6, 7); K = np.exp(-x**2 / (2 * sig**2)); K /= K.sum()
def shifted(T, s):
    ok = np.isfinite(T); return np.interp(px - s, px[ok], T[ok], left=np.nan, right=np.nan)
def fit_shift(f, e, T):
    best = (np.inf, 0)
    for s in np.arange(-40, 40.01, 0.25):
        r = (f - shifted(T, s)) / e; c = np.nanmean(r[20:-20]**2)
        if c < best[0]: best = (c, s)
    return best[1]
def zstat(r, e):
    w = 1 / e**2; w[~np.isfinite(w)] = 0; r = np.where(np.isfinite(r), r, 0)
    num = np.convolve(r * w, K, 'same'); den = np.convolve(w, K**2, 'same')
    with np.errstate(all='ignore'): z = num / np.sqrt(den)
    z[:45] = z[-45:] = np.nan   # edges + max shift
    return z
rows = []; shifts = {}
for sid, L in stars.items():
    F = np.array([a[1] for a in L]); E = np.array([a[2] for a in L])
    good = np.where(np.isfinite(F).sum(1) > 800)[0]
    S = np.zeros(len(L))
    T = np.nanmedian(F[good], 0)
    for it in range(2):
        for i in good: S[i] = fit_shift(F[i], E[i], T)
        # template in the mean frame: unshift each epoch and median
        T = np.nanmedian([shifted(F[i], -S[i]) for i in good], 0)
    shifts[sid] = float(np.ptp(S[good]) * 0.025 / 858 * 3e5)
    for i in good:
        tid, f, e, n = L[i]
        r = f - shifted(T, S[i]); z = zstat(r, e)
        s = 1.4826 * np.nanmedian(np.abs(z - np.nanmedian(z))); zz = z / s
        j = np.nanargmax(zz)
        rows.append(dict(sid=sid, tid=tid, wl=round(wl[j], 3), z=round(float(zz[j]), 2), nccd=int(n[j]), rsd=round(float(s), 2)))
Z = np.array([r['z'] for r in rows])
print('spectra', len(rows), 'stars', len(stars))
print('RV spread per star (km/s, peak-to-peak):', {k: round(v, 1) for k, v in shifts.items()})
for t in [4, 5, 6, 7, 8]: print(f'max z > {t}: {np.sum(Z > t)}')
rows.sort(key=lambda r: -r['z'])
for r in rows[:15]: print(r)
print('per star >6:', collections.Counter(r['sid'] for r in rows if r['z'] > 6).most_common())
json.dump(rows, open('data/pilot_rows.json', 'w'))
