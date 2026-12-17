import pickle, re, numpy as np, collections
d = pickle.load(open('data/test20.pkl', 'rb'))
wl = 846 + 0.025 * np.arange(961)
stars = {}
for k, (f, e, n) in d.items():
    m = re.search(r'DR4_(\d+)-(\d+)', k)
    stars.setdefault(m.group(1), []).append((m.group(2), np.array(f, float), np.array(e, float), np.array(n)))
sig = 3 / 2.355; x = np.arange(-6, 7); k = np.exp(-x**2 / (2 * sig**2)); k /= k.sum()
rows = []
for sid, L in stars.items():
    F = np.array([a[1] for a in L]); E = np.array([a[2] for a in L]); N = np.array([a[3] for a in L])
    good = np.isfinite(F).sum(1) > 800
    T = np.nanmedian(F[good], 0)
    for (tid, f, e, n) in [L[i] for i in np.where(good)[0]]:
        r = f - T; w = 1 / e**2; w[~np.isfinite(w)] = 0; r = np.where(np.isfinite(r), r, 0)
        num = np.convolve(r * w, k, 'same'); den = np.convolve(w, k**2, 'same')
        with np.errstate(all='ignore'): z = num / np.sqrt(den)
        z[:10] = z[-10:] = np.nan
        s = 1.4826 * np.nanmedian(np.abs(z - np.nanmedian(z)))
        i = np.nanargmax(z); zz = z / s
        # width: number of contiguous px with zz > half peak
        hp = zz[i] / 2; j0 = i; j1 = i
        while j0 > 0 and zz[j0 - 1] > hp: j0 -= 1
        while j1 < 960 and zz[j1 + 1] > hp: j1 += 1
        # raw pixel-level excess (unsmoothed), peak / err
        rawsn = (r[i] / e[i]) if np.isfinite(e[i]) else np.nan
        rows.append((sid, tid, round(wl[i], 3), round(zz[i], 1), j1 - j0 + 1, int(n[i]), round(rawsn, 1), round(T[i], 2)))
rows.sort(key=lambda r: -r[3])
print('sid tid wl z width_px nccd raw_sn template_flux')
for r in rows[:40]: print(*r)
big = [r for r in rows if r[3] > 8]
print('n>8', len(big), 'per star', collections.Counter(r[0] for r in big).most_common(8))
print('wl hist', np.histogram([r[2] for r in big], bins=np.arange(846, 871, 2))[0])
print('widths', collections.Counter(min(r[4], 20) for r in big))
