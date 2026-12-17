"""Systematics correction, brightening score, threshold, injections (PREREG.md). Usage: search.py"""
import os, json
import numpy as np
import pandas as pd
from astropy.table import Table
from astropy_healpix import HEALPix
import astropy.units as u

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(2028)

# ---------- sample, main-sequence cut, split
t = Table.read(f'{HERE}/data/gcns_w1.ecsv').to_pandas()
t['gidx'] = np.arange(len(t))
t['bprp'] = t['phot_bp_mean_mag'] - t['phot_rp_mean_mag']
t['MG'] = t['phot_g_mean_mag'] + 5 * np.log10(t['parallax'] / 100)
bins = np.arange(np.floor(t['bprp'].min() * 10) / 10, t['bprp'].max() + 0.1, 0.1)
t['cbin'] = np.digitize(t['bprp'], bins)
loc = t.groupby('cbin')['MG'].median()
t['dMG'] = t['MG'] - t['cbin'].map(loc)
t['ms'] = (t['dMG'] >= -1.0) & (t['dMG'] <= 1.5) & t['bprp'].notna()
t['split'] = np.where(rng.random(len(t)) < 0.3, 'cal', 'test')
hp8, hp4 = HEALPix(8, 'nested'), HEALPix(4, 'nested')
t['pix8'] = hp8.lonlat_to_healpix(t['ra'].values * u.deg, t['dec'].values * u.deg)
t['pix4'] = hp4.lonlat_to_healpix(t['ra'].values * u.deg, t['dec'].values * u.deg)

v = pd.read_parquet(f'{HERE}/data/visits.parquet')
v = v.merge(t[['gidx', 'ms', 'split', 'pix8', 'pix4', 'w1mpro_pm_wise']], on='gidx')
v = v[v['ms']]
v['halfyear'] = np.floor((v['mjd'] - 56658) / 182.625).astype(int)
v['magbin'] = np.floor(v['w1mpro_pm_wise']).astype(int)

# ---------- systematics correction per band
for b in ('w1', 'w2'):
    v[f'{b}_rel'] = v[b] - v.groupby('gidx')[b].transform('median')
    for pix in ('pix8', 'pix4'):
        grp = v.groupby([pix, 'halfyear', 'magbin'])[f'{b}_rel']
        v[f'{b}_off_{pix}'] = grp.transform('median'); v[f'{b}_cnt_{pix}'] = grp.transform('count')
    off = np.where(v[f'{b}_cnt_pix8'] >= 10, v[f'{b}_off_pix8'], v[f'{b}_off_pix4'])
    v[f'{b}c'] = v[b] - off

# ---------- error scaling: median reduced chi^2 of constant fit over calibration stars = 1 per band, magbin
def const_chi2(g, b):
    x, e = g[f'{b}c'].values, g[f'{b}_err'].values
    ok = np.isfinite(x) & np.isfinite(e) & (e > 0)
    if ok.sum() < 3:
        return np.nan
    w = 1 / e[ok] ** 2; m = np.sum(w * x[ok]) / w.sum()
    return np.sum(w * (x[ok] - m) ** 2) / (ok.sum() - 1)

scale = {}
for b in ('w1', 'w2'):
    cal = v[v['split'] == 'cal']
    rc = cal.groupby('gidx').apply(lambda g: const_chi2(g, b), include_groups=False).rename('rc')
    mb = cal.groupby('gidx')['magbin'].first()
    df = pd.concat([rc, mb], axis=1)
    for m, g in df.groupby('magbin'):
        scale[(b, int(m))] = float(np.sqrt(np.nanmedian(g['rc'])))
    v[f'{b}_errc'] = v[f'{b}_err'] * v['magbin'].map(lambda m: scale.get((b, int(m)), np.nan))


# ---------- brightening score
def score(x1, e1, x2, e2, mjd):
    """B = max over split of sum over bands of (-step / sigma), only where both bands brighten."""
    o = np.argsort(mjd); x1, e1, x2, e2 = x1[o], e1[o], x2[o], e2[o]
    n = len(x1); best = (0.0, None)
    for k in range(3, n - 2):
        zs = []
        for x, e in ((x1, e1), (x2, e2)):
            a, b_ = slice(0, k), slice(k, n)
            oka, okb = np.isfinite(x[a]) & (e[a] > 0), np.isfinite(x[b_]) & (e[b_] > 0)
            if oka.sum() < 3 or okb.sum() < 3:
                zs.append(np.nan); continue
            wa, wb = 1 / e[a][oka] ** 2, 1 / e[b_][okb] ** 2
            ma, mb = np.sum(wa * x[a][oka]) / wa.sum(), np.sum(wb * x[b_][okb]) / wb.sum()
            zs.append((ma - mb) / np.sqrt(1 / wa.sum() + 1 / wb.sum()))   # >0 = brightening
        if np.all(np.isfinite(zs)) and min(zs) > 0:
            s = sum(zs)
            if s > best[0]:
                best = (s, k)
    return best


def star_stats(g):
    g = g.sort_values('mjd')
    if np.isfinite(g['w1c']).sum() < 10:
        return None
    a = [g[c].values.astype(float) for c in ('w1c', 'w1_errc', 'w2c', 'w2_errc', 'mjd')]
    B, k = score(*a)
    x, e = a[0], a[1]; ok = np.isfinite(x) & (e > 0)
    w = 1 / e[ok] ** 2; m = np.sum(w * x[ok]) / w.sum()
    chi = float(np.sum(w * (x[ok] - m) ** 2) / (ok.sum() - 1))
    sd = float(np.nanstd(x))
    return dict(B=B, k=k, tstep=float(np.sort(a[4])[k]) if k else np.nan, chi2r_w1=chi, sd_w1=sd,
                nvis=int(ok.sum()))


stats = {}
for gi, g in v.groupby('gidx'):
    s = star_stats(g)
    if s:
        stats[gi] = s
S = pd.DataFrame.from_dict(stats, orient='index')
S = S.join(t.set_index('gidx')[['split', 'bprp', 'w1mpro_pm_wise', 'source_id', 'ra', 'dec', 'MG', 'dMG']])
S.to_parquet(f'{HERE}/results/stats.parquet')

# gates
out = {}
nms = int(t['ms'].sum()); out['n_ms'] = nms; out['n_usable'] = len(S); out['G2'] = len(S) / nms
calS = S[S['split'] == 'cal']
mid = calS[(calS['w1mpro_pm_wise'] >= 10) & (calS['w1mpro_pm_wise'] < 11.5)]
out['G1_median_sd_w1_10_11.5'] = float(np.median(mid['sd_w1']))
T = float(np.percentile(calS['B'], 99.9)); out['T'] = T
test = S[S['split'] == 'test']
flags = test[test['B'] > T].sort_values('B', ascending=False)
out['n_test'] = len(test); out['n_flag'] = len(flags)
# permutation test
Ball = S['B'].values; iscal = (S['split'] == 'cal').values
def cnt(c):
    return int((Ball[~c] > np.percentile(Ball[c], 99.9)).sum())
perm = np.array([cnt(rng.permutation(iscal)) for _ in range(2000)])
out['perm_mean'] = float(perm.mean()); out['perm_p'] = float((perm >= len(flags)).mean())
flags.to_csv(f'{HERE}/results/flags.csv')
out['scale'] = {f'{k[0]}_{k[1]}': x for k, x in scale.items()}
json.dump(out, open(f'{HERE}/results/summary.json', 'w'), indent=1)
print(json.dumps({k: x for k, x in out.items() if k != 'scale'}, indent=1))

# ---------- injections (every 10th test star)
AMPS = [0.01, 0.02, 0.03, 0.05, 0.10, 0.20]
inj = []
tst = v[v['split'] == 'test']
ids = sorted(test.index)[::10]
for gi in ids:
    g = tst[tst['gidx'] == gi].sort_values('mjd')
    a = [g[c].values.astype(float) for c in ('w1c', 'w1_errc', 'w2c', 'w2_errc', 'mjd')]
    n = len(a[4]); rec = dict(gidx=gi)
    for A in AMPS:
        hits = 0
        for _ in range(20):
            k = rng.integers(3, n - 2)
            dm = -2.5 * np.log10(1 + A)
            x1 = a[0].copy(); x2 = a[2].copy(); x1[k:] += dm; x2[k:] += dm
            hits += score(x1, a[1], x2, a[3], a[4])[0] > T
        rec[str(A)] = hits / 20
    inj.append(rec)
I = pd.DataFrame(inj).set_index('gidx').join(S[['bprp', 'w1mpro_pm_wise']])
I.to_csv(f'{HERE}/results/injections.csv')
I['A90'] = [next((A for A in AMPS if r[str(A)] >= 0.9), np.inf) for _, r in I.iterrows()]
for name, sel in (('all', I), ('BP-RP<1.8', I[I['bprp'] < 1.8]), ('1.8-2.5', I[(I['bprp'] >= 1.8) & (I['bprp'] < 2.5)]),
                  ('>2.5', I[I['bprp'] >= 2.5])):
    print(name, len(sel), {str(A): round(float(np.mean(sel['A90'] <= A)), 3) for A in AMPS})
