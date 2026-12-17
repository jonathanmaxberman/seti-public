"""Post-hoc diagnostics for the nuclear-window test (not pre-registered; see RESULTS.md §5).
Reuses the §6 definitions: artefact-control RR, null-distribution quantiles, no-winsor and
unstratified variants, and the RR at each day lag from -10 to +10.
Usage: posthoc_nuclear.py data/cand_A.parquet -> results/nuclear_posthoc.json"""
import json
import sys

import numpy as np
import pandas as pd
from astropy.time import Time

rng = np.random.default_rng(20261212)
D = pd.read_parquet(sys.argv[1])
PL = pd.read_parquet('data/plates.parquet').set_index('plate_id')
pilot = set(pd.read_csv('data/pilot_plates.csv').plate_id)
nt = pd.read_csv('data/nuclear_tests_1949_1957.csv')
tdays = np.sort(pd.to_datetime(nt.date_utc).values.astype('datetime64[D]'))

P = PL[PL.eligible & (PL.window == 'A') & ~PL.index.isin(pilot)].copy()
cnt = pd.read_csv('data/src_A/counts.csv', names=['plate_id', 'n_all', 'n_star']).drop_duplicates('plate_id')
P = P.join(cnt.set_index('plate_id'), how='inner')
ast = D.get('asteroid', pd.Series(False, index=D.index))
astc = D.get('asteroid_ctrl', pd.Series(False, index=D.index))
P['y_c'] = P.index.map(D[D.cand & ~ast].groupby('plate_id').size()).fillna(0).astype(float)
P['y_k'] = P.index.map(D[D.ctrl & ~astc].groupby('plate_id').size()).fillna(0).astype(float)
P['w'] = P.n_star.clip(lower=1).astype(float)
P['day'] = Time(P.jd_mid.values, format='jd').datetime64.astype('datetime64[D]')
P['terc'] = pd.qcut(P.exptime.rank(method='first'), 3, labels=False)
P['stratum'] = P.observatory.astype(str) + '|' + P.telescope.astype(str) + '|' + P.terc.astype(str)
P = P.reset_index()
code = pd.factorize(P.stratum)[0]
one = np.zeros_like(code)
days = P.day.values.astype('datetime64[D]')
w = P.w.values


def dist(shift=0):
    td = tdays + np.timedelta64(int(shift), 'D')
    i = np.searchsorted(td, days)
    lo = np.abs((days - td[np.clip(i - 1, 0, len(td) - 1)]).astype(int))
    hi = np.abs((td[np.clip(i, 0, len(td) - 1)] - days).astype(int))
    return np.minimum(lo, hi)


def rr(code, y, w, win):
    k = code.max() + 1
    a = np.bincount(code[win], y[win], k)
    b = np.bincount(code[~win], y[~win], k)
    W1 = np.bincount(code[win], w[win], k)
    W0 = np.bincount(code[~win], w[~win], k)
    W = W0 + W1
    ok = (W1 > 0) & (W0 > 0)
    den = (b[ok] * W1[ok] / W[ok]).sum()
    return float((a[ok] * W0[ok] / W[ok]).sum() / den) if den > 0 else float('nan')


def wins(y):
    return np.minimum(y, np.percentile(y, 95))


yc, yk = wins(P.y_c.values), wins(P.y_k.values)
win = dist() <= 1
shifts = [s * g for s in range(5, 61) for g in (-1, 1)]
null_c = np.array([rr(code, yc, w, dist(s) <= 1) for s in shifts])
null_k = np.array([rr(code, yk, w, dist(s) <= 1) for s in shifts])
obs_k = rr(code, yk, w, win)
out = dict(
    n_plates=len(P), in_window=int(win.sum()),
    cand_RR=rr(code, yc, w, win),
    cand_null_q=dict(zip(['p2.5', 'p50', 'p97.5'], map(float, np.percentile(null_c, [2.5, 50, 97.5])))),
    ctrl_RR=obs_k,
    ctrl_null_q=dict(zip(['p2.5', 'p50', 'p97.5'], map(float, np.percentile(null_k, [2.5, 50, 97.5])))),
    ctrl_p_two_sided=float(2 * min(np.mean(null_k >= obs_k), np.mean(null_k <= obs_k))),
    cand_RR_no_winsor=rr(code, P.y_c.values, w, win),
    cand_RR_unstratified=rr(one, yc, w, win),
    cand_RR_unweighted=rr(code, yc, np.ones_like(w), win),
    in_window_plates_by_observatory={str(k): int(v) for k, v in
                                     zip(*np.unique(P.observatory.astype(str).values[win], return_counts=True))},
    lag_curve={},
)
for lag in range(-10, 11):
    wl = dist(lag) == 0
    out['lag_curve'][lag] = dict(n=int(wl.sum()), RR=rr(code, yc, w, wl))
json.dump(out, open('results/nuclear_posthoc.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
