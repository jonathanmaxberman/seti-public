"""Confirmatory analysis (PREREG §5, §6, §8). Usage: analysis.py data/cand_A.parquet
Writes results/shadow.json, results/shadow_plates.csv, results/nuclear.json, results/injection.csv."""
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy import stats

import shadow

warnings.filterwarnings('ignore')
rng = np.random.default_rng(20261211)
os.makedirs('results', exist_ok=True)

cand_path = sys.argv[1]
D = pd.read_parquet(cand_path)
PL = pd.read_parquet('data/plates.parquet').set_index('plate_id')
pilot = set() if os.environ.get('GLINT_DRYRUN') else set(pd.read_csv('data/pilot_plates.csv').plate_id)
COUNTS = os.environ.get('GLINT_COUNTS', 'data/src_A/counts.csv')


# ---------------------------------------------------------------- shadow geometry helpers
def classify3(pid, ra, dec, R=shadow.R_GEO, enlarge=1.0, shift_h=0.0, mid_only=False):
    p = PL.loc[pid]
    cols = ('jd_mid',) if mid_only else ('jd_start', 'jd_mid', 'jd_end')
    st = []
    for c in cols:
        t = Time(p[c] + shift_h / 24.0, format='jd', scale='utc')
        o, s = shadow.site_and_sun(p.site_longitude, p.site_latitude, p.site_elevation, t)
        st.append(shadow.classify(ra, dec, o, s, R=R, enlarge=enlarge)[0])
    st = np.array(st)
    um = (st == 2).all(0)
    sl = (st == 0).all(0)
    return um, sl


def plate_terms(sub, smap, **kw):
    """For each plate: n (secure points), k (secure umbra), f (expected umbra share from sensitivity map)."""
    rows = []
    for pid, g in sub.groupby('plate_id'):
        if pid not in smap:
            continue
        um, sl = classify3(pid, g.ra_icrs.values, g.dec_icrs.values, **kw)
        s = smap[pid]
        su, ss = classify3(pid, s.ra_icrs.values, s.dec_icrs.values, **kw)
        if su.sum() + ss.sum() == 0:
            continue
        rows.append(dict(plate_id=pid, n=int(um.sum() + sl.sum()), k=int(um.sum()),
                         f=su.sum() / (su.sum() + ss.sum()), n_cand_plate=len(g)))
    return pd.DataFrame(rows)


def poisson_binomial_cdf(n, f, k):
    n = np.asarray(n, int)
    f = np.asarray(f, float)
    N = n.sum()
    if N > 20000:   # normal approximation for very large totals
        mu = (n * f).sum()
        var = (n * f * (1 - f)).sum()
        return float(stats.norm.cdf((k + 0.5 - mu) / np.sqrt(max(var, 1e-12))))
    pmf = np.array([1.0])
    for ni, fi in zip(n, f):
        if ni == 0:
            continue
        pmf = np.convolve(pmf, stats.binom.pmf(np.arange(ni + 1), ni, fi))
    return float(pmf[:k + 1].sum())


def shadow_stat(t, boot=10000):
    if t.empty or t.n.sum() == 0:
        return dict(n_plates=0)
    E = float((t.n * t.f).sum())
    k = int(t.k.sum())
    R = k / E if E > 0 else np.nan
    p_lo = poisson_binomial_cdf(t.n, t.f, k)
    p_hi = 1 - poisson_binomial_cdf(t.n, t.f, k - 1) if k > 0 else 1.0
    bs = []
    idx = np.arange(len(t))
    for _ in range(boot):
        b = t.iloc[rng.choice(idx, len(idx))]
        e = (b.n * b.f).sum()
        if e > 0:
            bs.append(b.k.sum() / e)
    lo, hi = np.percentile(bs, [2.5, 97.5]) if bs else (np.nan, np.nan)
    return dict(n_plates=int((t.n > 0).sum()), N_secure=int(t.n.sum()), N_umbra_obs=k, E_umbra=round(E, 2),
                R=round(R, 3), R_ci95=[round(lo, 3), round(hi, 3)], p_deficit=float(np.clip(p_lo, 0, 1)),
                p_excess=float(np.clip(p_hi, 0, 1)), p_two_sided=float(np.clip(2 * min(p_lo, p_hi), 0, 1)))


def run_shadow():
    sp = PL[PL.eligible & (PL.window == 'A') & (PL.f_geo_umbra >= 0.01)].index
    smap = {}
    for pid in sp:
        f = f'data/sensmap/{pid}.parquet'
        if os.path.exists(f):
            smap[pid] = pd.read_parquet(f)
    C = D[D.cand & D.plate_id.isin(sp)]
    K = D[D.ctrl & D.plate_id.isin(sp)]
    out = {'shadow_plates': len(sp), 'with_sensmap': len(smap)}
    t_all = plate_terms(C, smap)
    t_all.to_csv('results/shadow_plates.csv', index=False)
    low = t_all[t_all.n_cand_plate <= 50]
    out['S_all'] = shadow_stat(t_all)
    out['S_low'] = shadow_stat(low)
    head = 'S_low' if out['S_low'].get('E_umbra', 0) >= 10 else 'S_all'
    out['headline_scope'] = head
    h = out[head]
    out['verdict'] = ('deficit' if (h.get('p_deficit', 1) < 0.01 and h.get('R', 1) < 0.5) else 'no deficit')
    # secondary f from uniform footprint points
    if not t_all.empty:
        tg = t_all.merge(PL[['f_geo_umbra', 'f_geo_sunlit']], left_on='plate_id', right_index=True)
        tg['f'] = tg.f_geo_umbra / (tg.f_geo_umbra + tg.f_geo_sunlit)
        out['S_all_geometric_f'] = shadow_stat(tg, boot=2000)
    # null calibration on artefact controls
    tk = plate_terms(K, smap)
    out['null_calibration_ctrl'] = shadow_stat(tk, boot=2000)
    out['null_calibration_pass'] = out['null_calibration_ctrl'].get('p_two_sided', 1) > 0.01
    # sensitivity variants (headline scope plates)
    var = {}
    keep = set((low if head == 'S_low' else t_all).plate_id)
    Ch = C[C.plate_id.isin(keep)]
    vlist = [('enlarge_1.02', dict(enlarge=1.02), None), ('R_20000km', dict(R=20000.0), None),
                          ('R_80000km', dict(R=80000.0), None), ('mid_only', dict(mid_only=True), None),
                          ('mp_ge_0.95', {}, Ch.model_prediction >= 0.95),
                          ('bright_L-2', {}, Ch.natmag_est <= Ch.maglim - 2)]
    if 'asteroid' in Ch:
        vlist.append(('no_asteroids', {}, ~Ch.asteroid))
    for name, kw, sel in vlist:
        sub = Ch if sel is None else Ch[sel]
        var[name] = shadow_stat(plate_terms(sub, smap, **kw), boot=1000)
    for sh in (12.0, -12.0):
        var[f'placebo_{sh:+.0f}h'] = shadow_stat(plate_terms(Ch, smap, shift_h=sh), boot=1000)
    out['variants'] = var
    # injection
    th = low if head == 'S_low' else t_all
    inj = []
    for dfrac in (0.0, 0.25, 0.5, 0.75, 1.0):
        ps, Rs = [], []
        for rep in range(200):
            rows = []
            for r in th.itertuples():
                k = rng.binomial(r.n, r.f)                 # umbra draws from sensitivity map
                kept = rng.binomial(k, 1 - dfrac)
                rows.append(dict(n=r.n - k + kept, k=kept, f=r.f))
            tt = pd.DataFrame(rows)
            E = (tt.n * tt.f).sum()
            Rs.append(tt.k.sum() / E if E > 0 else np.nan)
            ps.append(poisson_binomial_cdf(tt.n, tt.f, tt.k.sum()))
        inj.append(dict(deficit=dfrac, power_p01=float(np.mean(np.array(ps) < 0.01)),
                        R_median=float(np.nanmedian(Rs)), R_p90=float(np.nanpercentile(Rs, 90))))
    inj = pd.DataFrame(inj)
    inj.to_csv('results/injection.csv', index=False)
    Robs = h.get('R', np.nan)
    excl = inj[inj.R_p90 < Robs].deficit
    out['deficit_excluded_90'] = float(excl.min()) if len(excl) else None
    json.dump(out, open('results/shadow.json', 'w'), indent=1, default=float)
    print(json.dumps({k: out[k] for k in ('S_all', 'S_low', 'headline_scope', 'verdict', 'null_calibration_pass',
                                         'deficit_excluded_90')}, indent=1, default=float))


# ---------------------------------------------------------------- nuclear window
def run_nuclear():
    nt = pd.read_csv('data/nuclear_tests_1949_1957.csv')
    tdays = pd.to_datetime(nt.date_utc).values.astype('datetime64[D]')
    P = PL[PL.eligible & (PL.window == 'A') & ~PL.index.isin(pilot)].copy()
    cnt = pd.read_csv(COUNTS, names=['plate_id', 'n_all', 'n_star']).drop_duplicates('plate_id')
    P = P.join(cnt.set_index('plate_id'), how='inner')
    cc = D[D.cand & ~D.get('asteroid', pd.Series(False, index=D.index))].groupby('plate_id').size()
    P['y'] = P.index.map(cc).fillna(0).astype(float)
    cap = np.percentile(P.y, 95)
    P['yw'] = np.minimum(P.y, cap)
    P['w'] = P.n_star.clip(lower=1)
    P['day'] = Time(P.jd_mid.values, format='jd').datetime64.astype('datetime64[D]')
    P['terc'] = pd.qcut(P.exptime.rank(method='first'), 3, labels=False)
    P['stratum'] = P.observatory.astype(str) + '|' + P.telescope.astype(str) + '|' + P.terc.astype(str)

    def inwin(days, shift=0):
        td = np.sort(tdays + np.timedelta64(int(shift), 'D'))
        i = np.searchsorted(td, days)
        lo = np.abs((days - td[np.clip(i - 1, 0, len(td) - 1)]).astype(int))
        hi = np.abs((td[np.clip(i, 0, len(td) - 1)] - days).astype(int))
        return np.minimum(lo, hi) <= 1

    def rr_arr(code, yw, w, win):
        """Mantel-Haenszel rate ratio over strata (numpy only)."""
        k = code.max() + 1
        a = np.bincount(code[win], yw[win], k)
        b = np.bincount(code[~win], yw[~win], k)
        W1 = np.bincount(code[win], w[win], k)
        W0 = np.bincount(code[~win], w[~win], k)
        W = W0 + W1
        ok = (W1 > 0) & (W0 > 0)
        num = (a[ok] * W0[ok] / W[ok]).sum()
        den = (b[ok] * W1[ok] / W[ok]).sum()
        return num / den if den > 0 else np.nan

    P = P.reset_index()
    code = pd.factorize(P.stratum)[0]
    yw = P.yw.values.astype(float)
    w = P.w.values.astype(float)
    days = P.day.values.astype('datetime64[D]')
    win = inwin(days)
    obs = rr_arr(code, yw, w, win)
    perm = []
    for _ in range(10000):
        s_ = rng.integers(5, 61) * rng.choice([-1, 1])
        perm.append(rr_arr(code, yw, w, inwin(days, s_)))
    perm = np.array(perm)
    bs = []
    n = len(P)
    for _ in range(2000):
        ix = rng.integers(0, n, n)
        bs.append(rr_arr(code[ix], yw[ix], w[ix], win[ix]))

    def rr(df, win_):
        return rr_arr(code, yw, w, win_)
    out = dict(n_plates=len(P), in_window=int(win.sum()), cand_total=float(P.y.sum()), winsor_cap=float(cap),
               RR=float(obs), RR_ci95=[float(np.nanpercentile(bs, 2.5)), float(np.nanpercentile(bs, 97.5))],
               p_perm_one_sided=float(np.mean(perm[~np.isnan(perm)] >= obs)), reference_RR=1.45)
    for label, sel in [('above_ground', nt.above_ground.astype(str).str.upper().str.startswith('Y')),
                       ('drop_soviet_date_only', ~((nt.country == 'USSR') & nt.time_utc.isna()))]:
        td_save = tdays.copy()
        tdays_sub = pd.to_datetime(nt.date_utc[sel]).values.astype('datetime64[D]')
        globals_td = tdays_sub
        w2 = np.abs((days[:, None] - globals_td[None, :]).astype('timedelta64[D]').astype(int)).min(1) <= 1
        out[label] = dict(in_window=int(w2.sum()), RR=float(rr(P, w2)))
        tdays[:] = td_save
    json.dump(out, open('results/nuclear.json', 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    what = sys.argv[2] if len(sys.argv) > 2 else 'both'
    if what in ('both', 'shadow'):
        run_shadow()
    if what in ('both', 'nuclear'):
        run_nuclear()
