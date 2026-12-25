"""C-00100 revision: corrected injections and injection-through-vetting for the kick search (kick.py unchanged).

inject2: after adding a kick to the real weighted residuals, the null fit is re-solved (projection out of the null
Jacobian) and its reduced chi^2 is recomputed from the injected data before forming D' (the referee's point 2;
kick.inject kept the pre-injection noise scale). Outlier rejection is not repeated (stated limitation).

vet_lin: the pre-registered vetting steps 1 (drop the edge apparition) and 2 (drop one station) applied to the same
linear model, so injected real kicks pass through the vetting exactly as the flags did (the referee's point 1).
A step 'explains' a kick if D' falls to <= T or no tb grid remains, as in neo/vet.py.
"""
import numpy as np
from kick import scan, make_grid, CMS


def _dprime(J, r, Ks, w, dof):
    drops, dvs = scan(J, r, Ks, w)
    Q, _ = np.linalg.qr(J[w]); rr = r[w]; rp = rr - Q @ (Q.T @ rr)
    rchi2 = float(rp @ rp) / max(dof, 1)
    k = int(np.argmax(drops))
    return float(drops[k] / rchi2), k, dvs[k], rchi2


def dof_of(res, w):
    return int(w.sum()) - res['npar']


def inject2(ctx, dv_cms, rng, ntrial=20, return_trials=False):
    res, Ks, w = ctx['res'], ctx['Ks'], ctx['w']; dof = dof_of(res, w); out = []
    for _ in range(ntrial):
        g = int(rng.integers(len(Ks))); u = rng.normal(size=3); u /= np.linalg.norm(u)
        r = res['r'] + Ks[g] @ (u * dv_cms / CMS)
        D, k, dv, rc = _dprime(res['J'], r, Ks, w, dof)
        out.append((D, g, r) if return_trials else D)
    return out


def apparitions(t, gap=120):
    order = np.argsort(t); lab = np.zeros(len(t), int); k = 0
    for a, b in zip(order[:-1], order[1:]):
        if t[b] - t[a] > gap:
            k += 1
        lab[b] = k
    return lab


def vet_lin(ctx, obs, r, g_tb, T, min_station=20):
    """Apply vetting steps 1-2 to weighted residual vector r (2n) of a kick at grid index g_tb. Returns (explained_by, details)."""
    res, Ks, w0, grid, m = ctx['res'], ctx['Ks'], ctx['w'], ctx['grid'], ctx['m']
    n = obs['n']; t = obs['tdb']; keep = w0[:n]; tm = m.t0; tb = grid[g_tb]
    lab = apparitions(t); napp = lab.max() + 1
    far = (t - tb) * (tm - tb) <= 0; far_apps = sorted(set(lab[far & keep]))
    det = {}

    def sub(use):
        k2 = keep & use; w = np.r_[k2, k2]
        gr = make_grid(obs, k2)
        if len(gr) == 0:
            return None
        idx = [j for j, x in enumerate(grid) if gr[0] - 1e-6 <= x <= gr[-1] + 1e-6]
        if not idx:
            return None
        return _dprime(res['J'], r, [Ks[j] for j in idx], w, dof_of(res, w))[0]

    if len(far_apps) == 1 and far_apps[0] in (0, napp - 1):
        d1 = sub(lab != far_apps[0]); det['edge'] = d1
        if d1 is None or d1 <= T:
            return 'edge apparition', det
    st = obs['stn']; drops = {}
    for s in sorted(set(st[keep])):
        use = st != s
        if (keep & use).sum() < min_station or (keep & ~use).sum() == 0:
            continue
        drops[s] = sub(use)
    det['stations'] = {str(k): v for k, v in drops.items()}
    bad = [s for s, d in drops.items() if d is None or d <= T]
    return (('station ' + ','.join(map(str, bad))) if bad else None), det


def station_vectors(ctx, obs, g_tb, min_rows=10):
    """Kick vector at grid index g_tb fitted with each station alone (plus all others' null constraint): dv per station."""
    res, Ks, w0 = ctx['res'], ctx['Ks'], ctx['w']; n = obs['n']; keep = w0[:n]; out = {}
    for s in sorted(set(obs['stn'][keep])):
        k2 = keep & (obs['stn'] == s)
        if k2.sum() < min_rows:
            continue
        # null parameters still constrained by all data: solve kick only from station-s rows of the null-projected problem
        J = res['J'][w0]; Q, _ = np.linalg.qr(J)
        rr = res['r'][w0]; rp = rr - Q @ (Q.T @ rr); K = Ks[g_tb][w0]; Kp = K - Q @ (Q.T @ K)
        sel = np.r_[k2, k2][w0]
        A = Kp[sel].T @ Kp[sel]
        try:
            dv = np.linalg.solve(A, Kp[sel].T @ rp[sel]); cov = np.linalg.inv(A)
        except np.linalg.LinAlgError:
            continue
        out[s] = (dv * CMS, np.sqrt(np.diag(cov)) * CMS, int(k2.sum()))
    return out
