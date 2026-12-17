"""Linearized search for a single impulsive delta-v in an asteroid's astrometry (PREREG_kick.md).

Null model: gravity + transverse A2 (g = r^-2), fitted non-linearly with fitorb.fit (3.5 sigma rejection).
Kick model: null + dv (3) at time tb. The kick's effect on each observation is linear in dv:
    d r(t) / d v(tb) = [Phi(t, t0) Phi(tb, t0)^-1]_{pos, vel}
with Phi from finite-difference integrations of the null orbit. For each tb on a grid, the chi^2 drop from
adding dv (with the null parameters re-solved) is computed by linear algebra.
"""
import math
import numpy as np
from fitorb import Model, fit, EPH, ARCS, C_AUD

K2 = 0.0002959122082855911          # GM_sun, au^3/d^2
EPS = math.radians(84381.448 / 3600)  # J2000 obliquity
CMS = 1.495978707e11 * 100 / 86400   # cm/s per au/d
GRID_STEP = 15.0                      # days


def elements_to_state(a, e, inc, om, w, ma, epoch_tdb):
    """Heliocentric ecliptic J2000 osculating elements (deg) -> barycentric ICRF state at epoch (days since J2000)."""
    i, O, W, M = map(math.radians, (inc, om, w, ma))
    E = M
    for _ in range(50):
        E = E - (E - e * math.sin(E) - M) / (1 - e * math.cos(E))
    nu = 2 * math.atan2(math.sqrt(1 + e) * math.sin(E / 2), math.sqrt(1 - e) * math.cos(E / 2))
    p = a * (1 - e * e); r = a * (1 - e * math.cos(E))
    h = math.sqrt(K2 * p)
    xo, yo = r * math.cos(nu), r * math.sin(nu)
    vxo, vyo = -K2 / h * math.sin(nu), K2 / h * (e + math.cos(nu))
    cO, sO, cw, sw, ci, si = math.cos(O), math.sin(O), math.cos(W), math.sin(W), math.cos(i), math.sin(i)
    R = np.array([[cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci],
                  [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci],
                  [sw * si, cw * si]])
    pos = R @ [xo, yo]; vel = R @ [vxo, vyo]
    ce, se = math.cos(EPS), math.sin(EPS)
    rot = np.array([[1, 0, 0], [0, ce, -se], [0, se, ce]])
    pos, vel = rot @ pos, rot @ vel
    sun = EPH.get_particle('sun', epoch_tdb)
    return [pos[0] + sun.x, pos[1] + sun.y, pos[2] + sun.z, vel[0] + sun.vx, vel[1] + sun.vy, vel[2] + sun.vz]


def states(model, x, times):
    """barycentric pos+vel at times, any order."""
    out = np.zeros((len(times), 6))
    for direction in (+1, -1):
        sel = [k for k in range(len(times)) if (times[k] >= model.t0) == (direction > 0)]
        sel = sorted(sel, key=lambda k: direction * times[k])
        if not sel:
            continue
        sim, ex = model._sim(x)
        sim.t = model.t0
        for k in sel:
            ex.integrate_or_interpolate(times[k])
            p = sim.particles[0]
            out[k] = (p.x, p.y, p.z, p.vx, p.vy, p.vz)
    return out


def null_fit(obs, x0, t0, ng=('A2',), use=None):
    m = Model(obs, t0, ng, g=Model.GR2)
    res = fit(m, list(x0) + [0.0] * len(ng), use)
    if 'A2' in m.ng:
        j = 6 + m.ng.index('A2'); res['A2'] = res['x'][j]; res['sA2'] = math.sqrt(res['cov'][j, j])
    return m, res


def kick_basis(m, res, grid):
    """Weighted design columns K[tb] (2n x 3) for each tb in grid, for all observations."""
    obs = m.obs; x = res['x']; n = obs['n']
    # emission times from the null orbit
    r = m.positions(x, obs['tdb'])
    for _ in range(2):
        rho = np.linalg.norm(r - m.obsbary, axis=1)
        te = obs['tdb'] - rho / C_AUD
        r = m.positions(x, te)
    times = np.r_[te, grid]
    S0 = states(m, x, times)
    Phi = np.zeros((len(times), 6, 6))
    h = np.r_[[1e-9] * 3, [1e-11] * 3]   # small steps: larger ones were non-linear over 30-yr arcs
    for k in range(6):
        xp = x.copy(); xp[k] += h[k]
        Phi[:, :, k] = (states(m, xp, times) - S0) / h[k]
    Pobs, Pgrid = Phi[:n], Phi[n:]
    v = S0[:n, :3] - m.obsbary
    rho = np.linalg.norm(v, axis=1)
    ra = np.arctan2(v[:, 1], v[:, 0]); dec = np.arcsin(v[:, 2] / rho)
    e_ra = np.c_[-np.sin(ra), np.cos(ra), np.zeros(n)]
    e_de = np.c_[-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)]
    sig = obs['sig']
    tobs = obs['tdb']
    Ks = []
    for g, tb in enumerate(grid):
        M = Pobs @ np.linalg.inv(Pgrid[g])           # Phi(t, tb), n x 6 x 6
        drdv = M[:, :3, 3:]                           # n x 3 x 3
        side = (tobs - tb) * (m.t0 - tb) <= 0         # observations on the far side of tb from t0
        sgn = 1.0 if tb >= m.t0 else -1.0
        dra = np.einsum('ni,nij->nj', e_ra, drdv) / rho[:, None] / ARCS
        dde = np.einsum('ni,nij->nj', e_de, drdv) / rho[:, None] / ARCS
        dra[~side] = 0; dde[~side] = 0
        Ks.append(sgn * np.r_[dra / sig[:, None], dde / sig[:, None]])
    return Ks


def make_grid(obs, keep, min_nights=3):
    t = obs['tdb'][keep]
    nights = np.unique(np.floor(t + 0.5))
    if len(nights) < 2 * min_nights:
        return np.array([])
    lo, hi = nights[min_nights - 1] + 0.5, nights[-min_nights] - 0.5
    if hi <= lo:
        return np.array([])
    return np.arange(lo, hi, GRID_STEP)


def scan(Jn, r, Ks, w):
    """chi^2 drop for each tb. Jn: weighted null Jacobian (2n x p), r: weighted residual, w: kept rows."""
    J = Jn[w]; rr = r[w]
    Q, _ = np.linalg.qr(J)
    rperp = rr - Q @ (Q.T @ rr)
    drops, dvs = [], []
    for K in Ks:
        Kw = K[w]
        Kp = Kw - Q @ (Q.T @ Kw)
        A = Kp.T @ Kp
        try:
            dv = np.linalg.solve(A, Kp.T @ rperp)
        except np.linalg.LinAlgError:
            drops.append(0.0); dvs.append(np.zeros(3)); continue
        drops.append(float(rperp @ (Kp @ dv)))
        dvs.append(dv)
    return np.array(drops), dvs


def analyze(obs, x0, t0, ng=('A2',), use=None):
    m, res = null_fit(obs, x0, t0, ng, use)
    keep = res['keep']; w = np.r_[keep, keep]
    rchi2 = res['chi2'] / max(2 * res['nobs'] - res['npar'], 1)
    grid = make_grid(obs, keep)
    out = dict(nobs=res['nobs'], nused=res['nused'], rchi2=rchi2, A2=res.get('A2'), sA2=res.get('sA2'),
               ngrid=len(grid))
    if len(grid) == 0:
        out['D'] = None
        return out, None
    Ks = kick_basis(m, res, grid)
    # weighted Jacobian at the converged solution (sign convention of fitorb: J = -d r_w / dx)
    drops, dvs = scan(res['J'], res['r'], Ks, w)
    k = int(np.argmax(drops))
    out.update(D=float(drops[k] / rchi2), tb=float(grid[k]), dv_cms=float(np.linalg.norm(dvs[k]) * CMS))
    ctx = dict(m=m, res=res, grid=grid, Ks=Ks, w=w, rchi2=rchi2)
    return out, ctx


def inject(ctx, dv_cms, rng, ntrial=10):
    """Return list of D' for injected kicks of size dv_cms at random tb and direction (linear model)."""
    res, Ks, w, rchi2 = ctx['res'], ctx['Ks'], ctx['w'], ctx['rchi2']
    Ds = []
    for _ in range(ntrial):
        g = rng.integers(len(Ks))
        u = rng.normal(size=3); u /= np.linalg.norm(u)
        dv = u * dv_cms / CMS
        r = res['r'] + Ks[g] @ dv
        drops, _ = scan(res['J'], r, Ks, w)
        Ds.append(float(drops.max() / rchi2))
    return Ds
