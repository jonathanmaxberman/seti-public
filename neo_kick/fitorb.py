"""Least-squares orbit fitter (ASSIST/REBOUND) for PREREG_refit.md.

Model: barycentric ICRF state at epoch t0 (TDB, days since J2000) + optional A1..A3 (g = r^-2)
+ optional impulse dv (au/d) at time tb. Partials by finite differences.
"""
import json, math, re, functools
import numpy as np
import assist, rebound
from astropy.time import Time
from astropy.coordinates import EarthLocation
import astropy.units as u

HERE = __file__.rsplit('/', 1)[0]
EPH = assist.Ephem(f'{HERE}/ephem/linux_p1550p2650.440', f'{HERE}/ephem/sb441-n16.bsp')
C_AUD = 173.1446326846693  # speed of light, au/day
ARCS = math.pi / 180 / 3600


@functools.lru_cache(None)
def obscodes():
    out = {}
    for line in open(f'{HERE}/obs/ObsCodes.html'):
        if not re.match(r'^[0-9A-Z]{3}', line):
            continue
        try:
            out[line[:3]] = (float(line[3:13]), float(line[13:21]), float(line[21:30]))
        except ValueError:
            pass
    return out


def load(name):
    """Return dict of arrays for an object's optical astrometry."""
    codes = obscodes()
    path = name if name.endswith('.json') else f'{HERE}/obs/{name}.json'
    d = json.load(open(path))
    d = d[0]['ADES_DF'] if isinstance(d, list) and d and 'ADES_DF' in d[0] else d
    rows = [r for r in d if r['Obstype'] == 'optical' and r.get('deprecated') in (None, '')
            and (r.get('sys') == 'ICRF_KM' or (not r.get('sys') and r['stn'] in codes))]
    t = Time([r['obstime'].rstrip('Z') for r in rows], format='isot', scale='utc')
    tdb = t.tdb.jd - 2451545.0
    ra = np.radians([float(r['ra']) for r in rows]); dec = np.radians([float(r['dec']) for r in rows])
    # observer geocentric position, au, ICRF
    geo = np.zeros((len(rows), 3))
    gnd = [i for i, r in enumerate(rows) if not r.get('sys')]
    for i, r in enumerate(rows):
        if r.get('sys'):
            geo[i] = [float(r['pos1']), float(r['pos2']), float(r['pos3'])]
            geo[i] /= 1.495978707e8
    lon = np.array([codes[rows[i]['stn']][0] for i in gnd]); rc = np.array([codes[rows[i]['stn']][1] for i in gnd])
    rs = np.array([codes[rows[i]['stn']][2] for i in gnd])
    Re = 6378.137  # km
    x = rc * Re * np.cos(np.radians(lon)); y = rc * Re * np.sin(np.radians(lon)); z = rs * Re
    loc = EarthLocation.from_geocentric(x * u.km, y * u.km, z * u.km)
    p, _ = loc.get_gcrs_posvel(t[gnd])
    geo[gnd] = p.xyz.to(u.au).value.T
    # weights
    sig = np.zeros(len(rows))
    for i, r in enumerate(rows):
        rms = [float(r[k]) for k in ('rmsra', 'rmsdec') if r.get(k)]
        if rms:
            sig[i] = max(max(rms), 0.1)
        else:
            sig[i] = 0.5 if t[i].jd > 2455197.5 else 1.0
    night = np.array([f"{r['stn']}{math.floor(t[i].jd - 0.5 + codes.get(r['stn'], (0,))[0] / 360)}"
                      for i, r in enumerate(rows)])
    for n in set(night):
        m = night == n
        if m.sum() > 4:
            sig[m] *= math.sqrt(m.sum() / 4)
    year = np.array([int(r['obstime'][:4]) for r in rows])
    return dict(tdb=tdb, ra=ra, dec=dec, geo=geo, sig=sig, year=year, stn=np.array([r['stn'] for r in rows]),
                n=len(rows))


def earth_pos(tdb):
    return np.array([[EPH.get_particle('earth', ti).x, EPH.get_particle('earth', ti).y,
                      EPH.get_particle('earth', ti).z] for ti in tdb])


class Model:
    """params: x[0:6] state at t0; then nongrav comps (list of 'A1','A2','A3'); then dv (3) if tb set."""

    GMARSDEN = (0.1112620426, 4.6142, 2.15, 5.093, 2.808)   # alpha, nk, nm, nn, r0 (JPL comet law)
    GR2 = (1.0, 0.0, 2.0, 1.0, 1.0)                           # g = (1 au / r)^2

    def __init__(self, obs, t0, ng=(), tb=None, g=None):
        self.obs, self.t0, self.ng, self.tb = obs, t0, tuple(ng), tb
        self.g = g or Model.GMARSDEN
        self.E = earth_pos(obs['tdb'])
        self.obsbary = self.E + obs['geo']

    def npar(self):
        return 6 + len(self.ng) + (3 if self.tb is not None else 0)

    def _sim(self, x):
        sim = rebound.Simulation()
        sim.add(x=x[0], y=x[1], z=x[2], vx=x[3], vy=x[4], vz=x[5])
        sim.t = self.t0
        ex = assist.Extras(sim, EPH)
        A = [0.0, 0.0, 0.0]
        for j, k in enumerate(self.ng):
            A[int(k[1]) - 1] = x[6 + j]
        if any(A):
            ex.particle_params = np.array(A)
            ex.alpha, ex.nk, ex.nm, ex.nn, ex.r0 = self.g
        else:
            ex.forces = [f for f in ex.forces if f != 'NON_GRAVITATIONAL']
        sim.ri_ias15.min_dt = 1e-3
        return sim, ex

    def _run(self, x, t_start, times, idx, out):
        """integrate from state x (6 + ng) at t_start to times[idx], both directions."""
        for direction in (+1, -1):
            sel = [i for i in idx if (times[i] >= t_start) == (direction > 0)]
            if not sel:
                continue
            sel = sorted(sel, key=lambda i: direction * times[i])
            sim, ex = self._sim(x)
            sim.t = t_start
            for i in sel:
                ex.integrate_or_interpolate(times[i])
                p = sim.particles[0]
                out[i] = (p.x, p.y, p.z)

    def positions(self, x, times):
        """barycentric positions at arbitrary TDB times (any order)."""
        out = np.zeros((len(times), 3))
        nng = len(self.ng)
        if self.tb is None:
            self._run(x[:6 + nng], self.t0, times, range(len(times)), out)
            return out
        dv = np.asarray(x[6 + nng:6 + nng + 3])
        near = [i for i in range(len(times)) if (times[i] - self.tb) * (self.t0 - self.tb) > 0]
        far = [i for i in range(len(times)) if (times[i] - self.tb) * (self.t0 - self.tb) <= 0]
        self._run(x[:6 + nng], self.t0, times, near, out)
        # exact state at tb, then kick (forward in time adds dv; crossing backward removes it)
        sim, ex = self._sim(x[:6 + nng]); sim.t = self.t0
        sim.integrate(self.tb, exact_finish_time=1)
        p = sim.particles[0]
        s = 1.0 if self.tb >= self.t0 else -1.0
        xb = [p.x, p.y, p.z, p.vx + s * dv[0], p.vy + s * dv[1], p.vz + s * dv[2]] + list(x[6:6 + nng])
        self._run(xb, self.tb, times, far, out)
        return out

    def predict(self, x):
        t = self.obs['tdb']
        r = self.positions(x, t)
        for _ in range(2):
            rho = np.linalg.norm(r - self.obsbary, axis=1)
            r = self.positions(x, t - rho / C_AUD)
        v = r - self.obsbary
        ra = np.arctan2(v[:, 1], v[:, 0]) % (2 * np.pi)
        dec = np.arcsin(v[:, 2] / np.linalg.norm(v, axis=1))
        return ra, dec

    def resid(self, x):
        ra, dec = self.predict(x)
        o = self.obs
        dra = ((o['ra'] - ra + np.pi) % (2 * np.pi) - np.pi) * np.cos(o['dec']) / ARCS
        ddec = (o['dec'] - dec) / ARCS
        return dra, ddec


def fit(model, x0, use=None, iters=12, reject=True, verbose=False):
    o = model.obs; n = o['n']
    use = np.ones(n, bool) if use is None else use.copy()
    keep = use.copy()
    x = np.array(x0, float)
    steps = np.r_[[1e-7] * 3, [1e-9] * 3, [1e-14] * len(model.ng), [1e-9] * (3 if model.tb is not None else 0)]
    for it in range(iters):
        dra, ddec = model.resid(x)
        r = np.r_[dra, ddec] / np.r_[o['sig'], o['sig']]
        J = np.zeros((2 * n, model.npar()))
        for k in range(model.npar()):
            xp = x.copy(); xp[k] += steps[k]
            a, b = model.resid(xp)
            J[:, k] = -(np.r_[a, b] / np.r_[o['sig'], o['sig']] - r) / steps[k]
        w = np.r_[keep, keep]
        N = J[w].T @ J[w]
        dx = np.linalg.solve(N, J[w].T @ r[w])
        x = x + dx
        newkeep = keep
        if reject and it >= 2:
            dra, ddec = model.resid(x)
            z = np.maximum(abs(dra), abs(ddec)) / o['sig']
            newkeep = use & (z <= 3.5)
        conv = np.all(abs(dx) < 1e-3 * np.sqrt(np.diag(np.linalg.inv(N))))
        if verbose:
            print(it, int(keep.sum()), dx[:2])
        if conv and (newkeep == keep).all() and it >= 3:
            break
        keep = newkeep
    dra, ddec = model.resid(x)
    r = np.r_[dra, ddec] / np.r_[o['sig'], o['sig']]
    w = np.r_[keep, keep]
    chi2 = float((r[w] ** 2).sum())
    cov = np.linalg.inv(N)
    return dict(x=x, cov=cov, chi2=chi2, nobs=int(keep.sum()), nused=int(use.sum()), keep=keep,
                dra=dra, ddec=ddec, npar=model.npar(), J=J, r=r)


def bic(res):
    return res['chi2'] + res['npar'] * math.log(2 * res['nobs'])
