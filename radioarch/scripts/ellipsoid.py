"""SETI-ellipsoid crossing times (Seto 2021; Nilipour et al. 2023) for every Gaia-matched BL target.

For a star at position r_e (pc, Earth-centred, at the emission epoch) and a supernova at R (pc):
  a signal sent by the star when it saw the SN arrives at Earth at
      T_arr = T_SN(Earth) + (|R - r_e| + |r_e| - |R|) / c.
The crossing epoch T_cross solves T_cross = T_SN + dt(r_e(T_emit)), T_emit = T_cross - |r_e|/c, with the star
moved linearly from its Gaia DR3 (J2016.0) position by its proper motion and radial velocity.
Uncertainty: Monte Carlo over parallax (stat. error plus 0.02 mas systematic in quadrature), proper motions and
radial velocity (Gaia RV error, or 30 km/s if no RV), and the SN distance. sigma_T = half the 16-84% range.

Input : data/targets_gaia.csv   Output: data/ellipsoid_times.csv
"""
import numpy as np
import pandas as pd

PC_LY = 3.261563777  # light-years per parsec -> light-travel years per pc
KMS_PC_YR = 1.0227121650537077e-6  # 1 km/s in pc/yr
MAS = np.pi / 180 / 3600e3
NMC = 4000
rng = np.random.default_rng(19870223)

SNE = {
    # name: (ra deg, dec deg, distance pc, sigma distance pc, Earth arrival epoch MJD)
    "SN1987A": (83.86675, -69.26974, 51.4e3, 1.2e3, 46849.3160),  # neutrino burst 1987-02-23 07:35 UT
    "SN2023ixf": (210.91067, 54.31165, 6.85e6, 0.15e6, 60082.75),  # first light 2023-05-18.75 (Hiramatsu+ 2023)
}


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)


def star_state(ra, dec, plx, pmra, pmdec, rv):
    """Position (pc) and velocity (pc/yr) in ICRS cartesian at J2016.0. Arrays broadcast."""
    d = 1000.0 / plx
    ra_r, dec_r = np.radians(ra), np.radians(dec)
    u = unit(ra, dec)
    e_ra = np.stack([-np.sin(ra_r), np.cos(ra_r), np.zeros_like(ra_r)], axis=-1)
    e_dec = np.stack([-np.sin(dec_r) * np.cos(ra_r), -np.sin(dec_r) * np.sin(ra_r), np.cos(dec_r)], axis=-1)
    k = 4.740470446  # km/s per (mas/yr * kpc)
    vt_ra = k * pmra * d / 1000.0
    vt_dec = k * pmdec * d / 1000.0
    v = (u * rv[..., None] + e_ra * vt_ra[..., None] + e_dec * vt_dec[..., None]) * KMS_PC_YR
    return u * d[..., None], v


def crossing(pos, vel, Rvec, t_sn_yr):
    """Solve for T_cross (decimal year) by fixed-point iteration. pos, vel at J2016.0."""
    T = np.full(pos.shape[:-1], t_sn_yr + 30.0)
    D = np.linalg.norm(Rvec, axis=-1)
    for _ in range(6):
        r0 = np.linalg.norm(pos, axis=-1)
        t_emit = T - r0 * PC_LY
        re = pos + vel * (t_emit - 2016.0)[..., None]
        dt = (np.linalg.norm(Rvec - re, axis=-1) + np.linalg.norm(re, axis=-1) - D) * PC_LY
        T = t_sn_yr + dt
    return T


def mjd_to_year(m):
    return 2000.0 + (m - 51544.5) / 365.25


def main():
    t = pd.read_csv("data/targets_gaia.csv").drop_duplicates("source_id")
    ok = (t["parallax"] > 0).to_numpy()
    t = t[ok].reset_index(drop=True)
    n = len(t)
    ra, dec = t["ra"].to_numpy(), t["dec"].to_numpy()
    plx, eplx = t["parallax"].to_numpy(), np.hypot(t["parallax_error"].to_numpy(), 0.02)
    pmra, pmdec = t["pmra"].fillna(0).to_numpy(), t["pmdec"].fillna(0).to_numpy()
    epmra, epmdec = t["pmra_error"].fillna(1).to_numpy(), t["pmdec_error"].fillna(1).to_numpy()
    rv = t["radial_velocity"].to_numpy()
    erv = t["radial_velocity_error"].to_numpy()
    has_rv = np.isfinite(rv)
    rv0 = np.where(has_rv, rv, 0.0)
    erv = np.where(has_rv, erv, 30.0)
    out = {"source_id": t["source_id"].to_numpy(), "has_rv": has_rv,
           "dist_pc": 1000 / plx, "plx_over_err": plx / t["parallax_error"].to_numpy()}
    for name, (sra, sdec, D, eD, tmjd) in SNE.items():
        tsn = mjd_to_year(tmjd)
        u_sn = unit(np.array(sra), np.array(sdec))
        pos, vel = star_state(ra, dec, plx, pmra, pmdec, rv0)
        T0 = crossing(pos, vel, (u_sn * D)[None, :], tsn)
        # Monte Carlo
        # chunked MC to limit memory
        draws = []
        for _ in range(NMC // 400):
            p = plx[:, None] + eplx[:, None] * rng.standard_normal((n, 400))
            p = np.where(p > 1e-3, p, 1e-3)
            a = pmra[:, None] + epmra[:, None] * rng.standard_normal((n, 400))
            b = pmdec[:, None] + epmdec[:, None] * rng.standard_normal((n, 400))
            v = rv0[:, None] + erv[:, None] * rng.standard_normal((n, 400))
            Dd = D + eD * rng.standard_normal((1, 400))
            ps, vs = star_state(ra[:, None] + 0 * p, dec[:, None] + 0 * p, p, a, b, v)
            Rv = u_sn[None, None, :] * Dd[..., None]
            draws.append(crossing(ps, vs, Rv, tsn))
        Ts = np.concatenate(draws, axis=1)
        q16, q50, q84 = np.percentile(Ts, [16, 50, 84], axis=1)
        cos_th = pos @ u_sn / np.linalg.norm(pos, axis=-1)
        out[f"{name}_theta_deg"] = np.degrees(np.arccos(np.clip(cos_th, -1, 1)))
        out[f"{name}_Tcross_yr"] = T0
        out[f"{name}_Tcross_med_yr"] = q50
        out[f"{name}_sigT_yr"] = 0.5 * (q84 - q16)
        out[f"{name}_Tcross_mjd"] = 51544.5 + (T0 - 2000.0) * 365.25
    pd.DataFrame(out).to_csv("data/ellipsoid_times.csv", index=False)
    print("wrote", n, "stars")


if __name__ == "__main__":
    main()
