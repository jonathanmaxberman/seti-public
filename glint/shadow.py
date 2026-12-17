"""Earth's-shadow geometry for a line of sight from a ground observer.

For a direction u (ICRS unit vector) seen from site at time t, find the point P on the
line of sight at geocentric distance R (default GEO, 42164 km) and classify it as
umbra / penumbra / sunlit using a conical solid-Earth shadow (no atmospheric
enlargement; that is a pre-registered sensitivity variant, scale factor 1.02)."""
import numpy as np
import astropy.units as u
from astropy.coordinates import EarthLocation, get_body, GCRS, CartesianRepresentation
from astropy.time import Time

R_EARTH = 6378.137        # km
R_SUN = 695700.0          # km
R_GEO = 42164.0           # km


def _unit(ra_deg, dec_deg):
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)


def site_and_sun(lon_deg, lat_deg, elev_m, t):
    """Observer and Sun geocentric positions (km, GCRS) at Time t."""
    loc = EarthLocation.from_geodetic(lon_deg * u.deg, lat_deg * u.deg, (elev_m or 0) * u.m)
    pos, _ = loc.get_gcrs_posvel(t)
    o = pos.xyz.to_value(u.km)
    s = get_body('sun', t).cartesian.xyz.to_value(u.km)   # geocentric GCRS
    return o, s


def classify(ra_deg, dec_deg, o, s, R=R_GEO, enlarge=1.0):
    """Return (state, rho_over_Ru) arrays. state: 2 umbra, 1 penumbra, 0 sunlit, -1 no intersection."""
    uvec = _unit(np.asarray(ra_deg, float), np.asarray(dec_deg, float))
    ob = o @ o
    b = uvec @ o
    disc = b * b - (ob - R * R)
    state = np.full(uvec.shape[:-1], -1, int)
    ratio = np.full(uvec.shape[:-1], np.nan)
    ok = disc >= 0
    sl = -b[ok] + np.sqrt(disc[ok])            # forward intersection (observer inside sphere)
    P = o + sl[:, None] * uvec[ok]
    dsun = np.linalg.norm(s)
    a = -s / dsun                              # anti-solar axis
    x = P @ a
    rho = np.linalg.norm(P - x[:, None] * a, axis=1)
    Ru = (R_EARTH * enlarge) - x * (R_SUN - R_EARTH * enlarge) / dsun
    Rp = (R_EARTH * enlarge) + x * (R_SUN + R_EARTH * enlarge) / dsun
    st = np.zeros(len(x), int)
    st[(x > 0) & (rho < Rp)] = 1
    st[(x > 0) & (rho < Ru)] = 2
    state[ok] = st
    ratio[ok] = np.where(x > 0, rho / Ru, np.inf)
    return state, ratio


if __name__ == '__main__':
    # Validation: total lunar eclipse 1953-01-29, greatest eclipse ~23:47 UT; the Moon must be in umbra
    # at its own distance, and sunlit a day earlier.
    for ts in ['1953-01-29 23:47', '1953-01-28 23:47', '2000-01-21 04:43', '2019-01-21 05:12']:  # last two: gamma -0.295, +0.368
        t = Time(ts, scale='utc')
        o, s = site_and_sun(9.98, 53.48, 40, t)     # Hamburg-Bergedorf
        mg = get_body('moon', t).cartesian.xyz.to_value(u.km)   # geocentric (no location!)
        # topocentric direction of the Moon
        d = mg - o
        d /= np.linalg.norm(d)
        ra, dec = np.degrees(np.arctan2(d[1], d[0])) % 360, np.degrees(np.arcsin(d[2]))
        st, r = classify([ra], [dec], o, s, R=np.linalg.norm(mg))
        print(ts, 'moon state', st[0], 'rho/Ru %.2f' % r[0])
    # GEO umbra angular size from geocentre-ish check
    t = Time('1955-06-21 00:00')
    o, s = site_and_sun(0, 0, 0, t)
    a = -s / np.linalg.norm(s)
    ra0, dec0 = np.degrees(np.arctan2(a[1], a[0])) % 360, np.degrees(np.arcsin(a[2]))
    g = np.linspace(-15, 15, 301)
    st, _ = classify(ra0 + g / np.cos(np.radians(dec0)), np.full_like(g, dec0), np.zeros(3) + 1e-6, s)
    print('GEO umbra full width from geocentre (deg): %.2f' % (np.ptp(g[st == 2])))
