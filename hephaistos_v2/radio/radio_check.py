"""Radio position check for Hephaistos candidate A (Gaia DR3 3496509309189181184).
Fits each VLASS quick-look cutout (3 GHz, ~2.5" beam) with a beam-shaped Gaussian near the star and
compares the radio position with the star's position propagated to that epoch. RACS catalogue
positions (CASDA TAP) are compared the same way. Writes radio/radio_check.csv."""
import glob

import numpy as np
import pandas as pd
import pyvo
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.optimize import least_squares

RA0, DE0, PMRA, PMDE = 191.30392370869112, -26.86757675063225, -5.717259990094477, -88.75991300342503


def star_at(year):
    dt = year - 2016.0
    de = DE0 + PMDE * dt / 3.6e6
    ra = RA0 + PMRA * dt / 3.6e6 / np.cos(np.radians(DE0))
    return SkyCoord(ra, de, unit='deg')


def offset(c_radio, c_star):
    dra, dde = c_star.spherical_offsets_to(c_radio)
    return dra.to('arcsec').value, dde.to('arcsec').value


rows = []
for f in sorted(glob.glob('vlass*.fits')):
    h = fits.open(f)[0]
    hd = h.header
    img = np.squeeze(h.data).astype(float)
    w = WCS(hd).celestial
    t = Time(hd.get('DATE-OBS'))
    st = star_at(t.decimalyear)
    x0, y0 = (float(v) for v in w.world_to_pixel(st))
    pix = abs(hd['CDELT2']) * 3600
    bmaj, bmin, bpa = hd['BMAJ'] * 3600, hd['BMIN'] * 3600, hd['BPA']
    yy, xx = np.indices(img.shape)
    r = np.hypot(xx - x0, yy - y0) * pix
    ann = img[(r > 20) & (r < 55) & np.isfinite(img)]
    rms = 1.4826 * np.median(np.abs(ann - np.median(ann)))
    box = (r < 8) & np.isfinite(img)
    peak_near = np.nanmax(img[box])
    rec = dict(survey=f[:-5], date=t.iso[:10], freq_GHz=3.0, beam=f'{bmaj:.1f}x{bmin:.1f}', rms_uJy=rms * 1e6,
               peak_within_8as_uJy=peak_near * 1e6, snr=peak_near / rms, value_at_star_uJy=float(img[int(round(y0)), int(round(x0))]) * 1e6)
    if peak_near / rms > 4:
        sx, sy = bmaj / 2.3548 / pix, bmin / 2.3548 / pix
        th = np.radians(bpa + 90)

        def model(p):
            a, xc, yc = p
            dx, dy = xx[box] - xc, yy[box] - yc
            u = dx * np.cos(th) + dy * np.sin(th)
            v = -dx * np.sin(th) + dy * np.cos(th)
            return a * np.exp(-0.5 * (u ** 2 / sx ** 2 + v ** 2 / sy ** 2))
        iy, ix = np.unravel_index(np.nanargmax(np.where(box, img, -np.inf)), img.shape)
        fit = least_squares(lambda p: (model(p) - img[box]) / rms, [peak_near, ix, iy])
        J = fit.jac
        cov = np.linalg.inv(J.T @ J)
        c = w.pixel_to_world(fit.x[1], fit.x[2])
        dra, dde = offset(c, st)
        rec.update(fit_peak_uJy=fit.x[0] * 1e6, dra_as=dra, ddec_as=dde, sep_as=float(np.hypot(dra, dde)),
                   pos_err_as=float(np.sqrt(cov[1, 1] + cov[2, 2]) / np.sqrt(2) * pix))
    rows.append(rec)

# RACS catalogue components (CASDA)
svc = pyvo.dal.TAPService('https://casda.csiro.au/casda_vo_tools/tap')
for tab, freq in [('AS110.racs_low2_v02', 0.888), ('AS110.racs_mid_components_v01', 1.3675),
                  ('AS110.racs_high_components_v01', 1.655), ('AS110.racs_dr1_gaussians_galacticcut_v2021_08_v02', 0.888)]:
    r = svc.run_sync(f"SELECT * FROM {tab} WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA0},{DE0},0.0083))").to_table()
    for x in r:
        dec = x['dec_corr'] if 'dec_corr' in r.colnames else x['dec']
        yr = Time(float(x['obs_start_time']), format='mjd').decimalyear if 'obs_start_time' in r.colnames else 2021.5
        st = star_at(yr)
        dra, dde = offset(SkyCoord(x['ra'], dec, unit='deg'), st)
        era = x['e_ra'] if x['e_ra'] > 0.01 else x['e_ra'] * 3600
        ede = x['e_dec'] if x['e_dec'] > 0.01 else x['e_dec'] * 3600
        rows.append(dict(survey=tab.split('.')[1], date=f'{yr:.1f}', freq_GHz=freq, total_flux_mJy=float(x['total_flux'] if 'total_flux' in r.colnames else x['total_flux_gaussian']),
                         dra_as=dra, ddec_as=dde, sep_as=float(np.hypot(dra, dde)), pos_err_as=float(np.hypot(era, ede) / np.sqrt(2))))

df = pd.DataFrame(rows)
df.to_csv('radio_check.csv', index=False)
pd.set_option('display.width', 250)
print(df.round(2).to_string())
