"""Injection-recovery on the control stars (PREREG_ETZ.md, Sensitivity).
For each injection: pick a control star and one of its good visits, add an unresolved Gaussian emission line
(FWHM 3 px) of equivalent width W (nm) at a random unmasked wavelength, redo that visit's velocity shift and
residual against the star's template (built without the injection, as the median over all visits barely moves),
and record the matched-filter z, the fitted FWHM and nccd at the nearest peak within 2 px.
Recovered = peak found with FWHM 2-5 px and nccd == 3 and z > T (T applied later, from the frozen rule).
Usage: inject.py specdir controls.csv out.csv"""
import sys, os, glob, csv
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tierB import WL, PX, MASK, shifted, fit_shift, zstat, width_px

indir, ctl, out = sys.argv[1:4]
grvs = {r['source_id']: r.get('grvs_mag') or r.get('grvs') or '' for r in csv.DictReader(open(ctl))}
rng = np.random.default_rng(20261218)
EWS = [0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0]
NPER = 200
SIG_PX = 3 / 2.355; SIG_NM = SIG_PX * 0.025
ok_px = np.where(~MASK)[0]

stars = []
for p in sorted(glob.glob(f'{indir}/*.npz')):
    d = np.load(p); F = d['flux'].astype(float); E = d['flux_error'].astype(float)
    good = np.where(np.isfinite(F).sum(1) > 800)[0]
    if len(good) < 5:
        continue
    S = np.zeros(len(F)); T = np.nanmedian(F[good], 0)
    for _ in range(2):
        for i in good:
            S[i] = fit_shift(F[i], E[i], T)
        with np.errstate(all='ignore'):
            T = np.nanmedian([shifted(F[i], -S[i]) for i in good], 0)
    rsd = {}
    for i in good:
        z = zstat(F[i] - shifted(T, S[i]), E[i]); rsd[i] = 1.4826 * np.nanmedian(np.abs(z - np.nanmedian(z)))
    stars.append(dict(sid=os.path.basename(p)[:-4], F=F, E=E, N=d['nccd'], T=T, good=good, rsd=rsd))
print('stars', len(stars), flush=True)

with open(out, 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['ew_nm', 'source_id', 'grvs', 'visit', 'px', 'wl', 'z', 'fwhm', 'nccd', 'rsd'])
    for ew in EWS:
        amp = ew / (SIG_NM * np.sqrt(2 * np.pi))
        for k in range(NPER):
            s = stars[rng.integers(len(stars))]; i = int(rng.choice(s['good'])); c = float(rng.choice(ok_px))
            f = s['F'][i] + amp * np.exp(-(PX - c) ** 2 / (2 * SIG_PX ** 2))
            sh = fit_shift(f, s['E'][i], s['T'])
            r = f - shifted(s['T'], sh); z = zstat(r, s['E'][i]) / s['rsd'][i]
            lo, hi = int(max(c - 2, 0)), int(min(c + 3, 961))
            seg = z[lo:hi]
            if np.all(~np.isfinite(seg)):
                w.writerow([ew, s['sid'], grvs.get(s['sid'], ''), i, c, round(WL[int(c)], 3), '', '', '', '']); continue
            j = lo + int(np.nanargmax(seg))
            w.writerow([ew, s['sid'], grvs.get(s['sid'], ''), i, c, round(WL[j], 3), round(float(z[j]), 2),
                        round(float(width_px(r, j)), 2), int(s['N'][i][j]), round(float(s['rsd'][i]), 3)])
        fh.flush(); print('ew', ew, 'done', flush=True)
