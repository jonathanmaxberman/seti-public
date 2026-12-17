"""Automatic vetting of flagged IR brighteners (PREREG.md 'Vetting'). Usage: vet.py
Steps in order; the first that applies is the verdict. Writes results/vetting.csv and results/vetting.json.

Operational details not spelled out in PREREG.md (fixed here before looking at any flagged star):
- Blend: Gaia DR3 cone of 8" around the 2016.0 position, any other source with G < G_star + 4.
- SIMBAD (CDS, or SIMBAD_TAP mirror) matched by Gaia DR3 identifier. Variable/young otypes:
  see VAR_OTYPES. VarWISE: Extended Catalog, 3" around the 2019.0 position; vartype != 'unclear'.
- Optical: Gaia DR3 phot_variable_flag == 'VARIABLE', or ZTF (catflags == 0, 1.5" around the 2020.0
  position) nightly medians showing (a) noise-corrected amplitude 2*sqrt(SD^2 - err^2) >= 0.5 * |IR step|
  in either band, or (b) a step at the IR step time with |step| >= 0.5 * |IR step| and S/N >= 3.
- Band/season: W1-only and W2-only best brightening splits differ by more than one visit, or the star's
  systematics cell (either band) at the half-year of the step has |offset| > 3 robust SD of all cell offsets
  in its magnitude bin.
"""
import os, json, io, time
import numpy as np
import pandas as pd
import requests
import pyvo
from astropy.table import Table
from astropy_healpix import HEALPix
import astropy.units as u

HERE = os.path.dirname(os.path.abspath(__file__))
VAR_OTYPES = {'V*', 'V*?', 'Ir*', 'Er*', 'Ro*', 'Ro?', 'BY*', 'BY?', 'RS*', 'RS?', 'El*', 'El?', 'EB*', 'EB?',
              'Pu*', 'Pu?', 'RR*', 'RR?', 'Ce*', 'Ce?', 'dS*', 'LP*', 'LP?', 'Mi*', 'Mi?', 'sr*', 'SX*', 'gD*',
              'bC*', 'WV*', 'Fl*', 'Fl?', 'Or*', 'TT*', 'TT?', 'Ae*', 'Ae?', 'Y*O', 'Y*?', 'pr*', 'pr?', 'out',
              'HH', 'CV*', 'CV?', 'No*', 'No?', 'XB*', 'XB?', 'WR*'}

# ---------- reproduce search.py's sample, split and systematics correction exactly
rng = np.random.default_rng(2028)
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
cells = {}
for b in ('w1', 'w2'):
    v[f'{b}_rel'] = v[b] - v.groupby('gidx')[b].transform('median')
    for pix in ('pix8', 'pix4'):
        grp = v.groupby([pix, 'halfyear', 'magbin'])[f'{b}_rel']
        v[f'{b}_off_{pix}'] = grp.transform('median'); v[f'{b}_cnt_{pix}'] = grp.transform('count')
    use8 = v[f'{b}_cnt_pix8'] >= 10
    v[f'{b}_off'] = np.where(use8, v[f'{b}_off_pix8'], v[f'{b}_off_pix4'])
    v[f'{b}c'] = v[b] - v[f'{b}_off']
    # robust z of each visit's cell offset within its magbin (over unique cells)
    cl = v[[f'{b}_off', 'magbin']].dropna().drop_duplicates()
    st = cl.groupby('magbin')[f'{b}_off'].agg(lambda x: 1.4826 * np.median(np.abs(x - np.median(x))))
    md = cl.groupby('magbin')[f'{b}_off'].median()
    v[f'{b}_offz'] = (v[f'{b}_off'] - v['magbin'].map(md)) / v['magbin'].map(st)

S = pd.read_parquet(f'{HERE}/results/stats.parquet')
summ = json.load(open(f'{HERE}/results/summary.json'))
scale = {tuple([k.split('_')[0], int(k.split('_')[1])]): x for k, x in summ['scale'].items()}
for b in ('w1', 'w2'):
    v[f'{b}_errc'] = v[f'{b}_err'] * v['magbin'].map(lambda m: scale.get((b, int(m)), np.nan))

F = pd.read_csv(f'{HERE}/results/flags.csv', index_col=0)
F = F.join(t.set_index('gidx')[['phot_g_mean_mag', 'pmra', 'pmdec', 'parallax', 'ruwe']], rsuffix='_t')
print(len(F), 'flags', flush=True)


def prop(row, year):
    dt = year - 2016.0
    dec = row['dec'] + np.nan_to_num(row['pmdec']) / 3.6e6 * dt
    ra = row['ra'] + np.nan_to_num(row['pmra']) / 3.6e6 * dt / np.cos(np.radians(row['dec']))
    return ra, dec


def retry(f, *a, n=4):
    for i in range(n):
        try:
            return f(*a)
        except Exception as e:
            err = e; time.sleep(10 * (i + 1))
    raise err


# ---------- step 1: blends (Gaia DR3)
gaia = pyvo.dal.TAPService('https://gea.esac.esa.int/tap-server/tap')
def gaia_cone(row):
    q = (f"SELECT source_id, phot_g_mean_mag, phot_variable_flag, phot_g_n_obs, phot_g_mean_flux_over_error, "
         f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {row['ra']}, {row['dec']}))*3600 AS d "
         f"FROM gaiadr3.gaia_source WHERE CONTAINS(POINT('ICRS', ra, dec), "
         f"CIRCLE('ICRS', {row['ra']}, {row['dec']}, {8 / 3600})) = 1")
    return gaia.search(q).to_table().to_pandas()

# ---------- step 2: SIMBAD + VarWISE
simbad = pyvo.dal.TAPService(os.environ.get('SIMBAD_TAP', 'https://simbad.cds.unistra.fr/simbad/sim-tap'))
ids = ",".join(f"'Gaia DR3 {int(s)}'" for s in F['source_id'])
SIMBAD_OK = True
try:
    sb = retry(lambda: simbad.search(
        "SELECT i.id, b.main_id, o.otype FROM ident AS i JOIN basic AS b ON i.oidref = b.oid "
        f"JOIN otypes AS o ON o.oidref = b.oid WHERE i.id IN ({ids})").to_table().to_pandas())
    sb['source_id'] = sb['id'].str.replace('Gaia DR3 ', '').astype(np.int64)
    sb_types = sb.groupby('source_id')['otype'].apply(lambda x: sorted(set(x)))
    sb_name = sb.groupby('source_id')['main_id'].first()
except Exception as e:
    print('SIMBAD unavailable:', repr(e)[:120], flush=True)
    SIMBAD_OK = False; sb_types = pd.Series(dtype=object); sb_name = pd.Series(dtype=object)

irsa = pyvo.dal.TAPService('https://irsa.ipac.caltech.edu/TAP')
ra19, de19 = zip(*[prop(r, 2019.0) for _, r in F.iterrows()])
up = Table(dict(gidx=np.array(F.index, dtype=np.int64), ra=np.array(ra19), dec=np.array(de19)))
vw = retry(lambda: irsa.run_sync(
    "SELECT u.gidx, p.vartype, p.confidence, p.w1_amp, p.period1 FROM TAP_UPLOAD.up AS u, varwiseext AS p "
    f"WHERE CONTAINS(POINT('ICRS', p.ra, p.dec), CIRCLE('ICRS', u.ra, u.dec, {3 / 3600})) = 1",
    uploads={'up': up}).to_table().to_pandas())
vw = vw.drop_duplicates('gidx').set_index('gidx')


# ---------- step 3: ZTF
def ztf(row):
    ra, dec = prop(row, 2020.0)
    url = (f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE%20{ra}%20{dec}%20{1.5 / 3600}"
           "&BANDNAME=g,r&FORMAT=csv")
    r = requests.get(url, timeout=300); r.raise_for_status()
    d = pd.read_csv(io.StringIO(r.text))
    if len(d) == 0:
        return d
    d = d[d['catflags'] == 0]
    # one ZTF object per band per field can appear; keep all, nightly medians per band
    d['night'] = np.floor(d['mjd'] - 0.3)
    return d.groupby(['filtercode', 'night']).agg(mag=('mag', 'median'), err=('magerr', 'median'),
                                                   n=('mag', 'size')).reset_index()


def optical_test(n, ir_step, tstep):
    res = {}
    for f, g in n.groupby('filtercode'):
        if len(g) < 10:
            continue
        m, e = g['mag'].values, g['err'].values / np.sqrt(g['n'].values)
        sd = 1.4826 * np.median(np.abs(m - np.median(m)))
        amp = 2 * np.sqrt(max(sd ** 2 - np.median(e) ** 2, 0))
        rec = dict(nights=len(g), amp=float(amp), med_err=float(np.median(e)))
        bef, aft = g['night'] < tstep, g['night'] >= tstep
        if bef.sum() >= 5 and aft.sum() >= 5:
            st = np.median(m[bef]) - np.median(m[aft])          # > 0 = brightening
            se = 1.2533 * np.sqrt(np.std(m[bef]) ** 2 / bef.sum() + np.std(m[aft]) ** 2 / aft.sum())
            rec.update(step=float(st), step_snr=float(st / se) if se > 0 else 0.0)
        rec['explains'] = bool(amp >= 0.5 * abs(ir_step) or
                               (abs(rec.get('step', 0)) >= 0.5 * abs(ir_step) and abs(rec.get('step_snr', 0)) >= 3))
        res[f] = rec
    return res


# ---------- step 4: per-band split and season outliers
def band_split(x, e):
    n = len(x); best = (0.0, None)
    for k in range(3, n - 2):
        a, b = slice(0, k), slice(k, n)
        oa, ob = np.isfinite(x[a]) & (e[a] > 0), np.isfinite(x[b]) & (e[b] > 0)
        if oa.sum() < 3 or ob.sum() < 3:
            continue
        wa, wb = 1 / e[a][oa] ** 2, 1 / e[b][ob] ** 2
        z = (np.sum(wa * x[a][oa]) / wa.sum() - np.sum(wb * x[b][ob]) / wb.sum()) / np.sqrt(1 / wa.sum() + 1 / wb.sum())
        if z > best[0]:
            best = (z, k)
    return best


out = []
for gi, row in F.iterrows():
    g = v[v['gidx'] == gi].sort_values('mjd')
    k = int(row['k'])
    x1, e1, x2, e2 = (g[c].values.astype(float) for c in ('w1c', 'w1_errc', 'w2c', 'w2_errc'))
    ir1 = np.nanmedian(x1[:k]) - np.nanmedian(x1[k:]); ir2 = np.nanmedian(x2[:k]) - np.nanmedian(x2[k:])
    rec = dict(gidx=int(gi), source_id=int(row['source_id']), B=float(row['B']), tstep=float(row['tstep']),
               step_w1=float(ir1), step_w2=float(ir2), G=float(row['phot_g_mean_mag']), W1=float(row['w1mpro_pm_wise']),
               bprp=float(row['bprp']), ruwe=float(row['ruwe']), nvis=len(g))
    verdict = None
    # 1 blend
    try:
        gc = retry(gaia_cone, row)
        me = gc[gc['source_id'] == row['source_id']]
        oth = gc[(gc['source_id'] != row['source_id']) & (gc['phot_g_mean_mag'] < row['phot_g_mean_mag'] + 4)]
        rec['blend_n'] = len(oth); rec['blend_min_sep'] = float(oth['d'].min()) if len(oth) else None
        rec['gaia_var'] = str(me['phot_variable_flag'].iloc[0]) if len(me) else None
        if len(me):  # Gaia G relative scatter proxy, recorded only (not a verdict rule)
            rec['gaia_amp_proxy'] = float(np.sqrt(me['phot_g_n_obs'].iloc[0]) / me['phot_g_mean_flux_over_error'].iloc[0])
        if len(oth):
            verdict = f'1 blend ({len(oth)} Gaia source(s) within 8", nearest {oth["d"].min():.1f}")'
    except Exception as e:
        rec['blend_err'] = repr(e)[:100]
    # 2 known variable / young
    sid = int(row['source_id'])
    rec['simbad_ok'] = SIMBAD_OK
    rec['simbad'] = sb_name.get(sid); rec['simbad_otypes'] = ','.join(sb_types.get(sid, []))
    rec['varwise'] = vw['vartype'].get(gi) if gi in vw.index else None
    if verdict is None:
        hit = [o for o in sb_types.get(sid, []) if o in VAR_OTYPES]
        if hit:
            verdict = f'2 known variable/young (SIMBAD {",".join(hit)})'
        elif rec['varwise'] not in (None, 'unclear'):
            verdict = f"2 known variable (VarWISE {rec['varwise']})"
    # 3 optical
    try:
        n = retry(ztf, row)
        zt = optical_test(n, max(abs(ir1), abs(ir2)), row['tstep']) if len(n) else {}
    except Exception as e:
        zt = {}; rec['ztf_err'] = repr(e)[:100]
    rec['ztf'] = json.dumps(zt)
    if verdict is None:
        if rec.get('gaia_var') == 'VARIABLE':
            verdict = '3 optical variable (Gaia DR3 flag)'
        elif any(z['explains'] for z in zt.values()):
            verdict = '3 optical tracks IR (ZTF ' + ','.join(f for f, z in zt.items() if z['explains']) + ')'
    # 4 band / season
    z1, k1 = band_split(x1, e1); z2, k2 = band_split(x2, e2)
    rec['k'] = k; rec['k_w1'] = k1; rec['k_w2'] = k2
    hy = int(g['halfyear'].values[k])
    oz = float(np.nanmax(np.abs([g['w1_offz'].values[k], g['w2_offz'].values[k]])))
    rec['cell_offz'] = float(oz)
    if verdict is None:
        if k1 is None or k2 is None or abs(k1 - k2) > 1:
            verdict = f'4 band artifact (W1 split {k1}, W2 split {k2})'
        elif oz > 3:
            verdict = f'4 season artifact (cell offset {oz:.1f} robust SD at half-year {hy})'
    rec['verdict'] = verdict or 'SURVIVOR: IR-only brightener'
    out.append(rec)
    print(gi, rec['verdict'], flush=True)

R = pd.DataFrame(out)
R.to_csv(f'{HERE}/results/vetting.csv', index=False)
json.dump(dict(n=len(R), by_step=R['verdict'].str[:1].value_counts().to_dict(),
               survivors=R[R['verdict'].str.startswith('SURV')]['gidx'].tolist()),
          open(f'{HERE}/results/vetting.json', 'w'), indent=1)
print(R['verdict'].str[:1].value_counts())
