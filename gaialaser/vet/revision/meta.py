"""C-00099 revision, step 1: catalogue vetting of the 55 stars with multi-CCD code-62 transits (results_tierA.json).
Queries Gaia DR4 TAP (sync). Writes vet/revision/meta.json."""
import sys, os, json, math, collections
HERE = os.path.dirname(os.path.abspath(__file__)); G = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, G)
from taputil import tap
R = json.load(open(f'{G}/results_tierA.json')); H = R['hits']; S = sorted({h['source_id'] for h in H}); ids = ','.join(S)
gs = {r['source_id']: r for r in tap(f"SELECT source_id, ra, dec, parallax, parallax_over_error, ruwe, unreliable_astrometry, "
                                     f"phot_g_mean_mag, bp_rp, grvs_mag, phot_variable_flag FROM gaiadr4.gaia_source WHERE source_id IN ({ids})")}
rv = {r['source_id']: r for r in tap(f"SELECT source_id, nb_transits_total, fraction_emission_lines, rv_template_teff FROM gaiadr4.all_source_rvs WHERE source_id IN ({ids})")}
try:
    fl = {r['source_id'] for r in tap(f"SELECT source_id FROM gaiadr4.vari_flaring_star WHERE source_id IN ({ids})")}
except Exception as e:
    fl = None; print('vari_flaring_star query failed:', str(e)[:200])
tr = collections.defaultdict(list)
for r in tap(f"SELECT source_id, transit_id, ccd_invalid_reason FROM gaiadr4.rvs_transit_description WHERE source_id IN ({ids})"):
    tr[r['source_id']].append(r)
out = {}
for s in S:
    a = gs[s]; n = []
    for r in tap(f"SELECT source_id, phot_g_mean_mag, ra, dec FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({a['ra']},{a['dec']},{30/3600})) AND source_id<>{s}"):
        sep = 3600 * math.hypot((float(r['ra']) - float(a['ra'])) * math.cos(math.radians(float(a['dec']))), float(r['dec']) - float(a['dec']))
        n.append((round(sep, 2), float(r['phot_g_mean_mag']) if r['phot_g_mean_mag'] else None, r['source_id']))
    n.sort()
    codes = [r['ccd_invalid_reason'] for r in tr[s]]
    out[s] = dict(gaia=a, rvs=rv.get(s), flaring=(None if fl is None else s in fl), n_transits=len(codes),
                  neighbours_30as=n, hits=[h for h in H if h['source_id'] == s],
                  code58_transits=sum('58' in c for c in codes), code62_transits=sum('62' in c for c in codes))
json.dump(out, open(f'{HERE}/meta.json', 'w'), indent=1); print('stars', len(out), 'flaring table', 'ok' if fl is not None else 'failed')
