import sys, json, math, collections
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from taputil import tap
S = sys.argv[1]
a = tap(f"SELECT source_id, ra, dec, parallax, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, phot_variable_flag FROM gaiadr4.gaia_source WHERE source_id={S}")[0]; print(a)
n = tap(f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({a['ra']},{a['dec']},{60/3600}))")
for r in n:
    r['sep'] = round(3600 * math.hypot((float(r['ra']) - float(a['ra'])) * math.cos(math.radians(float(a['dec']))), float(r['dec']) - float(a['dec'])), 1)
print('neighbours within 60":')
for r in sorted(n, key=lambda r: r['sep']): print(' ', r['sep'], r['source_id'], r['phot_g_mean_mag'], r['bp_rp'], r['parallax'])
t = tap(f"SELECT transit_id, ccd_invalid_reason, ccd_status, ccd_used_in_combine FROM gaiadr4.rvs_transit_description WHERE source_id={S}")
print('transits', len(t), collections.Counter(x['ccd_invalid_reason'] for x in t).most_common())
v = tap(f"SELECT nb_transits_total, rv_nb_transits, grvs_mag, fraction_emission_lines, rv_amplitude_robust, rv_template_teff, rv_invalid_reason, grvs_mag_invalid_reason FROM gaiadr4.all_source_rvs WHERE source_id={S}"); print(v)
json.dump(dict(star=a, neigh=n, transits=t, rvs=v), open(f'vet/star_{S}.json', 'w'), indent=1)
