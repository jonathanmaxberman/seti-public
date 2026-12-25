"""C-00099 revision, step 3: statistics. Uses results_tierA.json (frozen tier-A output), vet/revision/meta.json,
spectra.json, reliability.csv. Writes vet/revision/stats.json."""
import os, json, csv, math, collections
from scipy.stats import binom, poisson
HERE = os.path.dirname(os.path.abspath(__file__)); G = os.path.dirname(os.path.dirname(HERE))
R = json.load(open(f'{G}/results_tierA.json')); M = json.load(open(f'{HERE}/meta.json')); SP = json.load(open(f'{HERE}/spectra.json'))
split = {r['source_id']: r['split'] for r in csv.DictReader(open(f'{G}/data/sampleA.csv'))}
rel = {r['source_id']: r for r in csv.DictReader(open(f'{HERE}/reliability.csv'))}
H = R['hits']; T = R['tallies']; ntr_tot = T['tuning']['transits'] + T['confirmatory']['transits']; nstar = len(split)
out = {}
# 1 independence: per-CCD spike probability from single-CCD spikes (3 CCDs per transit)
p1 = R['single62_rate_per_transit']; q = p1 / 3
k = collections.Counter(h['codes'].count(62) for h in H)
out['independence'] = dict(per_ccd_q=q, expected_doubles=3 * q * q * (1 - q) * ntr_tot, expected_triples=q ** 3 * ntr_tot,
                           observed_doubles=k[2], observed_triples=k[3])
# 2 tuning vs confirmatory
nt, nc = R['stars_with_data']['tuning'], R['stars_with_data']['confirmatory']; ht, hc = T['tuning']['multi62'], T['confirmatory']['multi62']
f = nt / (nt + nc); out['split_test'] = dict(tuning=[ht, nt, 1e4 * ht / nt], confirmatory=[hc, nc, 1e4 * hc / nc],
    p_one_sided=float(binom.sf(ht - 1, ht + hc, f)), p_two_sided=float(min(1, 2 * binom.sf(ht - 1, ht + hc, f))))
# 3 repeats: binomial per star at the sample per-transit rate, look-elsewhere over all stars
r = len(H) / ntr_tot; rep = []
for s, o in M.items():
    n, kk = o['n_transits'], len(o['hits'])
    if kk >= 2:
        p = float(binom.sf(kk - 1, n, r)); rep.append(dict(source_id=s, hits=kk, transits=n, p_single=p, p_lee=min(1, p * nstar)))
out['repeats'] = dict(rate_per_transit=r, stars=rep)
# 4 reliability cut
def ok(s): return rel.get(s, {}).get('unreliable_astrometry') == 'false'
cut = {sp: sum(1 for s in split if split[s] == sp and ok(s)) for sp in ('tuning', 'confirmatory')}
hcut = {sp: sum(1 for h in H if h['split'] == sp and ok(h['source_id'])) for sp in ('tuning', 'confirmatory')}
out['reliability_cut'] = dict(stars_fetched=len(rel), stars_pass=cut, hits_pass=hcut,
    rate_per_1e4=dict((sp, 1e4 * hcut[sp] / max(cut[sp], 1)) for sp in cut),
    hits_fail=len(H) - sum(hcut.values()), stars_fail=nstar - sum(cut.values()),
    rate_fail_per_1e4=1e4 * (len(H) - sum(hcut.values())) / max(nstar - sum(cut.values()), 1))
f2 = cut['tuning'] / sum(cut.values()); out['reliability_cut']['split_p_one_sided'] = float(binom.sf(hcut['tuning'] - 1, sum(hcut.values()), f2))
# 5 triple-CCD table
tri = []
for h in H:
    if h['codes'].count(62) == 3:
        s = h['source_id']; g = M[s]['gaia']; n = M[s]['neighbours_30as']
        tri.append(dict(source_id=s, transit_id=h['transit_id'], split=h['split'], ruwe=g['ruwe'], unreliable=g['unreliable_astrometry'],
                        bp_rp=g['bp_rp'], G=g['phot_g_mean_mag'], n_transits=M[s]['n_transits'], hits_on_star=len(M[s]['hits']),
                        nearest_neighbour=n[0] if n else None, n_within_5as=sum(1 for x in n if x[0] < 5),
                        brightest_dG=(min(x[1] for x in n if x[1]) - float(g['phot_g_mean_mag'])) if n else None,
                        epoch_spectrum=SP.get(s, {}).get('hits', {}).get(h['transit_id'], {}).get('epoch_spectrum', False)))
out['triples'] = tri
json.dump(out, open(f'{HERE}/stats.json', 'w'), indent=1, default=str)
print(json.dumps({k: v for k, v in out.items() if k != 'triples'}, indent=1, default=str)[:3000])
for t in tri: print(t)
