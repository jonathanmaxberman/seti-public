"""Tier A analysis as pre-registered (PREREG.md, frozen 2026-12-17).
Input: data/flagsA.csv (per-transit CCD flags), data/sampleA.csv (split), data/stars50pc.csv (star info).
Output: results_tierA.json and a printed summary. Written before the harvest finished."""
import csv, json, collections
from scipy.stats import poisson

split = {r['source_id']: r['split'] for r in csv.DictReader(open('data/sampleA.csv'))}
info = {r['source_id']: r for r in csv.DictReader(open('data/stars50pc.csv'))}

def codes(s):
    return [int(x) for x in s.strip('()').split(',') if x.strip()]

tally = {sp: collections.Counter() for sp in ('tuning', 'confirmatory')}
single62 = collections.Counter()           # per star
ntr = collections.Counter()                # transits per star
hits, em58 = [], []
seen = set()
for r in csv.DictReader(open('data/flagsA.csv')):
    sid = r['source_id']
    if sid not in split or (sid, r['transit_id']) in seen:
        continue
    seen.add((sid, r['transit_id']))
    sp = split[sid]; c = codes(r['ccd_invalid_reason'])
    ntr[sid] += 1; tally[sp]['transits'] += 1
    n62 = c.count(62)
    if n62 == 1:
        single62[sid] += 1; tally[sp]['single62'] += 1
    if n62 >= 2:
        tally[sp]['multi62'] += 1
        hits.append(dict(source_id=sid, transit_id=r['transit_id'], split=sp, codes=c,
                         used=r['ccd_used_in_combine'], parallax=info[sid]['parallax'],
                         grvs=info[sid]['grvs_mag'], bp_rp=info[sid]['bp_rp']))
    if 58 in c:
        fe = info[sid]['fraction_emission_lines']
        if fe in ('', '0.0', '0'):
            em58.append(dict(source_id=sid, transit_id=r['transit_id'], split=sp, codes=c))

stars = {sp: sum(1 for s in split if split[s] == sp and ntr[s] > 0) for sp in ('tuning', 'confirmatory')}
missing = sum(1 for s in split if ntr[s] == 0)
tun_rate = 1e4 * tally['tuning']['multi62'] / max(stars['tuning'], 1)
background_limited = tun_rate > 5

# stars with unusually many single-CCD spikes: Poisson in the star's transit count at the sample mean rate
tot_tr = sum(ntr.values()); rate = sum(single62.values()) / max(tot_tr, 1)
excess = []
for s, n in single62.items():
    thr = poisson.ppf(0.999, rate * ntr[s])
    if n > thr:
        excess.append(dict(source_id=s, single62=n, transits=ntr[s], expected=round(rate * ntr[s], 2)))
excess.sort(key=lambda d: -d['single62'] / max(d['expected'], 1e-9))

out = dict(stars_with_data=stars, stars_without_flag_rows=missing, tallies={k: dict(v) for k, v in tally.items()},
           multi62_per_1e4_stars_tuning=round(tun_rate, 2), background_limited=background_limited,
           single62_rate_per_transit=rate, hits=hits, excess_single62_stars=excess, code58_in_non_emission_stars=em58)
json.dump(out, open('results_tierA.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k not in ('hits', 'excess_single62_stars', 'code58_in_non_emission_stars')}, indent=1))
print('hits (>=2 CCDs with code 62):', len(hits))
for h in hits[:30]:
    print(' ', h)
print('stars with excess single-CCD spikes:', len(excess), excess[:10])
print('code 58 in non-emission stars:', len(em58), em58[:10])
