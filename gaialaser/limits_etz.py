"""Per-star laser power limits for the ETZ targets from the control injection-recovery (inject.py output).
EW50(G_RVS): equivalent width at which 50% of injected lines pass criteria 1-3 at the run's threshold T,
interpolated in log EW within G_RVS bins. Converted to power with:
  F_line = EW50 * f_lambda(860 nm),  f_lambda = 9.5e-12 W m^-2 nm^-1 * 10^(-0.4 G_RVS)  (Vega at 860 nm; RVS is Vega-based,
           about +-20%)
  EIRP   = 4 pi d^2 F_line                        (isotropic-equivalent power, averaged over the ~13 s visit)
  P_10m  = EIRP / G,  G = (pi D / lambda)^2 = 1.33e15 for an ideal 10 m transmitter at 860 nm
Usage: limits_etz.py data/inject_controls.csv etz/etz_targets.csv etz/raw/Table1-MRT.txt data/etz_tierB.jsonl T out.csv"""
import sys, csv, json, math
import numpy as np

inj, tg, mrt, tb, T, out = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5]), sys.argv[6]
BINS = [(0, 9), (9, 11), (11, 12.5), (12.5, 30)]
R = list(csv.DictReader(open(inj)))


def rec(r):
    try:
        return float(r['z']) > T and 2 <= float(r['fwhm']) <= 5 and int(r['nccd']) == 3
    except ValueError:
        return False


ew50 = {}
for lo, hi in BINS:
    ews = sorted({float(r['ew_nm']) for r in R}); frac = []
    for ew in ews:
        s = [rec(r) for r in R if float(r['ew_nm']) == ew and r['grvs'] and lo <= float(r['grvs']) < hi]
        frac.append(np.mean(s) if s else np.nan)
    frac = np.array(frac); x = np.log10(ews); k = np.where(frac >= 0.5)[0]
    if len(k) == 0:
        ew50[(lo, hi)] = math.inf
    elif k[0] == 0:
        ew50[(lo, hi)] = ews[0]
    else:
        j = k[0]; f0, f1 = frac[j - 1], frac[j]
        ew50[(lo, hi)] = 10 ** (x[j - 1] + (0.5 - f0) / (f1 - f0) * (x[j] - x[j - 1]))
print('EW50 by G_RVS bin (nm):', {f'{a}-{b}': round(v, 4) for (a, b), v in ew50.items()})

dist = {}
for line in open(mrt):
    try:
        dist[line[24:43].strip()] = float(line[104:109])
    except ValueError:
        pass
nvis = {}
for l in open(tb):
    s = json.loads(l)['summary']; nvis[s['source_id']] = 0 if s.get('skipped') else s['n_good']

GAIN = (math.pi * 10 / 860e-9) ** 2; PC = 3.0857e16
rows = []
for r in csv.DictReader(open(tg)):
    g = float(r['grvs_mag']) if r['grvs_mag'] else math.nan
    d = dist.get(r['dr3_source_id'], math.nan)
    e = next((v for (lo, hi), v in ew50.items() if lo <= g < hi), math.inf) if g == g else math.inf
    fl = 9.5e-12 * 10 ** (-0.4 * g) if g == g else math.nan
    eirp = 4 * math.pi * (d * PC) ** 2 * e * fl if (d == d and fl == fl and e < math.inf) else math.nan
    rows.append(dict(source_id=r['source_id'], grvs=r['grvs_mag'], dist_pc=d, n_visits_searched=nvis.get(r['source_id'], 0),
                     ew50_nm=round(e, 4) if e < math.inf else '', eirp50_W=f'{eirp:.2e}' if eirp == eirp else '',
                     p10m50_W=f'{eirp / GAIN:.2e}' if eirp == eirp else ''))
with open(out, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
ok = [r for r in rows if r['eirp50_W'] and r['n_visits_searched']]
e = np.array([float(r['eirp50_W']) for r in ok]); p = np.array([float(r['p10m50_W']) for r in ok])
print('stars with limits', len(ok), 'EIRP50 W: min %.1e median %.1e' % (e.min(), np.median(e)),
      '| 10 m transmitter W: min %.1e 10%% %.1e median %.1e' % (p.min(), np.percentile(p, 10), np.median(p)))
print('visits searched in limited stars', sum(r['n_visits_searched'] for r in ok))
