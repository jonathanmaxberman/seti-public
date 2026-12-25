"""C-00099 revision, step 2: epoch-spectrum checks of the 58 multi-CCD code-62 transits.
For each of the 55 stars (vet/revision/spec/<id>.npz from fetch_spectra.py):
  - whether the flagged transit has a published epoch spectrum and from how many CCDs (combined_ccds_used);
  - Ca II triplet core excess in that transit: mean of (flux - shifted median template)/error within +-0.1 nm of
    849.80/854.21/866.21 nm, combined over the three lines (z);
  - the tier-B matched-filter peaks (tierB.process, Ca cores masked) in the flagged transit, and the star's
    largest |z| in other transits for comparison.
Writes vet/revision/spectra.json."""
import sys, os, json, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); G = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, G)
import tierB
R = json.load(open(f'{G}/results_tierA.json')); H = R['hits']
out = {}
for sid in sorted({h['source_id'] for h in H}):
    p = f'{HERE}/spec/{sid}.npz'
    hits = [int(h['transit_id']) for h in H if h['source_id'] == sid]
    if not os.path.exists(p):
        out[sid] = dict(status='no epoch spectra published' if os.path.exists(f'{HERE}/spec/{sid}.none') else 'not fetched'); continue
    d = np.load(p); F = d['flux'].astype(float); E = d['flux_error'].astype(float); N = d['nccd']; TID = d['transit_id']
    good = np.where(np.isfinite(F).sum(1) > 800)[0]
    o = dict(n_epoch_spectra=int(len(TID)), n_good=int(len(good)), hits={})
    if len(good) >= 3:
        S = np.zeros(len(F)); T = np.nanmedian(F[good], 0)
        for _ in range(2):
            for i in good: S[i] = tierB.fit_shift(F[i], E[i], T)
            with np.errstate(all='ignore'): T = np.nanmedian([tierB.shifted(F[i], -S[i]) for i in good], 0)
        ca = np.zeros(961, bool)
        for c in tierB.CA: ca |= np.abs(tierB.WL - c) <= 0.1
        caz = {}
        for i in good:
            r = (F[i] - tierB.shifted(T, S[i])) / E[i]; v = r[ca & np.isfinite(r)]
            caz[int(TID[i])] = float(v.sum() / np.sqrt(len(v))) if len(v) else np.nan
        vals = np.array([v for v in caz.values() if np.isfinite(v)]); o['ca_z_median_other'] = float(np.median(vals)); o['ca_z_mad'] = float(1.4826 * np.median(np.abs(vals - np.median(vals))))
        rows, summ = tierB.process(p); o['tierB_summary'] = summ
    for t in hits:
        k = np.where(TID == t)[0]
        if not len(k):
            o['hits'][str(t)] = dict(epoch_spectrum=False); continue
        i = k[0]; h = dict(epoch_spectrum=True, nccd_median=float(np.nanmedian(N[i])), n_finite=int(np.isfinite(F[i]).sum()))
        if len(good) >= 3 and i in good:
            h['ca_z'] = caz.get(int(t))
            pk = [x for x in rows if x['transit_id'] == t and x['sign'] == 1]
            h['tierB_peaks'] = sorted(pk, key=lambda x: -x['z'])[:3]
            h['max_z_other_transits'] = max([x['z'] for x in rows if x['transit_id'] != t and x['sign'] == 1] + [0])
        o['hits'][str(t)] = h
    out[sid] = o
json.dump(out, open(f'{HERE}/spectra.json', 'w'), indent=1, default=float)
n = sum(1 for v in out.values() for h in v.get('hits', {}).values() if h.get('epoch_spectrum'))
print('stars', len(out), 'flagged transits with an epoch spectrum', n, 'of', len(H))
