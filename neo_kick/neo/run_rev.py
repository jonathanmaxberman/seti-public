"""C-00100 revision run. For every sample object: the original null fit and kick scan (kick.analyze, unchanged), then
  - corrected injections (kick_rev.inject2) at the pre-registered sizes, 20 trials each;
  - for test objects, injection through the vetting: up to 6 recovered injections (D' > T) are passed through
    vetting steps 1-2 (kick_rev.vet_lin) and the explanation is recorded.
For the 14 flagged objects also: per-station kick vectors at the best tb, and the A1+A2+A3 null (step 4) for all.
T is the frozen threshold from results/kick_summary.json. Output res_rev/<spkid>.json. Usage: run_rev.py [nproc]"""
import json, os, sys, traceback
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
SIZES = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]; NTRIAL = 20
SUMM = json.load(open(f'{HERE}/../results/kick_summary.json')); T = SUMM['T']; FLAGS = {f['spkid'] for f in SUMM['flags']}


def one(r):
    sp = str(r['spkid']); fo = f'{HERE}/res_rev/{sp}.json'
    if os.path.exists(fo):
        return
    from fitorb import load, Model
    from kick import analyze, elements_to_state, states, CMS
    from kick_rev import inject2, vet_lin, station_vectors
    out = dict(spkid=sp, pdes=r['pdes'], earthlike=r['earthlike'], split=r['split'])
    try:
        orb = json.load(open(f'{HERE}/el/{sp}.json')); el = {e['name']: float(e['value']) for e in orb['elements']}
        t0 = float(orb['epoch']) - 2451545.0
        x0 = elements_to_state(el['a'], el['e'], el['i'], el['om'], el['w'], el['ma'], t0)
        obs = load(f'{HERE}/obs/{sp}.json'); tm = float(np.round(np.median(obs['tdb'])))
        x0 = list(states(Model(obs, t0, ()), np.array(x0), np.array([tm]))[0]); t0 = tm
        out['n_loaded'] = int(obs['n'])
        if obs['n'] < 20:
            out['status'] = 'too_few_obs'
        else:
            res, ctx = analyze(obs, x0, t0); out.update(res)
            if ctx is None:
                out['status'] = 'no_grid'
            elif not (res['rchi2'] < 5):
                out['status'] = 'bad_fit'
            else:
                out['status'] = 'ok'; rng = np.random.default_rng(int(sp) % 2**32 + 7)
                inj = {}; vet = []
                for s in SIZES:
                    tr = inject2(ctx, s, rng, NTRIAL, return_trials=True)
                    inj[str(s)] = [round(t[0], 3) for t in tr]
                    if r['split'] == 'test' and sp not in FLAGS and res['D'] <= T:
                        for D, g, rv in tr:
                            if D > T and sum(1 for v in vet if v['size'] == s) < 2 and len(vet) < 6:
                                why, det = vet_lin(ctx, obs, rv, g, T)
                                vet.append(dict(size=s, D=round(D, 2), explained=(None if why is None else str(why)),
                                                min_drop=min([d for d in det.get('stations', {}).values() if d is not None] + [det.get('edge') or 1e9])))
                out['inj2'] = inj; out['vet_inj'] = vet
                if sp in FLAGS:
                    g = int(np.argmin(np.abs(ctx['grid'] - res['tb'])))
                    sv = station_vectors(ctx, obs, g)
                    out['station_dv'] = {k: dict(dv=[round(float(x), 3) for x in v[0]], err=[round(float(x), 3) for x in v[1]], n=v[2]) for k, v in sv.items()}
                    why, det = vet_lin(ctx, obs, ctx['res']['r'], g, T)
                    out['vet_real_linear'] = dict(explained=(None if why is None else str(why)), details={k: v for k, v in det.items()})
                    r4, _ = analyze(obs, x0, t0, ng=('A1', 'A2', 'A3')); out['D_A1A2A3'] = r4.get('D')
    except Exception:
        out['status'] = 'error'; out['error'] = traceback.format_exc()[-500:]
    json.dump(out, open(fo, 'w'), default=float)


if __name__ == '__main__':
    os.makedirs(f'{HERE}/res_rev', exist_ok=True)
    sample = json.load(open(f'{HERE}/sample.json'))
    ready = [r for r in sample if os.path.exists(f'{HERE}/obs/{r["spkid"]}.json')]
    ready.sort(key=lambda r: str(r['spkid']) not in FLAGS)   # flags first
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as p:
        for k, _ in enumerate(p.imap_unordered(one, ready, chunksize=1)):
            if k % 50 == 0:
                print(k, len(ready), flush=True)
    print('DONE', flush=True)
