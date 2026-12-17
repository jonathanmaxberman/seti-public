"""Run the kick search + injections on the sample (PREREG_kick.md). Resumable; parallel.
Usage: run_kick.py [nproc]"""
import json, os, sys, math, traceback
import numpy as np
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
SIZES = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
NTRIAL = 20


def one(args):
    r, do_g1 = args
    sp = str(r['spkid']); fo = f'{HERE}/res/{sp}.json'
    if os.path.exists(fo):
        return
    from fitorb import load, Model
    from kick import analyze, inject, elements_to_state, CMS
    out = dict(spkid=sp, pdes=r['pdes'], earthlike=r['earthlike'], split=r['split'])
    try:
        orb = json.load(open(f'{HERE}/el/{sp}.json'))
        el = {e['name']: float(e['value']) for e in orb['elements']}
        t0 = float(orb['epoch']) - 2451545.0
        x0 = elements_to_state(el['a'], el['e'], el['i'], el['om'], el['w'], el['ma'], t0)
        obs = load(f'{HERE}/obs/{sp}.json')
        # move the fit epoch to mid-arc (Deviation 1)
        from kick import states
        tm = float(np.round(np.median(obs['tdb'])))
        x0 = list(states(Model(obs, t0, ()), np.array(x0), np.array([tm]))[0]); t0 = tm
        out['n_loaded'] = int(obs['n'])
        if obs['n'] < 20:
            out['status'] = 'too_few_obs'
        else:
            res, ctx = analyze(obs, x0, t0)
            out.update(res)
            out['arc_days'] = float(obs['tdb'].max() - obs['tdb'].min())
            if ctx is None:
                out['status'] = 'no_grid'
            elif not (res['rchi2'] < 5):
                out['status'] = 'bad_fit'
            else:
                out['status'] = 'ok'
                rng = np.random.default_rng(int(sp) % 2**32)
                out['inj'] = {str(s): inject(ctx, s, rng, NTRIAL) for s in SIZES}
                if do_g1:
                    m, res_ = ctx['m'], ctx['res']; x = res_['x']; errs = []
                    for g in (len(ctx['grid']) // 4, 3 * len(ctx['grid']) // 4):
                        tb = ctx['grid'][g]; dv = np.array([1., 0.5, -0.7]); dv = dv / np.linalg.norm(dv) / CMS
                        mk = Model(obs, m.t0, ('A2',), tb=tb, g=Model.GR2)
                        a0, b0 = mk.resid(np.r_[x, 0, 0, 0]); a1, b1 = mk.resid(np.r_[x, dv])
                        full = np.r_[a0 - a1, b0 - b1]
                        lin = ctx['Ks'][g] @ dv * np.r_[obs['sig'], obs['sig']]
                        errs.append(float(np.linalg.norm(lin - full) / np.linalg.norm(full)))
                    out['g1_relerr'] = errs
    except Exception as ex:
        out['status'] = 'error'; out['error'] = traceback.format_exc()[-400:]
    for k, v in list(out.items()):
        if isinstance(v, (np.floating,)):
            out[k] = float(v)
    json.dump(out, open(fo, 'w'))


if __name__ == '__main__':
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    os.makedirs(f'{HERE}/res', exist_ok=True)
    sample = json.load(open(f'{HERE}/sample.json'))
    ready = [r for r in sample if os.path.exists(f'{HERE}/obs/{r["spkid"]}.json')
             and os.path.exists(f'{HERE}/el/{r["spkid"]}.json')]
    cal = [r for r in ready if r['split'] == 'cal']
    g1 = {str(r['spkid']) for r in cal[:5]}
    jobs = [(r, str(r['spkid']) in g1) for r in ready]
    with Pool(nproc) as p:
        for k, _ in enumerate(p.imap_unordered(one, jobs, chunksize=1)):
            if k % 50 == 0:
                print(k, len(jobs), flush=True)
