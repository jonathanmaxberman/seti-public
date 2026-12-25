"""C-00100 revision: independent second fitter for the kick flags. GRSS (Makadia et al.) with Eggl 2020 star-catalogue
debiasing and Vereš 2017 weights; MPC astrometry fetched by GRSS. Starting orbit from our cached JPL elements (el/,
no SBDB call), diagonal starting covariance. Models at the object's best kick time tb from our scan:
  M0 = gravity + A2 (g = r^-2);   M1 = M0 + impulsive delta-v (3 components) at tb.
Reports dchi2 = chi2(M0) - chi2(M1) on the same accepted observations, and the fitted dv.
Outlier rejection runs once, in a first M0 fit (GRSS default 3.0/2.8 chi criteria); M0 and M1 are then both
refitted on the same remaining observations with rejection off, so dchi2 compares like with like.
Usage: kick_grss.py <spkid> <tb_jd>; writes grss2/<spkid>.json."""
import sys, os, json, io, contextlib
import numpy as np
from grss import fit
HERE = os.path.dirname(os.path.abspath(__file__))
sp, tb_jd = sys.argv[1], float(sys.argv[2])
orb = json.load(open(f'{HERE}/el/{sp}.json')); el = {e['name']: float(e['value']) for e in orb['elements']}
des = next(r['pdes'] for r in json.load(open(f'{HERE}/sample.json')) if str(r['spkid']) == sp)
x0 = dict(t=float(orb['epoch']) - 2400000.5, e=el['e'], q=el['q'], tp=el['tp'] - 2400000.5,
          om=np.radians(el['om']), w=np.radians(el['w']), i=np.radians(el['i']))
ng = dict(a1=0.0, a2=0.0, a3=0.0, alpha=1.0, k=0.0, m=2.0, n=0.0, r0_au=1.0)
obs = fit.get_optical_obs(des, debias_lowres=False, deweight=True, eliminate=False, num_obs_per_night=4)
obs = obs[obs['obsTimeMJD'] >= 49718.0] if 'obsTimeMJD' in obs else obs[obs['obsTime'] >= '1995-01-01']   # as in the frozen run
out = dict(spkid=sp, des=des, tb_jd=tb_jd, nobs=int(len(obs)))
sig0 = [1e-7, 1e-7, 1e-4, 1e-7, 1e-7, 1e-7]
def run(name, obs, reject):
    x = dict(x0, a2=0.0); keys = list(x); ev = None
    if name == 'M1':
        x.update(dvx0=0.0, dvy0=0.0, dvz0=0.0); ev = [[tb_jd - 2400000.5, 0.0, 0.0, 0.0, 1.0]]
    n = len(x) - 1; C = np.zeros((n, n)); C[:6, :6] = np.diag(np.square(sig0)); C[6, 6] = 1e-24
    for j in range(7, n): C[j, j] = 1e-14
    f = fit.FitSimulation(x, obs.copy(), cov_init=C, n_iter_max=20, de_kernel=440, nongrav_info=dict(ng), events=ev)
    f.reject_outliers = reject
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            f.filter_lsq(verbose=True)
    except Exception as e:
        return dict(error=repr(e)[:300], log_tail=buf.getvalue()[-800:])
    last = f.iters[-1]; k = list(f.x_nom.keys()); s = np.sqrt(np.diag(f.covariance))
    r = dict(converged=bool(getattr(f, 'converged', False)), chi2=float(last.chi_squared), reduced_chi2=float(last.reduced_chi_squared),
             n_rej=int(len(last.rejected_idx)), rejected=sorted(int(i) for i in last.rejected_idx),
             a2=float(f.x_nom['a2']), sig_a2=float(s[k.index('a2')]))
    if name == 'M1':
        dv = np.array([f.x_nom[c] for c in ('dvx0', 'dvy0', 'dvz0')]); sdv = np.array([s[k.index(c)] for c in ('dvx0', 'dvy0', 'dvz0')])
        cms = 1.495978707e13 / 86400; r.update(dv_cms=(dv * cms).tolist(), sig_dv_cms=(sdv * cms).tolist(), dv_norm_cms=float(np.linalg.norm(dv) * cms))
    return r


r0 = run('M0', obs, True); out['M0_reject'] = {k: v for k, v in r0.items() if k != 'rejected'}
if 'rejected' in r0:
    obs2 = obs.drop(obs.index[r0['rejected']]).reset_index(drop=True); out['nobs_fixed'] = int(len(obs2))
    out['M0'] = run('M0', obs2, False); out['M1'] = run('M1', obs2, False)
if 'chi2' in out.get('M0', {}) and 'chi2' in out.get('M1', {}):
    out['same_rejections'] = out['M0']['rejected'] == out['M1']['rejected']; out['dchi2'] = out['M0']['chi2'] - out['M1']['chi2']
json.dump(out, open(f'{HERE}/grss2/{sp}.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k not in ('M0', 'M1')}), {m: {a: b for a, b in out[m].items() if a not in ('rejected', 'log_tail')} for m in ('M0', 'M1') if m in out})
