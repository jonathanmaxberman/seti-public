"""Post-hoc (labelled) robustness check: candidates A and B against 100 extra matched controls each."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "scripts"); import track_test as T
gaia, det = T.load()
ext = pd.read_csv("data/controls_ext.csv")
gaia = pd.concat([gaia, ext.assign(group=ext.cand, kind="ctrl_ext").set_index("name")[gaia.columns]])
det = pd.concat([det, pd.read_csv("data/neowise_ctrl_ext.csv")], ignore_index=True)
rows = []
for label, keep in [("all_epochs", None), ("no_2010_W3W4", ["allsky_2band_p1bs_psd", "neowiser_p1bs_psd"])]:
    dd = det if keep is None else det[det.table.isin(keep)]
    v = T.visits(T.residuals(dd, gaia))
    fits = {n: T.fit(x) for n, x in v.groupby("name") if len(x) >= 6}
    for c in ["A", "B"]:
        g = gaia.loc[c]; L, sL = T.lag(fits[c], g.pmra, g.pmdec)
        ks = [k for k in gaia.index[(gaia.group == c) & (gaia.kind == "ctrl_ext")] if k in fits]
        Lk = np.array([T.lag(fits[k], g.pmra, g.pmdec)[0] for k in ks])
        m, s = np.median(Lk), 1.4826 * np.median(np.abs(Lk - np.median(Lk)))
        rows.append(dict(epochs=label, cand=c, L=L, L_err=sL, n_ctrl=len(Lk), ctrl_med=m, ctrl_sd=s,
                         z=(L - m) / s, z_incl_own_err=(L - m) / np.hypot(s, sL),
                         n_ctrl_ge=int(np.sum(Lk >= L)), p_emp=(1 + np.sum(Lk >= L)) / (1 + len(Lk))))
r = pd.DataFrame(rows); r.to_csv("results/extended_controls.csv", index=False)
print(r.round(3).to_string())
