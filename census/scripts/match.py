"""Pairwise cross-match of the six anomaly channels with chance-coincidence nulls (PREREG.md).

Run from census/: ../.venv/bin/python scripts/match.py
Outputs: results/pair_stats.csv, results/matches_raw.csv, results/triples.csv, results/null_summary.json
"""
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.spatial import cKDTree

NREAL = 2000
R_PT = 5.0 / 3600  # deg
R_EXT = 30.0 / 3600
SHIFT = (1.0, 3.0)  # deg, annulus for the local-shift null
CH = ["E", "K", "H", "G", "D", "I"]
rng = np.random.default_rng(20261211)
OUT = Path("results")
OUT.mkdir(exist_ok=True)

cat = {c: pd.read_csv(f"data/channels/{c}.csv") for c in CH}


def unitvec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)


def chord(deg):
    return 2 * np.sin(np.radians(deg) / 2)


def positions(c, partner):
    """RA/Dec of catalogue c, propagated to the partner's main epoch if c has proper motions (Exotica)."""
    df = cat[c]
    ra, dec = df.ra.values.astype(float), df.dec.values.astype(float)
    if c == "E" and partner != "G":
        ep = cat[partner].epoch.mode().iloc[0]
        dt = ep - df.epoch.values
        pmra = np.nan_to_num(df.pmra.values.astype(float))
        pmdec = np.nan_to_num(df.pmdec.values.astype(float))
        dec = dec + pmdec * dt / 3.6e6
        ra = ra + pmra * dt / 3.6e6 / np.cos(np.radians(dec))
    return ra % 360, dec


def shift(ra, dec, n):
    """Random great-circle offsets, uniform in area over the 1-3 deg annulus. Returns arrays (n, len(ra))."""
    lo, hi = np.radians(SHIFT)
    r = np.arccos(rng.uniform(np.cos(hi), np.cos(lo), size=(n, len(ra))))
    pa = rng.uniform(0, 2 * np.pi, size=(n, len(ra)))
    d0, a0 = np.radians(dec)[None], np.radians(ra)[None]
    d1 = np.arcsin(np.sin(d0) * np.cos(r) + np.cos(d0) * np.sin(r) * np.cos(pa))
    a1 = a0 + np.arctan2(np.sin(pa) * np.sin(r) * np.cos(d0), np.cos(r) - np.sin(d0) * np.sin(d1))
    return np.degrees(a1) % 360, np.degrees(d1)


def rotate_l(ra, dec, n):
    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg).galactic
    l, b = c.l.deg, c.b.deg
    dl = rng.uniform(10, 350, size=(n, 1))
    g = SkyCoord(l=((l[None] + dl) % 360).ravel() * u.deg, b=np.tile(b, (n, 1)).ravel() * u.deg,
                 frame="galactic").icrs
    return g.ra.deg.reshape(n, -1), g.dec.deg.reshape(n, -1)


class Fixed:
    """The fixed (larger) catalogue: a KD-tree, plus ellipses if it is G."""

    def __init__(self, c, partner, radius):
        self.c = c
        ra, dec = positions(c, partner)
        self.ra, self.dec = ra, dec
        self.tree = cKDTree(unitvec(ra, dec))
        self.radius = radius
        if c == "G":
            df = cat["G"]
            self.a, self.b, self.pa = df.a95.values, df.b95.values, np.radians(df.pa95.values)
            self.rmax = self.a.max()

    def match(self, ra, dec):
        """Return list of (i_moving, j_fixed) pairs."""
        v = unitvec(ra, dec)
        if self.c != "G":
            res = self.tree.query_ball_point(v, chord(self.radius))
            return [(i, j) for i, js in enumerate(res) for j in js]
        res = self.tree.query_ball_point(v, chord(self.rmax))
        pairs = []
        for i, js in enumerate(res):
            if not js:
                continue
            js = np.asarray(js)
            dx = (ra[i] - self.ra[js] + 180) % 360 - 180
            dx = dx * np.cos(np.radians(self.dec[js]))
            dy = dec[i] - self.dec[js]
            pa = self.pa[js]
            uu = dx * np.sin(pa) + dy * np.cos(pa)
            vv = dx * np.cos(pa) - dy * np.sin(pa)
            ok = (uu / self.a[js]) ** 2 + (vv / self.b[js]) ** 2 <= 1
            pairs += [(i, j) for j in js[ok]]
        return pairs


def run_pair(c1, c2, radius, null="shift"):
    # G is always fixed; otherwise the larger catalogue is fixed and the smaller one moves.
    if c1 == "G" or (c2 != "G" and len(cat[c1]) >= len(cat[c2])):
        fix, mov = c1, c2
    else:
        fix, mov = c2, c1
    F = Fixed(fix, mov, radius)
    ra, dec = positions(mov, fix)
    obs = F.match(ra, dec)
    rs, ds = (shift if null == "shift" else rotate_l)(ra, dec, NREAL)
    nnull = np.zeros(NREAL, int)
    hit = np.zeros((NREAL, len(ra)), bool)
    for k in range(NREAL):
        pr = F.match(rs[k], ds[k])
        nnull[k] = len(pr)
        for i, _ in pr:
            hit[k, i] = True
    return fix, mov, obs, nnull, hit.mean(0)


PAIRS = list(itertools.combinations(CH, 2))

if __name__ == "__main__":
    pairs = list(itertools.combinations(CH, 2))
    stats, matches = [], []
    for c1, c2 in pairs:
        row = dict(pair=f"{c1}-{c2}", n1=len(cat[c1]), n2=len(cat[c2]))
        fix, mov, obs, nnull, pm = run_pair(c1, c2, R_PT, "shift")
        row.update(fixed=fix, moved=mov, rule="95% ellipse" if "G" in (c1, c2) else '5"', N_obs=len(obs),
                   N_exp_shift=nnull.mean(), p_pair_shift=(1 + (nnull >= len(obs)).sum()) / (NREAL + 1),
                   P_ge1_shift=(nnull >= 1).mean())
        for i, j in obs:
            m, f = cat[mov].iloc[i], cat[fix].iloc[j]
            sep = SkyCoord(m.ra * u.deg, m.dec * u.deg).separation(SkyCoord(f.ra * u.deg, f.dec * u.deg)).arcsec
            matches.append(dict(pair=row["pair"], radius="primary", moved_chan=mov, moved_id=m.src_id,
                                moved_name=m["name"], moved_ra=m.ra, moved_dec=m.dec, moved_info=m["info"],
                                fixed_chan=fix, fixed_id=f.src_id, fixed_name=f["name"], fixed_info=f["info"],
                                sep_arcsec=round(sep, 2), p_match=pm[i]))
        _, _, obs_r, nnull_r, _ = run_pair(c1, c2, R_PT, "rot")
        row.update(N_exp_rot=nnull_r.mean(), p_pair_rot=(1 + (nnull_r >= len(obs_r)).sum()) / (NREAL + 1))
        if "G" not in (c1, c2) and ("H" in (c1, c2) or "E" in (c1, c2)):
            fixe, move, obs_e, nnull_e, pm_e = run_pair(c1, c2, R_EXT, "shift")
            row.update(N_obs_30=len(obs_e), N_exp_30=nnull_e.mean(),
                       p_pair_30=(1 + (nnull_e >= len(obs_e)).sum()) / (NREAL + 1))
            for i, j in obs_e:
                m, f = cat[move].iloc[i], cat[fixe].iloc[j]
                if any(x["moved_id"] == m.src_id and x["fixed_id"] == f.src_id for x in matches):
                    continue
                sep = SkyCoord(m.ra * u.deg, m.dec * u.deg).separation(SkyCoord(f.ra * u.deg, f.dec * u.deg)).arcsec
                matches.append(dict(pair=row["pair"], radius="secondary_30as", moved_chan=move, moved_id=m.src_id,
                                    moved_name=m["name"], moved_ra=m.ra, moved_dec=m.dec, moved_info=m["info"],
                                    fixed_chan=fixe, fixed_id=f.src_id, fixed_name=f["name"], fixed_info=f["info"],
                                    sep_arcsec=round(sep, 2), p_match=pm_e[i]))
        print(row, flush=True)
        stats.append(row)

    ps = pd.DataFrame(stats)
    ps["significant_bonf"] = ps.p_pair_shift < 0.05 / len(pairs)
    ps.to_csv(OUT / "pair_stats.csv", index=False, float_format="%.4g")
    mt = pd.DataFrame(matches)
    mt.to_csv(OUT / "matches_raw.csv", index=False)


    # ---------- triples: objects matched in >= 3 channels ----------
    def components(edges):
        parent = {}

        def find(x):
            parent.setdefault(x, x)
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for a, b in edges:
            parent[find(a)] = find(b)
        comp = {}
        for x in parent:
            comp.setdefault(find(x), set()).add(x)
        return list(comp.values())


    def n_multi(edges, k=3):
        return sum(len({x[0] for x in cmp}) >= k for cmp in components(edges))


    prim = mt[mt.radius == "primary"] if len(mt) else mt
    obs_edges = [((r.moved_chan, r.moved_id), (r.fixed_chan, r.fixed_id)) for r in prim.itertuples()]
    obs_comps = [c for c in components(obs_edges) if len({x[0] for x in c}) >= 3]
    pd.DataFrame([dict(members="; ".join(f"{a}:{b}" for a, b in sorted(c))) for c in obs_comps]).to_csv(
        OUT / "triples.csv", index=False)

    # null for triples: shift every catalogue except G independently, rematch all pairs
    base = {c: (cat[c].ra.values.astype(float), cat[c].dec.values.astype(float)) for c in CH}
    fixedG = {c: Fixed("G", c, R_PT) for c in CH if c != "G"}
    NTRI = 2000
    tri_null = np.zeros(NTRI, int)
    for k in range(NTRI):
        pos = {"G": base["G"]}
        for c in CH:
            if c != "G":
                r_, d_ = shift(*base[c], 1)
                pos[c] = (r_[0], d_[0])
        edges = []
        for c1, c2 in pairs:
            if "G" in (c1, c2):
                o = c2 if c1 == "G" else c1
                for i, j in fixedG[o].match(*pos[o]):
                    edges.append(((o, i), ("G", j)))
            else:
                t = cKDTree(unitvec(*pos[c2]))
                for i, js in enumerate(t.query_ball_point(unitvec(*pos[c1]), chord(R_PT))):
                    edges += [((c1, i), (c2, j)) for j in js]
        tri_null[k] = n_multi(edges)
    summ = dict(n_triples_obs=len(obs_comps), n_triples_null_mean=tri_null.mean(),
                p_triples=(1 + (tri_null >= len(obs_comps)).sum()) / (NTRI + 1), ntri_real=NTRI,
                n_matches_primary=int(len(prim)), n_pairs=len(pairs))
    json.dump(summ, open(OUT / "null_summary.json", "w"), indent=1)
    print(summ)
