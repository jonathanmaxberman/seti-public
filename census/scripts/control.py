"""Pipeline positive controls (not part of the pre-registered test).

1. All 697 Exotica sidereal entries (every sample) vs ALL 201,266 Giles & Walkowicz Kepler targets, 5":
   checks that the matching, Exotica proper-motion propagation and the KIC positions line up, and reports the
   Kepler outlier rank of every Exotica object in the Kepler field (e.g. KIC 8462852).
2. All Exotica entries vs ALL 4FGL-DR4 sources (associated too), 95% ellipse: Exotica's gamma-ray prototypes
   (blazars, pulsars) should be recovered.
Run from census/: ../.venv/bin/python scripts/control.py
"""
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, "scripts")
import match as M  # noqa: E402

ex = pd.read_csv("data/exotica/BLExoticaCatalog_20E_Sidereal.csv", header=None)
ex = ex[np.isfinite(ex[3]) & np.isfinite(ex[4])]
E = pd.DataFrame(dict(chan="E", src_id=[f"EX{i}" for i in ex[0]], name=ex[1].values, ra=ex[3].values,
                      dec=ex[4].values, epoch=2000.0, pmra=ex[9].values, pmdec=ex[10].values, info=""))


def read_viz(path):
    lines = [l.rstrip("\n") for l in open(path) if not l.startswith("#") and l.strip()]
    header = lines[0].split("\t")
    body = [l.split("\t") for l in lines[3:] if not l.startswith("-")]
    return pd.DataFrame(body, columns=header).apply(lambda s: s.str.strip())


k = read_viz("data/vizier/giles_all.tsv")
k = k[k["_RA"] != ""]
K = pd.DataFrame(dict(chan="K", src_id=k.KIC.values, name=("KIC " + k.KIC).values, ra=k["_RA"].astype(float).values,
                      dec=k["_DE"].astype(float).values, epoch=2000.0, info=("rankmed=" + k.rankmed + " rankmin=" + k.rankmin).values))
g = read_viz("data/vizier/4fgl_dr4.tsv")
g = g[g.amaj95 != ""]
G = pd.DataFrame(dict(chan="G", src_id=g["4FGL"].values, name=g["4FGL"].values, ra=g.RAJ2000.astype(float).values,
                      dec=g.DEJ2000.astype(float).values, a95=g.amaj95.astype(float).values,
                      b95=g.bmin95.astype(float).values, pa95=g.PA95.astype(float).values,
                      info=(g.Cl1 + " " + g.Assoc1).values))
M.cat.update(dict(E=E, K=K, G=G))

F = M.Fixed("K", "E", M.R_PT)
pairs = F.match(*M.positions("E", "K"))
print(f"Control 1: {len(pairs)} Exotica entries matched to a Kepler target")
for i, j in pairs:
    print("   ", E.name.iloc[i], "->", K.name.iloc[j], K["info"].iloc[j])
F = M.Fixed("G", "E", M.R_PT)
pairs = F.match(*M.positions("E", "G"))
print(f"Control 2: {len(pairs)} Exotica entries inside a 4FGL-DR4 95% ellipse (all classes)")
for i, j in pairs:
    print("   ", E.name.iloc[i], "->", G.name.iloc[j], G["info"].iloc[j])
