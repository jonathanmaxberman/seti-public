"""Build the six channel tables (PREREG.md) from the raw inputs in data/.

Output: data/channels/{E,K,H,G,D,I}.csv with columns
chan, src_id, name, ra, dec, epoch, pmra, pmdec, a95, b95, pa95, info
(positions in deg; pm in mas/yr, NaN if unknown; a95/b95 in deg and pa95 in deg for G only).
Run from census/: ../.venv/bin/python scripts/build_inputs.py
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

D = Path("data")
OUT = D / "channels"
OUT.mkdir(exist_ok=True)
COLS = ["chan", "src_id", "name", "ra", "dec", "epoch", "pmra", "pmdec", "a95", "b95", "pa95", "info"]


def frame(rows, chan):
    df = pd.DataFrame(rows)
    df["chan"] = chan
    for c in COLS:
        if c not in df:
            df[c] = np.nan
    return df[COLS]


def read_viz(path):
    lines = [l.rstrip("\n") for l in open(path) if not l.startswith("#") and l.strip()]
    header = lines[0].split("\t")
    body = [l.split("\t") for l in lines[3:] if not l.startswith("-")]
    return pd.DataFrame(body, columns=header).apply(lambda s: s.str.strip())


# ---------- E: Exotica anomaly sample ----------
tex = open(D / "arxiv/2006.11304/Exotica_20E_v4_arXiv.tex").read().splitlines()
start = next(i for i, l in enumerate(tex) if "label{table:FullSidereal}" in l)
samples = {}
for l in tex[start:]:
    if l.startswith("\\enddata"):
        break
    p = l.split("&")
    if len(p) > 10 and p[0].strip().isdigit():
        samples[int(p[0])] = p[2].strip()
ex = pd.read_csv(D / "exotica/BLExoticaCatalog_20E_Sidereal.csv", header=None)
rows = []
for _, r in ex.iterrows():
    s = samples.get(int(r[0]), "")
    if not ("A" in s or "E" in s):
        continue
    if not np.isfinite(r[3]) or not np.isfinite(r[4]):
        continue
    rows.append(dict(src_id=f"EX{int(r[0])}", name=str(r[1]), ra=r[3], dec=r[4], epoch=2000.0,
                     pmra=r[9], pmdec=r[10], info=f"samples={s}; simbad={r[2]}"))
E = frame(rows, "E")
missing = [k for k, s in samples.items() if ("A" in s or "E" in s) and f"EX{k}" not in set(E.src_id)]
print("E:", len(E), "anomaly entries; without coordinates in CSV:", missing)

# ---------- K: Giles & Walkowicz Kepler outliers ----------
k1, k2 = read_viz(D / "vizier/giles_rankmed.tsv"), read_viz(D / "vizier/giles_rankmin.tsv")
k = pd.concat([k1, k2]).drop_duplicates("KIC")
nocoord = k[k["_RA"] == ""]
k = k[k["_RA"] != ""]
print("K: dropped", len(nocoord), "entries without coordinates (KIC >= 1e8 custom apertures):", sorted(nocoord.KIC)[:3], "...")
K = frame([dict(src_id=f"KIC{r.KIC}", name=f"KIC {r.KIC}", ra=float(r["_RA"]), dec=float(r["_DE"]), epoch=2000.0,
                info=f"rankmed={r.rankmed}; rankmin={r.rankmin}; Qmin={r.Qmin}; simbad_type={r.Type}")
           for _, r in k.iterrows()], "K")
print("K:", len(K), f"(rankmed<=1000: {len(k1)}, rankmin<=100: {len(k2)})")

# ---------- H: AnomalyMatch HLA ----------
h = pd.read_csv(D / "anomalymatch/DOR_PG2025_anomalies.csv")
H = frame([dict(src_id=f"HSC{r.SourceID}", name=f"HSC {r.SourceID}", ra=r.RA, dec=r.Dec, epoch=2010.0,
                info=f"class={r.Classification}; referenced={r.Referenced}") for r in h.itertuples()], "H")
print("H:", len(H))

# ---------- G: 4FGL-DR4 unassociated ----------
g = read_viz(D / "vizier/4fgl_dr4.tsv")
g = g[g["Cl1"] == ""]
print("G: unassociated without 95% ellipse (dropped):", list(g[g["amaj95"] == ""]["4FGL"]))
g = g[g["amaj95"] != ""]
G = frame([dict(src_id=f"4FGL {r._1}", name=f"4FGL {r._1}", ra=float(r.RAJ2000), dec=float(r.DEJ2000),
                a95=float(r.amaj95), b95=float(r.bmin95), pa95=float(r.PA95), info=f"flags={r.Flags}")
           for r in g.rename(columns={"4FGL": "_1"}).itertuples()], "G")
print("G:", len(G), "unassociated; median a95 =", round(G.a95.median() * 60, 2), "arcmin")

# ---------- D: dippers ----------
rows = []
ztf = open(D / "arxiv/2508.03964/sample631.tex").read().splitlines()
for l in ztf:
    m = re.match(r"^\s*(\d{15,19})\s*&\s*([\d.]+)\s*&\s*([-+\d.]+)\s*&", l)
    if m:
        rows.append(dict(src_id=f"GaiaDR3 {m[1]}", name=f"ZTF dipper Gaia DR3 {m[1]}", ra=float(m[2]),
                         dec=float(m[3]), epoch=2016.0, info="Tzanidakis+2025 Table 2 (arXiv excerpt)"))
ncont = 0
for l in ztf:
    m = re.match(r"^\s*([\d.]+)\s*&\s*\$([-+][\d.]+)\$\s*&", l)
    if m:
        ra, dec = float(m[1]), float(m[2])
        if not any(abs(r["ra"] - ra) < 3e-4 and abs(r["dec"] - dec) < 3e-4 for r in rows):
            rows.append(dict(src_id=f"ZTFdip {ra:.5f}{dec:+.5f}", name=f"ZTF dipper {ra:.5f}{dec:+.5f}", ra=ra,
                             dec=dec, epoch=2016.0, info="Tzanidakis+2025 contaminant table"))
            ncont += 1
nz = len(rows)
asn = open(D / "arxiv/2507.19594/main.tex").read().splitlines()
on = False
for l in asn:
    if "textbf{Dippers}" in l:
        on = True
        continue
    if on and "bottomrule" in l:
        break
    m = re.match(r"^\s*(J\d{6}\$-\$\d{6}|J\d{6}\$\+\$\d{6})\s*&\s*([\d.]+)\s*&\s*([-\d.]+)\s*&\s*(\w+)", l)
    if on and m:
        nm = m[1].replace("$", "")
        rows.append(dict(src_id=f"ASASSN {nm}", name=f"ASAS-SN dipper {nm}", ra=float(m[2]), dec=float(m[3]),
                         epoch=2016.0, info=f"Big-dipper (arXiv:2507.19594) {m[4]}"))
na = len(rows) - nz
sch = open(D / "arxiv/2111.01208/ms_arX.tex").read().splitlines()
for l in sch:
    m = re.match(r"^\s*(\d+)&(J\d{6}\.\d{2}[+-]\d{6}\.\d)&", l)
    if m:
        d = m[2]
        c = SkyCoord(f"{d[1:3]}h{d[3:5]}m{d[5:10]}s {d[10:13]}d{d[13:15]}m{d[15:]}s")
        rows.append(dict(src_id=f"NSVS {m[1]}", name=f"NSVS {m[1]} ({d})", ra=c.ra.deg, dec=c.dec.deg, epoch=2000.0,
                         info="Schmidt 2022 slow dipper"))
Dd = frame(rows, "D")
print("D:", len(Dd), f"(ZTF {nz} incl. {ncont} from contaminant table, ASAS-SN {na}, NSVS {len(Dd)-nz-na})")

# ---------- I: Hephaistos ----------
hc = pd.read_csv(D / "hephaistos/candidates.csv")
I = frame([dict(src_id=f"Heph {r.cand}", name=f"Hephaistos {r.cand} (Gaia DR3 {r.gaia_dr3_source_id})",
                ra=r.ra_deg, dec=r.dec_deg, epoch=2016.0, info=r.ren2026_verdict) for r in hc.itertuples()], "I")
print("I:", len(I))

for name, df in dict(E=E, K=K, H=H, G=G, D=Dd, I=I).items():
    df.to_csv(OUT / f"{name}.csv", index=False)
