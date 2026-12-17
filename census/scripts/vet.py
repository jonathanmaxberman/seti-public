"""Vet every match from match.py and write results/census_matches.csv.

- Refines p_match with 200,000 local shifts (match.py used 2,000; a source with 0/2000 hits only has p < 5e-4).
- Looks each matched source up in SIMBAD (CfA mirror TAP; the CDS site returned 404 on 2026-12-11).
- Writes a near-miss list (results/near_misses.csv: any cross-channel pair within 60" or within 2x a 4FGL 95%
  ellipse) as a diagnostic only; it is not part of the pre-registered test.
Verdict notes are written by hand below, following PREREG.md's vetting order.
Run from census/: ../.venv/bin/python scripts/vet.py
"""
import itertools
import sys

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, "scripts")
import match as M  # noqa: E402  (match.py's pipeline only runs under __main__)

SIMBAD = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"


def simbad_cone(ra, dec, r_arcsec):
    q = (f"SELECT main_id, otype, sp_type, ra, dec, DISTANCE(POINT('ICRS',ra,dec), POINT('ICRS',{ra},{dec}))*3600 AS sep "
         f"FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{ra},{dec},{r_arcsec/3600}))=1 ORDER BY sep")
    try:
        r = requests.post(SIMBAD, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=60)
        lines = r.text.strip().splitlines()[1:6]
        return " | ".join(lines) if lines else "no SIMBAD object"
    except Exception as e:  # noqa: BLE001
        return f"SIMBAD error {e}"


NOTES = {
    ("EX774", "4FGL J0745.6+0107c"): dict(
        verdict="known explanation (chance-typical at pair level)",
        note=("UW CMi is a Mira variable (GCVS type M, P = 344.5 d; SIMBAD Mi*), in Exotica's SETI-anomaly sample only "
              "as a Planck 'microwave-excess star' from Lacki 2016. It lies 6.2' from the centre of the 4FGL ellipse "
              "(a95 10.0' x b95 6.1'). The 4FGL source carries the 'c' suffix and flag 6 (value 32): it sits on an "
              "interstellar gas clump or a defect of the diffuse-emission model. The Planck Galactic cold clump PGCC "
              "G218.06+12.60 (11' x 4.6') lies about 6' from UW CMi and 7.5' from the gamma-ray position. One cold "
              "interstellar cloud explains both: it contaminates the Planck beam (microwave excess) and creates a "
              "spurious or diffuse-model gamma-ray excess. Local chance probability is small, but with 142 Exotica "
              "anomalies about 0.58 such ellipse hits are expected (P(>=1) = 0.45), so the coincidence itself is "
              "ordinary. Rejected.")),
    ("EX718", "HSC4501085524"): dict(
        verdict="dependent listing / different object (secondary 30\" radius only)",
        note=("GRB 060614, the long GRB with no supernova (Exotica non-SETI anomaly). The HLA anomaly ('merger', not "
              "in the literature) is 20.7\" from the GRB position, so it is a different galaxy: the GRB host is a faint "
              "dwarf at the afterglow position. HST imaged this field because of the GRB, so an HLA object near it "
              "is expected; the local-shift null (p=0) cannot model this, because it moves the Exotica position off "
              "the HST pointing. Not a match at the 5\" primary radius. Rejected.")),
}

if __name__ == "__main__":
    raw = pd.read_csv("results/matches_raw.csv")
    out = []
    for r in raw.itertuples():
        mov, fix = r.moved_chan, r.fixed_chan
        idx = int(np.where(M.cat[mov].src_id.values == r.moved_id)[0][0])
        if r.radius == "primary":
            F = M.Fixed(fix, mov, M.R_PT)
        else:
            F = M.Fixed(fix, mov, M.R_EXT)
        ra, dec = M.positions(mov, fix)
        rs, ds = M.shift(ra[idx:idx + 1], dec[idx:idx + 1], 200_000)
        hits = np.zeros(200_000, bool)
        for i, _ in F.match(rs[:, 0], ds[:, 0]):
            hits[i] = True
        k = int(hits.sum())
        n = M.cat[mov].shape[0]
        d = r._asdict()
        d.pop("Index")
        d.update(p_match_2000=r.p_match, p_match_200k=k / 200_000, p_match_conservative=(k + 1) / 200_001,
                 n_moved_catalogue=n, p_any_in_catalogue=1 - (1 - (k + 1) / 200_001) ** n,
                 simbad_moved=simbad_cone(r.moved_ra, r.moved_dec, 10),
                 secure=(k + 1) / 200_001 < 0.01)
        d.update(NOTES.get((r.moved_id, r.fixed_id), dict(verdict="UNVETTED", note="")))
        d.pop("p_match")
        out.append(d)
        print(d["moved_name"], "x", d["fixed_name"], k, d["simbad_moved"][:150])
    pd.DataFrame(out).to_csv("results/census_matches.csv", index=False)

    # near-miss diagnostic
    nm = []
    for c1, c2 in itertools.combinations(M.CH, 2):
        if "G" in (c1, c2):
            o = c2 if c1 == "G" else c1
            F = M.Fixed("G", o, M.R_PT)
            F.a, F.b = 2 * F.a, 2 * F.b
            F.rmax = F.a.max()
            for i, j in F.match(*M.positions(o, "G")):
                nm.append(dict(pair=f"{c1}-{c2}", src=M.cat[o].src_id[i], name=M.cat[o]["name"][i],
                               partner=M.cat["G"].src_id[j], rule="inside 2x 95% ellipse"))
        else:
            fix, mov = (c1, c2) if len(M.cat[c1]) >= len(M.cat[c2]) else (c2, c1)
            F = M.Fixed(fix, mov, 60 / 3600)
            for i, j in F.match(*M.positions(mov, fix)):
                nm.append(dict(pair=f"{c1}-{c2}", src=M.cat[mov].src_id[i], name=M.cat[mov]["name"][i],
                               partner=M.cat[fix].src_id[j], rule="within 60 arcsec"))
    pd.DataFrame(nm).to_csv("results/near_misses.csv", index=False)
    print(len(nm), "near misses")
