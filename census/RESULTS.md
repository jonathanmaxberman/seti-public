# Cross-catalogue census of multi-channel anomalies: results (2026-12-11)

Method frozen in `PREREG.md` before any cross-match; deviations are logged at its end. Code, run from `census/`:
`scripts/build_inputs.py` → `scripts/match.py` → `scripts/vet.py`, plus the exploratory `scripts/control.py`.
Outputs in `results/`: `census_matches.csv` (every match, chance probabilities, verdict, note), `pair_stats.csv`,
`triples.csv`, `null_summary.json`, `near_misses.csv` (diagnostic), `controls.txt` (pipeline checks).

## Bottom line
**No multi-channel signal of interest.** Across 15 pairs of six anomaly channels (5,240 objects in all), the
pre-registered rules found **one** coincidence, against **about 6** expected by chance. No object appears in three
channels (0 observed, 0.009 expected). The one match is UW CMi, a Mira variable listed by Breakthrough Listen as
a "microwave-excess star". It falls inside the error ellipse of an unassociated Fermi source that is flagged as
sitting on an interstellar gas clump. A Planck cold dust clump lies about 6' away, which most likely explains both
anomalies. A second pairing (GRB 060614 with a Hubble "merger" 21" away) appears only at the looser 30"
radius and is a different galaxy in a field Hubble observed because of the GRB.

The anomaly lists barely overlap because they cover different kinds of objects and different parts of the sky:
Kepler stars in one 115 deg² field, Hubble galaxies in small pointings, Galactic-plane gamma-ray ellipses, and a
few dozen dippers. The census is a clean null with low power, not evidence that multi-channel anomalies are rare.

## Inputs (what was and wasn't obtained)
| Code | Channel | Source | Used |
|---|---|---|---|
| E | Curated anomalies (incl. SETI) | BL Exotica (arXiv:2006.11304), Zenodo 5744996 + TeX sample codes | 142 sidereal entries in the Anomaly samples (A or E) |
| K | Kepler light-curve outliers | Giles & Walkowicz 2020, VizieR J/MNRAS/499/524 | 1,439 (rankmed ≤ 1000 or rankmin ≤ 100; 44 without coordinates dropped) |
| H | Hubble image anomalies | AnomalyMatch (arXiv:2505.03508), Zenodo 15401617 | 1,176 (the public table; the paper quotes "~1,400" including development-stage finds) |
| G | Unassociated gamma-ray sources | 4FGL-DR4, VizieR IX/72 | 2,407 with 95% ellipses (median semi-major axis 5.8') |
| D | Optical dippers | ZTF (arXiv:2508.03964, **40 of 81**), ASAS-SN big dippers (arXiv:2507.19594, 11), NSVS slow dippers (arXiv:2111.01208, 15) | 66 |
| I | Mid-IR excess | Project Hephaistos A–J (from `../hephaistos_v2`) | 10 |

**Not obtained:**
- *Gaia DR3 stellar-engine acceleration outliers* (arXiv:2608.16060, Huang et al.). The paper exists but reports
  only population limits. It lists no individual sources and says none is interpreted as a technological signal.
- *ZTF dippers, full list:* only the 40 rows printed in the arXiv TeX are used. The full 81-row table is in the
  journal's machine-readable file, which is not on arXiv or VizieR.
- *Schmidt 2019 Paper I* (21 NSVS dippers) was not retrieved.
- CDS (VizieR and SIMBAD) returned 404 all day, so the CfA mirrors were used.

## Pair statistics (primary rules; local-shift null, 2,000 realisations)
| Pair | Rule | N obs | N exp (shift) | N exp (l-rotation) | P(≥1) under null | p_pair |
|---|---|---|---|---|---|---|
| E–G | 95% ellipse | **1** | 0.58 | 0.59 | 0.45 | 0.45 |
| K–G | 95% ellipse | 0 | 3.22 | 6.02 | 0.96 | 1 |
| H–G | 95% ellipse | 0 | 2.12 | 1.99 | 0.88 | 1 |
| G–D | 95% ellipse | 0 | 0.26 | 0.38 | 0.23 | 1 |
| G–I | 95% ellipse | 0 | 0.015 | 0.020 | 0.015 | 1 |
| K–D | 5" | 0 | 0.0005 | 0 | 0.0005 | 1 |
| other 9 point–point pairs (E–K, E–H, E–D, E–I, K–H, K–I, H–D, H–I, D–I) | 5" | 0 | 0 | 0 | 0 | 1 |
| E–H (secondary, 30") | 30" | 1 | 0.000 | – | – | 0.0005 (selection effect, see below) |

The Bonferroni threshold is 0.05/15 = 0.0033, and no pair reaches it. In total 1 match was seen against 6.2
expected. The shortfall comes from K–G (P(N=0) = 0.04) and H–G (0.12). This is not significant after correction,
and it is partly built into the null: it moves each source independently, which removes the clustering of Kepler
stars and Hubble deep-field sources, so it understates how often a clustered list misses every ellipse (PREREG
deviation 2).

## Every match, with vetting
| Object (channel) | Partner (channel) | Separation | p_match (local) | Verdict |
|---|---|---|---|---|
| UW CMi (E, SETI anomaly: Planck microwave-excess star, Lacki 2016) | 4FGL J0745.6+0107c (G) | 6.2' inside a 10.0' × 6.1' ellipse | 4.9 × 10⁻⁴ (98/200,000) | **Rejected: known explanation.** UW CMi is a Mira (GCVS M, P = 344.5 d). The gamma source has the 'c' designation and flag 6: it sits on a gas clump or a defect of the diffuse model. The Planck Galactic cold clump PGCC G218.06+12.60 (11' × 4.6') is about 6' from the star and 7.5' from the gamma position. A cold interstellar cloud explains both the microwave excess (beam contamination) and the gamma-ray excess. The pair-level chance of at least one such hit is 0.45. |
| GRB 060614 (E, non-SETI anomaly: long GRB without supernova) | HSC 4501085524, "merger" (H) | 20.7" (30" secondary radius only) | < 5 × 10⁻⁶ under the shift null, which does not apply here | **Rejected: dependent listing and different object.** HST imaged this field because of the GRB. The GRB host is a faint dwarf at the afterglow position, so the HLA "merger" is a neighbouring galaxy. The shift null moves the GRB off the HST pointing, so its tiny p is meaningless for this pair. |

Both are in `results/census_matches.csv` with SIMBAD (CfA) lookups.

## Pipeline checks (exploratory; `results/controls.txt`)
- All 697 Exotica entries were matched against all 201,266 Kepler targets. This recovers 25 Kepler-field objects at
  < 5" (Boyajian's star, Kepler-444, KOI-54, RR Lyr and others), so positions, epochs and proper motions line up.
- All Exotica entries were matched against all 4FGL sources, including associated ones. This recovers 53 known
  gamma-ray objects (Crab, Geminga, 3C 273, TXS 0506+056, 47 Tuc and others). The ellipse test works.
- **Selection note:** Exotica's three Kepler-field anomalies have Giles–Walkowicz ranks outside the
  pre-registered cut: Boyajian's star (rankmin 1,266), the "impossible" triple KIC 2856960 (rankmed 2,599) and
  Spikey (rankmin 311). The cut, top ~0.7%, was set without tuning; with a top-~1.5% cut these would have been E–K
  matches. All three are dependent listings: Exotica includes them *because* of their Kepler light curves. So a
  looser cut would add known objects, not independent multi-channel ones.
- The near-miss list (`results/near_misses.csv`: 60", or twice the 4FGL ellipse) has 14 entries. These are mostly
  Hubble or Kepler sources in doubled gamma ellipses, plus Exotica GRB/supernova hosts near HLA anomalies, the
  same pointing effect as GRB 060614. None is a primary match.

## Limitations
- **Low power by construction.** The lists are tiny and their footprints barely overlap. At the 5" radius, chance
  gives about zero point–point matches, but a real shared object would also be rare unless two lists target the
  same population. Most pairs (Hubble galaxies vs Kepler stars, for instance) cannot overlap.
- **Incomplete inputs:** 40 of 81 ZTF dippers; no Gaia acceleration list; Exotica anomalies are a curated,
  literature-driven set, so they are often *dependent* on another channel.
- **The null** keeps footprints on scales above 3° but moves sources independently. That understates variance
  for clustered lists, and the local-shift p_match means nothing when one list was pointed at the other's object
  (HST at GRBs).
- **Fermi ellipses** are arcminutes wide, so a gamma "match" with a star is never an identification without a
  counterpart study.
- No radio-SETI hit list, X-ray, or Gaia VARI anomaly list was included. Adding Gaia DR3 VARI or the
  pulsator-timing anomalies (arXiv:2610.31860, citation unverified) would be the obvious next step.
