# Cross-catalogue census of objects anomalous in two or more channels

Frozen 2026-12-11, before any cross-match was computed. Input availability was checked and small inputs were
downloaded, but no catalogue was matched against another. Later changes go in "Deviations" at the end, with
date and reason.

Disclosure before freezing: while checking that the Giles & Walkowicz table had the expected columns, I looked up
one object, KIC 8462852 (Boyajian's star): rankmed 10032, rankmin 1266. The Kepler cut below was **not** chosen
to include it, and it does not. No other match-relevant value was looked at.

## Question
Which objects appear in two or more published anomaly lists that use independent observing channels? How many such
coincidences would chance alone produce? Does any coincidence survive a written mundane-explanation review?
"Signals of interest" is the only term used for survivors.

## Channels and inclusion cuts

| Code | Channel | Source | Cut | Epoch of positions |
|---|---|---|---|---|
| E | Curated anomalies (multi-wavelength, incl. SETI) | BL Exotica catalogue (Lacki+ 2021, arXiv:2006.11304), Zenodo 5744996 sidereal CSV; samples from the arXiv TeX table | Samples contain A (non-SETI anomaly) or E (SETI anomaly) | J2000, with the catalogue's proper motions |
| K | Kepler light-curve outliers | Giles & Walkowicz 2020, VizieR J/MNRAS/499/524 table3 | rankmed ≤ 1000 (persistent outliers) **or** rankmin ≤ 100 (extreme in at least one quarter) | KIC, ~J2000 |
| H | Image-morphology anomalies | AnomalyMatch HLA (O'Ryan & Gómez 2025, arXiv:2505.03508), Zenodo 15401617 `DOR_PG+2025_anomalies.csv` | all rows (every row is a classified anomaly) | HST, ~J2010; no proper motion |
| G | Unassociated gamma-ray sources | Fermi 4FGL-DR4, VizieR IX/72 | CLASS1 blank (no association or "unk" class) | n/a |
| D | Optical dimming / dipper stars | (a) Tzanidakis+ 2025 ZTF main-sequence dippers (arXiv:2508.03964): only the rows printed in the arXiv TeX (Table 2 excerpt + contaminant table), since the full 81-row machine-readable table is journal-only; (b) ASAS-SN big dippers (arXiv:2507.19594), "Dippers" section only (eclipsing-binary sections excluded as explained); (c) Schmidt 2022 NSVS slow dippers (arXiv:2111.01208), all 15 | as stated | Gaia J2016 for (a)(b); ~J2000 for (c) |
| I | Mid-IR excess (Dyson-sphere screen) | Project Hephaistos candidates A–J (Suazo+ 2024 and later), Gaia DR3 positions from `../hephaistos_v2/data/candidates.csv` (copied) | all 10 | Gaia J2016 |

Why D and I were added: D covers Boyajian-like dimming, the classic technosignature-adjacent optical anomaly, over a
much larger sky area than Kepler; the three dipper lists measure the same thing, so they are merged into one channel
rather than paired with each other. I is the only published all-sky waste-heat anomaly list.

**Not used** (verified 2026-12-11): the Gaia DR3 stellar-engine search (arXiv:2608.16060, Huang+) exists but
publishes only population limits; it lists no individual sources. The ZTF dipper full table (81) is in the ApJ
machine-readable file, not on arXiv or VizieR (CDS VizieR main site returned 404; the CfA mirror was used).
Schmidt 2019 Paper I (21 dippers) not retrieved.

**Related channels.** K and D are both optical time-domain photometry. A K–D match is reported but flagged
"same-domain" and is not counted as multi-channel.

## Matching
- Point-point pairs (all except G): angular separation ≤ 5". Exotica positions are first propagated with their
  proper motions from J2000 to the partner catalogue's epoch (J2016 for Gaia-based D(a,b) and I, J2010 for H,
  J2000 otherwise). Catalogue positional errors (≤ ~1.5" for Exotica's rounded coordinates, ≤ 1" for the others)
  are well inside 5"; the radius also covers ≤ 0.3"/yr of unmodelled proper motion over 16 yr.
- Pairs with G: the other source must lie inside the 4FGL 95% error ellipse (amaj95, bmin95, PA95).
- Secondary, not used for the corrected test: 30" for pairs involving H or E (extended galaxies).

## Chance-coincidence null
- **Primary (local shift):** in each of 2000 realisations, every source of the catalogue with fewer entries is
  moved by a random offset of 1°-3° at a random position angle (great-circle offset); the other catalogue stays
  fixed. This keeps each catalogue's footprint and Galactic-latitude distribution on scales > 3° (Kepler field,
  ZTF/NSVS declination limits, Galactic plane), while breaking object identity. Matching rules as above.
- **Secondary (Galactic-longitude rotation):** rotate the smaller catalogue by a random Δl in [10°, 350°], keeping b.
  This preserves latitude exactly but not the footprint, so it is reported only as a check.
- Pair statistic: observed number of matched pairs N_obs; null mean N_exp; p_pair = (1 + #{N_null ≥ N_obs}) / 2001.
  Number of pair tests: 15 (6 channels). An excess is significant if p_pair < 0.05/15 = 0.0033.
- Per-match chance probability p_match: the matched source of the smaller catalogue is shifted 2000 times with the
  same offset distribution; p_match is the fraction of shifts that still match any partner source. A match with
  p_match < 0.01 is a **secure association**; otherwise it is **chance-compatible** (still listed and vetted).
- Triples: objects matched in ≥ 3 channels are listed; the expected number comes from the same 2000 realisations,
  shifting every catalogue except the largest independently.

## Vetting (every match, written note)
Each matched object is looked up (SIMBAD if up; otherwise Gaia DR3, VizieR, NED, literature). Verdicts, first
applicable wins:
1. **Chance:** p_match ≥ 0.01 (typical of large Fermi ellipses).
2. **Dependent listing:** one list includes the object because of the other anomaly (e.g. Exotica lists an object
   because of its Kepler dips), so the two channels are not independent.
3. **Same-domain:** K–D only.
4. **Known explanation:** a known object class accounts for both anomalies (e.g. a YSO explains dips and IR excess; a
   blazar or pulsar explains gamma rays and variability), or one anomaly is an artifact.
5. **Survivor = multi-channel signal of interest:** secure, independent, and not explained by one known class.

## What counts as a result
- A pair with p_pair < 0.0033 means the two lists share more objects than chance; the vetting then says why.
- A survivor in step 5 is reported as a multi-channel signal of interest, not as evidence of technology.
- A list of known oddities, or no matches, is a valid null result.

## Outputs
`results/census_matches.csv` (every match, p_match, verdict, note), `results/pair_stats.csv`, `RESULTS.md`.

## Deviations
Logged 2026-12-11.
1. *Before any match was computed (input building):* 44 Kepler entries with KIC IDs ≥ 10^8 (custom apertures, no
   KIC coordinates) were dropped, leaving 1,439 in K. 16 unassociated 4FGL sources without a 95% ellipse (15
   extended templates and J2033.0+3900) were dropped, leaving 2,407 in G. "CLASS1 blank" was applied literally;
   'unk' sources were not included, because they have a named counterpart.
2. *Clarification of the null as run:* each source of the moving catalogue gets its own independent offset. This
   keeps the mean expected count but loses within-catalogue clustering (HST deep fields, the Kepler field), so the
   null variance is too small for H and K pairs. This matters only for the deficits noted in RESULTS.md.
3. *After matching:* p_match was recomputed with 200,000 shifts per matched source, because 2,000 gave zero hits
   for both matches (resolution limit). The conservative (k+1)/(n+1) is reported. Verdicts are unchanged.
4. *After matching, exploratory only:* pipeline positive controls (`scripts/control.py`), a near-miss list
   (`results/near_misses.csv`: 60" or 2x the ellipse), and the Kepler outlier ranks of the Exotica Kepler-field
   anomalies. None of these changes a pre-registered verdict.
5. SIMBAD and VizieR at CDS returned 404 all day. The CfA mirrors were used for both.
