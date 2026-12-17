# Hephaistos v2, Stage 1 results (2026-12-09)

## Bottom line

The WISE-to-NEOWISE co-motion test finds **no robust fixed contaminant** in any of the 10 published Project Hephaistos Dyson-sphere candidates. It also turns out to be the **wrong tool** for this job. The known contaminants (hot dust-obscured galaxies) are bright at 12–22 µm but faint at 3.4–4.6 µm. That is the only wavelength range where WISE kept observing after 2010. The test can only see a contaminant that supplies roughly 20–40% or more of the W1/W2 light, and that kind of contaminant would already show up in single-epoch W1/W2 offsets.

## What was done

- **Pre-registration:** written before any NEOWISE position was examined (`PREREG.md`, with 3 logged deviations).
- **Data:** about 25 visits per star in 2010–2024, from WISE All-Sky and NEOWISE-R single-exposure detections (IRSA TAP; about 20 MB in total).
- **Controls:** 15 matched Gaia M dwarfs per candidate, all within 3°.
- **Statistic:** lag fraction L, the slope of the centroid residual against the proper motion, divided by |μ|.

## Pre-registered result

| | A | B | C | D | E | F | G | H | I | J |
|---|---|---|---|---|---|---|---|---|---|---|
| proper motion (mas/yr) | 89 | 32 | 44 | 38 | 45 | 24 | 69 | 28 | 16 | 31 |
| L | 0.01 | 0.14 | −0.03 | 0.12 | 0.16 | −0.11 | 0.07 | 0.09 | 0.17 | −0.07 |
| z vs 15 controls | 2.6 | **5.5** | −0.8 | 1.6 | 1.9 | −0.4 | 1.5 | 0.4 | 1.0 | 0.4 |
| f₅₀ (injection) | 0.1 | 0.2 | 0.2 | 0.4 | 0.4 | 0.4 | 0.2 | 0.8 | >0.8 | 0.2 |
| pre-registered verdict | f<0.1 | detected | f<0.2 | uninf. | uninf. | uninf. | f<0.2 | uninf. | uninf. | f<0.2 |

Notes on the table:
- "uninf." means uninformative: f₅₀ > 0.3.
- **f** is the flux fraction in W1/W2, not at 12–22 µm.

## Robustness checks (post hoc, labelled as such)

1. **Dropping the 2010 4- and 3-band epochs:**
   - Why: those epochs include W3/W4 in the joint position fit, and W3/W4 is where the contaminant dominates.
   - Result: B stays at z = 3.4. Leaving out any single visit keeps L between 0.11 and 0.24.
2. **95 extra matched controls each for A and B, from within 8° (`results/extended_controls.csv`):**
   - B: z = 1.4–1.6, with 5–6 of 95 controls at or above B's L (empirical p ≈ 0.06–0.07).
   - A: z = 1.4–1.7.
   - **The "detection" of B does not survive.** The first 13 controls happened to scatter about 3× less than the larger sample (robust SD 0.048 vs 0.13). The f₅₀ values in the table were computed against those small control sets, so they are optimistic, especially for B.

## Interpretation

- **The result agrees with the literature.** Ren et al. 2026 find B and C contaminated through W3 offsets of 2.7″ and 3.8″, which shows up as a W2 offset only for B.
- **A W1/W2 flux fraction of at most a few percent is expected.** A hot dust-obscured galaxy is a W1/W2 dropout, so it contributes almost nothing there.
- **Even the best-case star cannot reach that level.** At the proper motions and brightnesses of these stars, NEOWISE astrometry gives a 1σ precision on L of about 0.02–0.15. Only candidate A has the motion to probe f below about 0.1.
- **The idea should be dropped as a primary test.** The report ranked "WISE→NEOWISE co-motion" as the cleanest discriminator for project 1. That was wrong for W3/W4-excess sources, because no 12–22 µm data exist after 2010.

## What would actually work

- **Per-band positions.** unWISE "unTimely" epochal catalogs separate W1 from W2, but the test would still be insensitive for the reason above.
- **Image-level, not catalog-level, tests at the 2010 epoch.**
  - Ren et al. have already done the W3/W4 offset against the propagated Gaia position.
  - What remains untested: forward-model the AllWISE W3/W4 images as a moving point source plus a fixed source. Use the 2010 Jan–Aug cryogenic coverage, typically two passes about 6 months apart, and Spitzer/AKARI archival 8–24 µm data. Fewer than 6 months gives little motion lever: 0.01–0.04″, below the W3 precision.
- **Deep optical/NIR imaging at the star's 2010 position, now that the star has moved away by 0.3–1.3″.**
  - Legacy Survey DR10, Euclid Q1/DR1 and Pan-STARRS cover this.
  - It is the proper-motion idea used correctly: look for the galaxy where the star used to be.
  - Hot DOGs are faint (r ≳ 23), so only the deepest data help.
- **A scaled re-screen** (project 1's second half) should adopt the Ren et al. diagnostics as hard cuts, not this test.

## Files

- `data/`: candidate list (Gaia IDs verified), controls, raw WISE/NEOWISE pulls
- `scripts/`:
  - `gaia_check.py`
  - `select_controls.py`
  - `neowise_pull.py`
  - `allwise_pull.py`
  - `track_test.py` (the pre-registered analysis)
  - `extended_controls.py`
- `results/`: CSVs and `stage1_summary.png`
