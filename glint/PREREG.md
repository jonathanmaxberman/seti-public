# Project 4: Earth's-shadow and nuclear-window test of plate "transients" on APPLAUSE plates — pre-registration

Status: FROZEN 2026-12-11 (see §10 for the hash). Before freezing, only these had been examined:
- plate metadata;
- the 200 pilot plates of §3, all of which lack Earth's shadow and are excluded from every confirmatory statistic.

No source on any shadow plate, and no association between candidates and dates, had been examined.

## 1. Question

Villarroel et al. (2025, PASP 137, 104504) report that single-epoch point-source "transients" on POSS-I red plates (1949-11-19 to 1957-04-28) are deficient inside Earth's umbra at geosynchronous distance. They read this as sunlight glinting off flat objects in high orbit. Bruehl & Villarroel (2025, Sci Rep 15, 34125) report an excess within ±1 day of nuclear tests (RR ≈ 1.45). Watters et al. (2026, arXiv:2601.21946) attribute the transients to emulsion faults and the nuclear link to the observing schedule. Hayes (2026, arXiv:2604.04810) finds no nuclear link in an independent DSS pipeline.

We ask whether the same two signatures appear in an independent plate archive (APPLAUSE DR4: Hamburg, Bamberg, Tartu, Potsdam and others), using the archive's source extraction and artefact classifier plus our own Gaia DR3 check.

Physics caveat, stated in advance: a sub-second glint deposits a fixed fluence. On a plate exposed for T seconds it appears with magnitude m_glint + 2.5 log10(T / dt). These plates reach natmag 11–13; POSS-I reached about 20. A glint therefore has to be roughly 7–9 mag brighter to show here, so a null limits bright glints only. It does not directly refute the POSS-I claim.

## 2. Data

- Archive: APPLAUSE DR4 TAP, queried plate by plate with the user's account token.
- Gaia DR3:
  - a local G < 14 copy (16.8 M stars, `data/gaia_g14`, ESA TAP);
  - the full catalogue through IRSA TAP upload joins.
- Window A (confirmatory): exposure start between 1949-11-19 and 1957-04-28 UTC.
- Window C (descriptive only): 1957-10-04 to 1962-12-31.
- Plate eligibility (`plates.py`), all of which must hold:
  1. a single exposure, with no objective prism;
  2. at least one astrometric solution, and the largest `pixel_scale` among them ≤ 5″/px (see §9, P3);
  3. finite `plate_mag_lim`, and a `phot_calib_curve` exists;
  4. `exptime` > 0;
  5. a real UT start time (not `flag_time` U/M, and not a 00:00:00 placeholder);
  6. finite mid and end Julian dates, with end after start.
- Window A: 3,484 eligible plates before the pilot is removed (3,306 after), 60 of which are shadow plates (as defined in §5). Window C: 4,645 eligible plates.

## 3. Pilot (excluded from confirmatory analysis)

200 eligible Window A plates were drawn at random (seed 20261211) from plates with no umbra in the field at any time (f_geo_umbra = f_mid_umbra = 0). They are used only to debug the cuts; findings P1–P4 are in §9. They are excluded from §6 and §7. They cannot enter §5, since they have no shadow.

## 4. Candidate definition

These steps are applied in order. Steps a–c run on the server (`fetch_sources.py`, `GLINT_SLIM=1`); the rest run locally (`candidates.py`, `xmatch_deep.py`).

a. **Unmatched:** a `source_calib` row with `gaiaedr3_id IS NULL`.

b. **Quality:** `sextractor_flags = 0`, `annular_bin ≤ 8` and `flag_clean = 1`. `model_prediction ≥ 0.8` defines candidates. Rows with `model_prediction < 0.8` are kept 1 in 10 (`MOD(source_id, 10) = 0`) as the artefact control set (§8).

c. **Bright:** natmag_est ≤ min(plate_mag_lim − 1, 12.0).
- natmag_est comes from mag_auto through the plate's final-iteration `phot_calib_curve`, made monotonic.
- On multi-solution plates, a source is assigned to the solution whose footprint contains it, or to the nearest centre if none does.
- Sources beyond the curve's mag_auto range are clamped. This is known to mis-assign faint sources on some plates (§9, P2); step e catches them.

d. **Stage 1 (local):** reject the source if a Gaia DR3 star with G < natmag_est + 2.5 lies within 20″, after propagating positions to epoch 1953.5 (window A) or 1960.0 (window C). Also reject it if a star with G < 6 lies within 10′ (bright-star halos and ghosts).

e. **Stage 2 (IRSA, full Gaia DR3):** reject the source if any Gaia DR3 source with G < natmag_est + 5 lies within 10″, at epoch 2016 with no proper-motion propagation. Stars with large proper motion are already handled at the bright end by step d.

Candidates are the rows that pass a–e with `model_prediction ≥ 0.8`.

Asteroids are not removed for the shadow test. Bright asteroids are sunlit, so near opposition they could only produce an excess inside the umbra, not a deficit.

For the rate tests (§6, §7), plates within 40° of the ecliptic with any candidate are checked with JPL `sb_ident` (V < 13, at mid-exposure). Candidates within 2′ of a predicted asteroid are removed.

## 5. Primary test: umbra deficit at GEO

Geometry (`shadow.py`, validated on the lunar eclipses of 1953-01-29, 2000-01-21 and 2019-01-21):
- Each line of sight from the observatory is followed to the point at geocentric distance 42,164 km.
- That point is classified under a conical solid-Earth shadow (R_E = 6378.137 km, R_sun = 695,700 km), using astropy's Sun position.
- Classifications are made at exposure start, mid and end:
  - **secure umbra:** in the umbra at all three times;
  - **secure sunlit:** outside the penumbra at all three times;
  - anything else is excluded from the statistic.

Shadow plates: eligible Window A plates where ≥ 1% of uniform points over the solution footprints are secure umbra.

Expected fraction f_p, per plate:
- **Primary:** the secure-umbra share, among secure points, of a sensitivity-map sample. The sample is the plate's Gaia-matched `source_calib` rows with `MOD(source_id, 20) = 0`, `annular_bin ≤ 8` and `sextractor_flags = 0`, fetched by `sensmap.py`.
- **Secondary:** the same share computed from uniform footprint points.

Statistic and test:
- N_obs = candidates in secure umbra.
- E = Σ_p n_p f_p, where n_p is the number of secure candidates (umbra plus sunlit) on plate p.
- R = N_obs / E.
- One-sided p-value for a deficit: the exact lower tail of a Poisson-binomial distribution (independent binomials (n_p, f_p), by convolution).
- 95% confidence interval for R: plate-level bootstrap, 10,000 resamples.

Two pre-registered scopes are reported:
- **S-all:** all shadow plates.
- **S-low:** shadow plates with ≤ 50 candidates. Heavily defect-ridden plates dominate S-all, and a few glints per plate would be diluted there.

The headline result is S-low, if it has E ≥ 10; otherwise it is S-all.

Interpretation:
- **Deficit:** the headline scope gives p < 0.01 and R < 0.5.
- **Otherwise:** we report R and its CI, plus the upper limit on the deficit from the injection study (§8).

Sensitivity variants (reported, not headline):
- umbra enlarged by 2% (atmosphere);
- shadow distances of 20,000 km and 80,000 km;
- classification at mid-exposure only;
- `model_prediction ≥ 0.95`;
- natmag_est ≤ plate_mag_lim − 2;
- asteroids removed.

## 6. Secondary test: nuclear-test window

- Test list: `data/nuclear_tests_1949_1957.csv`.
  - Compiled from DOE/NV-209 Rev16 for the US, Wikipedia's Soviet test list and CHRC for the UK. These are the sources Bruehl & Villarroel used.
  - 176 detonations from 1949-11 to 1957-12. Uncertain dates are noted in the file.
- Plates: eligible non-pilot Window A plates.
- A plate is in window if the UT date of its mid-exposure is within ±1 calendar day of any test's UTC date.
- Outcome: candidates per plate, winsorised at the 95th percentile of the per-plate count.
- Strata: observatory × telescope × exptime tercile.
- Statistic: RR = (Σ in-window counts / Σ in-window weights) / (the same for out-of-window plates), computed within each stratum and combined Mantel–Haenszel style. The weight is the plate's count of Gaia-matched stars with natmag < plate_mag_lim − 1, which normalises for depth and field.
- p-value: shift all test dates by a common random offset of ±(5–60) days, 10,000 draws. This keeps the observing schedule and its seasonality.
- 95% confidence interval: plate-level bootstrap.
- Reference effect: RR = 1.45.
- Also reported: the same test with tests restricted to above-ground detonations, and with the 31 date-only Soviet tests dropped.

## 7. Descriptive: Window C against Window A

Candidate rate per normalised plate, with the same strata where they overlap. Described only, not tested.

## 8. Validation and power

- **Injection:**
  - On the real shadow plates, draw positions from the sensitivity map with the observed n_p.
  - Delete a fraction d ∈ {0.25, 0.5, 0.75, 1.0} of the points that fall in secure umbra.
  - Report the power at p < 0.01 for each d, and the 90% upper limit on d if the result is null.
- **Null calibration:**
  - Run the §5 test on the artefact control set (`model_prediction < 0.8`, the 1-in-10 sample) on the same plates.
  - It must give a two-sided p > 0.01. If it does not, the primary test is declared invalid and reported as such.
- **Placebo:** shift every shadow plate's times by +12 h and −12 h and recompute f_p and the candidate classes. R should be consistent with 1. This is reported only, not used as a gate.

## 9. Pilot findings and resulting design changes (all made before the freeze)

- **P1.** APPLAUSE stores natmag = NULL for every source without a Gaia match, so the original cut `natmag < limit` returned nothing.
  - Fix: estimate natmag from mag_auto through `phot_calib_curve`.
  - Check: on matched stars of plate 69692 this reproduces natmag_plate to within 0.001 mag (median), with a scatter of 0.001.
- **P2.** On some plates the curve flattens at its faint end, so faint stars get natmag_est near the curve maximum and pass the brightness cut.
- **P3.** The archive's "unmatched" set is mostly real stars.
  - For 26 of 30 bright unmatched sources on plate 69692 (3.4″ pixels), a Gaia star of similar magnitude lies within 8″.
  - On the Bamberg 34° patrol plates (15″ pixels), the archive's own match radius is 24–72″, and matched stars sit a median 8–49″ from Gaia. Absence from Gaia cannot be established on those plates.
  - Changes: added the pixel-scale cut (≤ 5″), our own two-stage Gaia check (§4 d, e), and the S-low scope.
- **P4.** The fetch was too large in full-column mode (about 5,000 rows per plate). Main run: the quality cuts and the natmag 12.0 cap are applied on the server, and only 1 in 10 artefact rows is kept.

## 10. Freeze

SHA-256 of this file, excluding this line, is recorded in `PREREG.sha256` at the freeze. Any later change is listed below with its date.

### Deviations after freeze

- **D1 (2026-12-11, before any confirmatory source data was examined).** Asteroid identification uses daily JPL Horizons geocentric ephemerides instead of `sb_ident`.
  - **What:** 890 asteroids with H < 10.5 and q < 4 AU, interpolated to mid-exposure. Candidates within 2′ of one predicted at V < 13 are flagged (`horizons_ast.py`, `asteroids.py`).
  - **Why:** `sb_ident`'s second pass returns no objects for 1950s epochs. Its first pass put Ceres about 7° away from Horizons' position on 1954-01-10.
  - **Unchanged:** the 2′ radius and the V < 13 limit. The ecliptic-latitude restriction is dropped, since the full check is now cheap.

- **D2 (2026-12-11, after the confirmatory shadow run).** The pre-registered null calibration failed. The artefact controls gave R = 1.53 against the Gaia-star sensitivity map, so §5 is reported as invalid.
  - A post-hoc analysis (`posthoc_geo.py`) uses the geometric f_p (uniform footprint points), classified at start, mid and end.
  - It is labelled post hoc everywhere it is reported, and the controls and placebos are re-checked under it.
- **D3 (2026-12-11).** Two coding fixes, made before any confirmatory run of the affected code:
  - p-values from the normal approximation are now clipped to [0, 1];
  - the nuclear window had a units bug (nanoseconds read as days), fixed after the pilot dry run.
