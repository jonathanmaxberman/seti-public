# radioarch: archived Breakthrough Listen scans that were ellipsoid-timed or in transit

Run 2026-12-11. Pre-registration: `PREREG.md`, frozen at 15:58 EST before any event table was downloaded
(sha256 in `PREREG.sha256`, verifies OK). Deviations are listed at the end.

## Bottom line

**Null result. No signals of interest.** I screened every scan in the public Breakthrough Listen (BL) archive
index (GBT and Parkes, 2015-12-30 to 2022-11-19). Only one cadence caught a star on the SN 1987A SETI ellipsoid:
HIP 109388 (GJ 849, 8.8 pc), GBT S band, 2017-06-03. The scan was 4.7 ± 3.5 days before the predicted crossing.
Three cadences were securely in transit: HD 63433 b (GBT L, 2016) and GJ 367 b (Parkes 10 cm, twice in 2017),
both years before these planets were discovered. Seven more cadences were possibly in transit.

BL's published event tables (Price et al. 2020) have **zero events** in the ellipsoid cadence and in all three
secure in-transit cadences. Controls in the same sessions or of the same stars do have events, so there is no
excess (p = 1.0 in both confirmatory tests). The only two events in any test cadence are in a "possible"
HD 219134 c transit cadence, and both are explained: one is GPS L1 interference, the other recurs toward
another star.

Two caveats matter more than the null:

- The archive's header coordinates are often wrong (see Methods). For HIP 109388 the header Dec is 36′ from the
  star, and that offset does not fit the known header bug. So it is not certain the star was in the beam.
- The SN 2023ixf ellipsoid cannot be tested yet, because the public archive ends six months before that
  supernova.

The new, reusable products are:

- the per-scan crossing-time and transit lists with uncertainties;
- a list of 27 BL target stars that cross the SN 1987A ellipsoid in 2027–2031 with ≤ 30-day precision;
- a census of the header-coordinate problems in the archive.

## Key numbers

| quantity | value |
|---|---|
| archive files indexed (API, 13 parallel time ranges) | 859,044 (Parkes 723,237; GBT 131,040; APF 4,767 excluded) |
| radio scans / sessions | 40,881 / 1,256 (GBT 22,097; Parkes 18,784), MJD 57386–59902 |
| ON scans (target appears ≥ 2× in its session; Parkes `_R` and off-axis beams excluded) | 18,207 |
| non-diagnostic scans tied to a Gaia DR3 star | 24,159 of 32,476 (9,724 targets: 5,232 by Hipparcos name, 4,492 by position) |
| scans dropped because the star was outside the beam (pointing check) | 255 (frozen rule also drops 1,087 "header_dec_other", see Deviation 1) |
| ON cadences after the pointing check | 6,041 |
| **SN 1987A ellipsoid:** stars / ON scans with σ_T ≤ 1 yr | 1,116 stars / 8,280 ON scans (median σ_T = 14 d) |
| — secure on-ellipsoid (|ΔT| ≤ 2σ_T, σ_T ≤ 30 d) | **3 ON scans = 1 cadence (HIP 109388)** |
| — possible (30 d < σ_T ≤ 1 yr) | 0 |
| — chance expectation (36 stars with σ_T ≤ 30 d crossing inside the archive span, observing epochs random) | 0.67 cadences |
| **SN 2023ixf ellipsoid** | 0 scans possible (archive ends 2022-11-19; SN seen 2023-05-18) |
| **Transits:** ON scan × planet pairs | 673 (522 ON scans, 53 hosts; 52 confirmed planets, 16 TOI candidates) |
| — secure in transit (|t − T_n| ≤ D/2 − 2σ_n, σ_n ≤ D/4) | **5 ON scans = 3 cadences** (HD 63433 b; GJ 367 b ×2) |
| — possible | 17 ON scans = 7 cadences (GJ 367 b ×2, HD 219134 c, HD 101581 b with TOI-6276.03, KELT-23 A b, Kepler-446 b) |
| — sanity check: expected from duty cycles (Σ D/P, confirmed) vs observed secure+possible | 12.9 vs 19 ON scans (3 ON scans per cadence are correlated, so this is consistent) |
| Earth Transit Zone (|β| ≤ 0.2665°) | 56 Gaia-identified BL stars; 8 have ON cadences (12 cadences, 8 of them covered by the event tables; 2 event groups, both HIP 20917, rate 0.25 vs 1.25 per covered cadence elsewhere) |
| Price et al. 2020 event groups mapped to archive ON cadences | 5,694 of 6,154 (frozen rule); 6,142 (broad rule) |
| events in test cadences | 2, both vetted as explained (below) |

## Methods

The full rules are in `PREREG.md` and the scripts' docstrings. In order, the pipeline was as follows.

1. **Archive index** (`scripts/harvest_bl2.py`, `build_scans.py`). The BL API needs a target name. The regex
   `/.` matches every name, and each query returns at most 10,000 rows, so time windows were bisected until
   they returned fewer.
   - Products of one scan were merged into one scan record.
   - Scans were grouped into sessions (gaps under 30 min).
   - ON means the target appears at least twice in its session (ABACAD at GBT, ABABAB at Parkes).
   - Scan starts are spaced 320–350 s, which fits the assumed 300 s scans.
2. **Target identity** (`gaia_match.py`, `pointing_check.py`). The archive's per-file RA/Dec is often wrong.
   - At negative declination, thousands of scans have exactly the right RA but a wrong Dec.
   - 2,516 scans match the classic sign bug, dec = −D + m/60 + s/3600.
   - 1,587 more have the Dec pulled toward zero by some other amount.
   - 1,087 more have other Dec errors, including sign flips.
   - 286 scans have RA = Dec = 0.

   For that reason, Hipparcos-named targets were identified by name, through Gaia DR3
   `hipparcos2_best_neighbour`. Other names were identified by a 30″ cone on the header position (brightest
   Gaia source within 5″ after moving Gaia positions to J2000). A scan was kept if either:
   - its header position is within half the beam FWHM of the star; or
   - its header shows the RA-right, Dec-wrong pattern. These are accepted under the frozen rule only when the
     Dec is pulled toward zero (sign-bug or "unexplained"). The broad rule also accepts the other Dec errors.

   Scans with offsets that keep neither RA nor Dec (255, mostly GBT C/X band, 1–14′) were excluded. Price et
   al. 2020 treated the Dec-error scans as on-target: their event tables map onto them.
3. **Ellipsoid** (`ellipsoid.py`). This uses exact Seto (2021) geometry:
   T_cross = T_SN + (|R − r_e| + |r_e| − |R|)/c.
   - The star is moved in 3D from J2016 to its emission epoch.
   - Uncertainties come from a 4,000-draw Monte Carlo over parallax (with a 0.02 mas systematic added),
     proper motion, RV (30 km/s if missing) and SN distance.
   - Stars need parallax_over_error ≥ 5.
   - Tested on synthetic geometry: a star at 10 pc opposite SN 1987A gives 65.23 yr = 2d/c.
4. **Transit** (`transit.py`). Ephemerides come from NASA Exoplanet Archive `pscomppars` (tran_flag = 1) and
   from the TOI table (PC/APC).
   - Scan midpoints were converted to BJD_TDB.
   - σ_n = √(σ_T0² + n²σ_P²).
   - Hosts were matched within 20″ of the Gaia position of the identified star.
5. **Cadences and controls** (`classify.py`):
   - Test cadence: an ON cadence that is secure or possible for ellipsoid or transit.
   - Primary control: the same star and band, off-window (|ΔT| > 5σ and > 30 d; or P(in transit) < 0.01).
   - Secondary control: other ON targets in the same session.
6. **Events** (`events.py`). Price et al. 2020 event tables: GBT L/S, MJD 57388–58565; Parkes 10 cm, MJD
   57708–58137.
   - Events were mapped to cadences by target name and the MJD in the file name.
   - Each table row is an event group.
   - Test and control rates were compared with an exact conditional binomial test (one-sided).
   - Every event in a test cadence was vetted with the pre-registered order: RFI band, archival recurrence,
     zero drift, survivor.
7. **Summaries** (`summarize.py`): transit sanity check, near misses, upcoming crossings, ETZ, fetch list.

## Results in detail

### Ellipsoid-timed cadence (SN 1987A)

| target | telescope/band | scan (UTC) | dist | θ from SN | T_cross | ΔT | σ_T | pointing flag | Price events |
|---|---|---|---|---|---|---|---|---|---|
| HIP 109388 (GJ 849) | GBT S | 2017-06-03 11:24 | 8.81 pc | 93.1° | MJD 57912.15 (2017-06-08) | −4.7 d | 3.5 d | header_dec_unexplained (header Dec −4.037 vs star −4.641; RA exact) | 0 (session controls: 38 groups in 9 cadences) |

- **Near misses** (descriptive, ≤ 5σ): there is only one other. HIP 50341, GBT L, 2017-05-26, was −19.4 d (4.0σ)
  from its crossing. It also has an unexplained header Dec. See `results/sn1987a_near_misses.csv`.
- **Upcoming:** 27 BL target stars cross the SN 1987A ellipsoid in 2027–2031 with σ_T ≤ 30 d, all with Gaia RVs.
  They are in `results/sn1987a_upcoming_crossings_2027_2031.csv`. The first ones are:
  - HIP 108782 (10.6 pc), 2027-04-05 ± 8 d;
  - HIP 38931, 2027-05-29 ± 8 d;
  - HIP 25486, 2027-07-10 ± 11 d;
  - HIP 38956 (8.9 pc), 2027-08-08 ± 4 d;
  - HIP 101997, 2027-09-13 ± 8 d;
  - HIP 80459 (6.5 pc), 2028-06-28 ± 2.5 d.

  This list is a by-product: it is a list of epochs, not a prediction of signals.

### In-transit cadences

| planet | host | telescope/band | date | offset from mid-transit | σ_n | duration | class | Price events |
|---|---|---|---|---|---|---|---|---|
| HD 63433 b | HIP 38228 | GBT L | 2016-05-21 | +52 to +75 min (3 ON scans) | 2.6 min | 3.24 h | secure | 0 |
| GJ 367 b | HIP 47780 | Parkes 10 cm | 2017-05-31 | −0.2 to +23 min | 3.8 min | 0.63 h | secure (1 of 3 scans), possible | 0 |
| GJ 367 b | HIP 47780 | Parkes 10 cm | 2017-07-09 | −17 to −6 min | 3.7 min | 0.63 h | secure (1 scan), possible | 0 |
| GJ 367 b | HIP 47780 | Parkes 10 cm | 2017-04-10, 2017-06-28 | | ~3.8–4 min | | possible | 0 |
| HD 219134 c | HIP 114622 | GBT L | 2016-08-22 | −168 to −146 min | 80 min | 1.62 h | possible (P_in ≤ 0.11) | 2 (both explained) |
| HD 101581 b (+ TOI-6276.03) | HIP 56998 | Parkes 10 cm | 2017-10-01 | −39 to −16 min | 195 min | 1.77 h | possible (P_in ≈ 0.21) | 0 |
| KELT-23 A b (= TOI-1165) | TIC 458478250 | GBT S | 2019-11-24 | +78 min (first scan, at egress) | 6.4 min | 2.38 h | possible | not covered |
| Kepler-446 b | KEPLER446B | GBT L | 2018-03-25 | −17 to 0 min | 10 min | 0.65 h | possible | 0 (coverage unclear) |

Confirmatory tests (pre-registered, secure tier, same-star controls):
- **Ellipsoid:** HIP 109388 has no other S-band cadence, so no same-star control exists and the test cannot be
  run. The secondary (same-session) comparison gives 0 vs 38 event groups in 9 cadences, p = 1.0.
- **Transit:** 0 event groups in 3 test cadences vs 1 in 16 same-star control cadences, p = 1.0. The secondary
  comparison has 0 vs 0. The secure+possible tier gives 2 groups in 8 cadences vs 30 in 30 (p = 0.995) or
  vs 16 in 81 session controls (p = 0.49).
- The results are the same under the broad pointing rule (`results/broad/`) and when "unexplained" pointings
  are removed.

### Event vetting (`results/events_vetted.csv`)

| cadence | freq (MHz) | drift (Hz/s) | SNR | verdict |
|---|---|---|---|---|
| HD 219134 c possible (GBT L, 2016-08-22) | 1575.2466 | 0.689 | 24.4 | RFI band (GPS L1) |
| same | 1420.5186 | 3.320 | 13.7 | archival recurrence: event within 2 kHz toward HIP 24813. It also sits on Galactic H I emission (113 kHz above 1420.406 MHz). |

There are no survivors, so there are no signals of interest.

### Limits (`results/limits.csv`)

EIRP_min = 4πd² S_min. S_min uses S/N 10, δν 2.79 Hz, 300 s and both polarisations. "Coverage evidence" means
whether Price et al. processed the session (Deviation 2).

| target | class | EIRP_min | coverage evidence |
|---|---|---|---|
| HIP 109388 | SN 1987A secure | 7.6 × 10¹⁰ W (S band) | strong: 38 event groups in the same session. Pointing unverified. |
| HD 219134 (c possible) | transit possible | 3.5 × 10¹⁰ W (L band) | strong: 18 groups in the session |
| GJ 367 | transit secure | 2.5 × 10¹¹ W (10 cm) | moderate: target is in the Price sample (1 event at another epoch). Parkes events are sparse (60 rows in 966 cadences), so zero is normal. |
| HD 63433 | transit secure | 4.1 × 10¹¹ W (L band) | unknown: 0 groups in its whole 5-cadence session. The session may not have been processed, so no limit is claimed. |
| HD 101581 | transit possible | 4.7 × 10¹¹ W (10 cm) | unknown |
| Kepler-446 | transit possible | n/a (no Gaia distance) | unknown: not a Price sample star |

A population limit, 1 − 0.05^(1/N) with N ≤ 2 secure targets, is ≥ 78%, which is uninformative. I report it
only to show that the archive alone cannot give a useful population constraint.

## Overlap with prior work

- **Franz et al. 2022 (AJ 163, 104; arXiv:2201.00918)** is the serendipitous in-transit archival study the
  report mentioned. They checked BL GBT observations up to 2021 June of TESS TOIs against ExoFOP ephemerides.
  They found 61 TOIs in transit (66 cadences) and no signals of interest.
  - Their text describes no ephemeris-error propagation, no non-TOI hosts, no Parkes data and no ellipsoid timing.
  - Only 3 of their 61 TIC names appear in the public archive index, and only 2 match our host list.
  - KELT-23 A b (TOI-1165) is "possible" here: the first ON scan is at egress, consistent with their listing.
  - TOI-438.01: the public X-band cadence (2019-12-21) is 2.2 days from mid-transit with today's ephemeris. Their
    in-transit cadence is either a different, non-public epoch, or the ephemeris has changed.
  - In the current TOI table, 31 of their 61 TOIs are now false positives or false alarms (28 FP, 3 FA).
  - **None of our 3 secure or 7 possible in-transit cadences are in their sample.** Ours are confirmed planets
    found after the observations (HD 63433 b in 2020, GJ 367 b in 2021) and Parkes data.
- **Eclipse-timed programmes** (Barrett et al. 2025, 27 TESS planets at Parkes, secondary eclipse; Sheikh et al.
  2020, ETZ; the Kepler pre-synchronised GBT programme) are dedicated observations, not archival rescreens. I
  did not compare cadence lists with them.
- **Ellipsoid:** prior work is optical (arXiv:2402.11037 TESS; Nilipour et al. 2023 Gaia DR3) or proposed
  monitoring (Davenport et al. 2023, SN 2023ixf, ATA/GBT). I found no prior archival radio ellipsoid timing. This
  appears to be the first, and it finds that the archive caught one crossing, about what chance scheduling
  predicts (0.67).

## Limitations

- **Header coordinates.** I could not verify pointing for Dec-error scans: the HDF5 headers carry only
  src_raj/src_dej, and az/za are zero. I checked one header directly with a 1.3 MB byte-range read. This
  affects the only ellipsoid cadence. If the GBT really pointed at the header position, HIP 109388 was 36′ away,
  outside the 5.5′ S-band beam.
- **Event-table coverage.** Price et al. cover only GBT L/S 2016-01 to 2019-03 and Parkes 10 cm 2016-11 to
  2018-01. They used S/N ≥ 10, |drift| ≤ 4 Hz/s and their own ON-OFF filter. Zero events cannot be told apart
  from an unprocessed cadence except through other events in the same session.
- **Ephemerides.** I used one solution per planet (pscomppars) and symmetrised errors. TOI ephemerides from
  before about 2019 are mostly too uncertain to propagate (Σ P_in = 0.1 against 3.0 expected from duty cycles).
- **Ellipsoid uncertainty.** σ_T comes from distance only, plus motion. The emission model is the standard
  "transmit at the crossing" one, and I used no duration prior beyond the 1-day floor.
- **Missing stars.** Bright stars without Gaia DR3 astrometry (Hipparcos names with no best neighbour, about
  1,270) fall back to a cone on possibly wrong header positions. Many are therefore not screened.
- **Other logs.** MWA and UCLA SETI logs were not used (time). Only the public BL archive was screened, and
  BL's 2020–2021 TOI programme is mostly absent from it.
- **No raw-data re-analysis** (see the fetch list).

## Cadences worth a raw-data re-inspection (`results/fetch_list.csv`, URLs included)

Each block is the ABACAD/ABABAB set (ON plus interleaved OFF scans). The high-res column is the largest product
per scan, the turboSETI input.

| cadence | target | tel/band | date | class | files | total | high-res |
|---|---|---|---|---|---|---|---|
| 3155 | HIP 109388 | GBT S | 2017-06-03 | SN 1987A secure | 18 | 109.5 GB | 104.5 GB |
| 740 | HIP 38228 (HD 63433 b) | GBT L | 2016-05-21 | transit secure | 18 | 93.0 GB | 86.2 GB |
| 4559 | HIP 47780 (GJ 367 b) | Parkes 10 cm | 2017-05-31 | transit secure | 18 | 111.9 GB | 111.9 GB |
| 4811 | HIP 47780 (GJ 367 b) | Parkes 10 cm | 2017-07-09 | transit secure | 18 | 132.9 GB | 132.9 GB |
| 1189 | HIP 114622 (HD 219134 c) | GBT L | 2016-08-22 | possible | 18 | 100.3 GB | 93.0 GB |
| 1628 | Kepler-446 | GBT L | 2018-03-25 | possible | 27 | 66.0 GB | 62.5 GB |
| 3560 | TIC 458478250 (KELT-23 A b) | GBT S | 2019-11-24 | possible | 18 | 101.5 GB | 93.7 GB |
| 4505 | HIP 47780 (GJ 367 b) | Parkes 10 cm | 2017-04-10 | possible | 18 | 111.8 GB | 111.8 GB |
| 4684 | HIP 47780 (GJ 367 b) | Parkes 10 cm | 2017-06-28 | possible | 18 | 111.7 GB | 111.7 GB |
| 5378 | HIP 56998 (HD 101581 b) | Parkes 10 cm | 2017-10-01 | possible | 18 | 129.8 GB | 129.8 GB |

The total is about 1.07 TB. The four secure cadences alone are about 0.45 TB. Priorities, in order:

1. Cadence 3155. Before fetching it, check with BL whether the GBT pointed at the header position. If it did,
   the cadence is useless for HIP 109388.
2. Cadence 740 (HD 63433), whose event-table coverage is unknown.
3. Cadences 4559 and 4811 (GJ 367 b). A transit of only 0.6 h means a signal that switches on and off with the
   transit could be tested across the ABABAB scans.

The lower-resolution products (.0002.h5, about 0.27 GB per scan, 6 × 0.27 ≈ 1.6 GB per cadence) would allow a
cheaper broadband or pulse check, but not a narrowband turboSETI rerun.

## Deviations from the pre-registration (all 2026-12-11)

1. **Pointing rule broadened, as a sensitivity run.** The frozen rule accepted only Dec errors pulled toward
   zero. Mapping the event tables showed 460 of 6,154 event groups falling on scans that rule excluded
   (e.g. HIP 23296, header Dec 33′ farther from zero). These have the same RA-exact signature, and BL treated
   them as on-target. I added the flag `header_dec_other` and a `broad` run (`RADIOARCH_RULE=broad`,
   `results/broad/`), which maps 6,142 of 6,154 groups. The test-cadence lists and statistics are unchanged.
   Primary results use the frozen rule.
2. **Coverage evidence added.** The frozen rule counts a cadence as covered if it falls in Price et al.'s date
   range. After seeing that some covered sessions have zero events in every cadence, I claim limits only where
   there is evidence the session was processed. This only removes claims; the statistics are as frozen.
3. **Counting unit.** The pre-registration says "events per cadence". The tables' rows are event groups, so I
   counted groups (the Nevent sums are also stored).
4. **Outputs.** PREREG.md's disclosure gives the archive end as 2022-11-22; the correct date is 2022-11-19 (MJD 59902.37). The deviation log is kept here rather than appended to PREREG.md, so that the frozen hash still
   verifies.
5. **Download budget.** Stored data is small (radioarch/ is about 110 MB). But harvesting the archive index
   through the API transferred about 2.9 GB of JSON over the network, at about 600 bytes per row and about
   4.8 M rows. That figure includes a first serial harvest that was stopped and redone in parallel, plus the
   capped 10,000-row queries that had to be bisected. Nothing was written to disk beyond the 8.7 MB compressed
   index. No radio data was downloaded apart from one 1.3 MB header byte-range.

## Files

- `PREREG.md`, `PREREG.sha256`
- `scripts/`: harvest_bl.py (first serial harvester, superseded), harvest_bl2.py, build_scans.py,
  gaia_match.py, pointing_check.py, ellipsoid.py, transit.py, classify.py, events.py, summarize.py
- `data/`:
  - bl_files.csv.gz (archive index);
  - scans.csv; target_keys.csv; targets_gaia.csv; ellipsoid_times.csv;
  - pscomppars_transiting.csv; toi.csv;
  - franz2022_tic.txt;
  - events/ (Price et al. 2020 tables and paper);
  - raw/ (Gaia cone results, Hipparcos best-neighbour table, BL target list);
  - harv/*.log
- `results/`:
  - ellipsoid_scans.csv; transit_scans.csv;
  - cadences.csv; cadences_with_events.csv; test_cadences.csv; control_cadences.csv;
  - events_in_cadences.csv; event_stats.csv; events_vetted.csv; limits.csv;
  - sn1987a_near_misses.csv; sn1987a_upcoming_crossings_2027_2031.csv;
  - etz_targets.csv; etz_cadences.csv;
  - fetch_list.csv;
  - broad/ (sensitivity run);
  - *.log
