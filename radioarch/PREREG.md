# radioarch: archived radio SETI scans that were ellipsoid-timed or in transit

Written 2026-12-11. Frozen (sha256 in `PREREG.sha256`) before any hit or event table, waterfall or raw radio
data for any cadence was opened. Metadata (the BL Open Data Archive file index: target names, positions,
start times, centre frequencies, file sizes) was harvested before freezing, and the geometry and ephemeris
code was written before freezing; geometry may be run before or after the freeze, because it uses no radio
signal data. The timing criteria below were written before any geometry output was looked at. Later changes go
in "Deviations" with date and reason.

**Disclosure before freezing.** The geometry was run before freezing (no radio signal data involved). Seen: one
secure SN 1987A ellipsoid cadence (HIP109388, GBT S band, 2017-06-01), 3 secure and 7 possible in-transit
cadences, and 0 SN 2023ixf scans (the public archive index ends at MJD 59902 = 2022-11-22, before the SN). After
that first run, the archive header positions were found to be unreliable (next section) and the pointing check
was added; it did not change those counts. No event table had been downloaded or opened.

## Question
Which archived Breakthrough Listen (BL) radio scans observed a star (a) at the moment it sat on the SN 1987A
or SN 2023ixf SETI ellipsoid, or (b) while a known transiting planet (or TESS planet candidate) of that star was
in transit as seen from Earth? Do BL's published event tables show more events (ON-OFF filtered narrowband
signals) in those scans than in matched control scans? Are any events in them "signals of interest" after
vetting? What re-weighted transmitter limits follow?

## Prior work and overlap (checked 2026-12-11)
- The "serendipitous in-transit archival study" mentioned in the survey report is Franz et al. 2022 (AJ 163,
  104; arXiv:2201.00918): BL GBT observations up to 2021 June of TESS TOIs, with ExoFOP ephemerides; 61 TOIs in
  66 cadences were in transit; turboSETI null, no signals of interest. As far as its text says, no ephemeris
  error propagation was done, the screen covered only TESS TOIs (not other confirmed hosts), only GBT, and no
  ellipsoid timing. Their 61 TIC IDs are stored in `data/franz2022_tic.txt` (62 strings; `TIC2865611223` is a
  PDF footnote artefact of TIC 286561122) and overlap with our in-transit list will be reported.
- Dedicated eclipse-timed programmes: Barrett et al. 2025 (27 TESS planets, Parkes, secondary eclipse,
  arXiv:2506.13459); Sheikh et al. 2020 (20 Earth Transit Zone stars, arXiv:2002.06162); MacMahon/Tusay-type
  Kepler transit GBT programme (12 Kepler systems, pre-synchronised).
- Ellipsoid work: optical (TESS, 32 SN 1987A targets, arXiv:2402.11037; Nilipour et al. 2023 Gaia DR3,
  arXiv:2308.00066). Davenport et al. 2023 (RNAAS 7, 120) proposed SN 2023ixf ellipsoid radio monitoring with
  ATA/GBT; no exhaustive archival radio ellipsoid timing is known to us.
New here: an exhaustive screen of the full public BL archive index (GBT and Parkes) for both ellipsoids and for
all confirmed transiting planets plus TESS candidates, with propagated timing errors and controls.

## Data
- BL Open Data Archive file index, harvested through `api/query-files` (regex target `/.`, time-bisected
  windows below the 10,000-row cap, ranges run in parallel): `data/bl_files.csv.gz`. Scans and sessions: `scripts/build_scans.py`
  (rules in its docstring). APF (optical) is excluded. Scan length assumed 300 s (BL standard cadence; the
  index gives no duration; start-time spacing will be checked).
- Gaia DR3 (IRSA TAP `gaia_dr3_source`, MAXREC set; ESA Gaia TAP rejected jobs as overloaded on 2026-12-11) for positions, parallaxes, proper motions, radial velocities.
- NASA Exoplanet Archive `pscomppars` (tran_flag = 1) and `toi` (TFOPWG disposition PC or APC), downloaded
  2026-12-11.
- Event tables: Price et al. 2020 (`lband2019_events.csv`, `sband2019_events.csv`, `pks10cm2019_events.csv`
  from seti.berkeley.edu/listen2019, about 1.3 MB). Enriquez et al. 2017 full hit table is 10.8 GB and its
  candidate table 440 MB; not used (Price et al. 2020 re-processed that L-band sample).
- No raw filterbank/HDF5 data: a single high-resolution product is about 17 GB, so a cadence is ~100 GB,
  far over the 1 GB budget. Matched cadences worth fetching are listed with sizes instead.

## Target matching
- Metadata check made before freezing: the archive's per-file RA/Dec is sometimes not the target position
  (HIP2 is listed at Dec −19.179 in four sessions and at its true −19.499 in a fifth; ~3,300 of ~7,700 HIP
  pointings had no Gaia source within 5"). So target identity comes from the name where possible.
- `HIP<n>` names → Gaia DR3 via `gaiadr3.hipparcos2_best_neighbour`. Other names → the BL position is
  cone-matched to Gaia DR3 within 30"; Gaia positions are moved to J2000 with their proper motion; the match is
  the brightest source within 5" (ties: nearest). Unmatched targets (galaxies, stars without Gaia astrometry,
  bad coordinates) are counted and not screened.
- Pointing check (`scripts/pointing_check.py`): the offset between the BL header position and the star decides
  whether the star was in the beam. Header RA = Dec = 0 → identity by name. Negative-Dec scans whose header RA
  is right (< 1′) but whose Dec is pulled toward zero: if it matches the sign bug dec = −D + (m/60 + s/3600)
  exactly → header bug, accepted; otherwise "header_dec_unexplained": accepted in the primary analysis but
  flagged, and every result is also given without them. Any other scan counts only if the offset is ≤ 0.5 ×
  FWHM (GBT 12.6′/f_GHz, Parkes 19.7′/f_GHz); otherwise it is excluded.
- Parkes naming: `_S` = source, `_R` = reference (off) pointing, `_B2..B13` = off-axis multibeam beams; `_R`
  and off-axis beams are treated as OFF pointings.
- Transit: the scan's position (Gaia position of the identified star, else the BL header position) within 20"
  of the host position (archive position, or that position moved back 16 yr by its proper motion).

## (a) Ellipsoid timing — `scripts/ellipsoid.py`
- Exact geometry (Seto 2021): T_cross = T_SN + (|R − r_e| + |r_e| − |R|)/c, star moved linearly in 3D from
  J2016.0 to its emission epoch. SN 1987A: RA 83.86675, Dec −69.26974, D = 51.4 ± 1.2 kpc, T_SN = MJD
  46849.316. SN 2023ixf: RA 210.91067, Dec 54.31165, D = 6.85 ± 0.15 Mpc, T_SN = MJD 60082.75.
- σ_T = half of the 16–84% range of 4000 Monte Carlo draws (parallax error ⊕ 0.02 mas systematic; pm errors;
  RV error or 30 km/s if no Gaia RV; SN distance).
- Only stars with parallax_over_error ≥ 5 are screened (else σ_T is uninformative).
- For each scan: ΔT = t_scan − T_cross.
  - **on-ellipsoid, secure:** |ΔT| ≤ 2σ_T and σ_T ≤ 30 d;
  - **on-ellipsoid, possible:** |ΔT| ≤ 2σ_T and 30 d < σ_T ≤ 1 yr;
  - **unconstrained:** σ_T > 1 yr (never counted);
  - **off-ellipsoid:** otherwise.
  A floor of ±1 d is added to 2σ_T (i.e., |ΔT| ≤ max(2σ_T, 1 d)) because a transmitter timed to the crossing
  cannot be expected to be sub-day precise and Earth-orbit light-time terms are ~8 min.
- Reported for every Gaia-matched scan: T_cross, σ_T, ΔT, class; and the nearest-future crossing per target.

## (b) Transit timing — `scripts/transit.py`
- Scan midpoint (start + 150 s), UTC → BJD_TDB at the telescope toward the target (astropy).
- n = round((t − T0)/P), T_n = T0 + nP, σ_n = √(σ_T0² + n²σ_P²), symmetrised archive errors; duration D from
  the archive (pscomppars pl_trandur; TOI pl_trandurh); if missing, D = (P/π)(R*/a).
- **secure in transit:** |t − T_n| ≤ D/2 − 2σ_n and σ_n ≤ D/4.
- **possible:** |t − T_n| ≤ D/2 + 2σ_n and not secure.
- **no_error:** formally in transit but P or T0 error missing (listed, not counted as secure).
- P(in transit) also reported. Results are given separately for confirmed planets and for TOI candidates.
- **Earth Transit Zone flag:** ecliptic latitude |β| ≤ 0.2665° (R_sun/1 AU); also the wider ±(0.2665° +
  0.5°) "near-ETZ" band is listed for context. This is time-independent, so it is a target flag.

## Matched controls
- Unit of comparison: the ON cadence (session × target × band), i.e., the scans in which a target was the A of
  an ABACAD cadence, because events require ON-OFF filtering.
- A cadence is **test** if any of its ON scans is secure (primary) or secure-or-possible (secondary) for
  ellipsoid or transit.
- **Controls, primary:** for transits, cadences of the same host and band whose ON scans are all "out" with
  P(in transit) < 0.01. For ellipsoid, cadences of the same star and band with |ΔT| > 5σ_T and > 30 d.
- **Controls, secondary:** other ON targets of the same session (same telescope, band, night), which share the
  RFI environment.
- If a test target has no same-star control in the event-table coverage, only the session control is used.

## Hit/event re-analysis (after freezing)
1. Download the Price et al. 2020 event tables (~1.3 MB). Map each event to a cadence by target name (HIP
   names normalised, e.g. "HIP 1234" = "HIP1234") and by band; if the table has a time or file-name column,
   also by MJD within 0.1 d; otherwise events are assigned to every cadence of that target and band in the
   Price et al. epoch range and flagged "ambiguous".
2. Statistic: events per cadence in test vs control cadences; one-sided Poisson rate ratio test
   (exact conditional binomial) at α = 0.05, separately for ellipsoid and transit, primary controls first.
   Only the secure-tier test with primary controls is confirmatory (2 tests: ellipsoid, transit;
   Bonferroni α = 0.025 each); everything else is descriptive.
3. Limits: for test targets observed and covered by the event tables with no surviving event,
   EIRP_min = 4π d² S_min with S_min = SNR · SEFD · √(δν/(n_pol τ)) (Jy·Hz; Enriquez et al. 2017 form),
   SNR = 10, δν = 2.79 Hz, n_pol = 2, τ = 300 s, SEFD GBT L 10 Jy, S 12 Jy, C 10 Jy, X 15 Jy,
   Parkes 10 cm 35 Jy. Population limit: with N null targets, fewer than
   1 − 0.05^(1/N) of such targets host a transmitter above max EIRP_min (95%), reported per class.
4. If the event tables do not cover a test cadence (e.g., post-2019 data, C/X band), the cadence is listed as
   "needs raw re-analysis" with the sizes of its high-resolution products; no limit is claimed for it.

## Vetting of any event in a test cadence (written note for every one)
In order; the first applicable verdict wins:
1. **RFI band:** within a known allocated or notched band (GBT notch 1200–1341 MHz, 2300–2360 MHz; GPS
   L1/L2/L5 ±10 MHz; GLONASS 1598–1606 MHz; Iridium 1616–1626.5 MHz; ADS-B 1090 ± 5 MHz; Inmarsat/
   satellite downlinks 1525–1559 MHz; 2483.5–2500 MHz Globalstar; 2400–2483.5 ISM).
2. **Archival recurrence:** an event within ±2 kHz with |drift| within 0.5 Hz/s of it occurs in the event
   tables toward ≥ 1 other target not in the same session (BL flowchart step "archival recurrence").
3. **Zero drift:** |drift| < 0.01 Hz/s. A source off Earth should show some Doppler drift, so zero drift is
   the RFI signature; listed as "RFI-like" (not decisive alone).
4. **Survivor:** listed as a signal of interest needing raw-data inspection (waterfall plot from the raw
   cadence), with the cadence files and sizes. No claim beyond "signal of interest".

## What counts as a result
- Main deliverables are the lists (`results/ellipsoid_scans.csv`, `results/transit_scans.csv`, cadences and
  controls) with timing uncertainties, which are new regardless of the event step.
- A significant excess of events in test cadences over controls means the event tables say something
  different about those cadences; vetting then says why. No excess, or no events, is a valid null.

## Outputs
`results/ellipsoid_scans.csv`, `results/transit_scans.csv`, `results/test_cadences.csv`,
`results/control_cadences.csv`, `results/events_vetted.csv`, `results/fetch_list.csv`, `RESULTS.md`.

## Deviations
(none yet)
