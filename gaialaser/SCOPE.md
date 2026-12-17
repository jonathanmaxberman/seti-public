# Laser lines in Gaia DR4 epoch RVS spectra: scope (2026-12-17)

Report item: combines #7 (laser spikes in survey spectra) and #10 (Gaia DR4 epoch data) of
`reports/Untried SETI searches with public data.md`.

## Why this is new

- Gaia DR4 came out on 2 December 2026. For the first time it publishes about 6.9 billion single-visit
  ("epoch") spectra from the Radial Velocity Spectrometer (RVS) for about 296 million stars (DR4 RVS papers,
  arXiv 2612.04042 and 2612.05093).
- Published optical laser searches use ground-based spectra of a few hundred to a few thousand stars: Reines &
  Marcy 2002 (577 stars), Tellis & Marcy (APF, 388 stars), Marcy & Tellis 2024 (Galactic plane), the 2025 HARPS
  archive search (2,821 stars, arXiv 2508.08628). None used Gaia, and searches of web and arXiv turned up no
  RVS technosignature work.
- Gaia is in space, so there are no airglow or telluric lines. The only HARPS candidate turned out to be airglow.

## What the data are (verified in the pilot)

- 846–870 nm, 961 points at 0.025 nm, resolving power about 11 500. A resolution element is about 3 points, so an
  unresolved line is about 0.075 nm wide.
- Each epoch spectrum is the average of up to three CCD spectra taken about 4.4 s apart in one transit (about 13 s
  in total). The CCD spectra themselves are not published. Spectra are normalised to the continuum and put in the
  star's rest frame.
- Retrieval: DataLink `EPOCH_SPECTRUM_RVS`, `data_structure='DATAMODEL_STANDARD'` (astroquery 0.4.12 works).
  Columns: wavelength, flux, flux_error, combined_ccds_used.
- Per-CCD flags are queryable by TAP in `gaiadr4.rvs_transit_description` (`ccd_invalid_reason`,
  `ccd_used_in_combine`, CCD times). Code 62 = "significant spikes and structures that are not emission lines";
  a CCD with code 62 is left out of the epoch spectrum.
- The archive is slow at the moment (ESA notice: performing poorly; maintenance 18 Dec 10:00–12:00 CET).
  Spectra took about 20 s per star (20 stars, 746 files, 6.6 min). TAP flag queries take about 1 min per 400 stars.

## The key design point: two tiers

The pipeline drops any CCD spectrum with spikes (code 62). A laser bright enough to trip that test in all three
CCDs would be removed from the epoch spectra but would still be recorded in the flag table. So:

- **Tier A, flag table (cheap, no spectra).** Find transits where two or three CCDs carry code 62. A cosmic ray or
  CCD defect hits one CCD; a steady source hits all three. Pilot (2,000 stars within 50 pc, 95,379 transits): 230
  transits with code 62, every one on a single CCD; none on two or three. So the background for "two or more" is
  very low.
- **Tier B, epoch spectra (fainter lasers).** In each star's epoch spectra, fit each visit's velocity shift against
  the star's median template, subtract, and run a matched filter for an unresolved emission line. Then require
  that it is unresolved, not at a Ca II triplet core, and not at a wavelength that repeats across unrelated stars
  (instrumental).

## Pilot results (tier B, 20 bright stars within 50 pc, 740 spectra)

- With a fixed template, 64 spectra had peaks above 8σ, 53 of them from one binary (velocity spread 63 km/s)
  leaving residuals beside the Ca lines. Per-visit velocity shifts fix this: above 8σ drops to 2, above 6σ to 15.
- The remaining tail sits mostly on the Ca II triplet cores (849.8, 854.2, 866.2 nm), where active stars truly
  vary. Masking about ±0.3 nm round each core is needed. Even outside the cores the tail is heavier than
  Gaussian (about 1% of spectra above 6σ), so thresholds must come from the data (injection and the
  distribution across stars), not from Gaussian tables.

## Rough sensitivity

- A G_RVS ≈ 9 star gives per-point S/N ≈ 30 in one visit. A 5σ unresolved line then needs an equivalent width of
  about 0.007 nm, or about 2 × 10²¹ W isotropic-equivalent for a Sun-like star.
- Beamed through a 10 m aperture (gain about 5 × 10¹⁴ at 860 nm) that is about 4 MW of continuous laser power,
  aimed at us during a 13 s visit. Similar to the published ground-based searches, but over far more stars and
  about 30–100 visits each.
- It only catches emission between 846 and 870 nm that happens to be on during a visit.

## Sample and volume

- Stars within 50 pc with RVS data: 46,126 (list in `data/stars50pc.csv`). Larger samples later if this works.
- Tier A for all 46k: about 115 TAP queries, about 2 hours, under 100 MB.
- Tier B for all 46k: about 1.7 million spectra. About 10 days serial at the current archive speed, or 2–3 days
  with a few parallel requests if ESA allows. The download is over 10 GB, so ask the user first; process each
  batch and keep only the statistics.
- Pilot stars (`data/test20.csv`, and the first 2,000 rows of `data/stars50pc.csv` used for flags) are excluded
  from the confirmatory sample.

## Confounders to handle

1. Cosmic rays and CCD defects: single-CCD (tier A); in tier B, consistency with the combined_ccds count and a
   repeat-wavelength test across stars.
2. Velocity shifts (binaries): per-visit shift fit, done.
3. Chromospheric variability in the Ca II cores: mask.
4. Neighbouring stars' spectra overlapping (RVS is slitless): use the contamination flags (codes 78 and 81,
   is_contaminated); check a candidate's neighbours in Gaia.
5. Emission-line stars (flares, M dwarfs, Paschen lines in hot stars): the line lists of Paschen and Ca II, and
   a check against the flaring-star and emission tables.
6. Charge-transfer tails after a strong cosmic ray (DR4 paper, Fig. 20): asymmetric shape; test with a line-shape
   fit.

## Files

- `noise_test.py`, `spike_look.py`, `pilot_shift.py`: tier B pilot.
- `harvest_flags.py`: tier A flag harvest (resumable).
- `data/`: pilot downloads and star lists.
