# Pre-registration: laser lines in Gaia DR4 epoch RVS spectra (tier A frozen 2026-12-17; tier B draft)

Status: written 2026-12-17 after the pilot described in SCOPE.md. **Tier A is frozen** as of 2026-12-17, before
any flag data beyond the pilot were fetched; the SHA-256 of this file at freezing is in `PREREG_A.sha256`.
Tier B stays a draft until the download is approved; any change to it will be dated below.

## Question

Do any stars within 50 pc show an unresolved emission line between 846 and 870 nm in single Gaia RVS visits
that cannot be explained by known instrumental or astrophysical causes?

Language: anything that passes is a "signal of interest", never a candidate for ET. No claim without
independent re-observation.

## Sample

- Stars with `parallax > 20` in `gaiadr4.gaia_source` joined to `gaiadr4.all_source_rvs` (46,126, list frozen in
  `data/stars50pc.csv`, SHA-256 recorded at freeze).
- Excluded: the 20 tier-B pilot stars and the first 2,000 rows used for the tier-A pilot (they are reported
  separately as pilot).
- Frozen sample file `data/sampleA.csv`: 44,112 stars (SHA-256 6b7a4411…0adf), `data/stars50pc.csv` SHA-256
  d8fca83e…1761.
- Split by `source_id` hash (SHA-256 of the decimal string, mod 10 = 0 → tuning): 4,542 tuning, 39,570 confirmatory. Thresholds and masks may be adjusted on the
  tuning set only, then fixed before the confirmatory set is processed.

## Tier A: flag table

- Data: `gaiadr4.rvs_transit_description` for every sample star.
- Signal of interest: a transit with code 62 on two or more CCDs.
- Expected background: the pilot had 0 of 230 code-62 transits on more than one CCD. If the tuning set shows more
  than 5 such transits per 10,000 stars, tier A is reported as background-limited and its hits are vetted, not
  counted. Nothing else about tier A is tuned.
- Secondary tallies (reported, not signals): transits with code 62 on one CCD only (background rate per star;
  stars with an unusually high count, above the 99.9th percentile of a Poisson with the sample mean, are listed),
  and transits with code 58 (emission lines) in stars not otherwise flagged as emission-line stars.
- A tier A hit is one of: an instrumental artefact, a known astrophysical cause, or unexplained. Only "unexplained
  after all vetting" counts as a signal of interest.
- Vetting for each hit: the published epoch spectrum (if any), the star's other visits, Gaia neighbours within
  30″ (slitless overlap), the CCD timing (a steady source should be present at all three CCD times).

## Tier B: epoch spectra

- Processing per star: per-visit velocity shift against the median template (two iterations, ±40 px search);
  residual; matched filter with a Gaussian of FWHM 3 points; statistic rescaled by each spectrum's robust spread.
- Masks: 20 points at each end; ±0.3 nm round the Ca II triplet cores (849.80, 854.21, 866.21 nm vacuum, to be
  checked against the DR4 line list); Paschen lines in stars hotter than 7,000 K.
- Empirical null: the same statistic on the negated residual (absorption-like spikes). The detection threshold is
  the value above which the negated statistic gives an expected 1 false peak in the confirmatory set.
- A peak passes if all of these hold:
  1. it is above the threshold;
  2. a Gaussian fit gives FWHM 2–5 points (unresolved);
  3. combined_ccds_used = 3 at the peak and the transit has no contamination flag;
  4. no peak above 5 in more than 2 unrelated stars lies within 0.05 nm of it (repeated instrumental wavelength);
  5. the star is not in the DR4 flaring-star or emission-line tables, and the visit is not during a flare
     (epoch photometry check).
- Sensitivity: inject unresolved lines at random wavelengths into 1,000 real spectra of the tuning set, at
  equivalent widths of 0.002–0.05 nm, and report recovery against equivalent width and G_RVS.

## Outputs

- Every signal of interest, with all vetting results and a reason for each rejection.
- Upper limits: equivalent width and laser power (isotropic and through a 10 m aperture) per star, as a table.
- A null result is reported as a result.

## Settled at freezing (2026-12-17)

- Sample: 50 pc only. Extending further would be a new, separately registered run.
- Archive load: one request at a time (no parallel requests), retries with a 20 s pause.
- Tier B download volume is more than 10 GB and needs the user's OK; tier B is not run until then.
