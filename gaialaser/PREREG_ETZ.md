# Pre-registration: laser lines in Gaia DR4 RVS spectra of Earth-transit-zone stars (DRAFT 2026-12-17)

Status: FROZEN 2026-12-17. It is frozen (SHA-256 in `PREREG_ETZ.sha256`) after the control stars are processed and before any
target-star spectrum is downloaded. Target spectra are not fetched before then.

## Hypothesis and question

A civilisation that has seen Earth transit the Sun can know Earth's atmosphere holds oxygen and could aim a
laser beacon at it. Stars in the Earth Transit Zone (ETZ) are therefore the best-motivated targets for an
optical beacon. Question: does any ETZ star with DR4 epoch RVS spectra show an unresolved emission line at
846–870 nm in single visits, not explained by known instrumental or astrophysical causes?

Language: "signal of interest", never a candidate for ET. No claim without independent re-observation.

## Targets

- Kaltenegger & Faherty 2021 (arXiv 2107.07936), Table 1 from github.com/jfaherty17/ETZ: 2,034 stars within
  100 pc that see Earth transit within ±5,000 years of 2016 (1,402 now and for some time, 319 future, 313 past).
- Matched to DR4 through `gaiadr4.dr3_neighbourhood` (probable_match): 1,977. With DR4 RVS data: 1,766 stars,
  64,693 transits (`etz/etz_targets.csv`, SHA-256 122b2613…772f). All are confirmatory; none are used for tuning.

## Controls (tuning)

- 300 stars within 50 pc from the tier A tuning split, not ETZ, matched to the targets' G_RVS distribution
  (`etz/controls.csv`, SHA-256 38180560…5a83; random seed 20261217).

## Processing (identical for controls and targets): `tierB.py`

Per-visit velocity shift against the median template, residual, Gaussian matched filter (FWHM 3 px), statistic
rescaled by each spectrum's robust spread, masks of 45 px at each end and ±0.3 nm round the Ca II triplet cores.
Every local maximum above 4.5 is recorded with its Gaussian-fit FWHM and the number of CCDs combined there.

## Pass criteria for a target peak

1. FWHM between 2.0 and 5.0 px. Narrower than 2 px is sharper than the optics can make light (a cosmic ray or
   detector hit averaged in from one CCD). Wider than 5 px is resolved, so not a laser line.
2. combined_ccds_used = 3 at the peak (the source was present in all three CCD exposures).
3. z above the threshold T, defined on the controls: the smallest value such that control peaks passing 1 and 2,
   scaled to the number of target spectra, give an expected 1 false peak among the targets.
   (The pilot showed the mirrored, negative statistic underestimates the positive tail, so it is a diagnostic only.)
4. No control or other-target peak passing 1 and 2 within 0.05 nm of it in 3 or more other stars (instrumental
   wavelength).
5. Not explained after vetting: neighbours within 30″ in Gaia DR4 (slitless overlap), flag codes 78/81 and
   contamination for that transit, the star's DR4 flare and emission-line status, Paschen lines for Teff > 7,000 K.

A star with peaks passing 1–4 at the same wavelength (±0.05 nm) in two or more visits is reported first
regardless of T, as a repeat.

## Sensitivity

Inject unresolved Gaussian lines (FWHM 3 px) into the controls' real spectra at random unmasked wavelengths and
equivalent widths 0.002–0.05 nm; report recovery against equivalent width and G_RVS, and convert to laser
power (isotropic, and through a 10 m aperture) per target star using its distance and spectral type.

## Outputs

All passing peaks with vetting, each rejection with its reason, per-star limits, and a null result if null.

## Secondary tally added before freezing (2026-12-17): Earth's atmosphere as a sender would measure it

Reported only; it changes no pass criterion. A sender in the ETZ can measure Earth's transmission spectrum during
transit and would place a beacon where Earth's atmosphere is clear. For each peak passing criteria 1–2, record
Earth's zenith transmission at its wavelength (standard telluric model, 846–870 nm), and report the distribution
of passing peaks against it. Expected to be nearly flat here: 846–870 nm lies in a clean window between the O₂
A-band (759–770 nm) and the strong H₂O bands (890–990 nm), with only weak water lines. The tally matters more for
any future wider-band search; it is recorded here so the method is fixed in advance.

## Threshold, set from the controls on 2026-12-17, before any target spectrum was downloaded

Controls: 295 stars downloaded, 276 processed (19 skipped by `tierB.py`), 10,314 usable spectra
(`data/controls_tierB.jsonl`). Positive peaks passing criteria 1 and 2: 60 above z = 5. The tail is heavier than the
negative tail (27 against 4 above z = 6), confirming that the mirrored statistic cannot set the threshold.

Criterion 3 cannot be read straight off the controls: the targets will have about 6 times as many spectra, so T lies
beyond the largest control peak (z = 15.96). T is therefore set from a fit to the control tail. Rule, fixed now:

- Model: power law above z = 5, N(>z) = r · N_spec · (z/5)^(-α), maximum likelihood on the 60 control peaks:
  r = 0.005817 per spectrum, α = 4.13 ± 0.53. The power law is used because it is the more conservative of the two
  models tried (an exponential tail, scale 1.6, gives a lower T).
- T = 5 · (r · N_target)^(1/α), where N_target = the number of target spectra `tierB.py` processes (counted after the
  run, before any peak is looked at). For the expected N_target ≈ 66,000, T ≈ 21 (bootstrap 5–95%: 16–30).
- Also reported, not as passes: target peaks passing 1, 2, 4 with z between the exponential-tail threshold
  (5 + 1.6 · ln(r · N_target), about 14.5) and T, so a reader can see what a less conservative choice would add.
- Repeats (same wavelength ±0.05 nm in two or more visits of one star, each passing 1, 2, 4) are reported regardless
  of T, as stated above; with peaks at z > 6 the control stars (3 same-star pairs in 276 stars, a 0.1 nm window over about 19 nm) give about 0.1 chance repeats among the targets; lower-z repeats are listed with their own chance rate.
