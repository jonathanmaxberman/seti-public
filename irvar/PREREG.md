# IR-only brightening in nearby main-sequence stars (NEOWISE W1/W2, 2014-2024)

Frozen 2026-12-10, before any NEOWISE data beyond a 300-star pilot (`data/neowise_pilot300.ecsv`, used only
for throughput and noise level) was downloaded.

## Question
Do any mature main-sequence stars within 100 pc brighten at 3.4 and 4.6 um over 2014-2024 while their optical
light stays flat? That is what a dust or structure swarm growing around a star would do. If none do, how
large a brightening could have been missed, and how rare must such events be?

## Sample
- Gaia Catalogue of Nearby Stars (GCNS, `external.gaiaedr3_gcns_main_1`): gcns_prob > 0.38, wd_prob < 0.2,
  RUWE < 1.4, AllWISE W1 8.5-13.5 (unsaturated, adequate S/N). This gives 177,404 stars (`data/gcns_w1.ecsv`).
- Main-sequence cut, applied before analysis: absolute G within -1.0/+1.5 mag of a main-sequence locus fitted
  to the sample's own colour-magnitude diagram (running median of M_G in BP-RP bins of 0.1 mag). Stars more
  than 1 mag above the locus (pre-main-sequence, unresolved equal-mass binaries are at -0.75) or more than
  1.5 below are excluded.
- Split: 30% calibration, 70% test (numpy default_rng(2028)).

## Light curves
- NEOWISE-R single-exposure source table (`neowiser_p1bs_psd`, IRSA TAP), within 3" + 5.5 yr x proper motion
  of the star's 2019.0 position.
- Per exposure, keep the detection nearest the proper-motion-propagated position, if within 2.0". Quality:
  qual_frame > 0, qi_fact > 0, saa_sep > 5, moon_masked = '00', cc_flags[0:2] = '00', W1 or W2 ph_qual in A/B
  (per band).
- Visits: exposures grouped by gaps > 30 days; a visit needs >= 5 good exposures. Visit value = median
  magnitude; error = 1.253 x SD / sqrt(n).
- Systematics: in each cell of (HEALPix nside 8 sky pixel, calendar half-year, 1-mag W1 bin), the median over
  calibration and test stars of (visit mag - the star's median visit mag) is subtracted, separately per band.
  Cells with fewer than 10 stars use the nside 4 pixel.
- Error floor: visit errors are scaled per band and per 1-mag bin, so that the median reduced chi^2 of a
  constant fit over calibration stars is 1.

## Statistic (per star; needs >= 10 visits in W1)
B = brightening score: the largest step-up, over all split times with >= 3 visits on each side, of
(mean after - mean before) in W1 and W2 jointly. W1 and W2 steps are each divided by their uncertainty and
summed, counting only steps where both bands brighten. Brightening means a negative magnitude change.
Also reported, not used for flags: a linear trend score and a general variability chi^2.

## Threshold and flags
T = 99.9th percentile of B over calibration stars. Test stars with B > T are flagged (~0.1%, ~120 expected).
The population comparison uses a permutation test (reshuffling the split 2000 times), not a binomial
(lesson from the orbit search).

## Vetting (automatic, in order; the first that applies explains the flag)
1. **Blend:** a Gaia DR3 source within 8" with G < G_star + 4.
2. **Known variable or young:** SIMBAD object type in a variable/young/YSO/flare class, or a VarWISE entry with
   a class other than 'unclear'.
3. **Optical tracks IR:** the ZTF g/r light curve (IRSA ZTF DR) or the Gaia DR3 variability flag shows
   variability of comparable or larger amplitude, or the IR step coincides with an optical change.
4. **Band or season artifact:** W1 and W2 step times differ by more than one visit, or the step falls in the
   same half-year as a systematics-cell outlier.
Survivors get a written assessment each and are reported as **IR-only brighteners**.

## Sensitivity and occurrence limit
Inject step brightenings into real test light curves (W1 = W2 amplitude 1, 2, 3, 5, 10, 20%, random step time,
20 trials per star, every 10th test star). A90(star) is the smallest amplitude recovered at >= 90%. Reported:
the distribution of A90 by spectral group (BP-RP < 1.8, 1.8-2.5, > 2.5). If no IR-only brightener survives,
the 95% upper limit on the fraction of stars that brightened by >= A over the ~10-year window is
3 / N(A90 <= A).

## Gates (a failure makes the result exploratory)
- G1: after the systematics correction, the median visit-to-visit scatter of calibration stars in the 10-11.5
  W1 bin is <= 1.0% (pilot: 0.6%).
- G2: >= 80% of main-sequence sample stars yield a usable light curve (>= 10 W1 visits).

Limitations stated in advance: only 3.4 and 4.6 um, so cool (< ~300 K) waste heat is invisible; slow drifts
are partly removed by the half-year systematics correction if many stars share them; no data before 2014.

## Note (2026-12-10, no rule changed)
- Bug fix: the first download attempt failed to write parquet files (astropy's writer rejects string
  columns). Rows are now written through pandas. No query or cut changed.
- Dry run on the first 6 chunks (5,802 stars), to catch crashes before the full run. Only the run time and
  gate values were printed: G1 median W1 SD 0.53% for W1 10-11.5. No B values, threshold or flags were
  looked at. The dry-run outputs were in a scratch folder and are not used.

## Deviations (2026-12-10, after flags were vetted)
1. vet.py fix: the season-outlier check returned NaN for every star (np.median over cells with missing
   offsets); fixed with NaN-safe statistics and vetting rerun. No verdict changed.
2. SIMBAD (CDS and Harvard mirror) was unavailable; step 2 ran on VarWISE only.
3. Post hoc, after seeing the 19 survivors' light curves (slow trends, low Galactic latitude, mostly
   without ZTF coverage): a moving-blend test with CatWISE (`movblend.py`) and a Gaia G scatter proxy,
   each run on flags and on unflagged control stars. Reported separately in RESULTS.md, not as
   pre-registered verdicts.
