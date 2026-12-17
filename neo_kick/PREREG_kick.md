# Stage 2b: search for single impulsive delta-v in near-Earth asteroid orbits

Frozen 2026-12-10, before any sample object's astrometry was downloaded. Method development used only
2016 TA56, 2003 RM and 2010 LU108, none of which is in the sample (TA56 has n_obs < 100; RM and LU108 are
removed below if drawn).

## Question
Has any well-observed near-Earth asteroid changed velocity suddenly during its observed arc, beyond what a
smooth natural push (Yarkovsky or outgassing, A2) explains? If none, how small a kick would have been seen?

## Sample
- Pool: `neo/neo_pool.json`, the JPL SBDB query for NEO asteroids with n_obs_used >= 100 and condition code
  <= 1 (6562 objects, 2026-12-10). Objects with n_obs_used > 2000 are dropped (compute).
- Sample: every Earth-like orbit (0.8 <= a <= 1.25 au, e <= 0.3), plus a random draw of other pool objects
  (numpy default_rng(2026)) to make 1200 in total. 2003 RM and 2010 LU108 are excluded.
- Split: random 30% calibration, 70% test (default_rng(2027)), stratified by Earth-like or not.

## Data
- Full-precision JPL elements (sbdb.api, full-prec=1) converted to a barycentric state at the element epoch.
- MPC ADES astrometry (get-obs), slimmed on download to the fields used. Kept: optical, not deprecated,
  observed 1995-01-01 or later, with a known ground station or a geocentric satellite position.
  Weights, light time and observer positions as in `fitorb.py` (PREREG_refit.md).

## Models and statistic
- Null: gravity (DE440 + 16 asteroids, GR) + transverse A2 with g = r^-2, non-linear least squares,
  3.5 sigma rejection.
- Kick: null + dv (3 components) at time tb. The kick's effect is linearized through the state transition
  matrix (`kick.py`); the null parameters are re-solved jointly. tb runs on a 15-day grid between the third
  and the third-last observing night.
- Statistic per object: D' = max over tb of (chi^2_null - chi^2_kick) / (reduced chi^2 of the null fit).

## Threshold and flags
- T = 99th percentile of D' over the calibration objects with a valid fit.
- A test object is flagged if D' > T. About 1% of the test set (~8) is expected by construction.
- **Population result:** the number of flags is compared with the binomial expectation from 1%. An excess
  at p < 0.01 is reported as a population-level excess. It is not a detection until the vetting below.

## Vetting each flagged object (in order; the first that applies explains the flag)
1. **Edge apparition:** the kick splits off only the first or last apparition (season of observation),
   and refitting without that apparition drops D' below T. Possible mislinkage or catalogue bias.
2. **Single station:** removing the observations of one station drops D' below T.
3. **Close approach:** an Earth approach within 0.05 au lies within 30 days of tb (model or timing error).
4. **Natural push:** an A1 or A3 term (added to the null) drops D' below T.
Survivors are reported as **unexplained**, with their kick size and time.

## Gates (reported; a failure makes the result exploratory)
- G1, linearity: for 5 calibration objects, linearized and fully integrated 1 cm/s kicks agree within 5%
  (rms of the difference over rms of the effect). On the development objects it was 0-1.3%.
- G2, fit success: at least 90% of the sample yields a valid null fit (converged, reduced chi^2 < 5, a
  non-empty tb grid). Objects that fail are listed and excluded.

## Sensitivity and upper limit
Injection (linear, into the real weighted residuals, with the null re-solved): sizes 0.01, 0.03, 0.1, 0.3,
1, 3 and 10 cm/s, 20 trials each, random tb on the grid and random direction. For each test object,
dv90 = the smallest size recovered (D' > T) in >= 90% of trials. Reported: the distribution of dv90 for
all test objects and for the Earth-like subset. The upper-limit statement is: no unexplained kick larger
than the object's dv90 in its observed arc, for N objects.

Limitations stated in advance: a single kick only; no catalogue debiasing; kicks before the third or after
the third-last night are not tested; a kick-shaped signal could also come from a mislinked apparition,
which vetting step 1 targets.

## Deviation 1 (2026-12-10, after a test run on the first 18 downloaded objects; no threshold computed)
G1 failed on 4 of the 5 calibration objects: errors of 36-150% between the linearized and integrated kicks.
Two causes, both fixed:
- The fit epoch was the JPL element epoch (2026), at the end of 30-year arcs. It is now moved to the median
  observation time.
- The finite-difference steps for the state transition matrix (1e-7 au, 1e-9 au/d) were non-linear over long
  arcs. They are now 1e-9 au and 1e-11 au/d.
After the fixes, test objects 10563 and 141424 agree to 0.1% and 0%. The 18 test results were deleted and
the full run starts from scratch. D' values from that test run were seen (15 to 200, all objects), but
no threshold was set and no injection was analysed.
