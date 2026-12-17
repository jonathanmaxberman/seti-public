# Stage 2b: confirmatory validation (pre-registration)

Frozen 2026-12-09, before any frame of the fresh controls was downloaded. Deviations go at the bottom, dated.

## Why

Stage 2 (`PREREG.md`, deviations 1–6) failed gate G1 in the conservative direction, so its candidate results are exploratory. Two control fields with reduced χ² ≈ 4 inflated the error scale. Stage 2b fixes every method choice now, using only the Stage 2 control data as training. It then tests those choices on **100 fresh controls** the fitter has never seen.

## Honesty note on the candidates

The candidate fits were already seen in Stage 2. Stage 2b therefore cannot be blind to them. What it can make confirmatory is **the method's calibration**: whether the error bars and the false-positive rate behind the χ² > 11.8 decision are right. The decision rule and thresholds below are the same as in Stage 2 and are not tuned to the candidates. If the fresh-control validation passes, the Stage 2 candidate verdicts are re-reported under the frozen method, as confirmatory statements about position (not about the nature of the source).

## Frozen method (same code as Stage 2, `fitlib.py` / `fit_targets.py` with deviation 5)

- **Model:** W3+W4 two-source fit with shared Δ.
  - CatWISE2020 neighbours 4–35″ from the star are fitted with free fluxes.
  - The search region is ±5″.
  - The photosphere prior comes from AllWISE W1 and the bright-M-dwarf colours.
  - Raw WCS registration.
  - σ_sys = 0.161″.
- **Field-quality cut (new):** a field is **unusable** if the reduced χ² of its own (uninjected) fit is > 2.0. That applies to candidates and controls alike. The threshold was set from Stage 2 controls (the good fields sit at 0.94–1.53; J_c00, J_c04 and J_c01 are at 3.7–4.5).
- **Error scale s (new rule):** the 95th percentile of |pull| / 1.96 (floor 1), computed from **all** Stage 2 injections (both halves, Δ = 0–3″) in fields that pass the quality cut. This is computed once from `results/G1_injection.csv` and stored in `results/err_scale_2b.json` before the fresh data are fitted. Errors are curvature cov × s² + σ_sys².
- **Final error per candidate:** the larger of the bootstrap and the scaled curvature error, per axis (Stage 2 deviation 2).

## Fresh controls

These are controls c05–c14 of each candidate from `data/controls.csv`: Gaia M dwarfs matched in G, BP−RP and proper motion, within 3°, never used in Stage 2. That makes 100 fields. Any field without an AllWISE counterpart or with fewer than 4 usable W3 frames is skipped and reported. Only W3/W4 frames are downloaded.

## Gates on fresh controls (all must pass)

**G1, calibration.** In each usable field:
- one injection at Δ = 0;
- three injections at random position angles at each of 1, 2 and 3″;
- injected brightness equal to the median candidate excess (W3 11.63, W4 8.44 mag).

Pass requires, at each of Δ = 1, 2 and 3″:
- median pull |bias| < 0.3;
- robust pull SD in [0.75, 1.33].

**G1b, false positives.** At Δ=0, the fraction with χ² > 11.8 must be < 2%. With about 95 fields, 0 or 1 false positive passes and 2 or more fails.

**G2 (diagnostic only, as in Stage 2 deviation 5d).** The median |F_e/σ| of uninjected fits is reported but is not a stop rule.

**If G1 or G1b fails:** Stage 2 stays exploratory. No further method changes will be made in this project.

## Decision rule (unchanged)

- χ² = ΔᵀC⁻¹Δ > 11.8 → "excess off-star".
- Otherwise → "consistent with the star", with a 95% upper limit on the separation.
- Candidates in unusable fields → "no result".

## Result (2026-12-09, appended after the run)

- **G1b passed:** 1/94 false positives.
- **G1 failed:** robust pull SD was 0.72 and 0.70 at 2″ and 3″, below the 0.75 floor, meaning the errors are too large.
- Per the rule above, Stage 2 stays exploratory, and no further method changes will be made.
- Candidate verdicts under the frozen method are in `results/candidates_2b.csv`. They are unchanged from Stage 2: B and C off-star; A consistent with the star (95% limit 1.2″); D–I consistent; J unusable.

## Deviations

1. Fetch: 21 of 13,263 files failed after a retry. Those frames are skipped.
