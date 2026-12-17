# Hephaistos v2, Stage 2: where is the excess light? (pre-registration)

Frozen 2026-12-09, before any candidate image was fitted. Deviations go at the bottom, dated.

## Question

In the 2010 cryogenic WISE single exposures, does the W3/W4 excess sit on the star or at a measurable offset from it?

## Why this is new

Ren et al. 2026 (arXiv:2607.03619) measured where the centroid of the *total* light falls in the AllWISE Atlas coadds, which are PSF-convolved. Here each unconvolved single exposure is forward-modelled as two sources:

- the star, at its Gaia DR3 position propagated to the exposure MJD, with flux fixed to its predicted photospheric W3/W4 level;
- a free "excess" point source with its own offset Δ and flux.

The fit solves for **the position of the excess itself**. The total-light centroid dilutes that offset by the excess flux fraction.

## Data

- **Exposures:** WISE All-Sky 4-band (and 3-band, W3 only) Level-1b frames. For each exposure, W1, W3 and W4 `int`/`unc`/`msk` cutouts of 90″ (IRSA IBE).
- **Targets:** candidates A–J; 5 matched controls per candidate (the first 5 from Stage 1 `controls.csv`); and reference stars.
- **Reference stars:** up to 8 per field, within 1.5°, that are bright and isolated. Requirements:
  - AllWISE W3 6.5–8.5, ext_flag = 0, cc_flags = '0000';
  - a Gaia DR3 counterpart;
  - no other AllWISE source within 30″.

## Model, per band b ∈ {W3, W4}

For each frame i:

  data_i = sky_i + F*·PSF_b(x − x*_i) + F_e·PSF_b(x − x*_i − Δ) + noise (unc_i)

- x*_i is the Gaia position at frame i, transformed through the frame WCS.
- PSF_b is an empirical PSF built from the reference stars: 4× oversampled, sub-pixel registered on Gaia positions.
- F* is the photospheric flux. It is predicted from the star's own W1 frame flux times the median W1→W3 (W1→W4) flux ratio of the matched controls that are detected.
- The free parameters are Δ (east, north), F_e (≥ 0) and sky_i.
- Masked pixels (msk ≠ 0 on saturation, glitch or latent bits) are excluded.
- Uncertainties come from bootstrap over frames (500 resamples).

**Primary fit:** W3 and W4 jointly, sharing Δ, with separate F_e. **Secondary:** W3 alone.

## Frame registration

Chosen on the reference stars before any candidate is fitted. The options are the raw L1b WCS, or a per-exposure shift measured from the W1 PSF fit of the target star. The option giving the smaller W3 position scatter for reference stars against Gaia is used for everything. The scatter of reference-star offsets also sets the astrometric floor, σ_sys, which is added in quadrature.

## Validation gates (must pass before candidate results are interpreted)

**G1, injection.**
- Inject a PSF excess into the control stars' real frames:
  - flux at the median candidate excess (W3 SNR about 10);
  - |Δ| ∈ {0, 1, 2, 3}″, random position angle.
- Pass conditions:
  - Δ is recovered with bias below 0.3σ;
  - the pull standard deviation is between 0.75 and 1.33;
  - fewer than 2% of Δ = 0 injections give |Δ|/σ > 3.44, i.e. χ²(2 dof) > 11.8.
- If G1 fails, stop and report.

**G2, controls without injection.** Fitted F_e is consistent with 0: median |F_e/σ| < 1.5.

**G3, external truth.** Neither result is used to tune anything.
- D: the recovered Δ should agree within 2σ (plus σ_sys) with the JWST galaxy at about 1.1″, PA about 36° (arXiv:2607.09460). The position was taken from a summary of that paper's table and is not yet verified.
- C: the recovered Δ should point toward VMC J045603.25−741010.66, which is 3.5″ from the Gaia position (Ren 2026).

G3 is reported as is. A failure means the method cannot localize at that level.

## Decision rule (candidates)

- **"Excess off-star":** joint-fit χ² = Δᵀ C⁻¹ Δ > 11.8 (p < 0.0027, 2 dof), with C including σ_sys.
- **"Excess consistent with the star position":** χ² < 11.8. The report gives the 95% upper limit on |Δ|.
- An excess consistent with the star position does **not** mean it is circumstellar. A background source within the limit is still possible. That limit is converted into a chance-alignment probability using the Hot DOG surface density (about 1 per 31 deg², Ren et al. 2024).

## Deviations

1. 2026-12-09 (before any candidate fit): Injection-recovery fits (G1) use the Δχ² curvature errors, scaled by reduced χ² and with σ_sys added. They do not use a bootstrap, because 500 resamples × 400 injections is not computationally practical. The pull-distribution criterion in G1 therefore tests exactly the errors used for the candidate decision rule.
2. 2026-12-09 (before any candidate fit): The candidate bootstrap uses 200 resamples over exposures instead of 500. It is reported next to the curvature errors, and the larger of the two is used for the decision rule.
3. 2026-12-09 (before any candidate fit): 5 controls per candidate were fitted (50 total), rather than the full 15, to keep the download under about 400 MB (the user is short on disk space).
4. 2026-12-09 (before any candidate fit): Control D_c04 has no AllWISE counterpart, so the photosphere prior cannot be computed for it. It is excluded from G1 and G2, leaving 49 controls.
5. 2026-12-09 (after the first validation run failed G1 and G2; before any candidate fit). Diagnosis on controls only: with no real excess, the free-offset fit drifted to the edge of the ±8″ grid and onto unmodelled neighbours and noise peaks. 71% of controls were "off-star". At Δ=0 with the injected candidate-level excess, 10% gave false positives, and pulls had heavy tails (std 2.4; 1.6 after removing gross failures). Changes:
   (a) **Neighbours modelled.** Every CatWISE2020 source 4–35″ from the star (excluding anything within 4″ of the star at 2010.4 or 2015.4) is fitted as a fixed-position PSF with a free flux per band shared across frames (`fetch_neighbours.py`).
   (b) **Search region ±5″** instead of ±8″. Published contaminant offsets are ≤3.5″.
   (c) **Error calibration on a held-out split.** Controls c00/c02/c04 (calibration half) set an error scale s so that the 95th percentile of |pull| equals 1.96 (floor 1). The curvature covariance is multiplied by s² before σ_sys² is added. G1 is evaluated on controls c01/c03 only (test half), with scaled errors: pull bias < 0.3, robust pull SD 0.75–1.33 at Δ = 1, 2, 3″, and false positives at Δ=0 < 2%. Injections: 1 at Δ=0 (PA is irrelevant there) and 3 random PAs at each of 1, 2, 3″.
   (d) G2 as pre-registered (median |F_e/σ| of controls < 1.5) is still reported, but it is known to be biased upward by maximizing over position. It is therefore treated as diagnostic, not as a stop rule. The photosphere-prior check for the candidates is the F*×0.8/×1.2 sensitivity run.
   If G1 fails again, no candidate positions will be interpreted.
6. 2026-12-09 (after validation run 2; before any candidate fit). G1 failed again, in the conservative direction. The calibration-half scale (s = 1.76) was driven by two fields with reduced χ² ≈ 4 (J_c00, J_c04). On the test half it made the errors too large (robust pull SD 0.77/0.68/0.56 at 1/2/3″; criterion ≥ 0.75). For information only: the *unscaled* errors on the test half met every G1 criterion (robust pull SD 1.30/1.09/0.90, 0/20 false positives at Δ=0). That was observed after the fact, so it is not adopted as the rule. As pre-specified, **candidate positions are not confirmatory**. They are fitted as an exploratory analysis and reported with both scaled (conservative) and unscaled χ², plus field reduced χ². Fields with reduced χ² > 2 are flagged as unreliable. That threshold was set from the two bad control fields, before seeing any candidate. A confirmatory test would need a field-quality cut pre-registered and validated on fresh controls.
