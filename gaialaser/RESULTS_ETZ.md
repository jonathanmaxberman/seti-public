# Laser lines in Earth-transit-zone stars, Gaia DR4 epoch RVS spectra: results (2026-12-18)

Pre-registration: `PREREG_ETZ.md`, frozen 2026-12-17 with the threshold rule set on control stars before any target
spectrum was downloaded (hashes in `PREREG_ETZ.sha256`; public commit in seti-public the same day).

## Bottom line

**No signal of interest.** One peak passed the pre-registered criteria 1-4. Vetting shows it comes from a single
corrupted visit, not a source on the sky. No star shows a line at the same wavelength in two or more visits
(0 expected by chance).

## What was searched

- Targets: 1,766 Gaia DR4 stars from the Kaltenegger & Faherty (2021) Earth-transit-zone list (stars within 100 pc
  that could see Earth transit the Sun within ±5,000 years). 1,760 have DR4 epoch RVS spectra; 1,711 had at least 5
  usable visits; 48,858 visit spectra were searched (846-870 nm, R about 11,500).
- Method (`tierB.py`): per-visit velocity shift against the star's median template, residual, Gaussian matched filter
  (FWHM 3 px), statistic rescaled by each spectrum's robust spread; Ca II cores (±0.3 nm) and 45 px at each end masked.
- Criteria: FWHM 2-5 px; all 3 CCDs combined at the peak; z > T; wavelength not shared (±0.05 nm) by 3 or more
  other stars; vetting.
- Threshold: frozen rule T = 5 (r N)^(1/α) with r = 0.005817, α = 4.13 from the control tail; N = 48,858 gives
  **T = 19.64**. The exponential-tail alternative gives 14.04.

## Results (`results_etz.json`, `analyze_etz.py`)

| | count |
|---|---|
| Peaks passing criteria 1-2 (FWHM, 3 CCDs) at z ≥ 4.5 | 720 |
| ... above the exponential threshold (14.04) | 3 |
| ... of those, rejected as instrumental (criterion 4) | 2 |
| Passing criteria 1-4 (z > 19.64) | **1** |
| Between 14.04 and 19.64, not instrumental | 0 |
| Repeats (same star, same wavelength, ≥ 2 visits) | **0** (0 expected from the controls with the same filter) |

### The one passing peak: Gaia DR4 2637062404521452160, visit 110887509767798876, 859.35 nm, z = 75

The star is an M dwarf (Teff about 3,700 K) at 54 pc, G = 13.0, G_RVS = 11.6, high proper motion, flagged VARIABLE;
nearest Gaia neighbour 34″ (outside the 30″ overlap criterion); no per-CCD flags on that transit. In that visit the
flux rises to 8-12 times the continuum over 5 px. The vetting finds it is not a source on the sky:

1. The pipeline's own error for that visit is inflated: median per-pixel error 5.4, against 0.13-0.32 for the star's
   other visits. The search's rescaling by robust spread cancelled that warning (rsd = 0.042).
2. The same visit has other sharp spikes: 857.35 nm (1 px, 7×) and 860.55 nm (2 px, 16×). A real emitter gives one line.
3. No flare signature: Ca II triplet and Paschen lines unchanged in that visit (residuals 0.1-0.4 of the continuum).
4. The other 38 visits are flat at 859.35 nm.

Verdict: **corrupted visit (cosmic-ray or detector event), not astrophysical**. Reason 1 is not in the
pre-registered vetting list; it is reported as a post-hoc vetting step. Across all targets, 84 of 48,858 visits have a
median error more than 5 times their star's typical value, and they hold 2 of the 31 criterion-1-2 peaks above
z = 10 (this one and the instrumental-rejected z = 83 peak in 6306511277712335104). A future run should drop such
visits up front.

## Sensitivity and power limits (`SENSITIVITY_ETZ.md`, `inject.py`, `limits_etz.py`, `results/limits_etz.csv`)

Injection into real control spectra gives 50% recovery at equivalent width 0.02 nm (G_RVS < 9), 0.08 nm (9-11),
0.22 nm (11-12.5) and 1.9 nm (> 12.5). Recovery saturates near 85-90% because about 20% of pixels in a visit were not
combined from all three CCDs.

Converted with f_λ(860 nm) = 9.5 × 10⁻¹² W m⁻² nm⁻¹ × 10^(-0.4 G_RVS) and the ETZ-table distances, for 1,625 stars
(47,061 visits):

- Isotropic-equivalent power for 50% detection in one visit: median 2.9 × 10²¹ W, best 8 × 10¹⁸ W.
- Continuous power through an ideal 10 m transmitter aimed at Earth (gain 1.3 × 10¹⁵): median 2.2 MW,
  10th percentile 0.44 MW, best 6 kW (nearest stars, 2.4-7 pc).
- These apply only to emission between 846 and 870 nm that is on during a visit (about 13 s, 18-45 visits per star
  over 5.5 years), for a line narrower than about 0.1 nm.

## Limits of this result

- One band (846-870 nm) and the visit times Gaia happened to choose.
- Faint stars (most of the list) are constrained only for very strong lines.
- 86 processed stars lack a distance match in the ETZ table, so have no power limit (their search still ran).
- The zero point and ideal-gain assumptions are good to about ±20% and a factor of a few respectively.

## Secondary tally (Earth-atmosphere wavelengths)

Pre-registered as reported-only; with no passing line it is empty.
