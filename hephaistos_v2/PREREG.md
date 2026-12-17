# Hephaistos v2, Stage 1: pre-registration

Frozen 2026-12-09. Written after the Gaia astrometry pull but **before any NEOWISE position was examined**. Any change after this point goes in the "Deviations" section at the bottom, with its date and reason.

## Question

Is there a fixed (non-moving) mid-IR contaminant blended with the star? It would show up in the W1/W2 centroid track over 2010–2024.

## Sample

The 10 published Project Hephaistos candidates, A–J (`data/candidates.csv`). The Gaia DR3 IDs were verified on 2026-12-09 (`data/gaia_candidates.csv`).

Known status (Ren et al. 2026, arXiv:2607.03619):
- B and C: contaminated.
- G: radio AGN more than 5″ away.
- D and E: background galaxies within about 1″, from JWST (arXiv:2607.09460).

## Model

Let s(t) be the star's position at time t, from the Gaia DR3 position, proper motion and parallax propagated to each exposure's MJD. Let g be the position of a fixed contaminant, and f its fraction of the flux in the band. The blended PSF-fit centroid is then

  c(t) ≈ s(t) + f·(g − s(t)) + frame systematics

so the residual r(t) = c(t) − s(t) = f·(g − s0) − f·μ·(t − t0).

A fixed contaminant therefore produces a residual that drifts **linearly in time, antiparallel to the proper motion**, at a rate of f·|μ|.

## Primary statistic

For each band (W1, W2):

1. Average the single exposures into per-visit means. A visit is a cluster of exposures within 3 days.
2. Weighted least-squares fit of r(t) = a + b·(t − 2017).
3. Project b onto −μ̂. The lag fraction is L = −(b·μ̂)/|μ|. This estimates f, and is 0 under the null hypothesis.

Exposure cuts:
- qual_frame > 0
- cc_flags[band] == '0'
- nb == 1
- saa_sep > 0
- moon_masked[band] == '0'
- the band's magnitude is not null
- only the detection nearest the predicted star position, within 3″

## Null calibration

Matched control M dwarfs are selected before their WISE data are looked at. For each candidate there are up to 15 Gaia DR3 stars within 3° that match on:
- |ΔG| < 0.5
- |Δ(BP−RP)| < 0.3
- parallax between 3 and 8 mas
- proper motion between 10 and 120 mas/yr
- RUWE < 1.4

The controls go through the identical pipeline. Any control later found to have W1−W3 or W1−W4 excess is dropped (AllWISE colours more than 3σ above the control median).

Each candidate's L is compared with its own controls: z = (L − median_ctrl) / (1.4826·MAD_ctrl). An empirical p-value is computed as well.

## Power (injection–recovery)

Fake fixed contaminants are injected into the control tracks: f ∈ {0.05, 0.1, 0.2, 0.4}, with separations of 1–4″ at a random position angle. The pipeline is then rerun to get the detection fraction at z > 3. **This is reported before the candidate results are interpreted.** If the 50% detection threshold f₅₀ is above about 0.3 in W2 for a candidate, the test is declared **uninformative** for that candidate.

## Decision rules

These are fixed in advance.
- **Fixed contaminant detected in band X:** z_X > 3, one-sided, in the lag direction.
- **Consistent with no detectable contaminant:** z < 3 and the injection test shows f₅₀ ≤ 0.3. The result is reported as an upper limit on f.
- **Expected colour of a real red contaminant:** L_W2 ≥ L_W1. A W1-only lag is flagged as a likely systematic.
- **Secondary, descriptive only:** the direction of the constant term a (the mean offset) compared with Ren et al.'s W3 offset direction.
- **Sanity checks, not tests:** the published contaminated cases B and C should show the largest W2 lag if the method has power. If they do not, that points to low power, not absence of contamination.

## What this can't show

- A contaminant that sits within the PSF but has a W1/W2 flux fraction below about f₅₀ is invisible to this test.
- The W3/W4 excess itself was observed only in 2010. No later W3/W4 data exist, because NEOWISE observed W1/W2 only. The test therefore probes the contaminant's 3.4–4.6 µm light, not the 12–22 µm excess.
- A null result is not evidence for a Dyson sphere.

## Deviations

1. **2026-12-09, before any track was examined.** The WISE/NEOWISE single-exposure source tables give one position per detection, fitted jointly across all bands. There are no separate per-band positions. The statistic is therefore L for the joint (SNR-weighted, W1/W2-dominated) centroid. The per-band colour check (L_W2 ≥ L_W1) is dropped from this stage. It needs per-band positions, from unWISE "unTimely" epochal catalogs or from image-level fitting, and is deferred. Exposure cuts are applied to both W1 and W2 flags. The 2010 4-band and 3-band exposures also include W3 (and W4) in the joint fit at low SNR. They are kept, since that is the epoch where the excess was measured.
2. **2026-12-09, before tracks.** Controls with mid-IR excess are excluded using AllWISE `w1mpro−w3mpro` from `allwise_p3as_psd`. A control is excluded if its value exceeds the control median + 3×1.4826×MAD.
3. **2026-12-09, before tracks (clarification).** Control L values are computed by projecting each control's slope onto the **candidate's** μ̂ and dividing by the candidate's |μ|. Each control therefore gives a draw of the null slope noise in the same units as the candidate's L. Injections use the candidate's proper motion. f = 0.8 is added to the injection grid, so f₅₀ can be bracketed above 0.4.
