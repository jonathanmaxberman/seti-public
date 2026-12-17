# IR-only brightening in nearby main-sequence stars: results (2026-12-10)

Method frozen in `PREREG.md` before the full download (later notes and deviations are at its end). Code:
`fetch_neowise.py` → `build_lc.py` → `search.py` → `vet.py`, then the post-hoc `movblend.py`. Outputs in
`results/`: `summary.json`, `stats.parquet`, `flags.csv`, `injections.csv`, `vetting.csv`, `movblend.csv`,
`survivor_gaia_proxy.csv`, and `survivors/run1_lightcurves.png`.

The question: did any nearby mature main-sequence star brighten at 3.4 and 4.6 µm over 2014-2024 while its
optical light stayed flat? A growing dust or structure swarm would do that.

## Bottom line
**No IR-only brightener.** 149 of 112,139 test stars were flagged (114 expected, permutation p = 0.046).
The pre-registered vetting explains 130 of them. The other 19 survive the pre-registered rules, but each has
a likely ordinary explanation, from checks added after the survivors were seen:
- 10 of the 19 are moving toward an infrared-bright background star 7-10" away. 2 of them meet the 8"
  rule fixed in advance; 8 are just outside it at 8-10". Across all flags, 48% show an approaching
  neighbour within 10", against 3% of control stars.
- 7 bright stars are optically variable (Gaia scatter in the top 1% of controls).
- 2 others are a close blend and an erratic near-saturated star.

So the modest excess of flags is a crowding artifact: nearby stars with high proper motion drifting into
the WISE beam of stars that are faint in Gaia but bright in the infrared. The vetting caught this only
after the fact.

Sensitivity: a 10% brightening in both bands would have been found for 95% of test stars, and a 5% one for
69%. If the post-hoc explanations are accepted, fewer than about 3 in 100,000 nearby main-sequence stars
(95% upper limit) brightened by ≥10% in the IR alone over the decade.

## Gates
| Gate | Rule | Result |
|---|---|---|
| G1 | median visit-to-visit W1 SD, calibration stars, W1 10-11.5, ≤ 1.0% | **pass**: 0.58% |
| G2 | ≥ 80% of main-sequence stars usable (≥ 10 W1 visits) | **pass**: 159,740 / 172,760 = 92.5% |

Download: 177,404 stars, 178 chunks, 1.9 GB, no failures. 3.55 million visits for 171,300 stars.

## Flags
T = 99.9th percentile of the calibration B = 16.9. 149 test stars have B > T. Over 2,000 reshuffles of the
calibration/test split, the mean count is 113.7 and p = 0.046. The excess of about 35 is concentrated where
crowding matters:

| | test stars | flags | 19 survivors |
|---|---|---|---|
| median Galactic \|b\| | 31° | 17° | 12° |
| fraction at dec < -30° | 0.24 | 0.40 | 0.63 |

Flag rate by declination: 0.22% below -30° and 0.09-0.13% elsewhere. The far south holds the inner Galactic
plane and bulge.

## Pre-registered vetting (`vet.py`; the first step that applies is the verdict)
| Step | Flags explained |
|---|---|
| 1 Blend (Gaia DR3 source within 8", G < G★ + 4) | 50 |
| 2 Known variable (VarWISE: 8 lpv, 3 cv, 1 ew; SIMBAD unavailable, see below) | 12 |
| 3 Optical variable (Gaia DR3 VARIABLE flag 20; ZTF g/r tracks the IR 30) | 50 |
| 4 Band or season artifact (W1 and W2 step times differ by > 1 visit) | 18 |
| **Survivors** | **19** |

Rule details that PREREG.md left open (ZTF amplitude test, otype list, radii) are written in `vet.py`'s
header. They were fixed before any flag was vetted. No flag was explained only by a VarWISE 'sn' or 'agn'
label.

Gaps in the vetting as run:
- **SIMBAD was down** at CDS (404) and at the Harvard mirror (timeouts) during the run. Step 2 used VarWISE
  only. Any star SIMBAD would have caught was caught by a later step or is among the survivors.
- **ZTF does not reach the far south.** Most survivors have no ZTF light curve, so step 3 could not test
  them. ASAS-SN would cover them, but its client could not be installed in this session.

## Survivors and post-hoc checks
The survivors' light curves (`results/survivors/run1_lightcurves.png`) mostly show **slow, steady
brightening over the whole decade, not a step**. Two post-hoc checks were then run. Both were fixed before
being applied, and both were run on control stars as well as the flags.

**Moving blends (`movblend.py`).** Using CatWISE2020 sources within 20", the script takes neighbours with
W1 ≤ W1★ + 3. It follows the star's Gaia proper-motion track past them at every NEOWISE visit. Controls:
1,000 random unflagged test stars, and 745 unflagged stars matched to the flags in |b| and W1.

| Neighbour, and how the separation changes over the decade | flags | random | matched |
|---|---|---|---|
| within 8", approaching by ≥ 1" (the rule fixed in advance) | 31.5% | 1.3% | 0.9% |
| within 8", receding by ≥ 1" | 6.0% | 2.0% | 1.9% |
| within 10", approaching by ≥ 0.5" (looser, set after the first table) | 48.3% | 3.0% | 3.0% |
| within 10", receding by ≥ 0.5" | 7.4% | 3.0% | 3.8% |

Approaching is 16-35 times more common among flags than among controls, and approaching outnumbers
receding 5-7 to 1 among flags but not among controls. A real circumstellar brightening would not care
which way the star moves. Light from a neighbour sliding into the 6" WISE beam would.

**Gaia optical scatter.** The proxy is sqrt(n_obs) / (G flux over error), the star's relative G scatter
over 2014-2017. It was compared with the 1,745 control stars in the same G bin. Control 99th percentiles
are 1.6-1.9% for G < 16.

| gidx | Gaia DR3 | G | BP-RP | B | IR step W1/W2 | Gaia scatter, fraction of controls ≥ | IR neighbour, separation 2014→2024 (ΔW1) | Assessment |
|---|---|---|---|---|---|---|---|---|
| 160948 | 5247128354025136128 | 11.5 | 1.44 | 64 | 3/5% | 0.30 | none | not a step: ±10% visit-to-visit scatter in both bands at W1 8.8 (near saturation); artifact |
| 78555 | 3442584757839176320 | 12.2 | 1.84 | 31 | 4/3% | 0.005 | none | optically variable |
| 54196 | 5947851619840272768 | 15.3 | 2.61 | 30 | 15/10% | 0.69 | 9.7"→8.2" (+0.3) | approaching IR neighbour |
| 171600 | 6492132136383171200 | 12.1 | 1.46 | 30 | 4/3% | 0.000 | none | optically variable |
| 2944 | 5592084738372683008 | 14.2 | 2.59 | 30 | 12/9% | 0.65 | 10.6"→9.8" (+0.6) | approaching IR neighbour |
| 2917 | 5578143755560164736 | 17.0 | 3.26 | 27 | 21/15% | 0.38 | 9.6"→8.1" (+0.0) | approaching IR neighbour of equal W1 |
| 163215 | 5308314359372516352 | 15.9 | 2.77 | 27 | 11/5% | 0.32 | 10.2"→8.7" (+0.3) | approaching IR neighbour |
| 123165 | 5839010482758626304 | 14.3 | 2.67 | 25 | 10/8% | 0.68 | 9.1"→6.9" (+0.7) | moving blend (meets the 8" rule) |
| 132412 | 4092990622155744000 | 12.7 | 2.78 | 24 | 5/4% | 0.27 | 2.0"→7.5" (+1.4) | blended early with a neighbour that then separates; blend-driven |
| 153911 | 5223617054503458432 | 12.8 | 1.86 | 24 | 2/1% | 0.010 | none | optically variable |
| 53492 | 5586877245143517184 | 13.8 | 2.48 | 22 | 5/3% | 0.33 | 9.7"→7.3" (+1.2) | moving blend (meets the 8" rule) |
| 119611 | 6901552268993312128 | 15.5 | 2.58 | 22 | 10/7% | 0.79 | 9.9"→8.5" (+0.3) | approaching IR neighbour; ZTF r shows a 1.4% step at the same time (S/N 4) |
| 172713 | 6398892317693610496 | 13.1 | 1.96 | 20 | 3/2% | 0.004 | none | optically variable |
| 80168 | 5649534530154204544 | 16.6 | 3.26 | 20 | 18/12% | 0.79 | 8.9"→8.0" (−0.0) | approaching IR neighbour of equal W1 |
| 133711 | 4128978423601674240 | 17.7 | 4.29 | 19 | 15/9% | 0.04 | 9.2"→8.5" (+0.0) | approaching IR neighbour of equal W1 |
| 135910 | 4185815478176300160 | 13.7 | 2.22 | 18 | 26/19% | 0.82 | 9.3"→8.5" (+0.2) | approaching IR neighbour; change concentrated in 2014-2016 |
| 172723 | 6692446391708546432 | 12.7 | 1.80 | 18 | 4/3% | 0.000 | none | optically variable |
| 167184 | 6647030063193654528 | 12.0 | 1.98 | 18 | 2/1% | 0.010 | none | optically variable |
| 11595 | 2015703094908891776 | 11.3 | 1.47 | 17 | 3/2% | 0.000 | none | optically variable |

The two groups split cleanly:
- **Fainter red stars (G 14-18)** with large steps (5-26%): all 10 have a comparably bright IR neighbour
  closing in at 7-10". 2 meet the 8" rule fixed in advance; the other 8 pass only the looser 10" check.
- **Bright stars (G 11-13)** with small steps (1-4%), and no neighbour, all have Gaia scatter in the top
  1% of controls. They vary optically at about the size of their IR step. These are probably active or
  young stars that the main-sequence cut did not remove.

## Sensitivity and occurrence limit
Injections into every 10th test star (11,214 stars): steps equal in W1 and W2, 20 trials per size. The
table gives the fraction of stars whose A90 (smallest step recovered in ≥ 90% of trials) is at or below
each step size.

| group | N | 2% | 3% | 5% | 10% | 20% |
|---|---|---|---|---|---|---|
| all | 11,214 | 0.07 | 0.36 | 0.69 | 0.95 | 1.00 |
| BP-RP < 1.8 (FGK) | 1,041 | 0.26 | 0.86 | 0.98 | 0.99 | 1.00 |
| 1.8-2.5 (late K, early M) | 2,565 | 0.13 | 0.64 | 0.96 | 0.99 | 1.00 |
| > 2.5 (M) | 7,608 | 0.03 | 0.19 | 0.57 | 0.93 | 1.00 |

The pre-registered limit is 3 / N(A90 ≤ A), and it applies only if no IR-only brightener survives. Under
the pre-registered rules alone, 19 survive, so the formal limit does not apply. If the post-hoc
explanations above are accepted, the 95% upper limits on the fraction of nearby main-sequence stars that
brightened in the IR alone over 2014-2024 are:
- 2.8 × 10⁻⁵ for a brightening of ≥ 10% (N ≈ 106,800);
- 3.9 × 10⁻⁵ for ≥ 5% (N ≈ 77,800);
- 3.3 × 10⁻⁴ for FGK stars only, at ≥ 3% (N ≈ 9,000 of 10,466 test FGK stars).

## Limitations
- Only 3.4 and 4.6 µm. Waste heat cooler than about 300 K is invisible, as is anything that brightens
  only at W3/W4.
- The half-year systematics correction removes drifts shared by many stars in a sky cell, and a few stars'
  slow trends with them.
- Gaia's G < G★ + 4 blend rule misses neighbours that are faint in Gaia but bright in the infrared, and
  so it missed the main source of flags. A rerun should vet blends in the infrared with CatWISE along each
  star's proper-motion track, decided in advance.
- SIMBAD was unavailable, and there is no southern optical light curve (ASAS-SN) for most survivors.
- PREREG.md promised a linear-trend score; it was not implemented. The general variability chi² is in
  `stats.parquet`.
