# Hephaistos v2, Stage 2 results: where is the mid-infrared excess? (2026-12-09)

## Bottom line

I fitted each candidate's cryogenic WISE single exposures (W3 12 µm and W4 22 µm, 2010) with a two-source model:
- the star at its Gaia position, carrying its expected photospheric flux;
- a free "excess" source.

The goal was to find where the excess actually sits. The method **failed its pre-registered validation gate in the conservative direction, twice**: once in Stage 2, and again in a confirmatory rerun on 100 fresh controls (Stage 2b, below). So these results are formally **exploratory**. In Stage 2b, however, the **false-positive rate was confirmed on fresh data: 1 of 94 fields**. That is the property an "off-star" claim depends on. The failure is that the error bars are about 25–30% too *large* at 2–3″. Off-star calls are therefore, if anything, understated, and on-star limits are, if anything, too loose. Numbers below use the frozen Stage 2b method. With that caveat:

- **C (known background galaxy):** the excess is **3.7″ off the star** and lands on the known galaxy. This is the external-truth check, and it passed.
- **B:** off the star by about 3.0″ (χ² 32 under the frozen Stage 2b method; threshold 11.8). This agrees with the radio source Ren et al. found 3″ away, so B is most likely a background galaxy.
- **A:** the 22σ excess sits **on the star**, within 1.2″ (95%; χ² off-star 2.9). No unrelated W3 source this bright is expected that close to a given star (chance about 1 × 10⁻⁴). The Legacy Survey's independent deblend also assigns the 12 µm flux to the star. **A is the candidate that survives this test.** The test cannot exclude a galaxy closer than about 1″, however, and D shows such galaxies exist (see the caveats).
- **D and E:** consistent with both the star and an offset of about 1–2″. JWST has already found galaxies within about 1″ of both, so this method cannot settle them and JWST already has.
- **F, G, H, I, J:** too little 12 µm excess to locate (2–3σ; AllWISE agrees: w3snr 2–6), or a broken field (J). No conclusion.

**Update 2026-12-11 (`../radio/RESULTS.md`).**
- JWST programme 7199 (Zackrisson) took MIRI/MRS spectra of A on 2026-07-14. They are proprietary until 2027-07-16.
- A persistent radio source of about 1.5 mJy (RACS, 0.9–1.7 GHz) sits on the star within about 1″. VLASS does not detect it at 3 GHz.
- The radio-to-22 µm ratio matches the star-forming-galaxy relation, and the radio power is about 100× an M dwarf's. Together these favour a dusty background galaxy aligned with the star.

**For SETI:** one candidate (A) still has a strong 12 µm excess centred on the star at WISE resolution. It is the only Hephaistos candidate left that this method can neither assign to a background galaxy nor call uninformative. The next step is resolved imaging (JWST/MIRI or ALMA), not more WISE analysis.

![summary](results/stage2_summary.png)

## Stage 2b: confirmatory rerun on fresh controls

Everything was frozen in `PREREG_2b.md` before any fresh data were downloaded:
- a field-quality cut (reduced χ² > 2 → unusable), set from Stage 2 controls;
- an error scale s = 1.25, refitted on Stage 2's 44 good control fields;
- the decision rule, unchanged.

The test set was 100 new matched control stars (c05–c14 per candidate, about 155 MB of W3/W4 frames). Of these, 94 fields were usable. Six failed the quality cut; four were in J's region, where 8 of 15 control fields are bad.

| gate (fresh controls) | required | result | |
|---|---|---|---|
| G1b false positives at Δ=0 (χ² > 11.8) | < 2% | **1/94 = 1.1%** | pass |
| pull bias at 1/2/3″ | \|bias\| < 0.3 | −0.02 / 0.08 / −0.01 | pass |
| robust pull SD at 1/2/3″ | 0.75–1.33 | 0.78 / **0.72 / 0.70** | fail at 2″, 3″ (errors too large) |
| plain pull SD at 1/2/3″ (not a gate) | n/a | 0.96 / 0.91 / 0.97 | n/a |
| \|pull\| > 3 | n/a | about 1% | n/a |

Under the frozen rule, **G1 failed, so Stage 2 stays exploratory, and the method will not be changed again.** The failure is mild and conservative. The core of the pull distribution is about 25–30% narrower than the error bars claim, while the tails are about right.

**Candidates under the frozen method** (`results/candidates_2b.csv`). Errors are the larger of the bootstrap and the s-scaled curvature, per axis:

| | A | B | C | D | E | F | G | H | I | J |
|---|---|---|---|---|---|---|---|---|---|---|
| sep (″) | 0.46 | 2.96 | 3.70 | 1.43 | 2.24 | 1.75 | 4.15 | 1.18 | 4.42 | n/a |
| χ² off-star | 2.9 | **32.0** | **58.5** | 6.6 | 2.3 | 1.0 | 1.9 | 0.9 | 2.7 | n/a |
| 95% limit (″) | **1.2** | n/a | n/a | 2.8 | 6.4 | 7.8 | 13.1 | 4.9 | 12.4 | n/a |
| verdict | on star | **off star** | **off star** | consistent | consistent | consistent | consistent | consistent | consistent | unusable |

"Consistent" for D–I means the method cannot reject the star position. For F–I that is because their 12 µm excess is too weak (0–3σ) to locate. For D and E it is because JWST's galaxies (0.6″, about 1″) are closer than WISE can separate.

## Method

- **Data:** 2,000+ WISE L1b single exposures (int/unc/msk) from IRSA, as 90″ cutouts, about 380 MB in total. They cover:
  - 10 candidates;
  - 5 matched Gaia M-dwarf controls per candidate;
  - 8 bright isolated reference stars per field.
- **PSF:** an empirical, 4× oversampled ePSF per band, built from 80 reference stars. W3 positions repeat to 0.17″ per frame; field σ_sys is 0.16″.
- **Model per exposure:** sky + F★·PSF(star) + F_e·PSF(star + Δ) + Σ F_k·PSF(neighbour k).
  - The star is at its Gaia position propagated to the exposure epoch, including parallax.
  - F★ is fixed from AllWISE W1 and the median W1−W3/W1−W4 colour of bright nearby M dwarfs. This is needed because star and excess are degenerate at small Δ.
  - CatWISE2020 neighbours 4–35″ away have free fluxes.
  - Δ is shared by W3 and W4 and searched over ±5″, with sky, F_e and F_k profiled out.
- **Errors:** curvature of the Δχ² surface, scaled by reduced χ², plus σ_sys. They are reported two ways:
  - "conservative": scaled ×1.76 by the pre-registered calibration rule;
  - "unscaled".

## Validation (what failed, and why)

The full log is `PREREG.md` (frozen before any fit), deviations 1–6.

1. **Run 1 (as pre-registered): failed badly.** With no real excess, the free-offset fit drifted to the edge of the ±8″ grid, onto unmodelled neighbours and noise peaks:
   - 71% of controls came out "off-star";
   - with a candidate-strength excess injected *on* the star, 10% were called off-star.
2. **Fix, decided on controls only, before any candidate fit:**
   - model the neighbours;
   - shrink the search to ±5″;
   - calibrate an error scale on half the controls and test on the other half.
3. **Run 2: G1 failed again, in the conservative direction.**
   - The calibration half contained two bad fields (J_c00 and J_c04, reduced χ² ≈ 4). Those set the scale to 1.76, which made the errors too large on the test half: robust pull SD 0.77/0.68/0.56 at 1/2/3″ against a required ≥ 0.75. There were 0 false positives.
   - Observed afterwards and *not* adopted: the unscaled errors on the test half met every criterion (pull SD 1.30/1.09/0.90, 0/20 false positives).
   - **Per the pre-registration, candidate positions are therefore not confirmatory.**
4. **G2** (median control |F_e/σ| < 1.5): 1.78, failed. This statistic is biased upward by maximizing over position, so it is diagnostic only (deviation 5d). The photosphere-prior check is the F★ ×0.8/×1.2 run below.
5. **G3 (external truth):**
   - C: recovered Δ vs. the VMC galaxy, χ² = 2.5 (2 dof). **Pass.**
   - D: recovered Δ vs. the JWST galaxy, χ² = 2.1. Consistent, but also consistent with the star, so uninformative.

## Candidate results (exploratory)

| | W3 excess (σ) | Δ from star (″) | χ² off-star (cons. / unscaled) | 95% limit on sep. (″) | chance src within limit | DR10 forced W1−W3 of star | verdict |
|---|---|---|---|---|---|---|---|
| A | 22 | 0.46 | 2.2 / 4.3 | 1.3 | 1×10⁻⁴ | 2.05 (35σ) | **on star** |
| B | 8 | 2.96 | **17.0 / 47.7** | n/a | n/a | 2.67 | **off star**, matches radio 3″ |
| C | 15 | 3.70 | **31.8 / 85.4** | n/a | n/a | no WISE forced phot | **off star**, matches VMC galaxy |
| D | 11 | 1.43 | 4.0 / 11.4 | 3.2 | 6×10⁻⁴ | 3.08 | ambiguous (JWST: galaxy at 0.6″) |
| E | 10 | 2.24 | 3.8 / 11.3 | 5.1 | 2×10⁻³ | 2.60 | ambiguous (JWST: galaxy ~1″) |
| F | 3 | 1.75 | 1.9 / 5.7 | 6.3 | 5×10⁻³ | 0.35 (3.5σ) | too faint to locate |
| G | 2 | 4.15 | 4.7 / 14.5 | 9.1 | 6×10⁻³ | n/a (0.5σ) | too faint to locate |
| H | 3 | 1.18 | 0.5 / 1.4 | 6.4 | 3×10⁻³ | 1.49 (2.7σ) | too faint to locate |
| I | 0 | 4.42 | 17.6 / 52.0 | n/a | n/a | 1.20 (2.8σ) | no W3 excess; offset driven by W4 alone, not interpreted |
| J | 13 | n/a | n/a | n/a | n/a | 0.76 (2.8σ) | field unreliable (reduced χ² 25) |

Notes on the columns:
- "chance src" is the probability that an unrelated AllWISE source at least as bright in W3 falls within the 95% limit. It uses the local density (1–5 × 10⁻⁵ per arcsec², `results/w3_density.csv`).
- Photospheric W1−W3 for these stars is about 0.15–0.32.

**Photosphere sensitivity** (F★ ×0.8 and ×1.2, `results/candidates_fstar*.csv`):
- A, C, D, E, H and I are essentially unchanged.
- B stays off-star: χ² 13.8 and 17.5.
- F and J fail to converge in one variant.

**Bootstrap over exposures** (200 resamples, `results/candidates_bootstrap.csv`). Pre-registered rule (deviation 2): the larger of the bootstrap and conservative curvature errors decides.

| | A | B | C | D | E | F | G | H | I | J |
|---|---|---|---|---|---|---|---|---|---|---|
| bootstrap σ (E, N) ″ | 0.22, 0.31 | 0.49, 0.23 | 0.24, 0.42 | 0.53, 0.42 | 1.70, 0.80 | 2.01, 2.26 | 2.94, 3.64 | 1.25, 1.11 | 2.97, 2.95 | 1.48, 3.12 |
| bootstrap / curvature | 0.85 | 0.68 | 0.61 | 0.76 | 1.28 | 1.35 | 1.69 | 0.61 | 1.80 | n/a |

- **A–D:** the conservative curvature errors are the larger ones, so the verdicts above stand.
- **E–I:** the bootstrap errors are larger, which only weakens results that were already inconclusive.
- **I:** with bootstrap errors its W4-driven offset drops to χ² ≈ 2, so it is not off-star.

## Independent checks

- **Legacy Survey DR10** (`deep_optical.py`): every Tractor source within 15″ of each star's 2010 position, for candidates and the 50 controls.
  - Candidates are no more likely than controls to have an optical neighbour within 3″ (10% vs 8%) or 5″ (40% vs 42%).
  - Tractor's forced unWISE photometry, fitted jointly with the optical neighbours, puts the W3 excess *on the star* for A, B, D and E (W1−W3 = 2.0–3.1, against about 0.37 for controls).
  - This agrees with our fit for A. It disagrees for B, because Tractor only models sources it sees in the optical, and B's contaminant is optically invisible.
  - D's JWST galaxy at 0.6″ does not appear in DR10 either.
- **Spitzer SEIP:** none of the 10 candidates is in the catalogue.
- **AKARI:** too shallow (about 10× above these mJy fluxes).

## Caveats that matter

1. **Resolution.** The W3 PSF is about 6.5″ FWHM. D's JWST galaxy sits 0.6″ from the star, and this method could not separate it. "On star within 1.3″" for A therefore does **not** exclude a dusty galaxy at < 1″.
2. **The selection effect beats the per-star chance probability.** The 1 × 10⁻⁴ chance for A is per star. Hephaistos screened about 5 million stars, so roughly hundreds of such chance blends are expected in the parent sample. Selecting for "M dwarf with an IR excess" picks out exactly those blends. A centred excess is necessary for a real Dyson-sphere candidate, but nowhere near sufficient.
3. **A's radio counterpart.** Ren et al. report a RACS radio source 2.5″ from A. Our W3 excess is within 1.3″ of the star, which argues against that radio source producing the 12 µm emission. However, RACS positions for faint sources carry arcsecond-level errors, and the epochs differ (A moves 0.09″/yr), so this is suggestive only.
4. **Validation failed.** Under the frozen rules, nothing here is confirmatory. A confirmatory rerun would pre-register a field-quality cut (reduced χ² > 2 → excluded, set here from the controls) and validate on fresh controls. About 100 more control fields would be needed (about 200 MB).

## Files

- Scripts: `select_refs.py`, `photosphere.py`, `fetch_frames.py`, `build_psf.py`, `fetch_neighbours.py`, `fitlib.py`, `fit_targets.py` (validate | candidates | sensitivity | bootstrap), `deep_optical.py`, `make_figure.py`.
- Results in `results/`:
  - `G1_G2.json`, `G1_injection.csv`, `G2_controls.csv`;
  - `candidates*.csv`, `candidate_summary.csv`, `candidates_bootstrap.csv`;
  - `deep_optical*.csv`, `w3_density.csv`;
  - `stage2_summary.png`.
- `cutouts/` (380 MB) can be deleted to free disk space. `fetch_frames.py` rebuilds it.
