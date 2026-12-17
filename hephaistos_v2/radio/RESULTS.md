# Candidate A: radio and archive check (2026-12-11, exploratory, not pre-registered)

Candidate A is Gaia DR3 3496509309189181184: an M dwarf at 144 pc with G = 16.0. It moves 89 mas/yr, almost due south. Stage 2 placed its 12 µm excess on the star, within 1.2″.

## JWST has already observed it

JWST programme **7199** (PI E. Zackrisson, the Hephaistos team) obtained MIRI/MRS integral-field spectra of "Object_A" on **2026-07-14**, using all four channels and all three sub-bands.
- The data are exclusive to the team until **2027-07-16**.
- The same programme observed D and E in 2025. Those data are public and are probably the source of the reported galaxies near D and E (not checked).
- The MRS spectrum should settle A. A dusty galaxy would show redshifted PAH or fine-structure lines; warm circumstellar material would not.
- ALMA has no observations of the field. HST and Spitzer have no pointed observations of it.

## Radio

RACS components, from the CASDA TAP service, are offset from the star's position propagated to the epoch of each survey:

| Catalogue | ν (GHz) | S (mJy) | ΔRA, ΔDec (″) | sep (″) | ±(″) |
|---|---|---|---|---|---|
| RACS-low DR1 (2020.3) | 0.89 | 1.75 | −2.1, −2.5 | 3.3 | 1.4 |
| RACS-low2 | 0.89 | 1.86 | −0.5, +0.4 | 0.6 | 0.8 |
| RACS-mid | 1.37 | 1.24 | −1.0, +0.3 | 1.0 | 0.6 |
| RACS-high | 1.66 | 1.45 | +1.1, −1.4 | 1.8 | 0.9 |

Notes on the table:
- The ± column gives catalogue errors only. RACS astrometric systematics are about 0.5–1″ on top of these.
- The 2.5″ offset Ren et al. quote probably comes from the old RACS-low DR1 position.
- The three newer catalogues put the radio source **on the star within about 1″**.
- The source is persistent from 2020 to 2022 at about 1.5 mJy.

**VLASS** quick-look images at 3 GHz with a 2.5″ beam, fitted by `radio_check.py`:
- There is no detection in any of the four epochs, 2018–2026. The brightest pixel within 8″ is under 3σ in each, with rms 130–270 µJy.
- Against RACS-mid, this requires either a steep spectrum (α < −1.5) or emission spread over several arcseconds and resolved out by VLASS. Two RACS fits do give deconvolved sizes of about 10″, but at 7–10σ those sizes are weak evidence.

## Reading

- **Too bright for an M dwarf.** At the star's distance, the radio flux implies L_ν ≈ 4 × 10¹⁶ erg s⁻¹ Hz⁻¹, steady over three years. That is roughly 100× the quiescent emission of active M dwarfs. Not impossible, but unusual.
- **Radio-to-infrared ratio of a star-forming galaxy.** log(S₂₂µm / S₁.₄GHz) = 1.1 (W4 15.8 mJy). The infrared–radio correlation for star-forming galaxies gives q₂₄ ≈ 0.8 ± 0.3, so the ratio is consistent with a star-forming galaxy.
- **Optically invisible apart from the star.** Legacy Survey DR10 shows nothing but the star within 8″. Any galaxy would have to be fainter than r ≈ 24 or sit within about 1″, lost in the star's glare. That is the D configuration, a JWST galaxy 0.6″ away.
- **Overall.** The radio emission independently favours a dusty background galaxy aligned with the star. A Dyson sphere predicts no radio. This is exploratory, and the MRS spectrum will decide.

Files: `vlass_fetch.py` and `vlass[1-4].fits` (2′ cutouts, 0.4 MB), `radio_check.py` → `radio_check.csv`.
