# ETZ injection-recovery (control stars, 2026-12-18; `inject.py`, seed 20261218, 200 injections per line strength)

Unresolved Gaussian lines (FWHM 3 px) injected into one real visit of a random control star, at a random unmasked
wavelength. Recovered = peak within 2 px with FWHM 2-5 px, nccd = 3 and z above the threshold. Single-visit RVS
spectra of faint stars are noisy (per-pixel error about 0.4 of the continuum at G_RVS ~ 13), so the search is only
sensitive to strong lines except in bright stars.

Equivalent width (nm) for 50% recovery at T = 21, by G_RVS (the final run's T was 19.64; `limits_etz.py` recomputes at that value, giving the same table to the precision shown):

| G_RVS | stars injected (share of controls) | EW50 | EW at ~85% |
|---|---|---|---|
| < 9 | ~20 per level | ~0.02 nm | 0.05 nm |
| 9-11 | ~28 | ~0.08 nm | 0.2 nm |
| 11-12.5 | ~42 | ~0.2-0.3 nm | 1 nm |
| > 12.5 | ~103 | ~2 nm | not reached by 2 nm |

Recovery saturates near 85-90% even for strong lines, because about 20% of pixels in a visit were combined from
fewer than 3 CCDs and criterion 2 rejects them. The threshold matters less than brightness: at T = 6 (the repeat
test) the faint-star EW50 is still above 1 nm. Table: `data/inject_controls.csv`.
