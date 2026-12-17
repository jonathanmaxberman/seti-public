# Stage 2b: near-Earth kick search (2026-12-10)

Method frozen in `PREREG_kick.md` (one deviation, logged there before any threshold was set). Code:
`kick.py`, `neo/run_kick.py`, `neo/analyze_kick.py`, `neo/vet.py`. Outputs: `results/kick_summary.json`,
`results/kick_objects.csv`, `results/kick_vetting.json`.

The question: does any near-Earth asteroid's astrometry fit better with one sudden velocity change (a "kick",
as from a deliberate push or an impact) than with a smooth gravity-plus-A2 orbit? Sample: 1200 objects (all
536 Earth-like orbits with n_obs <= 2000, plus a random fill), split 30% calibration / 70% test. Statistic
D' = the largest chi^2 drop from a kick anywhere on a 15-day grid, divided by the null fit's reduced chi^2.
Threshold T = 99th percentile of calibration D' = 141.2.

## Bottom line
**No unexplained kick.** 14 of 836 test objects passed the threshold (8.4 expected). All 14 are explained by
the pre-registered vetting: removing one observatory's data, or the edge apparition, drops each below T.
ZTF (station I41) is involved in 8 of the 14. A kick larger than about 10 cm/s is excluded for 71% of the
test objects, and larger than about 3 cm/s for 28%.

## Gates
| Gate | Rule | Result |
|---|---|---|
| G1 linearity | linear vs integrated 1 cm/s kick within 5% (5 calibration objects) | **pass**: 0.002-0.095% (10 checks) |
| G2 fit success | >= 90% valid null fits | **pass**: 1195/1200 (99.6%); 4 errors, 1 with no grid |

## Is 14 flags an excess?
The pre-registered binomial test gives p = 0.045 (14 against 8.4). That test assumes the calibration 99th
percentile is exact; with only 359 calibration objects it is not. A permutation test (re-drawing the
calibration/test split 10,000 times and recomputing T each time) gives a mean of 10.6 flags, a 5-95% range of
3-21, and **p = 0.29**. The calibration and test D' distributions agree (KS p = 0.98). The permutation test
was chosen after seeing the binomial result, so it is post hoc; it is reported because the binomial ignores
a known source of noise, not to dismiss a result. Either way the vetting explains all 14.

## Vetting (steps in the prereg order; the first step that drops D' below T is the verdict)
| Object | D' | Kick (cm/s) | Verdict |
|---|---|---|---|
| 354663 | 295 | 3.0 | one station: I41 (D' -> 16) |
| 2009 HC | 292 | 6.7 | edge apparition (D' -> 3); Earth-like |
| 523633 | 251 | 7.3 | one station: I41 (D' -> 29) |
| 2012 BC124 | 238 | 4.0 | edge apparition (D' -> 108) |
| 443103 | 213 | 6.0 | one station: I41 (D' -> 29); Earth-like |
| 523664 | 204 | 3.9 | one station: Z80 (D' -> 77) |
| 3554 Amun | 173 | 10.1 | one station: I41 (D' -> 73) or W92 |
| 152637 | 170 | 2.2 | one station: M22 (D' -> 73), 900 or Y84 |
| 441825 | 169 | 3.2 | one station: I41 (D' -> 22) |
| 161989 | 161 | 1.3 | one station: H72 (D' -> 104) or 151 |
| 490581 | 161 | 3.5 | one station: C20 (D' -> 64), C51 or G96 |
| 2062 Aten | 160 | 3.6 | one station: I41 (D' -> 31), H21, 557 or G45 |
| 143649 | 150 | 3.1 | one station: C23 (D' -> 90) and six others, I41 among them; marginal |
| 2018 NE4 | 142 | 9.1 | edge apparition (D' -> 60) |

Steps 3 (close approach) and 4 (natural A1/A3 push) were never needed. The pattern is the main finding:
a real kick would appear in every observatory's data after the kick time, not mostly in one. The strongest
flags lose 85-95% of their D' when ZTF is removed. That points to station-specific systematics in ZTF
astrometry (likely catalogue or timing biases over some seasons), uncorrected here because the fit does
no catalogue debiasing (a stated limitation). Edge-apparition flags fit the expected
mislinkage/old-catalogue pattern.

## Sensitivity (test objects, the 14 flagged excluded)
Injected kicks of 0.01-10 cm/s, 20 trials each; dv90 = the smallest size recovered in >= 90% of trials.
The 14 flagged objects are excluded because their own D' is already above T, so any injection "recovers".

| Group | N | dv90 <= 3 cm/s | dv90 <= 10 cm/s |
|---|---|---|---|
| All | 822 | 27.9% | 70.9% |
| Earth-like | 364 | 30.5% | 70.3% |
| Other | 458 | 25.8% | 71.4% |

The other 29% are not recovered even at 10 cm/s, the largest injected size (short or sparse arcs). For
scale, DART changed Dimorphos's speed around Didymos by a few mm/s, and the pair's speed around the Sun
by far less. So this search could not have seen DART. It is sensitive only to pushes about 10-40 times
DART's local effect, applied to the whole asteroid.

## Limitations
- One kick per object; a continuous or repeated push would look like a smooth A2 term and is not tested.
- No catalogue debiasing or station-specific weighting. This is the likely source of every flag. Adding it
  (e.g. Eggl+ 2020 debiasing, per-station error models) is the first upgrade for any rerun.
- Kicks before the third or after the third-last night are not tested.
- 1200 of about 6500 eligible objects; n_obs <= 2000 excludes the best-observed NEOs.
