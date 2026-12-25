# Stage 2b revision (2026-12-25): response to the C-00100 referee

The frozen analysis (`kick.py`, `neo/run_kick.py`, `results/kick_summary.json`, T = 141.2) is unchanged. This
revision re-tests the vetting and the sensitivity, as the referee asked. Everything here was decided after the
original results were seen, so it is exploratory and labelled so.

New code: `kick_rev.py` (corrected injection, linear vetting, per-station kick vectors), `neo/run_rev.py`
(driver), `neo/fetch_obs_rev.py` (re-download with checksums), `neo/kick_grss.py` (second fitter).
Outputs: `neo/res_rev/`, `neo/obs_sha256.csv`, `neo/grss2/`, `neo/grss2_summary.json`.

## 0. Astrometry re-downloaded, with checksums
The 2026-12-10 MPC files were not kept. `fetch_obs_rev.py` re-fetched them with the same request and the same
cuts, plus a cutoff at 2026-12-10T00:00 UTC; `neo/obs_sha256.csv` gives the count and SHA-256 of each slimmed
file. 15 of 1,200 objects now have 2-8 more or fewer observations (MPC back-fills and deletions); D' changed by
more than 1% of T for 2 objects, neither crossing T. The 14 flags reproduce exactly.

## 1. Sensitivity with the noise scale recomputed
The frozen `kick.inject` divided by the pre-injection reduced chi^2. `kick_rev.inject2` re-solves the null fit
and recomputes the reduced chi^2 from the injected data before forming D'. Outlier rejection is still not
repeated after injection (stated limitation). Same sizes and 20 trials per size; new random seeds.

| Test objects (flags excluded) | N | dv90 <= 3 cm/s (old -> new) | dv90 <= 10 cm/s (old -> new) |
|---|---|---|---|
| All | 822 | 27.9% -> 22.6% | 70.9% -> 60.3% |
| Earth-like | 364 | 30.5% -> 25.0% | 70.3% -> 59.9% |
| Other | 458 | 25.8% -> 20.7% | 71.4% -> 60.7% |

This matches the referee's estimate that the old limits were optimistic. And these are recovery rates before
any vetting (next section).

## 2. Injected kicks through the vetting
For test objects that were not flagged, up to 6 recovered injections (D' > T) per object were passed through
pre-registered vetting steps 1 (drop the edge apparition) and 2 (drop one station), on the same linear model:
3,569 injected real kicks in all.

| Injected size | Recovered and vetted | Survive vetting |
|---|---|---|
| 0.3 cm/s | 321 | 45% |
| 1 cm/s | 770 | 41% |
| 3 cm/s | 1,175 | 43% |
| 10 cm/s | 1,210 | 41% |

**The vetting would have explained away 58% of real kicks** (2,074 of 3,569; 56% if a refit that leaves no
kick grid, D' = None, is not counted as an explanation, as the frozen rule counts it: 88 cases). Dropping one large survey (ZTF, Pan-STARRS,
Catalina) removes most of the information about a kick after it, so D' falls below T whether or not the kick
is real: for injected kicks the median ratio of D' after the worst single-station drop to D' before is 0.59,
and 10% fall below 0.034. The flags' ratios (0.01-0.66) lie in the same range. **The original verdict "all 14
explained" is withdrawn.** Step 4 (A1/A3) was not tested on injections.

## 3. Replacement tests for the 14 flags
1. **Station consistency** (`kick_rev.station_vectors`): the kick vector at the flag's tb fitted from each
   station's data alone (null parameters held by all data), and a chi^2 of the station vectors about their
   weighted mean. A real kick gives consistent vectors; a single-station systematic does not.
2. **Second fitter** (`neo/kick_grss.py`): GRSS 4.6.0 (Makadia et al.), Eggl et al. 2020 star-catalogue
   debiasing, Vereš et al. 2017 weights, its own MPC fetch, observations from 1995 on. Outlier rejection runs
   once in the null fit; null (gravity + A2) and kick (null + impulsive dv at the flag's tb) are then refitted on
   the same observations with rejection off. D'_GRSS = dchi^2 / reduced chi^2 of the null, compared with 100
   calibration objects (random, default_rng(2028)) each evaluated at its own best tb from our scan.
   Calibration D'_GRSS: median 8.8, 95th percentile 40, 99th 71, maximum 191. p_emp = (number of
   calibration objects at or above + 1) / 101.
3. **Smooth natural acceleration**: the frozen step 4 (null with A1, A2, A3), D'_A123, run for every flag.

| Object | Our D' | Station chi^2/dof (p) | D'_GRSS (p_emp) | GRSS dv (cm/s) | D'_A123 | Reading |
|---|---|---|---|---|---|---|
| 2009 HC | 292 | 0.61 (0.9) | 334 (0.010) | 5.8 | 65 | known dark-comet candidate with out-of-plane A3 (Santana-Ros, Micheli, Farnocchia; Gemini GS-2025B-DD-107); A1-A3 null removes it |
| 490581 | 161 | 0.54 (0.99) | 133 (0.020) | 2.9 | 81 | A1-A3 null removes it |
| 161989 | 161 | 1.20 (0.07) | 67 (0.040) | 0.7 | 66 | A1-A3 null removes it |
| 2018 NE4 | 142 | 2 stations | 7.5 (0.56) | 4.9 | 26 | not reproduced by GRSS; A1-A3 removes it |
| 441825 | 169 | 2.36 (1.5e-7) | 2.4 (0.83) | 0.3 | 353 | station-inconsistent (I41); not reproduced |
| 143649 | 150 | 2.99 (1e-15) | 36 (0.11) | 2.0 | 196 | station-inconsistent (Z80) |
| 2012 BC124 | 238 | 3.21 (1.5e-9) | 12 (0.41) | 0.9 | 303 | station-inconsistent (T08); not reproduced |
| 523633 | 251 | 0.94 (0.55) | 15 (0.36) | 0.9 | 184 | not reproduced by GRSS |
| 523664 | 204 | 0.66 (0.99) | 24 (0.18) | 3.2 | 206 | not reproduced by GRSS |
| 2062 Aten | 160 | 1.14 (0.22) | 92 (0.020) | 1.2 | 156 | **unexplained** |
| 152637 | 170 | 1.07 (0.30) | 64 (0.050) | 1.3 | 169 | **unexplained** |
| 354663 | 295 | 1.12 (0.30) | 57 (0.050) | 2.1 | 301 | **unexplained** |
| 3554 Amun | 173 | 1.39 (0.018) | 38 (0.089) | 7.3 | 173 | **unexplained** (weak in GRSS) |
| 443103 | 213 | 0.55 (1.0) | 34 (0.11) | 6.2 | 158 | **unexplained** (weak in GRSS) |

Reading the table:
- Four flags are explained by a smooth natural push that the A2-only null lacks (A1/A3): with two apparitions
  or a long gap, an impulse and a smooth acceleration are hard to tell apart. 2009 HC is a professional team's
  dark-comet candidate, recovered here independently for the second time (our separate non-gravitational sweep also found it).
- Three are inconsistent across stations, and four more are not reproduced by the independent fitter with
  debiasing. These point to catalogue or station systematics in our fitter, which has no debiasing.
- **Five remain unexplained: 2062, 152637, 354663, 3554, 443103.** All are modest in the second fitter
  (p_emp 0.02-0.11, kicks 1.2-7 cm/s). That they rank high in GRSS is expected in part even for noise, because
  they were selected as the most extreme objects in the same astrometry. Five survivors is fewer than the 8.4
  false flags expected by construction (1% of 836).
- These tests were chosen after the result and are not calibrated against injected kicks (except that the
  station test is a chi^2 with known behaviour for a real kick if the weights are right). They are evidence,
  not a pre-registered verdict.

## 4. What the result now says
- Population: 14 flags against 8.4 expected (binomial p = 0.045, above the pre-registered 0.01 for an
  excess; permutation over calibration splits p = 0.29). No population excess.
- Objects: no flag is a convincing kick. Four are explained by smooth non-gravitational acceleration, seven
  point to systematics, and five are unexplained at a level consistent with chance.
- Limit: for 60% of the 822 unflagged test objects, a kick of 10 cm/s or more after the third observing night
  and before the third-last would have produced a flag at least 90% of the time (23% at 3 cm/s). This is
  detection, not detection-after-vetting: the vetting as pre-registered cannot separate real kicks from
  systematics, so a real kick in these objects would have been flagged and then, more often than not, wrongly
  explained. Taken with the five unexplained flags, the honest statement is: no kick above dv90 in the 822
  objects that were not flagged, and five objects where a 1-7 cm/s kick is neither shown nor excluded.

## 5. Still not done
- An observation-level injection test (kicks integrated into simulated astrometry and refitted
  non-linearly, for 500 objects). Gate G1 showed the linear model agrees with full integration to within
  0.1%, so the linear injections should carry over, but outlier rejection after injection is untested.
- A kick scan inside GRSS itself (here GRSS was run only at the tb from our scan), and debiasing in the
  main scan.
- A Δchi^2 against an A1/A2/A3 null for every object (done for the 14 flags only).
