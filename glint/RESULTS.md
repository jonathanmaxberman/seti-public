# Project 4: Earth's-shadow and nuclear-window test of bright plate transients on APPLAUSE plates — results

Status: both tests done, 2026-12-11.

Method: `PREREG.md`, frozen 2026-12-11, hash in `PREREG.sha256`, with deviation D1. Code: `plates.py` → `fetch_sources.py` (`GLINT_SLIM=1`) → `candidates.py` → `xmatch_deep.py` → `asteroids.py` → `analysis.py`. The post-hoc analysis is in `posthoc_geo.py`.

## Bottom line

**Shadow test.** On independent 1949–57 plates from Hamburg, Bamberg and Tartu, bright point sources with no Gaia counterpart show no deficit inside Earth's shadow at geosynchronous distance. The pre-registered test came out formally invalid, because its null calibration failed. A post-hoc rerun with a corrected expectation passes every calibration check. On the low-defect plates it gives:
- 78 sources in the umbra, against 84 expected;
- R = 0.93 (95% CI 0.75–1.07), p = 0.23.

The fraction of these sources that could be sunlit objects in high orbit is at most about 50% (90% confidence).

**Nuclear-window test.** Plates taken within ±1 day of a 1949–57 nuclear test show no excess of these sources:
- RR = 0.85 (95% CI 0.70–1.01), one-sided permutation p = 0.64 (3,304 plates, 539 in window);
- the reference effect, RR = 1.45 (Bruehl & Villarroel 2025), lies well outside the interval.

**Scope.** These plates reach natmag about 12, so they only see glints roughly 7–9 mag brighter than the POSS-I transients. The result says nothing about the faint POSS-I population itself.

## 1. What was searched

- **Plates:** 60 Window A shadow plates (1949-11-19 to 1957-04-28), selected as in PREREG §2 and §5. 56 of them had unmatched bright sources:
  - single exposures, no objective prism;
  - pixel scale ≤ 5″;
  - real exposure times;
  - Earth's GEO umbra covering ≥ 1% of the field for the whole exposure.
- **Candidates (PREREG §4):** 11,236 sources, after these steps:
  - the archive's own Gaia match failed;
  - clean and not at the plate edge;
  - natmag_est ≤ min(limit − 1, 12);
  - no Gaia star with G < m + 2.5 within 20″, and no G < 6 star within 10′;
  - no Gaia DR3 source with G < m + 5 within 10″ (IRSA).
- **Contaminants:** 14 candidates lie within 2′ of a known bright asteroid. Most of the rest are emulsion and plate defects: on several plates there are hundreds to thousands per plate, compared with a median of about 9.
- **The two scopes:**
  - S-low: plates with ≤ 50 candidates. 24 plates have candidates in secure umbra or secure sunlight, 208 candidates in total; median exposure 2,010 s, median limit 12.0.
  - S-all: all 39 plates with secure candidates, 9,636 candidates.

**Pipeline checks:**
- The shadow geometry reproduces three lunar eclipses to about 0.01 in the umbral radius.
- 8 of the 20 bright asteroids predicted inside pilot-plate footprints were recovered as unmatched sources 1.5–8.7″ from their Horizons positions (19″ for a ninth). That checks the plate times, the astrometry and the ephemerides together. Most misses were on the coarse 15″/px Bamberg plates, which the main run excludes.

## 2. Pre-registered result: invalid (null calibration failed)

| scope | plates | secure | in umbra | expected | R (95% CI) | p (deficit) |
|---|---|---|---|---|---|---|
| S-low (headline) | 24 | 208 | 78 | 83.7 | 0.93 (0.71–1.12) | 0.14 |
| S-all | 39 | 9,636 | 3,857 | 2,902 | 1.33 (1.05–1.80) | — (excess) |
| artefact controls | 22 | 620 | 253 | 166 | 1.53 (1.10–2.25) | — (excess) |

The pre-registered expectation used the plate's Gaia-matched stars as the map of where a source can be detected. Artefacts and defects are not distributed like stars, so the controls showed an "excess" in the umbra (R = 1.53). The ±12 h placebo showed "deficits" (R = 0.74 and 0.81). Under the pre-registered rule (§8), the primary test is declared invalid.

## 3. Post-hoc result: geometric expectation (not pre-registered)

Here the expected umbra share comes from points spread uniformly over each plate's footprint, out to the radius its sources occupy, and classified exactly like the candidates (`results/shadow_posthoc_geo.json`).

| set | R (95% CI) | p (two-sided) |
|---|---|---|
| artefact controls | 1.08 (0.94–1.29) | 0.10 |
| controls, placebo +12 h / −12 h | 0.97 / 0.98 | 0.35 / 0.49 |
| **candidates, S-low** | **0.93 (0.75–1.07)** | **0.23** |
| candidates, S-all | 1.03 (0.95–1.14) | 0.004 |
| S-all placebo +12 h / −12 h | 0.99 / 0.975 | 0.21 / 0.001 |
| S-low at 20,000 km | 1.00 | 1.0 |
| S-low at 80,000 km | 0.64 (0.41–1.03), 16 vs 25.1 | 0.013 |

How to read these rows:
- **Calibration:** the controls and their placebos are consistent with R = 1, so the geometric expectation is calibrated.
- **S-all:** S-all has about 10,000 candidates, so its statistical errors are tiny. At that size, systematics of a few per cent show up: the −12 h placebo is also "significant" at R = 0.975. S-all can only rule out effects larger than about 5%.
- **80,000 km:** this is the single smallest p among more than ten variants. A placebo fluctuated almost as much (S-low +12 h: R = 0.81, p = 0.075). The hypothesis is about GEO, where the same candidates give R = 0.93, so we treat it as noise.

**Upper limit.** The pre-registered injection study removed a fraction d of the umbra candidates on the S-low plates:
- d = 0.5 gives a median R of 0.79, and 90% of trials below 0.86;
- the observed R is 0.93.

So deficits of ≥ 50% are excluded at 90%, with 62% power at p < 0.01. Because most candidates are presumably defects, this caps the fraction of bright candidates that could be glints from sunlit GEO objects at about 50%.

## 4. Limitations

- **Brightness:** these plates detect only bright flashes. A glint has to be about 7–9 mag brighter than typical POSS-I transients to show here.
- **Small sample:** S-low has only 24 plates and 208 sources. Most of the overlap with the shadow comes from the 1949–57 Bamberg and Hamburg plates.
- **Candidates:** defects dominate the candidate list. We did not inspect images, so we cannot separate real point sources from emulsion faults.
- **Geometry:** the shadow model is a solid-Earth cone with no atmospheric refraction. The 2% enlargement variant is reported.
- **Post hoc:** the post-hoc expectation is a deviation, chosen after the pre-registered one failed calibration. It was not tuned on the candidate result: the same choice was applied to the controls and placebos, and those pass.

## 5. Nuclear-window test

Pre-registered as in PREREG §6, run 2026-12-11 on the full Window A pull.

**Data.**
- 3,306 non-pilot eligible plates were requested. Two had no photometric calibration curve and were dropped (`data/src_A/failed.txt`), leaving 3,304.
- Of these, 539 are in window: 321 Hamburg, 121 Tartu and 97 Bamberg (Remeis).
- Candidates: 797,137 passed stage 1 and 758,600 passed the full Gaia DR3 check. 87 were flagged as known asteroids and removed.
- Winsorisation cap: 756 candidates per plate (95th percentile).

**Pre-registered result** (`results/nuclear.json`):

| Test | In window | RR | 95% CI | p (one-sided, excess) |
|---|---|---|---|---|
| All 176 tests | 539 | 0.85 | 0.70–1.01 | 0.64 |
| Above-ground tests only | 534 | 0.85 | — | — |
| 31 date-only Soviet tests dropped | 417 | 0.84 | — | — |

There is no excess. The reference RR of 1.45 lies far above the upper confidence bound.

**Post-hoc diagnostics** (not pre-registered; `posthoc_nuclear.py` → `results/nuclear_posthoc.json`):
- *The estimator is biased low.* Over all 112 date shifts used for the permutation null (±5–60 days), the RR has a median of 0.89 (2.5–97.5%: 0.69–1.21). So the observed 0.85 is typical of the null rather than a real deficit. Dividing by the null median gives about 0.96.
- *Power.* An RR of 1.45 on top of this bias (about 1.29) would sit above the null's 97.5th percentile (1.21). An effect of the reference size would therefore have been seen.
- *Artefact controls.* The control set (`model_prediction < 0.8`) gives RR = 0.81, two-sided p = 0.86 against its own date-shift null. The schedule does not create a spurious signal in either set.
- *Robustness.* With no winsorisation, RR = 0.75; unstratified, 0.65; unweighted, 0.78. None of the variants shows an excess.
- *Day-lag curve.* Using plates exactly k days after a test (k = −10…+10), the RR at k = 0 and +1 is 0.86 and 1.02. The largest value, 1.35, is at k = +6, the expected scatter across 21 lags. There is no peak around the test dates.

**Caveats.**
- These are bright sources (natmag ≤ 12, at most min(lim − 1, 12)) on European plates. The POSS-I transients are much fainter, on Palomar plates. A null here does not test their population directly.
- Most in-window plates are from Hamburg, so the test leans on one observatory's schedule.
