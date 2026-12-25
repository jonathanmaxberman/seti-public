# Tier A revision (2026-12-25): response to the C-00099 referees

The tier A analysis itself is unchanged (frozen `analyze_tierA.py`, `results_tierA.json`). This note adds the
vetting the pre-registration called for and corrects statements in the first write-up. Scripts and outputs are
in `vet/revision/`:

| Step | Script | Output |
|---|---|---|
| Catalogue vetting of the 55 stars (gaia_source, all_source_rvs, vari_flaring_star, rvs_transit_description, neighbours within 30″) | `meta.py` | `meta.json` |
| Epoch spectra of the 55 stars (DataLink EPOCH_SPECTRUM_RVS, anonymous, 10 per call) | `fetch_spectra.py` | `spec/` (not redistributed) |
| Spectrum checks of the 58 flagged transits | `spectra.py` | `spectra.json` |
| unreliable_astrometry, RUWE, parallax_over_error for all 44,112 stars | `rel_fetch.py` | `reliability.csv` |
| Statistics (independence, split test, repeats, reliability cut, triple-CCD table) | `stats.py` | `stats.json` |
| ADS full-text literature check | `ads_search.py` | `ads_search.json` |

## 1. The flags are not independent
The single-flag rate gives a per-CCD spike probability q = 8.0 × 10⁻⁴. With independent CCDs, the 1,865,890
transits would give 3.6 transits with two flagged CCDs and 0.001 with three. Observed: 44 and 14. So nearly
every multi-CCD hit has one cause acting on the whole transit (about 10 s across three CCDs), not chance
coincidences of cosmic rays.

## 2. The two repeat stars
Per-transit rate of multi-CCD hits r = 58 / 1,865,890 = 3.1 × 10⁻⁵. Binomial chance for each star, then
multiplied by the 44,112 stars searched (look-elsewhere):

| Star | Hits / transits | p (one star) | p (any star) | Vetting |
|---|---|---|---|---|
| 3314312226646863488 | 3 / 8 | 1.7 × 10⁻¹² | 7 × 10⁻⁸ | unreliable_astrometry true, RUWE 32, G 17.1 source 1.05″ away, a source 4.8 mag brighter within 30″, fraction_emission_lines = 1.0, code 58 in two other transits; no epoch spectrum for any of the 3 flagged transits |
| 5986986880825986048 | 2 / 18 | 1.5 × 10⁻⁷ | 0.0065 | unreliable_astrometry true, RUWE 24, BP−RP 0.43, 5 Gaia sources within 5″; transit 99191798055495027 (62, 94, 62) has no epoch spectrum; transit 96220485881487711 (62, 62, 0) has one from one CCD, which shows the Ca II triplet 22σ deeper than the star's other 12 transits and a much quieter continuum, as if a different source dominated that window |

Both are significant repeats, not chance. Both are blends with untrustworthy astrometry, which is where
window contamination is expected. Neither is fully vetted: the flagged CCD spectra are not published.
The first write-up called 3314312226646863488 "the only repeat"; that was wrong.

## 3. The 14 triple-CCD transits (13 stars)
None has a published epoch spectrum: when all three CCDs are rejected the transit has no combined spectrum.

| Star | Transit | Split | RUWE | unreliable | BP−RP | G | Nearest neighbour (″, G) | Sources < 5″ | Brightest within 30″ (ΔG) |
|---|---|---|---|---|---|---|---|---|---|
| 1583516203942155008 | 75855602479559324 | conf | 0.99 | false | 3.02 | 15.14 | 15.6, 14.83 | 0 | −0.3 |
| 1784632308185743616 | 121844039169393108 | conf | 0.97 | false | 2.93 | 14.69 | 23.7, 20.71 | 0 | +2.1 |
| 3137517697572611072 | 18072089772611214 | conf | 1.10 | false | 2.91 | 13.89 | 19.1, 18.13 | 0 | +4.2 |
| 4158047591228795008 | 19630936077255890 | tuning | 1.03 | false | 3.07 | 14.57 | 5.0, 20.92 (61 within 30″) | 0 | +1.1 |
| 2281333902896842752 | 68905255303009504 | conf | 6.06 | false | 3.04 | 14.33 | 13.0, 20.10 | 0 | +1.6 |
| 3366672379112835328 | 38855810486789888 | tuning | 1.01 | false | 0.87 | 17.06 | 2.1, 19.78 | 1 | +0.5 |
| 6081074324168964096 | 38905420170192724 | conf | — | null | 2.94 | 14.62 | 0.44, 17.24 | 1 | −0.3 |
| 3314312226646863488 | 119934089588139936 | conf | 32.3 | true | 2.22 | 17.51 | 1.05, 17.11 | 1 | −4.8 |
| 3314312226646863488 | 28471847825589987 | conf | 32.3 | true | 2.22 | 17.51 | (same star) | | |
| 4153160811791940352 | 28091970281039713 | conf | 62.5 | true | 1.88 | 16.83 | 0.34, 16.77 | 1 | −1.8 |
| 3856441724806819584 | 74636525330133323 | conf | 37.0 | true | — | 16.68 | 0.49, 17.59 | 2 | −10.3 |
| 4321894992937982720 | 73784331122275319 | conf | 5.77 | true | — | 18.18 | 3.6, 7.07 | 2 | −11.1 |
| 429560093266762496 | 67195341937886140 | tuning | 21.3 | true | 1.27 | 18.86 | 5.5, 6.23 | 0 | −12.6 |
| 4795998874875662208 | 35888151826035881 | conf | 102.7 | true | — | 19.14 | 2.8, 18.65 | 7 | −12.0 |

- Seven of the 14 are on sources whose astrometry Gaia flags as unreliable, four of them within 30″ of a star
  10–12.6 mag brighter, and two more are sub-arcsecond pairs (6081074324168964096, 4153160811791940352).
  Contamination of the RVS window by a neighbour is the obvious candidate cause there; it is not proven.
- Six are on single-looking stars with good astrometry, five of them M dwarfs with BP−RP ≈ 3 and G 13.9–15.1
  (1583516203942155008, 1784632308185743616, 3137517697572611072, 4158047591228795008, 2281333902896842752).
  These five are the only triple-CCD hits inside the brief's own sample (G_RVS < 14, reliable astrometry).
  **They are not vetted, and with public DR4 products they cannot be:** the flagged CCD spectra are not
  published, and no combined spectrum exists for these transits. The same-transit RP epoch spectrum and per-CCD
  G photometry (EPOCH_SPECTRUM_XP, EPOCH_PHOTOMETRY_CCD) are the remaining public checks; neither was fetched.

## 4. Epoch spectra of the 55 stars
54 of the 55 stars have published epoch spectra (4321894992937982720 has none). Of the 58 flagged transits, 31
have a published epoch spectrum, every one built from a single CCD (the unflagged one); the other 27, including
all 14 triples, have none. In those 31 surviving single-CCD spectra:
- **Ca II triplet:** the summed excess within ±0.1 nm of the three line centres, relative to the star's own
  median (velocity-shifted), is within 3.2 robust standard deviations of the star's other transits in 30 of
  31 cases (largest excess +2.5, largest deficit −3.1). The exception is 5986986880825986048 (−9.3, above).
- **Narrow features:** the tier-B matched filter (`tierB.py`, Ca II cores masked) finds peaks of z ≥ 4.5 in 8
  of the 31. None has the RVS line width: their fitted FWHM is 8.7–14.1 px (broad features at 847.2–848.6
  and 868.0–868.8 nm, next to the masked window edges) or 1.4 px (one, at 850.58 nm, narrower than the LSF).
  In 4 of the 8 stars a non-flagged transit has a larger peak, and in a fifth one within 0.03.
- What this does and does not show: a steady line bright enough to trip the spike flag on two CCDs would also
  be in the third. The surviving CCD shows none, which argues against steady lines in the 31 double-flag
  transits that have a spectrum. It says nothing about the 27 transits without a spectrum, or about a signal
  that varies on a few-second scale.

## 5. Reliability cut and rates
`unreliable_astrometry = 'false'` (the cut the brief asks for): 33,616 of 44,112 stars pass (7,062 true, 3,434
null). Hits on passing stars: 40 (9 tuning, 31 confirmatory), that is 25.9 and 10.3 per 10,000 stars.
Stars failing the cut have 18 hits on 10,496 stars (17.1 per 10,000; 19.8 on 'true', 11.6 on null). The brief's
own sample definition applied to our list (G_RVS < 14 and reliable) gives 25,665 stars and 27 hits
(10.5 per 10,000), 5 of them triple. Both rates stay above the pre-registered 5 per 10,000: tier A is
background-limited with or without the cut.

## 6. Tuning against confirmatory
Tuning 11 hits in 4,542 stars (24.2 per 10,000), confirmatory 47 in 39,570 (11.9). Under one common rate, the
chance of 11 or more of the 58 hits falling in the tuning set (10.3% of stars) is p = 0.033 one-sided
(0.066 two-sided); after the reliability cut, p = 0.019. The split was random, so this is either chance or a
difference we have not found. The background-limited decision rested on the tuning rate; at the confirmatory
rate (11.9, or 10.3 after the cut) it still exceeds the pre-registered 5 per 10,000.

## 7. What the flags can and cannot say
- Flares were suggested, not shown. 22 of the 40 hits on reliable stars (and 22 of all 58) have BP−RP > 3.
  None of the 55 stars is in `vari_flaring_star`, which covers only a subset of flaring stars. The common
  cause of the multi-CCD flags is not identified.
- The screen has no known sensitivity. We do not know what line strength, width or duration makes the
  pipeline set code 62, and the flagged CCD spectra are not published, so injection at the flag level is not
  possible. **No upper limit on laser power follows from tier A.**
- Verdict wording, corrected: tier A is a background measurement. 58 multi-CCD hits in 55 stars are listed;
  two repeats and a set of blended or contaminated sources are explained as far as public data allow; the
  rest, including five triple-CCD hits on clean M dwarfs, are **not yet vetted**. The earlier "no signal of
  interest" was stronger than the pre-registration allows.

## 8. Literature check, and the prior-work statements reconciled
- Before tier A ran (2026-12-17) the only literature check was the brief's own arXiv search (2026-12-07). The
  CharlesCNorton/seti-tools LEDGER entry (a DR3 mean-spectrum laser search, 2,363 FGK stars within 75 pc, null)
  was found after tier A ran. The first write-up said "found afterwards" in the results and "checked before
  this analysis" in the notes; the second was wrong.
- The ADS full-text check named in acceptance criterion 1 was run on 2026-12-25, after tier A, so for tier A
  the criterion is not met as worded; it now stands before any later stage. Queries and counts:
  `full:"RVS" AND full:"laser" AND full:"Gaia"` 59; `full:"RVS" AND full:"technosignature"` 1;
  `full:"Gaia" AND full:"RVS" AND (full:"SETI" OR full:"extraterrestrial intelligence")` 7;
  `full:"epoch spectra" AND full:"Gaia" AND (full:"laser" OR full:"technosignature")` 52. Titles were read for all
  111 distinct records; they are instrument papers (metrology lasers, gratings), stellar and exoplanet work,
  and one general review (Vidal, Fields & Sowinski 2026, arXiv:2605.21093, abstract read). None is a search of
  Gaia RVS data for laser lines or other technosignatures. Full lists in `vet/revision/ads_search.json`.
