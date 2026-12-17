# Project 6: literature anomaly mining, results (2026-12-11)

Prereg: `PREREG.md` (frozen; `PREREG.sha256` re-verified OK before analysis, all 7 hashed files unchanged). No deviations from the frozen code.

## Bottom line

- A local LLM (gpt-oss:20b) read 12,926 passages from 9,788 ADS papers (26 exact phrases such as "remains unexplained", "enigmatic object", "unknown nature") plus GCN circulars. It kept **1,800 records** naming **1,378 distinct objects** that a paper calls unexplained, enigmatic or of unknown nature; 754 resolved in SIMBAD.
- **Precision 73/100** (95% Wilson CI 64–81%). The main error is treating "peculiar" or "unusual" as "unexplained" (15 of the 27 failures).
- **Recall:** 7 of the 8 positive controls whose names appear in any retrieved passage are in the catalogue (VVV-WIT-08 was seen but not extracted). 2 of 10 controls (EPIC 204278916, ASASSN-21qj) never appear in the retrieved passages, so the phrase net is the bigger recall limit.
- **25 signals of interest** pass the prereg rule (24 unique objects: KIC 8462852 and "Boyajian's Star" were not merged because the curly apostrophe broke name resolution). After vetting: **2 explained since or false positive, 17 with a natural candidate explanation, 5 open**. None is a new technosignature lead. The open ones are open astrophysics puzzles, not SETI candidates.
- **For SETI:** null. Mining the literature for objects that authors call unexplained mostly returns famous puzzles (Boyajian's star, FRB 121102, CK Vul, AT2018cow) and long-standing stellar oddities. The useful product is the catalogue itself (`results/catalogue.csv`), a searchable list of 1,378 objects with quotes and bibcodes.

## Pipeline numbers

| Step | Count |
|---|---|
| ADS papers harvested (26 phrases, union of 4 highlight passes) | 9,788 |
| arXiv full-text fetches for papers without highlights | 4,401 (3,963 phrase found, 433 phrase not found, 5 HTTP errors) |
| Passages sent to the LLM (unique) | 12,926 |
| Records accepted (verbatim quote and identifier checks) | 1,800 (645 from ADS highlights, 1,153 from arXiv, 2 from GCN) |
| Records rejected by the guards | 124 (6.4%): 75 quote not verbatim, 39 identifier not in passage, 10 both; 0 LLM errors |
| Distinct objects | 1,378 (754 SIMBAD-resolved) |
| Status in accepted records | 1,774 unexplained, 21 other, 5 explained in the same paper |

Category mix: high-energy 398, other 387, stellar dimming/variability 243, extragalactic 241, spectral peculiarity 192, transient 100, radio 83, solar-system 63, motion/astrometry 44, IR excess 41, instrumental 8.

## Validation

**Controls** (`results/controls.csv`):

| Control | In passages | In catalogue |
|---|---|---|
| KIC 8462852 | yes | yes |
| VVV-WIT-08 | yes | **no** |
| EPIC 204278916 | no | no |
| HD 139139 | yes | yes |
| ASASSN-21qj | no | no |
| HD 101065 | yes | yes |
| SS 433 | yes | yes |
| Geminga | yes | yes |
| FRB 20121102A | yes | yes |
| 'Oumuamua | yes | yes |

**Precision** (`results/precision_check.csv`, 100 records, seed 20261211, pilot phrase excluded). A record counts as correct if the identifier is a real object, the passage really calls it (or a stated property of it) unexplained or of unknown nature, and the status is right. 73 correct. Failures: "peculiar/unusual/unique/anomalous" read as unexplained (15), the puzzle is about something other than the object (6: a model, a population, a cluster sample, discovery statistics, a historical question, other objects), an explanation follows in the next sentence or the quote does not support the status (3), data artifacts (2), and a bare section header (1). Four correct records have damaged identifiers (γ Dor read as "y Dor", HIP and HD prefixes dropped, a truncated Fermi name).

The precision check was done by Claude reading each passage, not by a human. A human spot-check of some of `pilot/precision_check_input.txt` against `results/precision_check.csv` would be the right thing before quoting the number anywhere.

## Signals of interest, vetted

Rule (prereg §5): called unexplained by ≥2 different first authors, at least once since 2015, in one of the six SETI-relevant categories, never flagged as instrumental. Vetting = the source quotes plus an ADS search for 2019–2026 papers (`results/soi_vetting_ads.txt`) and general knowledge of each object.

| Object | Authors | Last unexplained | Verdict | Note |
|---|---|---|---|---|
| KIC 8462852 (Boyajian's star; 2 keys) | 8 + 3 | 2023 | natural candidate | chromatic dimming points to circumstellar dust; long-term fading still debated |
| FRB 20121102A | 6 | 2022 | natural candidate | magnetar in a dense, magnetised environment; persistent radio source debated |
| GRS 1915+105 | 5 | 2026 | natural candidate | microquasar; the quotes are about specific variability features |
| CK Vul (Nova 1670) | 5 | 2025 | natural candidate | stellar merger or red nova; the progenitor is debated |
| SN 1987A | 4 | 2021 | natural candidate | a binary merger explains the compact blue progenitor |
| AT2018cow | 4 | 2021 | natural candidate | prototype fast blue optical transient; engine debated |
| IRAS 19312+1950 | 3 | 2016 | natural candidate | YSO vs AGB star; a 2026 paper argues an Orion KL analogue |
| GCRT J1745−3009 | 3 | 2025 | **open** | Galactic Centre radio transient; now grouped with long-period transients, nature unknown |
| Betelgeuse | 2 | 2024 | natural candidate | the Great Dimming is explained by a dust cloud; the 2024 quote is about a residual detail |
| β Lyr | 2 | 2017 | natural candidate | long photometric cycle; disc models exist |
| ω CMa | 2 | 2018 | natural candidate | Be-star disc build-up and dissipation |
| IGR J20569+4940 | 2 | 2020 | **false positive** | "peculiar object" class label; SIMBAD type BL Lac (also a precision-sample failure) |
| V1057 Cyg | 2 | 2018 | natural candidate | FU Ori outburst; line-strength detail |
| GD 356 | 2 | 2020 | natural candidate | magnetic white dwarf; unipolar inductor and ²²Ne distillation models |
| HD 50138 | 2 | 2019 | **open** | unclassified B[e] star; nature unclear (not SETI-relevant) |
| HD 54662 | 2 | 2019 | **explained since** | confirmed O+O binary (2020 MNRAS 494, 3937) |
| IRC +10216 | 2 | 2026 | natural candidate | detail of molecular spatial distribution in a carbon-star envelope |
| LHA 115-S 18 | 2 | 2026 | natural candidate | B[e] supergiant variability |
| VVV-WIT-07 | 2 | 2021 | **open** | one dedicated paper ("another Boyajian's star?"); occulting disc proposed |
| SN 1961V | 2 | 2019 | **open** | impostor vs pulsational pair-instability supernova, still argued |
| RX Cas | 2 | 2017 | natural candidate | interacting binary with long-term cycles; 2022 model |
| V Sge | 2 | 2025 | natural candidate | supersoft binary; detail unexplained within the model |
| V652 Her | 2 | 2022 | natural candidate | helium white dwarf merger product; pulsation models improved |
| Sun (GeV asymmetry) | 2 | 2025 | **open** | unexpected asymmetry in solar-disc GeV emission (2024 ApJ 962, 52) |

Of the 5 open or near-open objects, only VVV-WIT-07 is a SETI-adjacent "dipper". It is already in the census channel E list, and it is the same kind of object as the Boyajian's-star family that earlier projects covered.

## Cross-match with the census (project 5)

43 overlaps (`results/census_overlap.csv`): E (known exotica) 22, G (unassociated Fermi) 15, K (Kepler) 5, H 1.
- Channel E overlaps are expected; that list was built from the same famous objects.
- Channel K overlaps are known variables (RR Lyr, V380 Cyg, MV Lyr); nothing new.
- Channel G: one unassociated Fermi source, 4FGL J2108.0+5155 (1FGL J2107.5+5202c), is called of unknown nature by 4 first authors. It is not a signal of interest only because high-energy is not a prereg category. It is noted as a side finding and not pursued.
- Several G matches are at 60–850″ inside large 4FGL error ellipses, so they are weak associations.

## Limitations

- The phrase net misses objects described in other words (2 of 10 controls never appear). The 26 phrases were picked by ADS counts, not tuned for recall.
- Name resolution: 624 of 1,378 objects are unresolved (CDS SIMBAD was down; the Harvard mirror was used). Unresolved names merge only by exact normalised text, so duplicates such as Boyajian's star remain.
- The LLM over-reads "peculiar" as "unexplained". A stricter prompt would raise precision but was not allowed after freezing.
- The precision check and vetting were done by Claude, not checked by a human.
- ADS highlights are erratic; the 4-pass union reduces but does not remove misses.

## Files

- `results/catalogue.csv`: all 1,378 objects, with counts, years, categories and an example quote.
- `results/soi.csv`, `results/soi_vetting_ads.txt`: signals of interest and ADS vetting output.
- `results/precision_sample.csv`, `results/precision_check.csv`, `pilot/precision_check_input.txt`: precision sample, verdicts and the passages read.
- `results/controls.csv`, `results/census_overlap.csv`, `results/summary.json`.
- `data/records.jsonl`, `data/rejected.jsonl`: all LLM outputs.
