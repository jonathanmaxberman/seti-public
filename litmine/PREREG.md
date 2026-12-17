# Project 6: literature-flagged unexplained objects — pre-registration

Status: FROZEN 2026-12-11 (hash in PREREG.sha256). Before freezing, only these have been examined:
- ADS hit **counts** per phrase and the fraction of hits that return highlights (`pilot/phrase_counts*.csv`);
- the pilot described in §6.

No passages outside the pilot have been read.

## 1. Question

Which specific astronomical objects do authors describe, in the body of a paper or a GCN circular, as unexplained, of unknown nature, enigmatic or unclassifiable? Which of those are still described that way by independent authors in recent years?

The deliverable is a catalogue with a verbatim quote and a bibcode for every entry, plus a short vetted list of **signals of interest** in technosignature-relevant classes. It is not a detection claim.

## 2. Corpora

**A. ADS full text** (`database:astronomy`):
- Exact-match body search: the `=body:"…"` operator, which disables ADS synonym expansion.
- Stopword-free phrases only. ADS drops stopwords inside phrases, so "could not be classified" and "no plausible explanation" turn into loose queries.
- Phrases (26): unexplained brightening, unexplained dimming, defies classification, origin remains mysterious, nature remains mysterious, puzzling source, mysterious source, unexplained variability, anomalous object, true nature remains, puzzling object, mysterious object, unidentified object, unexplained excess, nature remains unclear, origin remains unknown, enigmatic object, enigmatic source, nature remains unknown, origin remains unclear, unclassifiable, unusual object, remains enigmatic, peculiar object, unknown nature, remains unexplained.
- Excluded as too generic: "unexplained" alone (13k papers) and "excluded from further analysis" (mostly data cleaning).

**B. GCN circulars**: the full archive as of 2026-12-11 (46,315 circulars), searched with the same phrases as case-insensitive regexes.

ATel was not used, because the site blocked this IP during scoping.

## 3. Passage retrieval

- **ADS highlights**: up to 5 snippets per paper, each about 400 characters.
- **No highlight, arXiv ID present**: download the arXiv PDF (one request every 3 s), convert it with `pdftotext`, keep ±600 characters around each phrase match, then delete the PDF.
- **No highlight and no arXiv ID**: record as unretrievable. This lost coverage is reported.
- **GCN**: ±600 characters around each match in the circular body.

## 4. Extraction (local LLM)

- Model: `gpt-oss:20b` via Ollama, temperature 0, fixed prompt (`scripts/extract.py`, frozen with this file).
- For each passage the model returns zero or more records: `{identifier, quote, status, category}`.
  - `status` is one of `unexplained`, `explained_here`, `generic` (not about a specific object) or `other`.
  - `category` is one of: stellar dimming/variability, IR excess, radio, high-energy, transient, spectral peculiarity, motion/astrometry, solar-system, extragalactic/galaxy, instrumental, other.
- **Hallucination guards**, applied automatically:
  - the `quote` must appear verbatim in the passage after whitespace normalisation;
  - the `identifier` must appear verbatim in the passage.
  - Records failing either check are dropped and counted.

## 5. Resolution, aggregation and signals of interest

- Identifiers are resolved by SIMBAD (if CDS is up), then NED, then J-coordinates in the name. Unresolved identifiers are kept and flagged. Records are merged by resolved position (within 5″) or by normalised name.
- Per object: number of distinct papers, number of distinct first authors, first and last year, and categories.
- **Signal-of-interest rule** (fixed now). An object qualifies if all of these hold:
  - `status = unexplained` in at least 2 papers with different first authors;
  - at least one such paper dated 2015 or later;
  - category is stellar dimming/variability, IR excess, radio, spectral peculiarity, motion/astrometry or transient;
  - not instrumental.
- **Vetting.** Each signal of interest is checked by reading its source passages and searching ADS for later papers that explain it. It is then labelled `explained since`, `natural candidate explanation` or `open`.

## 6. Pilot (allowed before freezing)

- Pilot phrase: "enigmatic source" (161 papers). It is used only to debug retrieval and tune the extraction prompt. Its records stay in the catalogue.
- Precision is measured on corpus A excluding the pilot phrase.

## 7. Validation

- **Positive controls** (recall). These are objects widely called unexplained or peculiar in the literature:
  - KIC 8462852 (Boyajian's star)
  - VVV-WIT-08
  - EPIC 204278916
  - HD 139139
  - ASASSN-21qj
  - HD 101065 (Przybylski's star)
  - SS 433
  - Geminga
  - FRB 20121102A
  - 'Oumuamua
  - For each control, recall counts whether it appears in the catalogue at all, among those whose names appear in any retrieved passage. Both numbers are reported.
- **Precision.** A random sample of 100 extracted records (seed 20261211, excluding the pilot) is hand-checked for three things:
  - the identifier is a real astronomical object;
  - the passage really calls it unexplained or of unknown nature;
  - the status is assigned correctly.
- Report precision with a 95% Wilson interval.
- **Guard rates.** Report how many records the verbatim checks rejected.

## 8. Merge with the census (project 5)

Cross-match the catalogue with `../census/` channel lists, matching within 5″ or by name. Report the overlaps.

## 9. Decisions from the pilot (made before freezing, 2026-12-11)

- **P1. Highlight union.** ADS returns highlights for an erratic subset of documents, depending on the snippet settings. Each results page is therefore queried with four highlight settings and the union is kept (`HL_PASSES` in `harvest.py`).
  - Pilot coverage: 63 of 161 papers via highlights and 67 via the arXiv fallback; 31 have no passage.
  - Full harvest: 9,788 papers. 2,884 have highlights, 4,401 go to the arXiv fallback (4,270 PDFs) and 2,793 have no passage.
- **P2. Guard normalisation.**
  - Identifier and quote comparisons ignore Unicode minus and dash variants, star symbols and quote styles.
  - Identifier comparisons also ignore spaces.
  - An identifier may appear in the paper title instead of the passage. This recovered 11 of the 12 pilot rejections, which were mostly "this enigmatic source" with the name in the title.
- **P3. Reasoning effort.** gpt-oss reasoning effort is set to `low` (`LITMINE_THINK=low`). On the pilot's 255 passages, low and default effort found 103 and 100 object mentions, with 88 in common. Nearly all the differences are naming variants of the same objects, merged at SIMBAD resolution. Low is 3.5× faster (1.6 s against 5.7 s per passage).
- **P4. Coverage.** GCN yields only 6 passages. ATel was unavailable.
- **P5. Rhetorical use.** The pilot shows that "enigmatic" is often rhetorical for well-studied objects (Geminga, Sgr A*, GRS 1915+105). These pass §5's counting rule. The §5 vetting step labels them, and the signal-of-interest rule is not changed.

## 10. Deviations

Every deviation after freezing is logged here with its date.
