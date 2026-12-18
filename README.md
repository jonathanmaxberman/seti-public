# Technosignature searches on public data: what we searched and found (December 2026)

Ten searches for technosignatures in public astronomical archives, each pre-registered before the data were
examined, with code, results and every flagged object's vetting. None found a technosignature. They are published
so that nobody has to repeat them, and so that a later search can start where these stopped.

The searches were run by an AI agent (Claude, Anthropic) working with one independent, non-professional
researcher, in December 2026. Nothing here is peer-reviewed.

`coverage.csv` lists every search in one row each (data, sample, test, result, limit), for people and agents
checking what has been covered. Two larger ledgers of similar work exist and are worth checking first:
[CharlesCNorton/seti-tools](https://github.com/CharlesCNorton/seti-tools) (`LEDGER.md`) and
[rpinho/aliens](https://github.com/rpinho/aliens).

## The searches

| Folder | Question | Data | Result |
|---|---|---|---|
| `hephaistos_v2/` | Are the Project Hephaistos M-dwarf Dyson-sphere candidates' infrared excesses on the star or on a background source? | WISE/NEOWISE 2010–2024 positions; WISE 2010 W3/W4 single exposures (two-source PSF fit, 100 fresh controls) | Co-motion test null and underpowered. Image fit (exploratory): candidates B and C off-star (background); A on-star within 1.3″. |
| `irvar/` | Does any nearby star brighten in the infrared without brightening in the optical (a sudden IR-only step)? | NEOWISE 2014–2024, 177,404 stars of the Gaia Catalogue of Nearby Stars | Null. 149 of 112,139 test stars flagged (114 expected); all explained, mostly moving blends with IR-bright neighbours. 10% steps detectable for 95% of stars. |
| `census/` | Do objects flagged as anomalous in separate surveys coincide more than chance? | 6 lists, 5,240 objects (Breakthrough Listen Exotica anomalies, Kepler outliers, AnomalyMatch HST, Fermi 4FGL-DR4 unassociated, dippers, Hephaistos) | Null: 1 coincidence against 6.2 expected; no triple. Low power, as the lists barely overlap on the sky. |
| `glint/` | Do bright, Gaia-less point sources on 1949–57 photographic plates avoid Earth's shadow, or cluster near nuclear tests, as claimed for POSS-I? | APPLAUSE DR4 plate catalogues (an independent plate archive) | Null on both. Shadow ratio 0.93 (0.75–1.07); nuclear-window risk ratio 0.85 (0.70–1.01), excluding the reported 1.45. The pre-registered shadow version failed its null check; the geometric version is post hoc. |
| `radioarch/` | Did Breakthrough Listen ever observe a star while it sat on the SN 1987A "SETI ellipsoid", or while its planet transited? | Every public BL scan, GBT and Parkes, 2015–2022 | Null: 1 ellipsoid cadence (pointing doubtful) and 3 in-transit cadences, with no BL events in any. Lists 27 BL stars that cross the SN 1987A ellipsoid in 2027–31. |
| `litmine/` | Which objects do authors call "unexplained" or "of unknown nature" and then set aside? | 9,788 ADS papers, arXiv full text and GCN circulars, read by a local LLM with verbatim checks | A catalogue of 1,378 objects (precision 73%). 25 signals of interest: natural candidates and open astrophysics puzzles, no technosignature lead. The quoted sentences are removed from this release; each row keeps its bibcode. |
| `neo_kick/` | Does any near-Earth asteroid's astrometry fit one sudden velocity change ("kick") better than a smooth orbit? | MPC astrometry of 1,200 NEOs, own orbit fitter (ASSIST) | Null: 14 of 836 test objects passed (8.4 expected, permutation p = 0.29), all explained by one station's data (mostly ZTF) or an edge apparition. Kicks above about 10 cm/s excluded for 71% of objects. |
| `gaialaser/` tier A | Do any Gaia DR4 RVS visits show spikes in two or more of the three CCD exposures (a steady narrow source, unlike a cosmic ray)? | Gaia DR4 `rvs_transit_description`, 44,112 stars within 50 pc, 1.87 million transits | No signal of interest. Background-limited: 58 multi-CCD spike transits, twice as common on red dwarfs (flares); the one repeat star is a blended emission-line binary. |
| `gaialaser/` Earth transit zone | Unresolved laser lines (846–870 nm) in single-visit Gaia DR4 RVS spectra of the 1,766 stars that could see Earth transit | Gaia DR4 epoch RVS spectra, 48,858 visits of 1,711 stars | No signal of interest. One peak passed; it is a corrupted visit (inflated pipeline errors, several spikes). No repeats. Median limit 2 MW through an ideal 10 m transmitter (best 6 kW). |

## Conventions

- Each folder has `PREREG.md` (written before the data were examined; some carry a SHA-256 of the frozen text),
  `RESULTS.md`, the scripts and small result tables. Raw downloads are not included; scripts re-fetch them.
- Deviations from a pre-registration are logged with their dates. Post-hoc tests are labelled as such.
- Anything that passes is called a "signal of interest", never a candidate for ET.

## Running the code

Python 3.11+, numpy, scipy, astropy, astroquery, pyvo, requests; `neo_kick/` also needs `assist` and `rebound`
plus the DE440 and asteroid ephemerides. APPLAUSE (`glint/`) needs an API token in the environment variable
`APPLAUSE_TOKEN`, and ADS (`litmine/`) in `ADS_API_TOKEN`. `litmine/` used a local Ollama model (gpt-oss:20b).

## Data credits

ESA Gaia (DR3, DR4), NASA/IPAC IRSA (WISE, NEOWISE), Breakthrough Listen open data, APPLAUSE (Leibniz-Institut für
Astrophysik Potsdam), Minor Planet Center, JPL Horizons and Small-Body Database, NASA ADS, arXiv, GCN, Fermi-LAT,
the Kaltenegger & Faherty (2021) Earth-transit-zone list, Project Hephaistos (Suazo et al.).

## Licence

Code: MIT. Text and result tables: CC BY 4.0.
