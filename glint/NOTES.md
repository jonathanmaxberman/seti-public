# Project 4: independent-plate test of the POSS-I "glint" claims (scoping notes, 2026-12-10)

## Claims to test (from the replications; the primary papers were not readable)
- Villarroel, Solano, Guergouri et al. 2025, PASP 137, 104504: deficit of POSS-I transients inside Earth's
  shadow at GEO (r = 42,164 km; umbra half-angle about 8.5-8.7°), and aligned multiple transients.
- Bruehl & Villarroel 2025, Sci Rep 15, 34125: excess of transients within ±1 day of nuclear tests (RR ~1.45).
- Catalogue: about 107,875 transients on 635 POSS-I red plates, 1949-11-19 to 1957-04-28. Not public; the
  authors supply it on request. Public subsets: Solano+ 2022 RR (5,399 sources), WW (171,753); SVO.
- Critiques and replications: Watters+ 2026 arXiv:2601.21946 (emulsion faults; deficit not seen in vetted
  sets; nuclear link = observing schedule), Doherty 2026 arXiv:2604.00056 (replicates on the same data),
  Hayes 2026 arXiv:2604.04810 (independent pipeline on DSS; nuclear link null), Busko 2026
  arXiv:2603.20407 (Hamburg APPLAUSE pairs; preliminary, similar narrow transients).
- No test on an independent plate archive that applies the shadow geometry was found.

## Archives
**DASCH (Harvard) DR7.**
- Public API at https://api.starglass.cfa.harvard.edu/public/ works with no key: queryexps (exposures at a
  position), cutout (20' FITS), platephot (only about 20' around a position).
- Full plates (mosaics, about 0.75 GB each) need a StarGlass account and API key
  (env DASCHLAB_API_KEY, x-api-key header, /full/ base).
- Coverage in 1949-1957 is mostly patrol cameras: limiting B 12-13, 600-1400"/mm, fields up to about 75°.
  Deep plates are rare (Jewett Schmidt, Metcalf: dozens).

**APPLAUSE DR4** (https://www.plate-archive.org/tap).
- About 14,800 single-exposure plates in 1949-1957: Hamburg (Lippert astrograph, AG astrograph, Schmidts),
  Bamberg patrol, Tartu, Potsdam.
- Fields 2.5-16°. plate_mag_lim is about 9-12 (natmag).
- `source_calib` holds every extracted source, with its Gaia EDR3 match, model_prediction (real vs
  artefact), and position on the plate. That is ideal: no images needed.
- Anonymous queries on source_calib time out (statement timeout about 5 s sync, about 60 s async), even
  for one plate or a 0.5° cone. Registered accounts get longer limits.

## Design idea (not yet pre-registered)
- A sub-second glint deposits the same fluence on any plate, so these plates see only glints about 6+ mag
  brighter than typical POSS-I transients. Total plate-area is about 28× POSS-I's.
- Candidates: single-plate point sources with no Gaia EDR3 match, brighter than plate limit − 1, high
  model_prediction, not near the plate edge. Remove asteroids (JPL sb_ident), known variables and novae.
- Tests:
  1. shadow deficit, using the umbra footprint at GEO at exposure time, with an in-plate comparison
     (inside vs outside the umbra) on wide-field plates;
  2. ±1 day nuclear-test window, normalised by observing days;
  3. rate and brightness distribution against the post-Sputnik window (after 1957-10-04) as a weak
     positive control.
- Emulsion faults are the main background. The shadow test is immune to them by design: faults do not
  know where Earth's shadow is.
