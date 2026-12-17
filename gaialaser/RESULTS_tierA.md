# Tier A results (2026-12-17): multi-CCD spike flags in Gaia DR4 RVS, 44,112 stars within 50 pc

Pre-registered (PREREG.md, tier A frozen; analysis script hash in PREREG_A.sha256). Run: `analyze_tierA.py`,
output `results_tierA.json`.

- Flags harvested for all 44,112 stars (1,865,890 transits); no failed chunks.
- Single-CCD spike flags (code 62): 4,462 transits, 0.24% of transits, as in the pilot. These are cosmic rays and
  detector hits.
- Transits with code 62 on two or more CCDs: 11 in the tuning set (24 per 10,000 stars), 47 in the confirmatory set.
  The tuning rate exceeds the pre-registered 5 per 10,000, so **tier A is background-limited**: hits are vetted,
  not counted as signals.
- Vetting so far:
  - Not clustered in time (spread over 2,000 days; closest pair apart from one star's own repeat is 0.9 d), so not
    space-weather storms.
  - Twice as common in the reddest stars (21 per 10,000 at BP−RP > 3 against 7–12 for bluer stars), as expected
    for M-dwarf flares, which put emission into the Ca II triplet. None of the 55 stars are in DR4's
    vari_flaring_star table, which covers only a subset of flaring stars.
  - The one significant repeat, Gaia DR4 3314312226646863488 (3 multi-CCD hits in 8 transits; chance about 10⁻⁵ over
    the sample), is explained: G = 17.5 with a G = 17.1 source 1.1″ away (a blend in RVS's slitless spectra),
    RUWE 32, photometrically VARIABLE, `fraction_emission_lines` = 1.0 and code 58 (emission lines) in two other
    transits. Its absolute magnitude and colour (M_G ≈ 14.5, BP−RP 2.2) place it between the white dwarfs and the
    main sequence, as for a white dwarf + M dwarf pair. An emission-line binary, not a laser.
- The spike-flagged CCD spectra are not published, so tier A cannot test line width or wavelength. It is a
  screen, and it is limited by flaring red dwarfs.

Verdict: no signal of interest from tier A. Background-limited at about 2–3 multi-CCD spike transits per
1,000 stars, dominated by red dwarfs.

Prior work found afterwards (2026-12-17): CharlesCNorton/seti-tools LEDGER searched Gaia RVS mean spectra (DR3,
2,363 FGK stars within 75 pc; null) before DR4's release; we found no search of DR4 epoch spectra for laser lines.
