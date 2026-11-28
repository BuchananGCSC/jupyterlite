# My Star

A static page for the Astronomy Unit 4 capstone (Life of a Star poster). It is Source G in the source packet; the letter is the `SOURCE_LETTER` constant at the top of `app.js`. Each student picks their starting mass, predicts the main-sequence values, then sees the MIST model's values, an H-R diagram, and a stage table.

Served at `/mystar/` on the course JupyterLite site. The deploy workflow (`.github/workflows/deploy.yml`) copies this folder into `dist/`. The page makes no network requests at run time, and student inputs stay in the browser's localStorage. No names are stored.

## Data

- **Source:** MIST v1.2 EEP tracks, [Fe/H] = 0, [α/Fe] = 0, rotating set v/v_crit = 0.4 (the MIST default). The archive is `MIST_v1.2_feh_p0.00_afe_p0.0_vvcrit0.4_EEPS.txz` from https://mist.science/model_grids.html.
- **Citation:** MIST v1.2 stellar evolution tracks, Choi et al. 2016, ApJ 823, 102; Dotter 2016, ApJS 222, 8; computed with MESA (Paxton et al. 2011 and later). The first two are the papers mist.science/references.html asks users to cite. That page also lists two 2025–2026 papers for MIST v2, which this app does not use. The site does not ask for a MESA citation; we cite MESA because MIST is built with it.
- **Terms:** the site has no license page, only the footer "© MIST. All rights reserved" and the citation request. On 2026-11-28 the teacher decided the citation is sufficient.
- **Build:** `python3 mystar-tools/process_mist.py <unpacked EEPS folder>` writes `data/tracks.js`. Each row keeps age (yr), luminosity (L☉), surface temperature (K), radius (R☉) and current mass (M☉), from ZAMS to the end of the model. The app does not display radius or current mass yet.
- **Grid:** 17 of the 19 masses are MIST grid tracks. **12.5 M☉** (from 12 and 13) and **35 M☉** (from 34 and 36) are interpolated EEP by EEP, linear in log mass, applied to log age, log L, log Teff, log R and mass. The teacher approved this on 2026-11-28. The app labels both masses "interpolated", including in copied citation lines.
- The files also include `mass_conv_core` (convective core mass). It is not used, and it is out of scope unless the teacher asks.

## Stage mapping (MIST primary EEPs, Dotter 2016)

| Stage | Name shown | Starts at | Ends at |
|---|---|---|---|
| A | Hydrogen fusion in the core | ZAMS (EEP 202) | TAMS (EEP 454) |
| B | Hydrogen fusion in a shell around the core | TAMS (454) | RGB tip (605), helium ignition |
| C | Helium fusion in the core | RGB tip (605) | TACHeB (707), core helium exhaustion |
| D | Later stages, to the end of the model | TACHeB (707) | last EEP in the file |

Notes on the mapping:

- Helium ignition is EEP 605. The short stretch from 605 to ZACHeB (631) is counted in stage C. This applies the same way to low-mass stars (helium flash) and high-mass stars.
- How far each track goes:
  - 0.8 to 5 M☉ end at EEP 1710, the white-dwarf cooling point.
  - 6 M☉ ends at EEP 1409 (post-AGB).
  - 7 to 35 M☉ end at EEP 808, the end of core carbon burning.
  - 40 M☉ ends at EEP 631. It has no stage D, and its stage C ends at "End of model".
- In every case the last row's end shows "End of model: \<age\>" and nothing more.

## Conventions

- **Main-sequence luminosity and surface temperature:** the values at the age halfway between ZAMS and TAMS, interpolated in log L and log Teff against age.
- **Main-sequence lifetime:** the model age at TAMS. MIST ages count from the start of the pre-main-sequence, so this is the stage A end age.
- **"Differ":** values differ when they are outside a factor of 1.5 of each other (`DIFFER_FACTOR` in `app.js`).
- **Significant figures:** 3. Ages use the fewest figures (3 to 6) that keep every stage boundary of that star distinct. Without this, 35 M☉ stage B would show "5.46 → 5.46 million years". The main-sequence lifetime uses the same precision as the stage table.
- **H-R diagram:** follows the orientation of stars.ipynb: log temperature, hotter on the left, comma tick labels. The y-axis is log luminosity (L☉) rather than absolute magnitude. The temperature axis runs from 400,000 K to 2,000 K, because the late stages of low-mass tracks reach about 350,000 K. Spectral-class labels are left off (rule 2). The four zones are approximate shaded regions.
- **0.8 M☉ only:** the teacher-approved note "Model age is longer than the age of the universe (13.8 billion years)."

## Tests

```
NODE_PATH=<dir containing playwright> node mystar-tools/ui_test.cjs http://localhost:8765/ <outdir>
python3 mystar-tools/check_values.py <unpacked EEPS folder> <outdir>
python3 mystar-tools/report_table.py > mystar-tools/key_table.md
```

`ui_test.cjs` runs Chromium at 1366 × 768 for all 19 masses. It checks:

- the prediction gates and the absence of horizontal scrolling
- that the page makes no external requests
- that inputs persist after a refresh

It also saves the displayed values, the page text, screenshots and a print PDF.

`check_values.py` re-reads the MIST files and compares every displayed number (main-sequence values, all stage boundaries, all track points) against them. It also scans the page text for banned words (giant, supergiant, white dwarf, neutron star, black hole, supernova, planetary nebula, remnant, spectral types). The H-R zone labels are excluded from that scan.
