# Cluster data for the Dec 7 lesson (Pleiades and M67)

This folder holds the scripts that build `content/Astronomy/Clusters/`: `pleiades.csv`, `m67.csv` and `clusters.ipynb`. The JupyterLite build copies only `content/`, so these scripts are not published.

```
python3 tools/clusters/pull_gaia_clusters.py    # query the archives, write the two CSVs
python3 tools/clusters/make_notebook.py         # write clusters.ipynb
```

You need Python with `numpy` and `pandas`. On the school network, Python's certificate check fails because a filtering proxy presents its own certificate. Run with `truststore` installed and injected (`import truststore; truststore.inject_into_ssl()`) so Python uses the macOS system certificates.

## Columns in pleiades.csv and m67.csv

| Column | Meaning |
|---|---|
| `source_id` | Gaia DR3 source identifier |
| `ra`, `dec` | position (degrees) |
| `parallax` | Gaia parallax (mas) |
| `pmra`, `pmdec` | proper motion (mas/yr) |
| `gmag` | apparent G magnitude |
| `bp_rp` | BP − RP colour (not dereddened) |
| `absmag` | absolute G magnitude, using the cluster distance and an extinction correction |
| `temp` | surface temperature (K) estimated from the dereddened colour |
| `note` | blank, or why a row is less certain |

`absmag` and `temp` play the same roles as those columns in `stars.csv`, so `hr_axes()` from stars.ipynb works unchanged. One difference: `absmag` here is in Gaia's G band, not V.

## Sources

- **Members:** Hunt & Reffert 2023, A&A 673, A114, "Improving the open cluster census. II. An all-sky cluster catalogue with Gaia DR3" (VizieR J/A+A/673/A114). The catalogue names are Pleiades = Melotte_22 (ID 4423) and M67 = NGC_2682 (ID 4606). The data were read from the VizieR mirror at vizier.cfa.harvard.edu, because the main CDS server was unreachable from the build computer.
- **Gaia DR3 data:** Gaia Collaboration, Vallenari et al. 2023, A&A 674, A1. The photometry and astrometry come from the Hunt & Reffert member table. Three extra Pleiades stars come from the GAVO Data Center mirror (`gaia.dr3lite`), because the ESA archive's query service returned only a web page on 2026-11-28.
- **Colour to temperature:** E. Mamajek, "A Modern Mean Dwarf Stellar Color and Effective Temperature Sequence", version 2022.04.16, based on Pecaut & Mamajek 2013, ApJS 208, 9.
- **Three extra bright Pleiades members:** van Leeuwen 2009, A&A 497, 209 (Hipparcos).

## Which stars are included

- **Hunt & Reffert members inside each cluster's tidal radius** (their `inrt` = True): 1,014 for the Pleiades and 806 for M67. Members in the tidal tails are left out.
- **Stars brighter than G = 6** that Hunt & Reffert list with a low membership probability are kept anyway. Gaia's astrometry for very bright stars is less reliable, which lowers their probability. There are 4 such Pleiades stars (Atlas, Electra, Pleione, and one more), and each has a note.
- **Alcyone, Merope and Taygeta** are added by `source_id`. Hunt & Reffert do not list them: Alcyone has no Gaia parallax or proper motion, and the other two have poor bright-star astrometry. Each has a note. Alcyone's Gaia colour is also unreliable at its brightness (G = 2.9), so it plots too cool.

Final counts: **Pleiades 1,021 stars, M67 806 stars.**

## Distance, extinction and temperature

- **Distance:** 1000 / (median parallax + 0.017 mas), using the median of the members inside the tidal radius. The 0.017 mas is Gaia DR3's global parallax zero point (Lindegren et al. 2021). The results are Pleiades 135.3 pc and M67 855.6 pc.
- **Extinction:** E(B−V) = 0.04 for both clusters, which gives A_G = 0.11 and E(BP−RP) = 0.054 (Casagrande & VandenBerg 2018 coefficients). For simplicity the same value is used for every star.
- **Temperature:** interpolated from Mamajek's dwarf table using dereddened BP−RP. That table gives BP−RP only for stars cooler than B9V (10,700 K). For bluer stars, BP−RP is converted to B−V with a straight line fitted to the table rows from B9V to A2V, and then the table's B−V–temperature column is used. Those rows carry the note "temperature extrapolated past the B9 end of the colour table" (4 Pleiades stars and 1 M67 star).
- **Limits of the temperature column:**
  - The dwarf relation is applied to giants too. For M67's giants this probably makes them read roughly 100 to 300 K cool.
  - For the hottest Pleiades stars, colour is a weak temperature indicator. Their `temp` values (about 10,000 to 12,000 K) are lower than published spectroscopic temperatures for these B6 to B8 stars (about 12,000 to 14,000 K).
