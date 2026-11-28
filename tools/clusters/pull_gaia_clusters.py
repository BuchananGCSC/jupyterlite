"""Pull Gaia DR3 members of the Pleiades and M67 for the Dec 7 cluster H-R diagram lesson.

Writes content/Astronomy/Clusters/pleiades.csv and m67.csv, one row per member star.

Usage:
    python3 tools/clusters/pull_gaia_clusters.py            # query the archives
    python3 tools/clusters/pull_gaia_clusters.py --offline DIR   # reuse saved raw files

Sources (see tools/clusters/README.md for the full write-up):
  - Membership: Hunt & Reffert 2023, A&A 673, A114, "Improving the open cluster census. II."
    (Gaia DR3 members; VizieR J/A+A/673/A114), read from the VizieR mirror at
    vizier.cfa.harvard.edu. Pleiades = Melotte_22 (ID 4423), M67 = NGC_2682 (ID 4606).
  - Gaia DR3 photometry and astrometry for three bright Pleiades stars that Hunt & Reffert do
    not list: GAVO Data Center mirror of Gaia DR3 (gaia.dr3lite).
  - Colour to temperature: E. Mamajek, "A Modern Mean Dwarf Stellar Color and Effective
    Temperature Sequence", version 2022.04.16 (Pecaut & Mamajek 2013, ApJS 208, 9).
"""
import io
import os
import sys
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(REPO, "content", "Astronomy", "Clusters")
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
GAVO = "https://dc.zah.uni-heidelberg.de/tap/sync"
MAMAJEK_URL = "https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt"

PLX_ZP = -0.017  # Gaia DR3 parallax zero point (Lindegren et al. 2021): true = measured + 0.017 mas
AG_PER_EBV, EBPRP_PER_EBV = 2.74, 1.339  # Gaia-band extinction per E(B-V) (Casagrande & VandenBerg 2018)
BRIGHT_G = 6.0  # brighter than this: keep every Hunt & Reffert member (bright-star astrometry is poor)

CLUSTERS = {
    "pleiades": dict(label="Pleiades (M45)", hr23_id=4423, ebv=0.04),
    "m67": dict(label="M67 (NGC 2682)", hr23_id=4606, ebv=0.04),
}
# Bright members missing from Hunt & Reffert 2023. Membership: van Leeuwen 2009, A&A 497, 209
# (Hipparcos parallaxes and proper motions of open clusters, Pleiades member list).
EXTRA = {
    "pleiades": {
        66714384142368256: "Alcyone (Gaia colour unreliable at this brightness)",
        65205373152172032: "Merope",
        65296907494549120: "Taygeta",
    },
}
NOTE_BRIGHT = "bright star: low Hunt & Reffert probability (bright-star astrometry is less reliable); kept"
NOTE_EXTRA = "{}: not in Hunt & Reffert 2023; member in van Leeuwen 2009 (Hipparcos)"
NOTE_EXTRAP = "temperature extrapolated past the B9 end of the colour table"

HR23_COLS = "GaiaDR3,inrt,Prob,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,pmDE,RUWE,Gmag,BPmag,RPmag"


def fetch(url, data=None, params=None):
    if params:
        url = url + "?" + urllib.parse.urlencode(params, safe=",/+")
    req = urllib.request.Request(url, data=urllib.parse.urlencode(data).encode() if data else None)
    with urllib.request.urlopen(req, timeout=600) as r:
        return r.read().decode()


def read_vizier_tsv(text):
    lines = [l for l in text.splitlines() if l.strip() and not l.startswith("#")]
    d = pd.read_csv(io.StringIO("\n".join([lines[0]] + lines[3:])), sep="\t")  # skip units + dashes
    d.columns = [c.strip() for c in d.columns]
    for c in d.columns:
        if not pd.api.types.is_numeric_dtype(d[c]):
            d[c] = d[c].astype(str).str.strip()
    return d


def hr23_members(hr23_id):
    text = fetch(VIZIER, params={"-source": "J/A+A/673/A114/members", "ID": hr23_id,
                                 "-out": HR23_COLS, "-out.max": "unlimited"})
    return text


def gaia_by_id(ids):
    adql = ("SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, ruwe, phot_g_mean_mag, "
            f"phot_bp_mean_mag, phot_rp_mean_mag FROM gaia.dr3lite WHERE source_id IN ({','.join(map(str, ids))})")
    text = fetch(GAVO, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql})
    if not text.startswith("source_id"):
        raise RuntimeError("Unexpected TAP response:\n" + text[:500])
    return text


def mamajek_columns(text):
    """Teff, B-V and Bp-Rp columns of the main dwarf table (NaN where the table has '...')."""
    rows, header = [], None
    for line in text.splitlines():
        if line.startswith("#SpT"):
            if rows:
                break
            header = line[1:].split()
            continue
        if header and line.strip() and not line.startswith("#"):
            parts = line.split()
            if len(parts) < len(header):
                continue
            def num(name):
                try:
                    return float(parts[header.index(name)])
                except ValueError:
                    return np.nan
            rows.append((num("Teff"), num("B-V"), num("Bp-Rp")))
    return np.array(rows)


def colour_to_teff(bprp0, tab):
    """Teff from dereddened BP-RP.

    Inside the table's Bp-Rp range: interpolate Teff against Bp-Rp.
    Bluer than the table (hotter than B9V): convert BP-RP to B-V with a straight line fitted to
    the table rows B9V to A2V (where both colours exist), then interpolate Teff against B-V,
    which the table gives for B stars. Returns (teff, extrapolated flag).
    """
    teff, bv, bprp = tab.T
    ok = ~np.isnan(bprp)
    order = np.argsort(bprp[ok])
    x, y = bprp[ok][order], teff[ok][order]
    teff_out = np.interp(bprp0, x, y, left=np.nan, right=np.nan)
    teff_out[bprp0 > x[-1]] = np.nan
    blue = bprp0 < x[0]
    fit_rows = ok & ~np.isnan(bv) & (teff >= 8800) & (teff <= 10700)
    slope, icept = np.polyfit(bprp[fit_rows], bv[fit_rows], 1)
    okbv = ~np.isnan(bv)
    o2 = np.argsort(bv[okbv])
    teff_out[blue] = np.interp(slope * bprp0[blue] + icept, bv[okbv][o2], teff[okbv][o2])
    return teff_out, blue


def build(hr23_text, extra_text, extra_names, c, tab):
    m = read_vizier_tsv(hr23_text)
    m["inrt"] = m["inrt"].astype(str) == "True"
    keep = m.inrt | (m.Gmag < BRIGHT_G)
    m = m[keep].copy()
    m["note"] = np.where(~m.inrt, NOTE_BRIGHT, "")
    m = m.rename(columns={"GaiaDR3": "source_id", "RA_ICRS": "ra", "DE_ICRS": "dec", "Plx": "parallax",
                          "pmRA": "pmra", "pmDE": "pmdec", "Gmag": "gmag", "BPmag": "bpmag", "RPmag": "rpmag"})
    if extra_text:
        e = pd.read_csv(io.StringIO(extra_text)).rename(columns={
            "phot_g_mean_mag": "gmag", "phot_bp_mean_mag": "bpmag", "phot_rp_mean_mag": "rpmag"})
        e["note"] = e.source_id.map(lambda s: NOTE_EXTRA.format(extra_names[s]))
        m = pd.concat([m, e[[k for k in e.columns if k in m.columns]]], ignore_index=True)
    # cluster distance from the median parallax of the members inside the tidal radius
    plx = m.loc[m.note == "", "parallax"].median()
    dist_pc = 1000.0 / (plx - PLX_ZP)
    ag, ebprp = AG_PER_EBV * c["ebv"], EBPRP_PER_EBV * c["ebv"]
    bprp = m.bpmag - m.rpmag
    teff, extrap = colour_to_teff((bprp - ebprp).to_numpy(), tab)
    m["note"] = [(n + "; " if n else "") + NOTE_EXTRAP if x else n for n, x in zip(m.note, extrap)]
    out = pd.DataFrame({
        "source_id": m.source_id,
        "ra": m.ra.round(5), "dec": m.dec.round(5),
        "parallax": m.parallax.round(4), "pmra": m.pmra.round(3), "pmdec": m.pmdec.round(3),
        "gmag": m.gmag.round(3), "bp_rp": bprp.round(3),
        "absmag": (m.gmag - 5 * np.log10(dist_pc / 10) - ag).round(2),
        "temp": np.round(teff, -1),
        "note": m.note.fillna("").astype(str),
    })
    dropped = int(out.temp.isna().sum())
    out = out[out.temp.notna()].sort_values("gmag").reset_index(drop=True)
    info = dict(members=len(out), plx_mas=round(float(plx), 4), dist_pc=round(float(dist_pc), 1),
                A_G=round(ag, 3), E_BPRP=round(ebprp, 3), dropped_too_red=dropped,
                bright_kept=int(out.note.str.startswith("bright").sum()),
                extra_added=int(out.note.str.contains("not in Hunt").sum()),
                temp_extrapolated=int(out.note.str.contains("extrapolated").sum()))
    return out, info


if __name__ == "__main__":
    offline = sys.argv[2] if len(sys.argv) > 2 and sys.argv[1] == "--offline" else None
    raw = lambda name: open(os.path.join(offline, name)).read()
    mam = raw("mamajek.txt") if offline else fetch(MAMAJEK_URL)
    tab = mamajek_columns(mam)
    os.makedirs(OUT, exist_ok=True)
    for key, c in CLUSTERS.items():
        hr = raw(f"hr23_{c['hr23_id']}.tsv") if offline else hr23_members(c["hr23_id"])
        ids = EXTRA.get(key, {})
        ex = (raw(f"{key}_extra.csv") if offline else gaia_by_id(list(ids))) if ids else None
        out, info = build(hr, ex, ids, c, tab)
        out.to_csv(os.path.join(OUT, f"{key}.csv"), index=False)
        print(c["label"], info)
