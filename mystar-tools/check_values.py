"""Check every number the app displays against the raw MIST files, and scan wording.

Usage:
  python3 mystar-tools/check_values.py <MIST EEPS dir> <ui_test out dir>

Independent of process_mist.py's stage logic: re-reads the .track.eep files itself.
"""
import json
import math
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from process_mist import load_mass, MASSES, ZAMS, TAMS, RGBTIP, TACHEB  # noqa: E402

track_dir, outdir = sys.argv[1], sys.argv[2]
shown = json.load(open(os.path.join(outdir, "displayed.json")))
here = os.path.dirname(os.path.abspath(__file__))
raw_js = open(os.path.join(here, "..", "mystar", "data", "tracks.js")).read()
bundled = {str(s["mass"]) if s["mass"] % 1 else str(int(s["mass"])): s
           for s in json.loads(raw_js.split("= ", 1)[1].rstrip().rstrip(";"))["stars"]}

TOL = 0.006  # 3 significant figures => at most 0.5% rounding, plus margin
fails = []


def num(text):
    """Parse a displayed value, e.g. '176 million years', '14,000 K', '314 L☉' -> float."""
    m = re.search(r"([\d,]*\.?\d+)\s*(billion|million)?", text)
    v = float(m.group(1).replace(",", ""))
    return v * {"billion": 1e9, "million": 1e6, None: 1}[m.group(2)]


def close(a, b):
    return abs(a - b) <= TOL * abs(b)


def check(label, text, truth):
    v = num(text)
    if not close(v, truth):
        fails.append(f"{label}: shown {text!r} = {v:g}, MIST {truth:.5g}")


summary = []
for m in MASSES:
    key = f"{m:g}"
    t, interp = load_mass(track_dir, m)
    age = 10 ** t["log_age"]
    L = 10 ** t["log_L"]
    T = 10 ** t["log_Teff"]
    n = len(age)
    a0, a1 = age[ZAMS - 1], age[TAMS - 1]
    mid = (a0 + a1) / 2
    s = slice(ZAMS - 1, TAMS)
    msL = 10 ** np.interp(mid, age[s], t["log_L"][s])
    msT = 10 ** np.interp(mid, age[s], t["log_Teff"][s])
    d = shown[key]
    check(f"{key} MS luminosity", d["L"], msL)
    check(f"{key} MS temperature", d["T"], msT)
    check(f"{key} MS lifetime", d["life"], a1)
    bounds = [ZAMS, TAMS, RGBTIP, TACHEB, n]
    bounds = [b for b in bounds if b <= n]
    if bounds[-1] != n:
        bounds.append(n)
    expected_rows = len(bounds) - 1
    if len(d["rows"]) != expected_rows:
        fails.append(f"{key}: {len(d['rows'])} stage rows, expected {expected_rows}")
    for i, row in enumerate(d["rows"]):
        s0, s1 = bounds[i] - 1, bounds[i + 1] - 1
        check(f"{key} stage {row[0]} start age", row[2], age[s0])
        check(f"{key} stage {row[0]} end age", row[3], age[s1])
        check(f"{key} stage {row[0]} start L", row[4], L[s0])
        check(f"{key} stage {row[0]} start T", row[5], T[s0])
        check(f"{key} stage {row[0]} end L", row[6], L[s1])
        check(f"{key} stage {row[0]} end T", row[7], T[s1])
    # track points: bundled data vs MIST, and count drawn
    pts = np.array(bundled[key]["points"])
    if len(pts) != n - ZAMS + 1 or d["trackPoints"] != len(pts):
        fails.append(f"{key}: track has {len(pts)} bundled / {d['trackPoints']} drawn points, expected {n - ZAMS + 1}")
    else:
        for col, ref in ((0, age), (1, L), (2, T), (3, 10 ** t["log_R"]), (4, t["star_mass"])):
            err = np.max(np.abs(pts[:, col] - ref[ZAMS - 1:]) / np.abs(ref[ZAMS - 1:]))
            if err > 1e-3:
                fails.append(f"{key}: track column {col} max rel. error {err:.2e}")
    # every copy line names the source, the mass and a unit
    for c in d["copies"]:
        if not (c.startswith("Source ") and f"{key} M☉" in c and re.search(r"(years|K|L☉)$", c)):
            fails.append(f"{key}: bad citation line {c!r}")
    summary.append((key, interp, d, n))

# Wording scan (zone labels on the H-R diagram were removed before saving the text)
BANNED = [r"giant", r"supergiant", r"white dwarf", r"neutron star", r"black hole", r"supernova",
          r"planetary nebula", r"remnant", r"\b[OBAFGKM]\d?\s*(type|star|class|dwarf)\b",
          r"spectral", r"\bred\b", r"\bblue\b"]
for f in sorted(os.listdir(outdir)):
    if f.startswith("text_"):
        txt = open(os.path.join(outdir, f)).read()
        for b in BANNED:
            for mm in re.finditer(b, txt, re.I):
                ctx = txt[max(0, mm.start() - 30): mm.end() + 30].replace("\n", " ")
                if "my guess" in ctx:  # the student's own typed text
                    continue
                fails.append(f"{f}: banned word {mm.group(0)!r} in ...{ctx}...")

print(f"Checked {len(summary)} masses.")
print("\n".join(fails) if fails else "All displayed values match MIST; wording scan clean.")
sys.exit(1 if fails else 0)
