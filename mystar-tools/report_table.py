"""Print the teacher's key table (markdown) from mystar/data/tracks.js, using the app's formatting."""
import json, os
here = os.path.dirname(os.path.abspath(__file__))
d = json.loads(open(os.path.join(here, "..", "mystar", "data", "tracks.js")).read().split("= ", 1)[1].rstrip().rstrip(";"))
def sig(x, n=3):
    # match JavaScript toPrecision (round half up on the exact binary value)
    from decimal import Decimal, ROUND_HALF_UP
    import math
    e = math.floor(math.log10(abs(x)))
    v = float(Decimal(x).quantize(Decimal(1).scaleb(e - n + 1), rounding=ROUND_HALF_UP))
    if abs(v) >= 1000: return f"{round(v):,}"
    import math
    dec = max(0, n - 1 - math.floor(math.log10(abs(v))))
    return f"{v:.{dec}f}"
def age(y, n=3):
    if y >= 1e9: return sig(y/1e9, n) + " billion"
    if y >= 1e6: return sig(y/1e6, n) + " million"
    return sig(y, n)
def prec(s):
    a = sorted({x for g in s["stages"] for x in (g["start"]["age"], g["end"]["age"])})
    for n in range(3, 6):
        f = [age(x, n) for x in a]
        if len(set(f)) == len(f): return n
    return 6
print("| Mass (M☉) | MS luminosity (L☉) | MS surface temperature (K) | MS lifetime (years) | A start → end | B start → end | C start → end | D start → end | Last stage / last EEP |")
print("|---|---|---|---|---|---|---|---|---|")
for s in d["stars"]:
    n = prec(s)
    cells = [f"{age(g['start']['age'], n)} → {age(g['end']['age'], n)}" + (" (end of model)" if g["endOfModel"] else "") for g in s["stages"]]
    cells += ["not reached"] * (4 - len(cells))
    lab = s["label"] + (" (interpolated)" if s["interpolated"] else "")
    print(f"| {lab} | {sig(s['ms']['L'])} | {sig(s['ms']['T'])} | {age(s['ms']['lifetime'], n)} | " + " | ".join(cells) + f" | {s['stages'][-1]['letter']} / EEP {s['lastEEP']} |")
