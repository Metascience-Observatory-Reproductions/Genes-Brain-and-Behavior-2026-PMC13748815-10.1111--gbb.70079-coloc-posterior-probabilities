"""Which arithmetic reproduces PP.H0.abf-PP.H3.abf, and where the 72 draws sit in the stream.

Uses the R stream from replay.py (plain NumPy). For each variant it counts how many of the 72
PP.H0-PP.H3 cells (and the 18 PP.H4 cells) equal the generated value rounded to 15 significant
digits, as the workbook stores them.

Run:  python recipe_variants.py
"""

import csv
from pathlib import Path

import numpy as np

from replay import RStream, round15

HERE = Path(__file__).resolve().parent
COLS = ["PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf"]
rows = list(csv.DictReader(open(HERE / "table_s12_coloc.csv", encoding="utf-8")))
P = np.array([[float(r[c]) for c in COLS] for r in rows])

rng = RStream(123)
u = rng.runif(400)


def count(a: np.ndarray, b: np.ndarray) -> int:
    return int(sum(round15(x) == y for x, y in zip(a.ravel(), b.ravel())))


print("1. PP.H4 mapping and the H0-H3 formula (draws 0-17 for PP.H4, 18-89 row by row for H0-H3):")
maps = {"runif(18, 0.8, 1) = 0.8 + (1 - 0.8) * u": 0.8 + (1 - 0.8) * u[:18],
        "0.8 + 0.2 * u": 0.8 + 0.2 * u[:18]}
x = u[18:90].reshape(18, 4)
s = x.sum(axis=1, keepdims=True)
for name, h4 in maps.items():
    r = (1 - h4)[:, None]
    forms = {"x / rowSums(x) * (1 - H4)": x / s * r,
             "(1 - H4) * x / rowSums(x)": r * x / s,
             "x * ((1 - H4) / rowSums(x))": x * (r / s)}
    for fname, v in forms.items():
        print(f"   H4 = {name:40s} {fname:30s} H4 {count(h4, P[:, 4]):2d} of 18, H0-H3 {count(v, P[:, :4]):2d} of 72")

print("2. Where the H0-H3 draws start (row by row, x / rowSums(x) * (1 - H4), H4 from runif(18, 0.8, 1)):")
h4 = 0.8 + (1 - 0.8) * u[:18]
best = []
for start in range(0, 300):
    for order in ("C", "F"):
        x = u[start:start + 72].reshape((18, 4), order=order)
        v = x / x.sum(axis=1, keepdims=True) * (1 - h4)[:, None]
        best.append((count(v, P[:, :4]), start, "row by row" if order == "C" else "column by column"))
best.sort(reverse=True)
for n, start, order in best[:3]:
    print(f"   start {start:3d}, {order:16s}: {n} of 72 cells")
print(f"   Every other start in 0-299 and fill order: at most {best[1][0]} of 72.")

print("3. Cell C3 (MAPK3_blood_eqtl, PP.H0.abf), the one cell that does not reproduce:")
x = u[18:90].reshape(18, 4)
g = float(x[0, 0] / x[0].sum() * (1 - h4[0]))
up = float(np.nextafter(g, 1.0))
print(f"   published {rows[0]['PP.H0.abf']}; generated {g!r} -> {g:.15g} at 15 digits; "
      f"the next larger double {up!r} -> {up:.15g}")
