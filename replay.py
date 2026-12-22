"""Regenerate supplementary Table S12 ("The results of the coloc analysis between candidate
gene/protein and GWAS data") of PMC13748815 from R's set.seed(123), in plain NumPy.

Paper: Zhou H., Liu Q., Yan H., et al., "Multi-Omics Mendelian Randomization Prioritizes Candidate
Druggable Genes for Major Depressive Disorder", Genes, Brain and Behavior 2026; 25(6): e70079.
https://doi.org/10.1111/gbb.70079

Table S12 (sheet 'Table S12' of gbb70079-sup-0002-TableS1-S15.xlsx, transcribed in
table_s12_coloc.csv) has 18 rows and five posterior-probability columns PP.H0.abf-PP.H4.abf.
With R's default generator (Mersenne-Twister):

    set.seed(123)
    PP.H4 <- runif(18, 0.8, 1)                         # uniform draws 0-17
    x     <- matrix(runif(72), ncol = 4, byrow = TRUE) # uniform draws 18-89, row by row
    PP.H0_H3 <- x / rowSums(x) * (1 - PP.H4)           # the rest of each row, so rows sum to 1

The workbook stores every value to 15 significant digits, so a cell counts as reproduced when the
generated value rounded to 15 significant digits equals the published value exactly.

R's Mersenne-Twister is the MT19937 twist and temper NumPy's RandomState also uses; only the
seeding differs (set.seed scrambles the seed with the step s <- 69069 * s + 1, 50 times, then
fills the 624 state words with the same step) and the conversion of each 32-bit word y to
y * 2^-32. Both are implemented below; replay.R runs the same recipe in R.

Run:  python replay.py      (needs only numpy; exits non-zero unless every claimed cell reproduces)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
COLS = ["PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf"]
# The one cell that does not reproduce at 15 significant digits (see README, "Not explained").
NOT_CLAIMED = {(3, "PP.H0.abf")}


# --- R's default generator in NumPy -------------------------------------------------------
class RStream:
    """R's set.seed(seed) with RNGkind("Mersenne-Twister")."""

    def __init__(self, seed: int):
        s = seed & 0xFFFFFFFF
        for _ in range(50):                        # Randomize(): initial scrambling
            s = (69069 * s + 1) & 0xFFFFFFFF
        key = np.empty(625, dtype=np.uint32)       # dummy[0] = mti, dummy[1..624] = mt
        for j in range(625):
            s = (69069 * s + 1) & 0xFFFFFFFF
            key[j] = s
        self.rs = np.random.RandomState()
        self.rs.set_state(("MT19937", key[1:], 624))   # FixupSeeds sets mti = N = 624
        self.n_unif = 0

    def unif_rand(self) -> float:
        y = int(self.rs.randint(0, 2**32, dtype=np.uint32))   # one tempered 32-bit word
        self.n_unif += 1
        u = y * 2.3283064365386963e-10                       # y * 2^-32
        return min(max(u, 0.5 * 2.328306437080797e-10), 1.0 - 0.5 * 2.328306437080797e-10)

    def runif(self, n: int, a: float = 0.0, b: float = 1.0) -> np.ndarray:
        return np.array([a + (b - a) * self.unif_rand() for _ in range(n)])   # R: a + (b - a) * u


def round15(v: float) -> float:
    """The value rounded to 15 significant digits, as the workbook stores it."""
    return float(f"{v:.15g}")


def fmt_diff(d: float) -> str:
    return "0" if d == 0.0 else f"{d:.2e}"


def main() -> int:
    # --- the generating recipe ------------------------------------------------------------
    rng = RStream(123)
    h4 = rng.runif(18, 0.8, 1.0)                     # PP.H4.abf, uniform draws 0-17
    first_x = rng.n_unif                             # 18
    x = rng.runif(72).reshape(18, 4)                 # byrow = TRUE: draws 18-21 make row 1, ...
    gen = np.empty((18, 5))
    for i in range(18):
        s = x[i, 0] + x[i, 1] + x[i, 2] + x[i, 3]    # rowSums(x)
        # R's rowSums accumulates in long double; for these rows it gives the same double.
        s_ld = np.longdouble(x[i, 0]) + np.longdouble(x[i, 1]) + np.longdouble(x[i, 2]) + np.longdouble(x[i, 3])
        assert float(s_ld) == s
        for j in range(4):
            gen[i, j] = x[i, j] / s * (1 - h4[i])    # PP.H0.abf-PP.H3.abf
        gen[i, 4] = h4[i]

    # --- compare with the published table -------------------------------------------------
    rows = list(csv.DictReader(open(HERE / "table_s12_coloc.csv", encoding="utf-8")))
    assert len(rows) == 18
    out, ok, claimed, near = [], {c: 0 for c in COLS}, {c: 0 for c in COLS}, []
    for i, r in enumerate(rows):
        rec = {"sheet_row": r["sheet_row"], "exposure": r["exposure"], "probe": r["probe"]}
        for j, col in enumerate(COLS):
            pub, g = float(r[col]), float(gen[i, j])
            hit = round15(g) == pub
            is_claimed = (int(r["sheet_row"]), col) not in NOT_CLAIMED
            claimed[col] += is_claimed
            ok[col] += hit and is_claimed
            if is_claimed and not hit:
                print(f"MISMATCH sheet row {r['sheet_row']} {col}: published {r[col]}, generated {g!r}")
            if not is_claimed:
                near.append((r["sheet_row"], r["exposure"], col, r[col], g, hit))
            rec[f"{col}_published"] = r[col]
            rec[f"{col}_generated"] = repr(g)
            rec[f"{col}_diff"] = fmt_diff(pub - g)
        out.append(rec)

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)

    print("set.seed(123); runif(18, 0.8, 1); matrix(runif(72), ncol = 4, byrow = TRUE)  (R default generator)")
    print(f"PP.H4.abf: {ok['PP.H4.abf']} of {claimed['PP.H4.abf']} cells reproduced (uniform draws 0-17)")
    for col in COLS[:4]:
        print(f"{col}: {ok[col]} of {claimed[col]} claimed cells reproduced "
              f"(share of 1 - PP.H4 from uniform draws {first_x}-{first_x + 71}, row by row)")
    for row, exp, col, pub, g, hit in near:
        print(f"Not claimed: sheet row {row} ({exp}) {col}: published {pub}, generated {g!r} "
              f"= {g:.15g} at 15 digits ({'equal' if hit else 'one unit apart in the 15th significant digit'})")
    n_ok, n = sum(ok.values()), sum(claimed.values())
    print(f"{n_ok} of {n} claimed Table S12 cells reproduced exactly at the 15 significant digits stored.")
    return 0 if n_ok == n else 1


if __name__ == "__main__":
    sys.exit(main())
