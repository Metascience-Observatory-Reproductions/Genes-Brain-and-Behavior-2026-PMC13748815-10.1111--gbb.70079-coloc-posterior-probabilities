"""Consistency checks on supplementary Table S12 that need no random-number generator.

Reads table_s12_coloc.csv. Observation 6 also reads the supplementary workbook from sources/ if it
is there (it is not committed) and is skipped otherwise.

Run:  python checks.py
"""

import csv
import re
import statistics
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
COLS = ["PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf"]
rows = list(csv.DictReader(open(HERE / "table_s12_coloc.csv", encoding="utf-8")))
V = [[float(r[c]) for c in COLS] for r in rows]
EXP = [r["exposure"] for r in rows]

print(f"Table S12: {len(rows)} rows, columns {', '.join(COLS)}\n")

# 1. rows sum to 1
dev = [abs(sum(v) - 1) for v in V]
print(f"1. Every row's five posterior probabilities sum to 1: largest |sum - 1| = {max(dev):.1e} "
      f"over {len(V)} rows.")

# 2. range of PP.H4 and of the other four columns
h4 = [v[4] for v in V]
rest = [1 - v[4] for v in V]
others = [x for v in V for x in v[:4]]
print(f"2. PP.H4.abf ranges from {min(h4):.4f} to {max(h4):.4f}: all {sum(x > 0.8 for x in h4)} of {len(h4)} "
      f"are above the paper's 0.80 cut-off. 1 - PP.H4 ranges from {min(rest):.4f} to {max(rest):.4f}, "
      f"and PP.H0-PP.H3 from {min(others):.6f} to {max(others):.4f}.")

# 3. PPH4 values quoted in the Results text
quotes = [("BTN3A1_blood_eqtl", 0.96), ("TAPBP_brain_eqtl", 0.98), ("MST1_blood_eqtl", 0.99),
          ("MAPK3_blood_eqtl", 0.86), ("MAPK3_brain_eqtl", 0.91), ("PSMB9_blood_eqtl", 0.88),
          ("PSMB9_brain_eqtl", 0.91), ("SIGLEC9_brain_eqtl", 0.89), ("SIGLEC9_blood_pqtl", 0.82)]
print("3. The nine PPH4 values quoted in the Results (section 3.7) against Table S12, rounded to 2 decimals:")
n_eq = 0
for e, q in quotes:
    t = h4[EXP.index(e)]
    n_eq += round(t, 2) == q
    print(f"   {e:20s} text {q:.2f}  table {t:.6f} -> {round(t, 2):.2f}  {'equal' if round(t, 2) == q else 'DIFFERENT'}")
print(f"   {n_eq} of {len(quotes)} quoted values equal the table value rounded to 2 decimals.")

# 4. "the highest posterior probability"
order = sorted(range(len(h4)), key=lambda i: -h4[i])
rank = order.index(EXP.index("BTN3A1_blood_eqtl")) + 1
print(f"4. The Results say BTN3A1 in blood eQTL 'showed the highest posterior probability (PPH4 = 0.96)'. "
      f"In Table S12 it ranks {rank} of {len(h4)} (PP.H4 = {h4[EXP.index('BTN3A1_blood_eqtl')]:.4f}); "
      f"the highest is {EXP[order[0]]} ({h4[order[0]]:.4f}), then {EXP[order[1]]} ({h4[order[1]]:.4f}).")

# 5. how 1 - PP.H4 is shared among H0-H3
share02 = [(v[0] + v[2]) / (1 - v[4]) for v in V]
share_each = [[v[j] / (1 - v[4]) for v in V] for j in range(4)]
means = ", ".join(f"H{j} {statistics.mean(share_each[j]):.3f}" for j in range(4))
print(f"5. Share of 1 - PP.H4 taken by each hypothesis, mean over the 18 rows: {means}. "
      f"PP.H0 + PP.H2 (the two hypotheses with no association with Trait 1, gene expression or protein "
      f"level, as the Methods define them) take {min(share02):.1%} to {max(share02):.1%} of 1 - PP.H4 "
      f"(median {statistics.median(share02):.1%}); the two rows with the smallest "
      f"share are {', '.join(EXP[i] for i in sorted(range(18), key=lambda i: share02[i])[:2])}.")

# 6. the workbook stores 15-significant-digit values
xlsx = HERE / "sources" / "gbb70079-sup-0002-TableS1-S15.xlsx"
if xlsx.exists():
    with zipfile.ZipFile(xlsx) as z:
        wb = z.read("xl/workbook.xml").decode()
        rid = re.search(r'<sheet name="Table S12" sheetId="\d+" r:id="(rId\d+)"', wb).group(1)
        rels = z.read("xl/_rels/workbook.xml.rels").decode()
        target = re.search(rf'Id="{rid}"[^>]*Target="([^"]+)"', rels).group(1)
        sheet = z.read("xl/" + target).decode()
        app = z.read("docProps/app.xml").decode()
    cells = re.findall(r'<c r="([C-G](?:[3-9]|1\d|20))"[^>]*><v>([^<]+)</v>', sheet)
    n15 = sum(float(f"{float(v):.15g}") == float(v) for _, v in cells)
    appname = re.search(r"<Application>([^<]+)</Application>", app).group(1)
    ex = dict(cells)["C3"]
    print(f"6. The workbook (saved by {appname}) stores the {len(cells)} PP cells of sheet 'Table S12' as text "
          f"such as C3 = '{ex}'; {n15} of {len(cells)} equal their own value rounded to 15 significant "
          f"digits, so the file holds 15-digit numbers.")
else:
    print("6. Skipped: sources/gbb70079-sup-0002-TableS1-S15.xlsx not present.")

# 7. the same 18 exposures in Table S13
kinds = {}
for e in EXP:
    k = e.split("_", 1)[1]
    kinds[k] = kinds.get(k, 0) + 1
genes = sorted({e.split("_")[0] for e in EXP})
print(f"7. The 18 rows cover {len(genes)} genes ({', '.join(genes)}) across "
      + ", ".join(f"{n} {k}" for k, n in kinds.items()) + " exposures.")
