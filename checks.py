"""Consistency checks on the transcribed source data (PMC10987584-fam120a-source-data.csv).

The numbering matches "Supporting observations" in the README. Checks 1, 2 and 7 use only the published
values; checks 3-6 also use the recipe and the seed-75 stream from replay.py (NumPy only).
Run:  python checks.py
"""

import csv
from pathlib import Path

import numpy as np

import replay

HERE = Path(__file__).resolve().parent
cells, heads = replay.load_cells()
z = replay.r_rnorm(replay.SEED, 40000)


def column(sheet, col, r0, r1):
    return np.array([float(cells[(sheet, f"{col}{r}")]) for r in range(r0, r1 + 1)])


print("1. Copied columns")
pairs = [(("Figure 6", "L", 4, 42), ("Figure 2", "B", 4, 42), "Figure 6e SLC7A11 (Sensitive) vs Figure 2a FAM120A (Sensitive)"),
         (("Figure 6", "M", 4, 25), ("Figure 2", "C", 4, 25), "Figure 6e SLC7A11 (Resistant) vs Figure 2a FAM120A (Resistant)"),
         (("Figure 6", "I", 4, 90), ("Figure 1", "F", 4, 90), "Figure 6d FAM120A vs Figure 1d FAM120A (Tumor)")]
for a, b, what in pairs:
    va, vb = column(*a), column(*b)
    print(f"   {what}: {int((va == vb).sum())} of {len(va)} cells identical")

print("2. Two SLC7A11 columns for the same tumours")
c6b, j6d = column("Figure 6", "C", 4, 90), column("Figure 6", "J", 4, 90)
print(f"   Figure 6b Tumor (C4:C90) vs Figure 6d SLC7A11 (J4:J90): {int((c6b == j6d).sum())} of 87 cells equal, "
      f"Pearson r = {np.corrcoef(c6b, j6d)[0, 1]:.2f}")

print("3. Sign pattern")
tot_neg = tot_hit = two_neg = two_hit = 0
for spec in replay.RECIPE:
    cid, sheet, col, r0, r1, pos, big_n, dec, neg, m, s, expect = spec
    g, raw = replay.recipe_values(z, spec)
    pub = column(sheet, col, r0, r1)
    if neg == "abs":
        neg_rows = raw < 0
        hit = np.abs(np.round(g, dec) - pub) < 1e-9
        tot_neg += int(neg_rows.sum())
        tot_hit += int((neg_rows & hit).sum())
        if dec == 2:
            two_neg += int(neg_rows.sum())
            two_hit += int((neg_rows & hit).sum())
        print(f"   {cid}: {int(neg_rows.sum())} negative draws, {int((neg_rows & hit).sum())} published as the absolute value")
print(f"   2-decimal mRNA columns: {two_hit} of {two_neg} negative draws are published as their absolute value")
print(f"   all absolute-value columns: {tot_hit} of {tot_neg}")
negs = [(sh, c, v) for (sh, c), v in cells.items() if c[1:].isdigit() and int(c[1:]) >= 4 and v.startswith("-")]
print(f"   negative numbers in the five transcribed sheets (rows 4 and below): {negs}")

print("4. Free least-squares fit of each column's mean and SD to its reproduced cells (not the rounded values in replay.py)")
for spec in replay.RECIPE:
    cid, sheet, col, r0, r1, pos, big_n, dec, neg, m, s, expect = spec
    g, raw = replay.recipe_values(z, spec)
    pub = column(sheet, col, r0, r1)
    hit = np.abs(np.round(g, dec) - pub) < 1e-9
    block = z[pos:pos + big_n]
    std = ((block - block.mean()) / block.std(ddof=1))[:r1 - r0 + 1]
    signed = np.where((raw < 0) & (neg == "abs"), -pub, pub)
    b_fit, a_fit = np.polyfit(std[hit], signed[hit], 1)
    print(f"   {cid}: fitted mean {a_fit:.4f}, SD {b_fit:.4f} from {int(hit.sum())} cells (recipe: {m}, {s})")

print("5. Cells that do not reproduce, and their distance from the generated value")
rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
dec_of = {s[0]: s[7] for s in replay.RECIPE}
shifted, other = [], []
for r in rows:
    p, g = float(r["published"]), float(r["generated"])
    d = dec_of[r["recipe_id"]]
    if abs(round(g, d) - p) < 1e-9:
        continue
    k = round(g - p)
    if d == 2 and k != 0 and abs((g - p) - k) < 0.02:
        shifted.append((r["recipe_id"], r["cell"], p, round(g, 3), k))
    else:
        other.append((r["recipe_id"], r["cell"], p, round(g, 3)))
by_k = {k: sum(1 for x in shifted if x[4] == k) for k in sorted({x[4] for x in shifted})}
print(f"   {len(shifted)} cells equal the generated value minus a whole number, to within 0.02 "
      f"(generated - published: {by_k}):")
for rid, cell, p, g, k in shifted:
    print(f"      {rid} {cell}: published {p}, generated {g}, generated - published = {k}")
ihc = [o for o in other if o[0] in ("F1B", "F1C")]
print(f"   {len(other) - len(ihc)} other 2-decimal cells:")
for rid, cell, p, g in other:
    if rid not in ("F1B", "F1C"):
        print(f"      {rid} {cell}: published {p}, generated {g}")
print(f"   {len(ihc)} IHC-score cells (F1B {sum(1 for o in ihc if o[0] == 'F1B')}, "
      f"F1C {sum(1 for o in ihc if o[0] == 'F1C')}); see compare.csv")

print("6. Other long columns: strongest Pearson correlation with any window of the first 40,000 seed-75 draws")
for sheet, col, r0, r1, what in (("Figure 1", "H", 4, 90, "Figure 1e survival days"), ("Figure 6", "E", 4, 90, "Figure 6c survival days"),
                                 ("Figure 6", "J", 4, 90, "Figure 6d SLC7A11"), ("Figure 1", "I", 4, 58, "Figure 1e High group")):
    v = column(sheet, col, r0, r1)
    n = len(v)
    w = np.lib.stride_tricks.sliding_window_view(z, n)
    wz = (w - w.mean(1, keepdims=True)) / w.std(1, keepdims=True)
    r = wz @ ((v - v.mean()) / v.std()) / n
    i = int(np.argmax(r))
    print(f"   {what} ({sheet} {col}{r0}:{col}{r1}): r = {r[i]:.2f} at stream position {i}")
i6 = column("Figure 6", "I", 4, 90)
print(f"   (Figure 6d SLC7A11 peaks at position 11091, the draws behind Figure 6d FAM120A, with which it correlates at "
      f"r = {np.corrcoef(i6, j6d)[0, 1]:.2f}; it has no exact match of its own)")

print("7. Cohort sizes: sensitive and resistant columns")
for sheet, a, b, what in (("Figure 2", "B", "C", "Figure 2a FAM120A"), ("Figure 4", "B", "C", "Figure 4d YTHDC1"),
                          ("Figure S1&S2", "H", "I", "Figure S2g METTL3"), ("Figure S1&S2", "K", "L", "Figure S2h METTL14"),
                          ("Figure S1&S2", "N", "O", "Figure S2i WTAP"), ("Figure 6", "L", "M", "Figure 6e SLC7A11")):
    ns = sum(1 for (sh, c) in cells if sh == sheet and c[0] == a and c[1:].isdigit() and int(c[1:]) >= 4)
    nr = sum(1 for (sh, c) in cells if sh == sheet and c[0] == b and c[1:].isdigit() and int(c[1:]) >= 4)
    print(f"   {what}: {ns} sensitive and {nr} resistant values ({ns + nr} patients)")
