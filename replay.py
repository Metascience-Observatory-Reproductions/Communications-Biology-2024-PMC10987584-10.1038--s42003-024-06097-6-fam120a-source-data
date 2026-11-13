"""Regenerate values of the source-data workbook of PMC10987584 from R's set.seed(75); rnorm(...), NumPy only.

Paper: "FAM120A deficiency improves resistance to cisplatin in gastric cancer by promoting ferroptosis",
Communications Biology 2024. https://doi.org/10.1038/s42003-024-06097-6
Source data: 42003_2024_6097_MOESM3_ESM.xlsx (Supplementary Data 1), transcribed in
PMC10987584-fam120a-source-data.csv.

The stream is R's default generator: set.seed(75), then rnorm(), which draws two uniforms per normal
(inversion). R scrambles the seed before loading the Mersenne Twister; this script reproduces that
scrambling (R's RNG.c) and then reads raw 32-bit outputs from NumPy's MT19937. `z[k]` is the k-th rnorm()
draw counting from 0 (R's `rnorm(n)[k + 1]`).

Recipe: for each spreadsheet column below, take N consecutive draws z[p], ..., z[p + N - 1], standardise them
(subtract their mean, divide by their sample SD), multiply by a round SD s and add a round mean m. The column's
rows are the first values of that vector (N is the number of rows, or 39 for the 22-row "Resistant" columns, whose
last 17 draws are not used). A negative value is replaced by its absolute value (except in the column marked
'keep'), and the result is rounded to the printed number of decimals. In R: m + s * as.vector(scale(rnorm(N))).

Run:  python replay.py   (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = 75
DATA = HERE / "PMC10987584-fam120a-source-data.csv"

# id, sheet, column, first row, last row, stream position of the first row, N draws standardised, decimals,
# negative rule, m, s, and the number of cells that reproduce (the rest are listed in the README under "Not explained")
RECIPE = [
    ("F4B", "Figure 4", "B", 4, 42, 10252, 39, 2, "abs", 1.0, 0.41, 39),
    ("F4C", "Figure 4", "C", 4, 25, 10292, 39, 2, "abs", 1.565, 0.68, 13),
    ("SH", "Figure S1&S2", "H", 4, 42, 10408, 39, 2, "abs", 1.0, 0.31, 39),
    ("SI", "Figure S1&S2", "I", 4, 25, 10447, 39, 2, "abs", 1.64, 0.56, 22),
    ("SK", "Figure S1&S2", "K", 4, 42, 10486, 39, 2, "abs", 1.0, 0.42, 39),
    ("SL", "Figure S1&S2", "L", 4, 25, 10525, 39, 2, "abs", 1.4, 0.4, 17),
    ("SN", "Figure S1&S2", "N", 4, 42, 10564, 39, 2, "keep", 1.0, 0.52, 39),
    ("SO", "Figure S1&S2", "O", 4, 25, 10603, 39, 2, "abs", 0.86, 0.34, 22),
    ("F1B", "Figure 1", "B", 4, 90, 10656, 87, 0, "abs", 50.0, 39.0, 69),
    ("F1C", "Figure 1", "C", 4, 90, 10743, 87, 0, "abs", 123.0, 102.0, 70),
    ("F1E", "Figure 1", "E", 4, 90, 11004, 87, 2, "abs", 1.0, 0.8, 78),
    ("F1F", "Figure 1", "F", 4, 90, 11091, 87, 2, "abs", 2.3, 1.7, 85),
    ("F6B", "Figure 6", "B", 4, 90, 11352, 87, 2, "abs", 1.0, 0.7, 85),
    ("F6C", "Figure 6", "C", 4, 90, 11439, 87, 2, "abs", 2.6, 2.4, 87),
    ("F2B", "Figure 2", "B", 4, 42, 11700, 39, 2, "abs", 1.8, 1.9, 39),
    ("F2C", "Figure 2", "C", 4, 25, 11739, 39, 2, "abs", 3.2, 2.8, 13),
]


def r_unif(seed, n):
    """The first n values of R's set.seed(seed); runif(n), as floats."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):                                   # R: initial scrambling of the seed
        s = (69069 * s + 1) & 0xFFFFFFFF
    i_seed = []
    for _ in range(625):                                  # R: 625 words, the first one is overwritten
        s = (69069 * s + 1) & 0xFFFFFFFF
        i_seed.append(s)
    key = np.array(i_seed[1:], dtype=np.uint32)           # 624 state words
    bg = np.random.MT19937()
    bg.state = {"bit_generator": "MT19937", "state": {"key": key, "pos": 624}}   # R: dummy[0] = 624
    u = bg.random_raw(n).astype(np.float64) * 2.3283064365386963e-10             # R: MT_genrand()
    return np.clip(u, 0.5 * 2.328306437080797e-10, 1 - 0.5 * 2.328306437080797e-10)   # R: fixup()


def qnorm(p):
    """R's qnorm5(p): Wichura's algorithm AS 241 (PPND16)."""
    p = np.asarray(p, dtype=float)
    q = p - 0.5
    out = np.empty_like(p)
    m = np.abs(q) <= 0.425
    r = 0.180625 - q[m] * q[m]
    out[m] = q[m] * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
                          + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                      + 133.14166789178437745) * r + 3.387132872796366608) / (
        ((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r
            + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
          + 42.313330701600911252) * r + 1.0)
    nm = ~m
    r = np.sqrt(-np.log(np.where(q[nm] < 0, p[nm], 1 - p[nm])))
    near = r <= 5
    rr = np.where(near, r - 1.6, r - 5)
    v1 = (((((((rr * 7.7454501427834140764e-4 + 0.0227238449892691845833) * rr + 0.24178072517745061177) * rr
              + 1.27045825245236838258) * rr + 3.64784832476320460504) * rr + 5.7694972214606914055) * rr
           + 4.6303378461565452959) * rr + 1.42343711074968357734) / (
        ((((((rr * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * rr + 0.0151986665636164571966) * rr
            + 0.14810397642748007459) * rr + 0.68976733498510000455) * rr + 1.6763848301838038494) * rr
          + 2.05319162663775882187) * rr + 1.0)
    v2 = (((((((rr * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * rr + 0.0012426609473880784386) * rr
              + 0.026532189526576123093) * rr + 0.29656057182850489123) * rr + 1.7848265399172913358) * rr
           + 5.4637849111641143699) * rr + 6.6579046435011037772) / (
        ((((((rr * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * rr + 1.8463183175100546818e-5) * rr
            + 7.868691311456132591e-4) * rr + 0.0148753612908506148525) * rr + 0.13692988092273580531) * rr
          + 0.59983220655588793769) * rr + 1.0)
    v = np.where(near, v1, v2)
    out[nm] = np.where(q[nm] < 0, -v, v)
    return out


def r_rnorm(seed, n):
    """The first n values of R's set.seed(seed); rnorm(n): inversion, two uniforms per normal."""
    u = r_unif(seed, 2 * n)
    big = 134217728.0
    return qnorm((np.floor(big * u[0::2]) + u[1::2]) / big)


def load_cells():
    cells, heads = {}, {}
    with open(DATA, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            cells[(r["sheet"], r["cell"])] = r["value"]
            heads[(r["sheet"], r["column"])] = f'{r["header_row2"]} | {r["header_row3"]}'
    return cells, heads


def recipe_values(z, spec):
    """The generated values of one recipe column, before rounding (a list, one per row)."""
    _cid, _sheet, _col, r0, r1, pos, big_n, _dec, neg, m, s, _expect = spec
    block = z[pos:pos + big_n]
    std = (block - block.mean()) / block.std(ddof=1)
    g = m + s * std[:r1 - r0 + 1]
    return np.abs(g) if neg == "abs" else g, m + s * std[:r1 - r0 + 1]


def main():
    z = r_rnorm(SEED, 11800)
    cells, heads = load_cells()
    out = []
    ok_all = n_all = 0
    bad = False
    for spec in RECIPE:
        cid, sheet, col, r0, r1, pos, big_n, dec, neg, m, s, expect = spec
        g_all, raw = recipe_values(z, spec)
        ok = n = 0
        for i, row in enumerate(range(r0, r1 + 1)):
            cell = f"{col}{row}"
            text = cells[(sheet, cell)]
            pub = float(text)
            g = float(g_all[i])
            d = pub - g
            hit = abs(round(g, dec) - pub) < 1e-9
            ok += hit
            n += 1
            out.append({"sheet": sheet, "cell": cell, "column": heads[(sheet, col)], "recipe_id": cid,
                        "stream_position": pos + i, "published": text, "generated": repr(g),
                        "diff": "0" if d == 0 else f"{d:.2e}"})
        n_neg = int((raw < 0).sum()) if neg == "abs" else 0
        flag = "" if ok == expect else f"  <-- expected {expect}"
        print(f"{cid} ({sheet} {col}{r0}:{col}{r1}, z[{pos}..{pos + r1 - r0}], {n_neg} negative draws made positive): "
              f"{ok} of {n} cells reproduced{flag}")
        bad |= ok != expect
        ok_all += ok
        n_all += n
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)
    total_expected = sum(r[-1] for r in RECIPE)
    print(f"\n{n_all - ok_all} further cells of these columns do not reproduce; they are listed in compare.csv "
          f"and in the README under 'Not explained'")
    print(f"{ok_all} of {total_expected} claimed cells reproduced")
    sys.exit(1 if bad or ok_all != total_expected else 0)


if __name__ == "__main__":
    main()
