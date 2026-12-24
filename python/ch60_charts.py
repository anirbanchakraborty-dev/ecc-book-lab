"""Draw the charts of chapter 60 of Error Correction Coding, "Syndromes and the Key Equation".

Needs Python 3.10 or later and nothing beyond the standard library. Run it from
the repository root:

    python3 python/ch60_charts.py --out figures

Every mark is placed from the values ch60_syndromes_and_the_key_equation.py
computes, so a chart cannot disagree with the numbers in the chapter. Without
--out the files go to the default folder of ch40_charts.py.
"""

import argparse
import os
from itertools import combinations

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, line, rect, sub, svg, text
from ch48_charts import heading
from ch59_charts import axes, cells
from ch60_syndromes_and_the_key_equation import (EXP, SYMBOL_ERRORS, THREE, TWO, at, binary, determinant, fates, hankel,
                                                 inverse, locator, mul, name, pgz, power, spectrum, times_mod)

W = 640


def short(v: int) -> str:
    """The exponent of a field element, or a dot for zero."""
    return "." if v == 0 else name(v)


def two_polynomials() -> str:
    s = binary(THREE, 3)
    p = mul(s[2] ^ power(s[0], 3), inverse(s[0]))
    square = [EXP[2 * j % 15] ^ mul(s[0], EXP[j]) ^ p for j in range(15)]
    cube = [at(locator(THREE), -j) for j in range(15)]
    assert all(square) and [j for j in range(15) if cube[j] == 0] == list(THREE)
    body = heading("The two-error quadratic and the cubic, tried at every position",
                   "Each box holds the exponent of the value found there. A dot marks the value zero.", W)
    x0, cw = 150, 31
    body.append(text(x0 - 12, 86, "position", "end", fill=TEXT3, size=11))
    body += [text(x0 + (j + 0.5) * cw, 86, str(j), "middle", mono=True, size=11, fill=TEXT3) for j in range(15)]
    for k, (label, row) in enumerate((("quadratic", square), ("cubic", cube))):
        y = 98 + 36 * k
        body.append(text(x0 - 12, y + 16, label, "end", size=11))
        body += cells(x0, y, cw, [short(v) for v in row], {j: ORANGE for j in range(15) if row[j] == 0})
    body.append(text(30, 192, "The quadratic of the last chapter is never zero, so it finds nothing. The cubic is", size=12))
    body.append(text(30, 210, "zero at positions 1, 6 and 13, where the three errors are.", size=12))
    return svg("Values of a quadratic and of a cubic at 15 positions, with zeros of the cubic at positions 1, 6 and 13",
               226, body, W)


def grid(x: float, y: float, rows, colours=lambda i, j: None, cw: float = 38, h: float = 30) -> list:
    out = []
    for i, row in enumerate(rows):
        for j, v in enumerate(row):
            c = colours(i, j)
            out += [rect(x + j * cw, y + i * h, cw, h, fill=BG2 if c else "none", stroke=c or TEXT3),
                    text(x + (j + 0.5) * cw, y + (i + 0.5) * h + 4, short(v), "middle", mono=True, size=12, fill=c or "")]
    return out


def factorization() -> str:
    s = binary(TWO, 6)
    X = [EXP[i] for i in TWO] + [0]
    V = [[1 if r == 0 else power(x, r) if x else 0 for x in X] for r in range(3)]
    V[0][2] = 1
    D = [[X[i] if i == j else 0 for j in range(3)] for i in range(3)]
    M = hankel(s, 3)
    for i in range(3):
        for j in range(3):
            v = 0
            for k in range(3):
                v ^= mul(mul(V[i][k], D[k][k]), V[j][k])
            assert v == M[i][j]
    body = heading("The syndrome matrix of errors at 4 and 10, taken apart",
                   "Each box holds an exponent of alpha. A dot marks the element zero.", W)
    y = 100
    hot = lambda i, j: ORANGE if j == 2 else None
    hot_d = lambda i, j: ORANGE if i == j == 2 else None
    hot_t = lambda i, j: ORANGE if i == 2 else None
    T = [[V[j][i] for j in range(3)] for i in range(3)]
    for x, m, c, label in ((28, M, lambda i, j: None, "syndromes"), (182, V, hot, "powers of locators"),
                           (336, D, hot_d, "values times locators"), (490, T, hot_t, "the powers, turned")):
        body += grid(x, y, m, c)
        body.append(text(x + 57, y + 112, label, "middle", size=11))
    for x, c in ((162, "="), (316, "x"), (470, "x")):
        body.append(text(x, y + 50, c, "middle", size=16))
    body.append(text(30, 246, "Two errors leave the third diagonal entry at zero, so the product has no inverse.", size=12))
    body.append(text(30, 264, "The third column is a spare, filled with the powers of a locator set to zero.", size=12))
    return svg("A 3 by 3 matrix of syndromes written as a product of three matrices, the middle one with a zero on its diagonal",
               280, body, W)


def flow() -> str:
    body = heading("Decoding at most three errors in a binary code",
                   "The test on A separates the short branch from the long one.", W)

    def box(x, y, w, lines, colour="currentColor"):
        h = 16 * len(lines) + 14
        out = [rect(x, y, w, h, fill=BG2, stroke=colour, width=1.4, rx=4)]
        for i, t in enumerate(lines):
            out.append(text(x + w / 2, y + 21 + 16 * i, t, "middle", size=12))
        return out

    body += box(190, 66, 260, ["Compute " + sub("S", "1", ",") + sub(" S", "3", " and") + sub(" S", "5"),
                               "A = cube of " + sub("S", "1", "plus") + sub(" S", "3")])
    body += box(30, 158, 250, ["A is zero", "Zero or one error is possible", sub("S", "5", "must be the fifth power of") + sub(" S", "1")], CYAN)
    body += box(360, 158, 250, ["A is not zero", "Two or three errors are possible", "Solve for the three coefficients"], GREEN)
    body += [line(250, 112, 170, 154, arrow=True), line(390, 112, 470, 154, arrow=True)]
    body += box(150, 266, 340, ["Try every position in the polynomial and collect its zeros"])
    body += [line(170, 220, 230, 262, arrow=True), line(470, 220, 410, 262, arrow=True)]
    body += box(30, 340, 270, ["As many zeros as the degree", "Flip those bits"], GREEN)
    body += box(340, 340, 270, ["Fewer zeros than the degree", "Report a failure and change nothing"], ORANGE)
    body += [line(230, 296, 180, 336, arrow=True), line(410, 296, 460, 336, arrow=True)]
    body += [line(30, 188, 14, 188), line(14, 188, 14, 414), line(14, 414, 475, 414), line(475, 414, 475, 390, arrow=True),
             text(24, 432, "the test on the fifth power fails", size=11, fill=TEXT3)]
    return svg("Flow of a three-error decoder that branches on whether A is zero and ends in a correction or a failure", 444, body, W)


def singular_chart() -> str:
    body = heading("Which syndrome matrices are singular in the (15,5) code",
                   "Each box counts error patterns whose m by m matrix has determinant zero.", W)
    x0, y0, cw, h = 200, 104, 110, 34
    for m in (1, 2, 3):
        body.append(text(x0 + (m - 0.5) * cw, 94, f"m = {m}", "middle", size=12))
    body.append(text(x0 + 3 * cw + 20, 94, "patterns", size=12, fill=TEXT3))
    for e in range(4):
        pats = list(combinations(range(15), e))
        y = y0 + e * h
        body.append(text(x0 - 14, y + 21, f"{e} error" + ("" if e == 1 else "s"), "end", size=12))
        for m in (1, 2, 3):
            n = sum(determinant(hankel(binary(p, 6), m)) == 0 for p in pats)
            c = ORANGE if n == len(pats) else CYAN if n == 0 else TEXT3
            assert (m > e) == (c == ORANGE) and (m != e or n == 0)
            body += [rect(x0 + (m - 1) * cw + 2, y + 2, cw - 4, h - 4, fill=BG2 if c != TEXT3 else "none", stroke=c, width=1.4),
                     text(x0 + (m - 0.5) * cw, y + 21, str(n), "middle", mono=True, size=12, fill=c)]
        body.append(text(x0 + 3 * cw + 20, y + 21, str(len(pats)), mono=True, size=12, fill=TEXT3))
    for x, c, s in ((30, CYAN, "never singular"), (190, ORANGE, "always singular"), (360, TEXT3, "depends on the pattern")):
        body += [rect(x, 262, 14, 12, fill=BG2 if c != TEXT3 else "none", stroke=c, width=1.4), text(x + 22, 272, s, size=11)]
    return svg("A grid of counts of singular matrices for zero to three errors and matrix sizes one to three", 288, body, W)


def golay_identities() -> str:
    body = heading("The syndromes in four of Newton's identities for the Golay code",
                   "Columns are the odd syndromes. Even ones are squares of earlier ones.", W)
    x0, y0, cw, h = 220, 108, 62, 34
    cols = (1, 3, 5, 7, 9)
    for j, k in enumerate(cols):
        body.append(text(x0 + (j + 0.5) * cw, 96, sub("S", str(k)), "middle", size=12, fill=ORANGE if k in (5, 7) else CYAN))

    def odd(k):
        while k % 2 == 0:
            k //= 2
        return k

    for i, k in enumerate((3, 5, 7, 9)):
        y = y0 + i * h
        used = {odd(j) for j in range(max(1, k - 3), k + 1)}
        body.append(text(x0 - 14, y + 21, f"identity {k}", "end", size=12))
        for j, c in enumerate(cols):
            on = c in used
            col = ORANGE if c in (5, 7) else CYAN
            body.append(rect(x0 + j * cw + 3, y + 3, cw - 6, h - 6, fill=BG2 if on else "none", stroke=col if on else TEXT3,
                             width=1.6 if on else 0.6))
            if on:
                body.append(text(x0 + (j + 0.5) * cw, y + 21, "used", "middle", size=11, fill=col))
    for x, c, s in ((30, CYAN, "known from the received word"), (300, ORANGE, "not known, to be eliminated")):
        body += [rect(x, 260, 14, 12, fill=BG2, stroke=c, width=1.6), text(x + 22, 270, s, size=11)]
    body.append(text(30, 298, "Four equations in three coefficients and two unknown syndromes. Together they leave", size=12))
    body.append(text(30, 316, "one equation, for the cube of one quantity.", size=12))
    return svg("Table of which odd syndromes appear in Newton's identities 3, 5, 7 and 9, with syndromes 5 and 7 unknown", 332, body, W)


def product_strip() -> str:
    s6 = binary(THREE, 9)
    three = times_mod(locator(THREE), s6, 9)
    s = spectrum(SYMBOL_ERRORS, 7)
    two = times_mod(pgz(s[:4], 2), s, 4)
    body = heading("Coefficients of the locator polynomial times the syndromes",
                   "Each box holds an exponent of alpha. A dot marks the value zero.", W)
    x0, cw = 210, 40
    body.append(text(x0 - 12, 86, "power of x", "end", fill=TEXT3, size=11))
    body += [text(x0 + (j + 0.5) * cw, 86, str(j), "middle", mono=True, size=11, fill=TEXT3) for j in range(9)]
    for r, (label, row, v, top) in enumerate((("three bit errors, t = 3", three[:6], 3, 6), ("two symbol errors, t = 2", two, 2, 4))):
        y = 98 + 44 * r
        body.append(text(x0 - 12, y + 16, label, "end", size=11))
        body += cells(x0, y, cw, [short(c) for c in row], {**{j: GREEN for j in range(v)}, **{j: CYAN for j in range(v, top)}})
        for j in range(top, 9):
            body += [rect(x0 + j * cw, y, cw, 23, stroke=TEXT3, dash="3 3"), text(x0 + (j + 0.5) * cw, y + 16, "?", "middle", size=11, fill=TEXT3)]
        assert not any(row[v:top])
    for x, c, d, t in ((30, GREEN, "", "error evaluator"), (190, CYAN, "", "must be zero"), (330, TEXT3, "3 3", "needs syndromes never received")):
        body += [rect(x, 192, 14, 12, fill=BG2 if c != TEXT3 else "none", stroke=c, width=1.4, dash=d), text(x + 22, 202, t, size=11)]
    return svg("Coefficients of two products, each split into the error evaluator, a run of zeros and an unknown part", 218, body, W)


def beyond() -> str:
    body = heading("What the (15,5) decoder does with four or more errors",
                   "Each bar is the share of error patterns of that weight that end in a wrong codeword.", W)
    x0, y0, x1, y1 = 80, 100, 610, 320
    sx = lambda e: x0 + 28 + (e - 4) * 43
    sy = lambda v: y1 - v * 2.1
    body += axes(x0, y0, x1, y1, range(4, 16), range(0, 101, 25), sx, sy, "bits in error", "percent miscorrected")
    for e, (good, wrong, seen) in enumerate(fates()):
        if e < 4:
            continue
        assert good == 0
        share = 100 * wrong / (wrong + seen)
        body.append(rect(sx(e) - 14, sy(share), 28, y1 - sy(share), fill=ORANGE, stroke=ORANGE))
        body.append(text(sx(e), sy(share) - 5, f"{share:.0f}", "middle", mono=True, size=10))
    return svg("Bars of the share of error patterns miscorrected, for weights 4 to 15", 372, body, W)


CHARTS = {
    "fig-60-1-two-polynomials.svg": two_polynomials,
    "fig-60-2-factorization.svg": factorization,
    "fig-60-3-decoder-flow.svg": flow,
    "fig-60-4-singular-matrices.svg": singular_chart,
    "fig-60-5-golay-identities.svg": golay_identities,
    "fig-60-6-product-strip.svg": product_strip,
    "fig-60-7-beyond-three.svg": beyond,
}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=default_out())
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name_, draw in CHARTS.items():
        with open(os.path.join(out, name_), "w", encoding="utf-8") as fh:
            fh.write(draw())
        print(os.path.join(out, name_))


if __name__ == "__main__":
    main()
