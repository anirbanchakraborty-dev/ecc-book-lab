"""Draw the charts of chapter 62 of Error Correction Coding,
"Decoding with the Euclidean Algorithm".

Needs Python 3.10 or later and nothing beyond the standard library. Run it from
the repository root:

    python3 python/ch62_charts.py --out figures

Every mark is placed from the values ch62_euclidean_algorithm_decoding.py
computes, so a chart cannot disagree with the numbers in the chapter. Without
--out the files go to the default folder of ch40_charts.py.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, W, default_out, dot, line, r, rect, svg, text, wire
from ch48_charts import heading
from ch59_bch_codes import EXP
from ch59_charts import axes, cells
from ch60_syndromes_and_the_key_equation import THREE, binary, elimination_cost, inverse
from ch61_berlekamp_massey_algorithm import synthesize
from ch62_euclidean_algorithm_decoding import (cost, deg, euclid, outcome, regular, scaled, solve, symbol_sequences,
                                               trim)

S = binary(THREE, 6)


def short(v: int) -> str:
    return str(EXP.index(v)) if v else "-"


def padded(poly, n: int) -> list:
    return [short(poly[k]) if k < len(poly) else "" for k in range(n)]


def degrees() -> str:
    rows = euclid(S)
    x0, y0, x1, y1 = 90, 72, 560, 300
    sx = lambda i: x0 + 40 + (i + 1) * 98
    sy = lambda v: y1 - v * 34
    body = heading("One degree falls while the other rises",
                   "The run on the syndromes of errors at 1, 6 and 13, with t = 3.", W)
    body += axes(x0, y0, x1, y1, range(-1, 4), range(0, 7), sx, sy, "step i", "degree")
    body += [line(x0, sy(3), x1, sy(3), stroke=RED, width=1.4, dash="6 4"),
             text(x0 + 8, sy(3) - 6, "t = 3", fill=RED, size=12)]
    falling = [(sx(i - 1), sy(deg(x.r))) for i, x in enumerate(rows)]
    rising = [(sx(i), sy(deg(x.u))) for i, x in enumerate(rows[1:])]
    body += [wire(falling, stroke=ORANGE, width=2), wire(rising, stroke=CYAN, width=2)]
    body += [dot(x, y, fill=ORANGE, r_=4) for x, y in falling]
    body += [rect(x - 4, y - 4, 8, 8, fill=CYAN, stroke=CYAN) for x, y in rising]
    body += [text(sx(0) + 12, sy(5) - 6, "remainder", fill=ORANGE), text(sx(1) + 12, sy(1) + 12, "multiplier", fill=CYAN),
             text(sx(3), sy(2) + 20, "first below t", "middle", size=11)]
    return svg("Degrees of the remainders 6, 5, 4, 3, 2 and of the multipliers 0, 1, 2, 3 over the steps of the run",
               350, body, W)


def division() -> str:
    q = euclid(S)[2].q
    lines = [("dividend", [0] * 6 + [1], TEXT3)]
    first = [0] + scaled(S, q[1])
    rest = [a ^ b for a, b in zip(lines[0][1], first)]
    second = scaled(S, q[0])
    last = [a ^ b for a, b in zip(rest, second + [0])]
    lines += [(r(f"alpha^{short(q[1])} x times S"), first, CYAN), ("sum", rest[:6], ORANGE),
              (r(f"alpha^{short(q[0])} times S"), second, CYAN), ("remainder", last[:5], GREEN)]
    if rest[6] or last[5]:
        raise SystemExit("the leading terms do not cancel")
    body = heading("Dividing by the syndrome polynomial",
                   "Boxes hold exponents of alpha, and a dash is the coefficient 0.", W)
    x0, cw = 190, 54
    body += [text(x0 + (k + 0.5) * cw, 78, r(f"x^{6 - k}") if k < 5 else ("x" if k == 5 else "1"), "middle", fill=TEXT3,
                  size=11) for k in range(7)]
    for j, (label, poly, colour) in enumerate(lines):
        y = 88 + 38 * j
        skip = 7 - len(poly)
        body.append(text(x0 - 14, y + 16, label, "end", size=12))
        body += cells(x0 + skip * cw, y, cw, [short(v) for v in reversed(poly)], {0: colour})
    return svg("Long division of x to the sixth by S, two rounds leaving a remainder of degree 4", 290, body, W)


def run() -> str:
    rows = euclid(S)
    body = heading("The whole run on the syndromes of three errors",
                   "Exponents of alpha, constant term at the left. A dash is the coefficient 0.", W)
    cw, xq, xr, xu = 30, 92, 190, 408
    for x, n, label in ((xq, 2, "quotient"), (xr, 6, "remainder"), (xu, 4, "multiplier")):
        body.append(text(x + n * cw / 2, 76, label, "middle", size=12, weight_="600"))
        for k in range(n):
            body.append(text(x + (k + 0.5) * cw, 94, "1" if k == 0 else "x" if k == 1 else r(f"x^{k}"), "middle",
                             fill=TEXT3, size=11))
    for i, row in enumerate(rows[1:]):
        y = 102 + 36 * i
        body.append(text(76, y + 16, f"step {i}", "end", size=12))
        if row.q:
            body += cells(xq, y, cw, padded(row.q, 2), {})
        last = i == len(rows) - 2
        body += cells(xr, y, cw, padded(row.r, 6), {len(row.r) - 1: ORANGE})
        body += cells(xu, y, cw, padded(row.u, 4), {0: RED} if last else {})
    u, w = solve(S)
    y = 102 + 36 * 4 + 14
    body += [line(xr, y - 8, xu + 4 * cw, y - 8, stroke=TEXT3, dash="4 3"),
             text(xr - 12, y + 16, "after scaling", "end", size=12)]
    body += cells(xr, y, cw, padded(w, 6), {0: GREEN, 1: GREEN, 2: GREEN})
    body += cells(xu, y, cw, padded(u, 4), dict.fromkeys(range(4), GREEN))
    body += [text(xr + 1.5 * cw, y + 42, "evaluator", "middle", fill=GREEN), text(xu + 2 * cw, y + 42, "locator", "middle",
                                                                                 fill=GREEN)]
    return svg("Quotients, remainders and multipliers of four steps, and the locator and evaluator after scaling",
               y + 60, body, W)


def one_step() -> str:
    rows = euclid(S, limit=0)
    body = heading("Only one step keeps both limits", "The run for t = 3 carried on until the remainder is 0.", W)
    x0, u, y0 = 100, 46, 96
    body += [text(x0 + 3 * u, 76, "2t = 6 split between the two degrees", "middle", fill=TEXT3),
             text(438, 70, "multiplier", "middle", size=11), text(438, 84, "at most t", "middle", size=11),
             text(556, 70, "remainder", "middle", size=11), text(556, 84, "below t", "middle", size=11)]
    for i in range(1, len(rows)):
        y = y0 + 32 * (i - 1)
        a, b = deg(rows[i].u), deg(rows[i - 1].r)
        if a + b != 6:
            raise SystemExit("the bar does not have length 6")
        good, small = a <= 3, deg(rows[i].r) < 3
        body.append(text(x0 - 14, y + 16, f"step {i - 1}", "end"))
        if a:
            body += [rect(x0, y, a * u, 22, fill=BG2, stroke=CYAN, width=1.4),
                     text(x0 + (a / 2 if b else 1.5) * u, y + 15, str(a), "middle", mono=True, fill=CYAN)]
        if b:
            body += [rect(x0 + a * u, y, b * u, 22, stroke=ORANGE, width=1.4, dash="4 3"),
                     text(x0 + (a + b / 2 if a else 4.5) * u, y + 15, str(b), "middle", mono=True, fill=ORANGE)]
        for x, ok in ((438, good), (556, small)):
            body.append(text(x, y + 16, "yes" if ok else "no", "middle", fill=GREEN if ok else RED))
        if good and small:
            body.append(rect(40, y - 4, 570, 30, stroke=GREEN, width=1.4, rx=3))
    y = y0 + 32 * (len(rows) - 1)
    body += [line(x0 + 3 * u, y0 - 8, x0 + 3 * u, y + 2, stroke=RED, dash="6 4", width=1.4),
             text(x0 + 3 * u, y + 16, "t", "middle", fill=RED),
             rect(x0, y + 28, 14, 12, fill=BG2, stroke=CYAN), text(x0 + 22, y + 38, "degree of the multiplier"),
             rect(x0 + 230, y + 28, 14, 12, stroke=ORANGE, dash="4 3"),
             text(x0 + 252, y + 38, "degree of the remainder before")]
    return svg("The two degrees add up to 6 at every step, and step 3 alone meets both limits", y + 54, body, W)


def two_ends() -> str:
    rows, steps = euclid(S), synthesize(S)
    body = heading("The same syndromes read from opposite ends",
                   "Exponents of alpha. Polynomials have the constant term at the left and equal to 1.", W)
    x0, cw = 200, 40
    body += [text(x0 + (k + 0.5) * cw, 78, f"S{k + 1}", "middle", fill=TEXT3, size=11) for k in range(6)]
    body += cells(x0, 86, cw, [short(v) for v in S], {})
    body += [line(x0 - 60, 98, x0 - 8, 98, stroke=CYAN, width=1.6, arrow=True),
             line(x0 + 6 * cw + 60, 98, x0 + 6 * cw + 8, 98, stroke=ORANGE, width=1.6, arrow=True)]
    body += [text(174, 142, "Berlekamp-Massey", "middle", fill=CYAN, weight_="600"),
             text(466, 142, "Euclid", "middle", fill=ORANGE, weight_="600")]
    for k in range(3):
        y = 156 + 36 * k
        c = trim(steps[2 * k + 1].poly)
        u = scaled(rows[k + 2].u, inverse(rows[k + 2].u[0]))
        same = c == u
        if same != (k == 2):
            raise SystemExit("the polynomials should agree in the last row only")
        for x, poly, label in ((130, c, f"after S{2 * k + 2}"), (422, u, f"step {k + 1}")):
            body.append(text(x - 12, y + 16, label, "end", size=12))
            body += cells(x, y, 34, padded(poly, 4), dict.fromkeys(range(4), GREEN) if same else {})
        body.append(text(312, y + 16, "equal" if same else "differ", "middle", fill=GREEN if same else RED, size=12))
    return svg("Registers of the Berlekamp-Massey algorithm and scaled multipliers of Euclid, equal only at the end", 280,
               body, W)


def tests() -> str:
    table = dict.fromkeys(("pass", "constant", "degree", "roots"), 0)
    for s, k in symbol_sequences():
        table[outcome(s)] += k
    if sum(table.values()) != 65536:
        raise SystemExit("the outcomes do not cover the syndromes")
    body = heading("Three tests decide the outcome", "Counts over the 65,536 syndromes of the symbol code with t = 2.", W)
    left = 65536
    tests_ = (("constant term of the", "multiplier is 0", "constant"), ("remainder degree not", "below the multiplier's", "degree"),
              ("fewer roots at positions", "than the degree", "roots"))
    for k, (a, b, key) in enumerate(tests_):
        y = 64 + 84 * k
        body += [rect(130, y, 210, 46, rx=4, width=1.4), text(235, y + 20, a, "middle"), text(235, y + 36, b, "middle"),
                 line(340, y + 23, 430, y + 23, arrow=True), text(385, y + 16, "yes", "middle", fill=TEXT3, size=11),
                 rect(438, y + 6, 150, 34, stroke=RED, fill=BG2, width=1.4),
                 text(513, y + 27, f"failure, {table[key]:,}", "middle", fill=RED),
                 line(235, y + 46, 235, y + 76, arrow=True), text(246, y + 65, "no", fill=TEXT3, size=11)]
        left -= table[key]
        body.append(text(222, y + 65, f"{left:,}", "end", mono=True, fill=TEXT3, size=11))
    if left != table["pass"]:
        raise SystemExit("the counts do not add up")
    y = 64 + 84 * 3
    body += [rect(130, y, 210, 34, stroke=GREEN, fill=BG2, width=1.4),
             text(235, y + 22, f"error pattern found, {left:,}", "middle", fill=GREEN)]
    return svg("Three tests in turn, with the number of syndromes that fail each one and the number that pass", y + 50, body, W)


def costs() -> str:
    x0, y0, x1, y1 = 90, 94, 440, 364
    sx = lambda t: x0 + (t - 1) * (x1 - x0 - 10) / 15
    sy = lambda v: y1 - math.log10(v) * 78
    body = heading("Multiplications to find both polynomials", "Regular case, 1 to 16 errors, logarithmic scale.", W)
    body += axes(x0, y0, x1, y1, range(1, 17, 3), (1, 10, 100, 1000), sx, sy, "errors to correct, t", "multiplications")
    omega = lambda t: t * (t - 1) // 2
    curves = (("elimination", ORANGE, lambda t: elimination_cost(t) + omega(t), -4),
              ("Euclid", RED, lambda t: cost(regular(t))[0], 4),
              ("Berlekamp-Massey", CYAN, lambda t: 2 * t * t + 1 + omega(t), 8))
    for label, colour, f, shift in curves:
        pts = [(sx(t), sy(f(t))) for t in range(1, 17)]
        body.append(wire(pts, stroke=colour, width=1.8))
        body += [dot(x, y, fill=colour, r_=3) for x, y in pts]
        body.append(text(pts[-1][0] + 12, pts[-1][1] + shift, f"{label}, {f(16):,}", fill=colour))
    return svg("Multiplications of elimination, Euclid and Berlekamp-Massey for 1 to 16 errors", 410, body, W)


CHARTS = {
    "fig-62-1-first-division.svg": division,
    "fig-62-2-three-error-run.svg": run,
    "fig-62-3-degrees-of-the-run.svg": degrees,
    "fig-62-4-one-stopping-step.svg": one_step,
    "fig-62-5-three-tests.svg": tests,
    "fig-62-6-opposite-ends.svg": two_ends,
    "fig-62-7-multiplication-counts.svg": costs,
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=default_out())
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        path = os.path.join(out, name)
        with open(path, "w", encoding="utf-8") as f:
            f.write(draw())
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
