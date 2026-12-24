"""Draw the charts of chapter 61 of Error Correction Coding,
"The Berlekamp-Massey Algorithm".

Needs Python 3.10 or later and nothing beyond the standard library. Run it from
the repository root:

    python3 python/ch61_charts.py --out figures

Every mark is placed from the values ch61_berlekamp_massey_algorithm.py computes,
so a chart cannot disagree with the numbers in the chapter. Without --out the
files go to the default folder of ch40_charts.py.
"""

import argparse
import math
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, RED, TEXT3, W, default_out, dff, dot, line, r, rect, svg, text,
                         wire, xor_left)
from ch48_charts import heading
from ch59_bch_codes import EXP, mul, name
from ch59_charts import axes, cells
from ch60_syndromes_and_the_key_equation import SYMBOL_ERRORS, THREE, TWO, binary, elimination_cost, spectrum
from ch61_berlekamp_massey_algorithm import cost, lengths, regular, synthesize, tabulate_binary

BEYOND = ((0, 1), (1, EXP[2]), (2, EXP[1]))


def short(v) -> str:
    return "." if v == 0 else name(v)


def made(taps, s, j: int) -> int:
    """The symbol the register with these taps puts after s_1 ... s_(j-1)."""
    v = 0
    for i, t in enumerate(taps, 1):
        v ^= mul(t, s[j - 1 - i])
    return v


def candidates() -> str:
    s = binary(THREE, 6)
    body = heading("Three registers against the six syndromes",
                   "Each box holds an exponent of alpha. A register is loaded with the first symbols.", W)
    x0, cw = 250, 58
    body.append(text(x0 - 14, 92, "symbol", "end", fill=TEXT3, size=11))
    body += [text(x0 + (j + 0.5) * cw, 92, f"S{j + 1}", "middle", mono=True, size=11, fill=TEXT3) for j in range(6)]
    body.append(text(x0 - 14, 118, "received word", "end", size=12))
    body += cells(x0, 102, cw, [short(v) for v in s], {})
    steps = synthesize(s)
    for k, at in enumerate((1, 3, 5)):
        taps = steps[at - 1].poly[1:]
        y = 150 + 46 * k
        label = "taps " + ", ".join(name(t) for t in taps)
        body.append(text(x0 - 14, y + 11, ("one stage", "two stages", "three stages")[k], "end", size=12, weight_="600"))
        body.append(text(x0 - 14, y + 26, label, "end", mono=True, size=11, fill=TEXT3))
        row, colours = [], {}
        failed = False
        for j in range(1, 7):
            if j <= len(taps):
                row.append("load")
            elif failed:
                row.append("")
            else:
                v = made(taps, s, j)
                row.append(short(v))
                failed = v != s[j - 1]
                colours[j - 1] = ORANGE if failed else GREEN
        body += cells(x0, y + 3, cw, row, colours)
    y = 306
    body += [rect(150, y, 14, 12, fill=BG2, stroke=GREEN), text(172, y + 10, "agrees with the syndrome", size=11),
             rect(370, y, 14, 12, fill=BG2, stroke=ORANGE), text(392, y + 10, "first disagreement", size=11)]
    return svg("Registers with one, two and three stages tried on the six syndromes, the first two failing at S3 and"
               " S5 and the third producing all six", 336, body, W)


def circuit() -> str:
    s = binary(THREE, 6)
    taps = synthesize(s)[-1].poly[1:]
    if [name(t) for t in taps] != ["4", "0", "5"]:
        raise SystemExit("the register changed")
    body = heading("The register found for the three errors",
                   "Every wire carries one element of GF(16), four bits wide.", W)
    xs, y = (190, 330, 470), 220
    wy = y + 12
    nodes = [x + 74 for x in xs]
    for k, x in enumerate(xs):
        body += dff(x, y)
        body.append(text(x + 22, y + 68, f"stage {k + 1}", "middle", size=11))
    body += [wire([(234, wy), (330, wy)]), wire([(374, wy), (470, wy)]), wire([(514, wy), (600, wy)], arrow=True),
             text(604, wy - 10, "output", "end", size=11)]
    body += [dot(n, wy) for n in nodes]
    body += xor_left(350, 100) + xor_left(210, 100)
    body += [wire([(nodes[0], wy), (nodes[0], 176)]), wire([(nodes[0], 152), (nodes[0], 108), (231, 108)]),
             wire([(nodes[1], wy), (nodes[1], 108), (371, 108)]),
             wire([(nodes[2], wy), (nodes[2], 176)]), wire([(nodes[2], 152), (nodes[2], 92), (371, 92)]),
             wire([(330, 100), (300, 100), (300, 92), (231, 92)]),
             wire([(190, 100), (140, 100), (140, wy), (190, wy)])]
    for n, e in ((nodes[0], 4), (nodes[2], 5)):
        body += [rect(n - 50, 152, 100, 24, stroke=CYAN, width=1.2, rx=3),
                 text(n, 168, r(f"times alpha^{e}"), "middle", size=11)]
    body.append(text(130, 170, "next symbol", "end", size=11))
    cols = (90, 170, 235, 300, 385, 455, 525, 600)
    heads = ("symbol made", "stage 1", "stage 2", "stage 3", "from 1", "from 2", "from 3", "sum")
    body += [text(x, 326, h, "middle", fill=TEXT3, size=11) for x, h in zip(cols, heads)]
    body.append(line(40, 334, 630, 334, stroke=TEXT3, width=0.8))
    for k, j in enumerate((4, 5, 6)):
        held = [s[j - 2], s[j - 3], s[j - 4]]
        parts = [mul(t, h) for t, h in zip(taps, held)]
        total = parts[0] ^ parts[1] ^ parts[2]
        if total != s[j - 1]:
            raise SystemExit("the register does not produce the syndromes")
        yy = 354 + 22 * k
        body += [text(x, yy, v, "middle", mono=True, size=12, fill=GREEN if x == cols[-1] else "")
                 for x, v in zip(cols, [f"S{j}"] + [name(v) for v in held + parts + [total]])]
    return svg("A three-stage shift register over GF(16) with constant multipliers alpha to the 4 and alpha to the 5"
               " and two XOR gates, and the contents of its stages while it makes S4, S5 and S6", 416, body, W)


def alignment() -> str:
    s = binary(THREE, 6)
    steps = synthesize(s)
    now, new = steps[3], steps[4]
    n, m = 4, now.m
    factor = mul(new.d, EXP[(15 - int(name(steps[m].d))) % 15])

    def sums(poly, upto):
        k = len(poly) - 1
        return {j: s[j - 1] ^ made(poly[1:], s, j) for j in range(k + 1, upto + 1)}

    c, b, after = sums(now.poly, n + 1), sums(now.saved, m + 1), sums(new.poly, 6)
    moved = {j + n - m: mul(factor, v) for j, v in b.items()}
    if c[n + 1] != moved[n + 1] or any(after.values()):
        raise SystemExit("the correction does not cancel")
    body = heading("How the correction at step 5 lines up",
                   "A box holds what a register leaves over, as an exponent of alpha. A dot is zero.", W)
    x0, cw = 290, 50
    body += [text(x0 + (j + 0.5) * cw, 92, f"S{j + 1}", "middle", mono=True, size=11, fill=TEXT3) for j in range(6)]
    rows_ = (("present register, length 2", c, {4: ORANGE}), ("saved register, length 1", b, {2: CYAN}),
             (f"saved, {n - m} symbols later, times " + ("alpha" if name(factor) == "1" else f"alpha^{name(factor)}"),
              moved, {4: CYAN}),
             ("sum of rows one and three", after, {4: GREEN}))
    for k, (label, vals, colours) in enumerate(rows_):
        y = 104 + 40 * k
        body.append(text(x0 - 14, y + 16, r(label), "end", size=12))
        for j in range(6):
            if j + 1 in vals:
                body += cells(x0 + j * cw, y, cw, [short(vals[j + 1])], {0: colours[j]} if j in colours else {})
            else:
                body.append(rect(x0 + j * cw, y, cw, 23, stroke=TEXT3, width=0.6, dash="3 3"))
    body.append(text(30, 288, "A dashed box is a loaded symbol, or one past the end of that register's use.", fill=TEXT3,
                     size=12))
    return svg("The saved register is moved two symbols later and scaled so that what it leaves over cancels the"
               " discrepancy of the present register at S5", 324, body, W)


def profiles() -> str:
    body = heading("How the length grows in four runs",
                   "The solid line is the length after n symbols. The dashed line is n/2.", W)
    runs = (("errors at 1, 6 and 13", binary(THREE, 6)), ("errors at 4 and 10", binary(TWO, 6)),
            ("errors at 0, 5 and 10", binary((0, 5, 10), 6)), ("three symbol errors, t = 2", spectrum(BEYOND, 4)))
    for k, (label, s) in enumerate(runs):
        x0, y0 = 70 + 310 * (k % 2), 100 + 190 * (k // 2)
        sx, sy = (lambda v, a=x0: a + 38 * v), (lambda v, a=y0: a + 110 - 34 * v)
        body += axes(x0, y0, x0 + 238, y0 + 110, range(0, 7), range(0, 4), sx, sy, "symbols read, n", "")
        body.append(text(x0, y0 - 12, label, size=12, weight_="600"))
        body.append(line(sx(0), sy(0), sx(6), sy(3), stroke=ORANGE, width=1.4, dash="5 4"))
        got = [0] + lengths(synthesize(s))
        pts = [(sx(0), sy(0))]
        for n in range(1, len(got)):
            pts += [(sx(n), sy(got[n - 1])), (sx(n), sy(got[n]))]
        clean = [p for i, p in enumerate(pts) if i == 0 or p != pts[i - 1]]
        body.append(wire(clean, stroke=CYAN, width=2))
        body += [dot(sx(n), sy(v), fill=CYAN, r_=3) for n, v in enumerate(got)]
    return svg("Length after each symbol for four runs, rising by reflection about half the number of symbols read", 470,
               body, W)


def reflection() -> str:
    n = 6
    body = heading("The new length when the discrepancy at step 7 is not zero",
                   "A length L of at most 3 becomes 7 - L, and a greater one stays.", W)
    x0, y0, x1, y1 = 110, 100, 560, 340
    sx, sy = (lambda v: x0 + 30 + 65 * v), (lambda v: y1 - 32 * v)
    body += axes(x0, y0, x1, y1, range(0, n + 1), range(0, n + 2), sx, sy, "length after six symbols, L", "new length")
    body.append(line(sx(0), sy(0), sx(6), sy(6), stroke=TEXT3, width=1, dash="4 4"))
    for old in range(n + 1):
        new = max(old, n + 1 - old)
        moved = new != old
        if moved:
            body.append(line(sx(old), sy(old), sx(old), sy(new) + 9, stroke=ORANGE, width=1.4, arrow=True))
            body.append(dot(sx(old), sy(old), fill=TEXT3, r_=3))
        body.append(dot(sx(old), sy(new), fill=ORANGE if moved else GREEN, r_=5))
    body += [rect(390, 292, 14, 12, fill=ORANGE, stroke=ORANGE), text(412, 302, "the length changes", size=11),
             rect(390, 312, 14, 12, fill=GREEN, stroke=GREEN), text(412, 322, "the length stays", size=11)]
    return svg("New length against old length after six symbols, equal to seven minus the old length up to three and"
               " to the old length above it", 394, body, W)


def discrepancies() -> str:
    body = heading("Discrepancies in six runs",
                   "Each box holds an exponent of alpha, and a dot is a discrepancy of zero.", W)
    x0, cw = 290, 50
    body += [text(x0 + (j + 0.5) * cw, 92, str(j + 1), "middle", mono=True, size=11, fill=TEXT3) for j in range(6)]
    body.append(text(x0 - 14, 92, "step", "end", fill=TEXT3, size=11))
    groups = (("binary code, t = 3", (("errors at 1, 6 and 13", binary(THREE, 6)), ("errors at 4 and 10", binary(TWO, 6)),
                                      ("errors at 0, 5 and 10", binary((0, 5, 10), 6)),
                                      ("errors at 0, 1, 2 and 3", binary((0, 1, 2, 3), 6)))),
              ("symbols of four bits, t = 2", (("two symbol errors", spectrum(SYMBOL_ERRORS, 4)),
                                                ("three symbol errors", spectrum(BEYOND, 4)))))
    y = 116
    for title, runs in groups:
        body.append(text(30, y + 2, title, size=12, weight_="600"))
        y += 12
        for label, s in runs:
            d = [x.d for x in synthesize(s)]
            body.append(text(x0 - 14, y + 16, label, "end", size=12))
            body += cells(x0, y, cw, [short(v) for v in d],
                          {j: (CYAN if j % 2 == 0 else ORANGE) for j, v in enumerate(d) if v})
            y += 29
        y += 22
    body.append(text(30, y + 2, "The binary runs are zero at steps 2, 4 and 6. The runs over symbols are not.",
                     fill=TEXT3, size=12))
    return svg("Discrepancies of four binary runs, all zero at even steps, and of two runs over symbols, which are not",
               y + 20, body, W)


def outcomes() -> str:
    table = tabulate_binary()
    good = sum(v for k, v in table.items() if k[0] == k[2] <= 3)
    bars = (("length 0 to 3, as many roots", good, GREEN), ("length 3, no root", table[(3, 3, 0)], ORANGE),
            ("length 4, one root", table[(4, 4, 1)], RED), ("length 4, four roots", table[(4, 4, 4)], RED),
            ("length 5, five roots", table[(5, 5, 5)], RED))
    if sum(b[1] for b in bars) != 1024:
        raise SystemExit("the bars do not cover the 1024 syndromes")
    body = heading("Where the 1024 syndromes of the (15,5) code end", "One bar for each kind of final register.", W)
    for k, (label, v, colour) in enumerate(bars):
        y = 82 + 34 * k
        body += [text(230, y + 15, label, "end", size=12),
                 rect(242, y, max(v * 0.55, 1.6), 22, fill=colour, stroke=colour),
                 text(250 + v * 0.55, y + 15, str(v), mono=True, size=12)]
    y = 268
    for k, (colour, label) in enumerate(((GREEN, "a pattern of at most 3 errors has these syndromes"),
                                         (ORANGE, "failure seen from the number of roots"),
                                         (RED, "failure seen from the length alone"))):
        body += [rect(242, y + 20 * k, 14, 12, fill=colour, stroke=colour), text(264, y + 10 + 20 * k, label, size=11)]
    return svg("Counts of the final registers over all 1024 syndromes of the (15,5) code, 576 of them decodable", 340,
               body, W)


def price() -> str:
    body = heading("Multiplications to find the locator polynomial",
                   "The vertical scale is logarithmic. No examined discrepancy is zero in these runs.", W)
    x0, y0, x1, y1 = 80, 100, 480, 360
    sx = lambda t: x0 + 10 + (t - 1) * 25
    sy = lambda v: y1 - math.log10(v) * 78
    body += axes(x0, y0, x1, y1, range(1, 17, 3), (1, 10, 100, 1000), sx, sy, "errors to correct, t", "multiplications")
    curves = (("elimination, size t", ORANGE, elimination_cost, 0),
              ("general form", CYAN, lambda t: cost(regular(2 * t))[0], -5),
              ("binary form", GREEN, lambda t: cost(regular(2 * t, 2), 2)[0], 6))
    for label, colour, f, shift in curves:
        pts = [(sx(t), sy(f(t))) for t in range(1, 17)]
        body.append(wire(pts, stroke=colour, width=1.8))
        body += [dot(x, y, fill=colour, r_=3) for x, y in pts]
        body += [text(492, pts[-1][1] + 1 + shift, label, size=12),
                 text(492, pts[-1][1] + 16 + shift, str(f(16)), mono=True, size=11, fill=TEXT3)]
    return svg("Multiplications against t for elimination and for the two forms of the algorithm, up to t = 16", 412,
               body, W)


CHARTS = {
    "fig-61-1-candidate-registers.svg": candidates,
    "fig-61-2-three-stage-register.svg": circuit,
    "fig-61-3-length-reflection.svg": reflection,
    "fig-61-4-correction-aligned.svg": alignment,
    "fig-61-5-length-profiles.svg": profiles,
    "fig-61-6-discrepancies.svg": discrepancies,
    "fig-61-7-final-registers.svg": outcomes,
    "fig-61-8-operation-counts.svg": price,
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
