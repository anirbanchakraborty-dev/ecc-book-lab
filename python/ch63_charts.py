"""Draw the charts of chapter 63 of Error Correction Coding,
"The Chien Search, Forney's Formula and Erasures".

Needs Python 3.10 or later and nothing beyond the standard library. Run it from
the repository root:

    python3 python/ch63_charts.py --out figures

Every mark is placed from the values ch63_chien_search_forney_and_erasures.py
computes, so a chart cannot disagree with the numbers in the chapter. Without
--out the files go to the default folder of ch40_charts.py.
"""

import argparse
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, W, default_out, dot, line, r, rect, svg, text, wire
from ch48_charts import heading
from ch59_bch_codes import EXP
from ch59_charts import axes, cells
from ch60_syndromes_and_the_key_equation import SYMBOL_ERRORS, inverse, locator
from ch62_euclidean_algorithm_decoding import scaled, times, trim
from ch63_chien_search_forney_and_erasures import (ERASED, SYMBOL_THREE, THREE_LOCATOR, chien, decode, derivative,
                                                   forney, modified, sequence, tally, value)


def short(v: int) -> str:
    return str(EXP.index(v)) if v else "-"


def search() -> str:
    rows = chien(THREE_LOCATOR)
    x0, cw = 112, 34
    body = heading("Four registers and their sum over the fifteen positions",
                   "Boxes hold exponents of alpha, and a dash is the sum 0.", W)
    body += [text(x0 + (i + 0.5) * cw, 74, str(i), "middle", fill=TEXT3, size=11) for i in range(15)]
    body.append(text(x0 - 12, 74, "position", "end", fill=TEXT3, size=11))
    labels = ("constant 1", "term in x", r("term in x^2"), r("term in x^3"))
    for k, label in enumerate(labels):
        y = 84 + 32 * k
        body.append(text(x0 - 12, y + 16, label, "end"))
        body += cells(x0, y, cw, [short(row[0][k]) for row in rows], {})
    y = 84 + 32 * 4 + 12
    zero = [i for i, row in enumerate(rows) if row[1] == 0]
    body += [line(x0, y - 8, x0 + 15 * cw, y - 8, stroke=TEXT3, dash="4 3"), text(x0 - 12, y + 16, "sum", "end", weight_="600")]
    body += cells(x0, y, cw, [short(row[1]) for row in rows], dict.fromkeys(zero, GREEN))
    body += [text(x0 + (i + 0.5) * cw, y + 42, "error", "middle", fill=GREEN, size=11) for i in zero]
    return svg("Register contents of the search at positions 0 to 14, with the sum zero at positions 1, 6 and 13", y + 58,
               body, W)


def counts() -> str:
    n = 255
    x0, y0, x1, y1 = 90, 74, 440, 344
    sx = lambda v: x0 + v * (x1 - x0) / 17
    sy = lambda m: y1 - m * (y1 - y0) / 8500
    body = heading("Multiplications to try 254 positions", "Code of length 255 and a locator of degree 1 to 16.", W)
    body += axes(x0, y0, x1, y1, range(0, 17, 4), range(0, 8001, 2000), sx, sy, "degree of the locator", "multiplications")
    curves = (("power by power, general", ORANGE, lambda v: (n - 1) * (2 * v - 1)),
              ("Horner, general", CYAN, lambda v: (n - 1) * v))
    for label, colour, f in curves:
        pts = [(sx(v), sy(f(v))) for v in range(1, 17)]
        body.append(wire(pts, stroke=colour, width=1.8))
        body += [dot(x, y, fill=colour, r_=3) for x, y in pts]
        body.append(text(x1 + 10, pts[-1][1] + 4, label, fill=colour))
    x, y = x1 + 10, sy((n - 1) * 16)
    body += [text(x, y + 22, "search, by constants", fill=CYAN), text(x, y + 40, "the same number", fill=TEXT3, size=11)]
    return svg("Multiplications against the degree of the locator for evaluation power by power, and for Horner and the search",
               390, body, W)


def halves() -> str:
    full = times(locator((3,)), locator(ERASED))
    slope = derivative(full)
    slope += [0] * (3 - len(slope))
    x0, cw = 214, 92
    body = heading("The derivative keeps the odd terms", "Exponents of alpha for errors at 3, 6 and 10. A dash is the coefficient 0.", W)
    powers = ("1", "x", r("x^2"), r("x^3"))
    body += [text(x0 + (k + 0.5) * cw, 78, p, "middle", fill=TEXT3) for k, p in enumerate(powers)]
    body.append(text(x0 - 16, 104, "locator", "end"))
    body += cells(x0, 88, cw, [short(v) for v in full], {1: GREEN, 3: GREEN})
    body.append(text(x0 - 16, 142, "factor k modulo 2", "end"))
    body += [text(x0 + (k + 0.5) * cw, 142, str(k % 2), "middle", mono=True, fill=GREEN if k % 2 else RED) for k in range(4)]
    body.append(text(x0 - 16, 180, "x times derivative", "end"))
    body += cells(x0, 164, cw, [short(v if k % 2 else 0) for k, v in enumerate(full)], {1: GREEN, 3: GREEN})
    for k in (1, 3):
        a, b = x0 + (k + 0.5) * cw, x0 + (k - 0.5) * cw
        body.append(wire([(a, 187), (a, 206), (b, 206), (b, 230)], arrow=True, stroke=GREEN, width=1.4))
    body.append(text(x0 - 16, 250, "derivative", "end"))
    body += cells(x0, 234, cw, [short(v) for v in slope], {0: GREEN, 2: GREEN})
    return svg("A locator of degree 3, its two odd terms kept, and the derivative one power lower", 280, body, W)


def values() -> str:
    s = sequence(SYMBOL_ERRORS, 4)
    full = locator([3, 10])
    evaluator = trim(times(full, s)[:4])
    slope = derivative(full)
    body = heading("From two polynomials to two error values", "Exponents of alpha, for the symbol errors at 3 and 10.", W)
    boxes = ((40, "locator", " ".join(map(short, full)), CYAN), (240, "derivative", short(slope[0]), CYAN),
             (440, "evaluator", " ".join(map(short, evaluator)), ORANGE))
    for x, label, inside, colour in boxes:
        body += [rect(x, 66, 160, 48, rx=4, stroke=colour, width=1.4), text(x + 80, 86, label, "middle", fill=colour),
                 text(x + 80, 104, inside, "middle", mono=True)]
    body.append(line(200, 90, 236, 90, arrow=True))
    heads = ((120, "position"), (240, "root"), (340, "evaluator"), (440, "derivative"), (550, "value"))
    body += [line(x, 114, x, 144, arrow=True) for x in (120, 320, 520)]
    body += [rect(40, 148, 560, 118, rx=4, width=1.4)]
    body += [text(x, 170, h, "middle", fill=TEXT3, size=11) for x, h in heads]
    body.append(line(52, 180, 588, 180, stroke=TEXT3, width=0.8))
    for j, i in enumerate((3, 10)):
        x = EXP[-i % 15]
        row = (str(i), short(x), short(value(evaluator, x)), short(value(slope, x)), short(forney(evaluator, full, i)))
        for (at, _), item in zip(heads, row):
            body.append(text(at, 208 + 34 * j, item, "middle", mono=True, size=14, fill=GREEN if at == 550 else ""))
    return svg("The locator gives the positions and the derivative, the evaluator the numerators, and the quotients the values",
               284, body, W)


def budget() -> str:
    r2t = 8
    x0, y0, u, h = 110, 96, 48, 40
    body = heading("The errors that remain correctable beside f erasures", "Eight syndromes, so 2e + f may be at most 8.", W)
    body += [text(x0 + 4.5 * u, 76, "erasures f", "middle", fill=TEXT3)]
    for f in range(r2t + 1):
        body.append(text(x0 + (f + 0.5) * u, y0 - 4, str(f), "middle", size=11, fill=TEXT3))
        for e in range(5):
            y = y0 + 4 + (4 - e) * h
            used = 2 * e + f
            colour = GREEN if used == r2t else ORANGE if used == r2t - 1 else CYAN if used < r2t else ""
            if colour:
                body += [rect(x0 + f * u + 3, y + 3, u - 6, h - 6, stroke=colour, fill=BG2, width=1.4),
                         text(x0 + (f + 0.5) * u, y + h / 2 + 4, str(used), "middle", mono=True, fill=colour)]
            else:
                body.append(dot(x0 + (f + 0.5) * u, y + h / 2, fill=TEXT3, r_=2))
    body += [text(x0 - 12, y0 + 4 + (4 - e) * h + h / 2 + 4, f"e = {e}", "end") for e in range(5)]
    for k, (colour, a, b) in enumerate(((GREEN, "8, budget", "used up"), (ORANGE, "7, one", "left over"), (CYAN, "6 or less", ""))):
        y = y0 + 20 + 56 * k
        body += [rect(556, y - 12, 14, 14, stroke=colour, fill=BG2, width=1.4), text(578, y, a, size=11)]
        if b:
            body.append(text(578, y + 15, b, size=11))
    return svg("Pairs of errors and erasures with 2e + f at most 8, a staircase falling by one error for every two erasures",
               y0 + 5 * h + 24, body, W)


def flow() -> str:
    s = sequence(SYMBOL_THREE, 4)
    outcome, found, rows = decode(s, ERASED)
    if outcome != "found":
        raise SystemExit("the example should decode")
    c = inverse(rows[-1].u[0])
    small, evaluator = scaled(rows[-1].u, c), scaled(rows[-1].r, c)
    show = lambda p: " ".join(map(short, p))
    body = heading("One error and two erasures through the decoder", "Exponents of alpha, constant term first. A dash is 0.", W)
    boxes = {
        "s": (30, 70, 170, "syndromes", show(s), ""),
        "g": (30, 150, 170, "erasure locator", show(locator(ERASED)), RED),
        "t": (240, 110, 170, "modified syndromes", show(modified(s, ERASED)), ORANGE),
        "e": (450, 110, 160, "Euclid, stop", "degree below 3", ""),
        "l": (450, 210, 160, "error locator", show(small), CYAN),
        "o": (240, 210, 170, "evaluator", show(evaluator), CYAN),
        "p": (450, 300, 160, "search", "error at 3", ""),
        "f": (240, 300, 170, "Forney's formula", "derivative of product", ""),
        "v": (30, 300, 170, "values at 3, 6, 10", show(found.values()), GREEN),
    }
    for x, y, w, label, inside, colour in boxes.values():
        body += [rect(x, y, w, 48, rx=4, stroke=colour or "currentColor", width=1.4),
                 text(x + w / 2, y + 20, label, "middle", fill=colour), text(x + w / 2, y + 38, inside, "middle", mono=True, size=11)]
    body += [wire([(200, 94), (220, 94), (220, 126), (236, 126)], arrow=True), wire([(200, 166), (220, 166), (220, 142), (236, 142)], arrow=True),
             line(410, 134, 446, 134, arrow=True), line(530, 158, 530, 206, arrow=True),
             wire([(450, 146), (430, 146), (430, 184), (325, 184), (325, 206)], arrow=True),
             line(530, 258, 530, 296, arrow=True), line(325, 258, 325, 296, arrow=True), line(450, 324, 414, 324, arrow=True),
             line(240, 324, 204, 324, arrow=True),
             wire([(115, 198), (115, 278), (270, 278), (270, 296)], arrow=True, stroke=RED)]
    return svg("Syndromes and erasure locator give modified syndromes, Euclid gives locator and evaluator, and the search and formula the values",
               366, body, W)


def shares() -> str:
    x0, y0, width = 120, 74, 440
    kinds = (("found", GREEN), ("constant", RED), ("degree", ORANGE), ("roots", CYAN))
    body = heading("What the decoder does with every syndrome sequence", "All 65,536 sequences of four syndromes, with f erased positions.", W)
    for f in range(5):
        out, x, y = tally(tuple(range(f))), x0, y0 + 40 * f
        if sum(out.values()) != 65536:
            raise SystemExit("the outcomes do not cover the sequences")
        body.append(text(x0 - 14, y + 18, f"f = {f}", "end"))
        for key, colour in kinds:
            w = width * out[key] / 65536
            if w:
                body.append(rect(x, y, w, 26, fill=colour if key == "found" else BG2, stroke=colour, width=1.2))
            x += w
        body.append(text(x0 + width + 10, y + 18, f"{100 * out['found'] / 65536:.2f}%", mono=True, fill=GREEN))
    y = y0 + 40 * 5 + 6
    legend = ((120, "pattern found", GREEN), (240, "constant term 0", RED), (374, "degree", ORANGE), (456, "too few roots", CYAN))
    for x, label, colour in legend:
        body += [rect(x, y, 12, 12, fill=colour if colour == GREEN else BG2, stroke=colour), text(x + 18, y + 10, label, size=11)]
    return svg("Shares of the syndrome sequences that end in a pattern or in each failure, for 0 to 4 erasures", y + 30, body, W)


CHARTS = {
    "fig-63-1-search-table.svg": search,
    "fig-63-2-search-multiplications.svg": counts,
    "fig-63-3-odd-terms.svg": halves,
    "fig-63-4-two-values.svg": values,
    "fig-63-5-error-and-erasure-budget.svg": budget,
    "fig-63-6-errors-and-erasures-flow.svg": flow,
    "fig-63-7-outcomes-by-erasures.svg": shares,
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
