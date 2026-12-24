"""Draw the charts of chapter 65 of Error Correction Coding, "Transform and
Interpolation Decoding".

Every value in a chart comes from the functions of
ch65_transform_and_interpolation_decoding.py. The diagram of the four routes holds words
only. Needs Python 3.10 or later and nothing beyond the standard library. Run it from the
repository root:

    python3 python/ch65_charts.py --out figures
"""

import argparse
import os

from ch40_charts import CYAN, GREEN, ORANGE, RED, TEXT3, W, default_out, line, r, rect, svg, text
from ch48_charts import heading
from ch59_charts import axes, cells
from ch60_syndromes_and_the_key_equation import names
from ch65_transform_and_interpolation_decoding import (
    F7, F16, F256, LONG_POINTS, POINTS, WORD, blahut, costs, deg, encode, euclid, long_word,
    long_word_256, newton, pointwise, system, value)


def exponents(values) -> list:
    """Exponents of alpha, with a dash for the element 0."""
    return ["-" if v == "zero" else v for v in names(values).split()]


def dot(x: float, y: float, colour: str, hollow: bool = False) -> str:
    fill = "none" if hollow else colour
    return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="6" fill="{fill}" stroke="{colour}" stroke-width="1.8"/>'


def parabola() -> str:
    body = heading(r("Six values of 2 + 3x + x^2 modulo 7, one of them wrong"),
                   "Five received values are values of the polynomial. The one at the point 4 is not.", W)
    x0, y0, x1, y1 = 90, 100, 600, 340
    sx = lambda a: x0 + a * 78
    sy = lambda v: y1 - v * 36
    body += axes(x0, y0, x1, y1, range(1, 7), range(0, 7), sx, sy, "point a", "value")
    right = encode(F7, POINTS, [2, 3, 1])
    for a, got, c in zip(POINTS, WORD, right):
        if got == c:
            body.append(dot(sx(a), sy(got), GREEN))
        else:
            body.append(line(sx(a), sy(got) + 7, sx(a), sy(c) - 7, stroke=RED, width=1.4, dash="4 4"))
            body += [dot(sx(a), sy(got), RED), dot(sx(a), sy(c), GREEN, hollow=True)]
            body += [text(sx(a) + 14, sy(got) - 13, f"received {got}", size=12, fill=RED),
                     text(sx(a) + 14, sy(c) - 13, f"sent {c}", size=12, fill=GREEN)]
    return svg("Received values against the message polynomial modulo 7", 400, body)


def erase() -> str:
    N, E = system(F7, POINTS, WORD, 3, 1)
    body = heading("The locator hides the wrong value",
                   "At each point N(a) is the received value times E(a), modulo 7.", W)
    x0, cw = 190, 66
    rows = [("point a", POINTS), ("received value", WORD), ("E(a) = a + 3", [value(F7, E, a) for a in POINTS]),
            ("N(a)", [value(F7, N, a) for a in POINTS]), ("f(a)", encode(F7, POINTS, [2, 3, 1]))]
    for i, (label, row) in enumerate(rows):
        y = 70 + 44 * i
        body.append(text(x0 - 14, y + 18, label, "end", size=12))
        body += cells(x0, y, cw, row, {3: [TEXT3, RED, ORANGE, ORANGE, GREEN][i]})
    return svg("Received values, locator values and product values at the six points", 304, body)


def ranks() -> str:
    trace = []
    pointwise(F16, LONG_POINTS, long_word(), 11, trace)
    runs = [[0] + [row[4][i] for row in trace] for i in (0, 1)]
    runs[1][0] = 21
    body = heading("The ranks of the two pairs in the (15,11) code",
                   "Every point raises one of the two ranks by 2. The smaller one ends at 25.", W)
    x0, y0, x1, y1 = 80, 96, 600, 356
    sx = lambda j: x0 + 10 + j * 33
    sy = lambda v: y1 - v * 9
    body += axes(x0, y0, x1, y1, range(0, 16), range(0, 28, 3), sx, sy, "points taken", "rank")
    for run, colour in zip(runs, (CYAN, ORANGE)):
        pts = [(sx(j), sy(v)) for j, v in enumerate(run)]
        for (a, b), (c, d) in zip(pts, pts[1:]):
            body.append(line(a, b, c, d, stroke=colour, width=1.8))
        body += [f'<circle cx="{a:.1f}" cy="{b:.1f}" r="3.2" fill="{colour}"/>' for a, b in pts]
    body += [text(sx(3), sy(22.1), "pair that starts as (0, 1)", "middle", size=12, fill=ORANGE),
             text(sx(6) + 12, sy(7), "pair that starts as (1, 0)", size=12, fill=CYAN)]
    return svg("Ranks of the two pairs after each point", 416, body)


def staircase() -> str:
    word = long_word()
    P, M = newton(F16, LONG_POINTS, word)
    rows = euclid(F16, M, P, 15, 11)
    body = heading("Gao's run on the (15,11) word",
                   "The remainders lose degree while the multipliers gain it. The run stops below 13.", W)
    x0, y0, x1, y1 = 80, 100, 610, 340
    sx = lambda i: x0 + 70 + i * 130
    sy = lambda v: y1 - v * 14.5
    body += axes(x0, y0, x1, y1, [], range(0, 16, 5), sx, sy, "row of the algorithm", "degree")
    for i, (_, R, u) in enumerate(rows):
        for shift, p, colour in ((-30, R, CYAN), (4, u, ORANGE)):
            if not p:
                continue
            top = sy(deg(p))
            if deg(p):
                body.append(rect(sx(i) + shift, top, 26, y1 - top, fill=colour, stroke=colour))
            body.append(text(sx(i) + shift + 13, top - 6, str(deg(p)), "middle", mono=True, size=11, fill=colour))
        body.append(text(sx(i), y1 + 19, ["product", "interpolant", "first division", "second division"][i], "middle", size=11))
    body.append(line(x0, sy(13), x1, sy(13), stroke=RED, width=1.4, dash="6 4"))
    body.append(text(x1 - 4, sy(13) - 7, "(n + k)/2 = 13", "end", size=12, fill=RED))
    body += [rect(210, 390, 12, 12, fill=CYAN, stroke=CYAN), text(228, 400, "remainder", size=12),
             rect(340, 390, 12, 12, fill=ORANGE, stroke=ORANGE), text(358, 400, "multiplier", size=12)]
    return svg("Degrees of the remainders and multipliers in Gao's algorithm", 418, body)


def spectra() -> str:
    trace = {}
    message = blahut(F16, 2, long_word(), 11, 1, trace)
    V, E = trace["V"], trace["E"][:15]
    body = heading("The spectrum of the received word, split in two",
                   r("Boxes hold exponents of alpha, with a dash for 0. Column j is the value at alpha^j here."), W)
    x0, cw = 110, 34
    known, rest = {j: ORANGE for j in range(4)}, {j: CYAN for j in range(4, 15)}
    lit = {j: GREEN for j in range(4, 15)}
    rows = [("j", list(range(1, 16)), {}), ("received", exponents(V), known), ("error", exponents(E), {**known, **rest}),
            ("difference", exponents([F16.sub(a, b) for a, b in zip(V, E)]), lit),
            ("message", ["" if j < 4 else f"f{14 - j}" for j in range(15)], lit)]
    for i, (label, row, colours) in enumerate(rows):
        y = 66 + 42 * i
        body.append(text(x0 - 12, y + 18, label, "end", size=12))
        if label == "j":
            body += [text(x0 + (j + 0.5) * cw, y + 18, str(v), "middle", mono=True, size=11, fill=TEXT3) for j, v in enumerate(row)]
        elif label == "message":
            body += [text(x0 + (j + 0.5) * cw, y + 18, v, "middle", mono=True, size=11, fill=GREEN) for j, v in enumerate(row) if v]
        else:
            body += cells(x0, y, cw, row, colours)
    assert [F16.sub(V[14 - l], E[14 - l]) for l in range(11)] == message
    body += [text(x0 + 2 * cw, 286, "known syndromes", "middle", size=12, fill=ORANGE),
             text(x0 + 9.5 * cw, 286, "errors extended by the recursion", "middle", size=12, fill=CYAN)]
    return svg("Received spectrum, error spectrum and their difference", 302, body, 650)


def routes() -> str:
    body = heading("Four routes from the received values to the message",
                   "All four stop with a failure when the last test does not pass.", 720)
    lanes = [("Linear system", CYAN, ["n equations in the", "coefficients of N, E"], ["elimination"], ["divide N by E,", "test"]),
             ("Point by point", CYAN, ["two starting pairs"], ["n updates, then the", "pair of small rank"], ["divide N by E,", "test"]),
             ("Gao", ORANGE, ["interpolating", "polynomial"], ["Euclid, to a degree", "below (n + k)/2"], ["divide R by u,", "test"]),
             ("Transform", GREEN, ["all n values at the", "powers of beta"], ["shortest register,", "extend to n places"], ["test the closing,", "subtract"])]
    for i, (name, colour, *boxes) in enumerate(lanes):
        y = 74 + 78 * i
        body.append(text(20, y + 29, name, size=13, weight_="600", fill=colour))
        for j, words in enumerate(boxes):
            x = 140 + 194 * j
            body.append(rect(x, y, 160, 50, stroke=colour, width=1.3))
            top = y + 29 if len(words) == 1 else y + 21
            body += [text(x + 80, top + 17 * m, w, "middle", size=12) for m, w in enumerate(words)]
            if j:
                body.append(line(x - 32, y + 25, x - 3, y + 25, arrow=True, stroke=colour))
    return svg("The steps of the four decoders side by side", 380, body, 720)


def bills() -> str:
    body = heading("Products formed while decoding t errors",
                   "The last bar adds reading the message from the corrected word to the syndrome decoder.", W)
    panels = [("(15,11) code, 2 errors", costs(F16, LONG_POINTS, long_word(), 11, 2, with_system=False)),
              ("(255,239) code, 8 errors", costs(F256, F256.exp, long_word_256(8), 239, 2, with_system=False))]
    x0, y = 170, 76
    for title, found in panels:
        body.append(text(x0, y, title, size=12, weight_="600"))
        cost = {name: m for name, m, _ in found}
        scale = 370 / max(cost["point by point"], 1)
        for i, name in enumerate(("point by point", "Gao", "transform", "syndromes")):
            top = y + 14 + 30 * i
            body.append(text(x0 - 10, top + 15, name, "end", size=12))
            width = cost[name] * scale
            body.append(rect(x0, top, width, 20, fill=CYAN, stroke=CYAN))
            label = f"{cost[name]:,}"
            if name == "syndromes":
                more = cost["read out"] * scale
                body.append(rect(x0 + width, top, more, 20, stroke=CYAN))
                label = f"{cost[name]:,} + {cost['read out']:,}"
                width += more
            body.append(text(x0 + width + 8, top + 15, label, mono=True, size=11))
        y += 164
    return svg("Products formed by four decoders in two codes", 400, body)


CHARTS = {
    "fig-65-1-one-wrong-value.svg": parabola,
    "fig-65-2-locator-hides.svg": erase,
    "fig-65-3-ranks.svg": ranks,
    "fig-65-4-gao-degrees.svg": staircase,
    "fig-65-5-spectra.svg": spectra,
    "fig-65-6-routes.svg": routes,
    "fig-65-7-products.svg": bills,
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
