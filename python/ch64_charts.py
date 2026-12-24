"""Draw the charts of chapter 64 of Error Correction Coding, "Reed-Solomon Codes".

Every value in a chart comes from the functions of ch64_reed_solomon_codes.py. Needs
Python 3.10 or later and nothing beyond the standard library. Run it from the repository
root:

    python3 python/ch64_charts.py --out figures
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, W, default_out, line, r, rect, svg, text, wire
from ch48_charts import heading
from ch59_bch_codes import EXP
from ch59_charts import axes, cells
from ch60_syndromes_and_the_key_equation import names
from ch63_chien_search_forney_and_erasures import value
from ch64_reed_solomon_codes import BETA, MESSAGE, SMALL_G, at7, beyond, divide, times, touched


def shown(values) -> list:
    """Exponents of alpha, with a dash for the element 0."""
    return ["-" if v == "zero" else v for v in names(values).split()]


def agreement() -> str:
    body = heading("Two message polynomials agree at no more than two points",
                   "Values modulo 7. The difference of the two has degree 2, so it has at most 2 roots.", W)
    x0, cw = 250, 56
    p, q = [2, 3, 1], [4, 0, 2]
    a, b = [[at7(f, x) for x in range(1, 7)] for f in (p, q)]
    gap = [(v - u) % 7 for u, v in zip(a, b)]
    body.append(text(x0 - 16, 86, "point x", "end", fill=TEXT3))
    body += [text(x0 + (i + 0.5) * cw, 86, str(i + 1), "middle", mono=True, fill=TEXT3) for i in range(6)]
    same_at = {i: GREEN for i in range(6) if gap[i] == 0}
    for y, label, row, colours in (
            (100, "2 + 3x + " + r("x^2"), a, same_at), (140, "4 + 2" + r("x^2"), b, same_at),
            (196, "difference 2 + 4x + " + r("x^2"), gap, {i: ORANGE for i in range(6) if gap[i]})):
        body.append(text(x0 - 16, y + 18, label, "end"))
        body += cells(x0, y, cw, row, colours, h=28)
    body.append(text(x0 + cw, 246, "2 agreements", "middle", fill=GREEN))
    body.append(text(x0 + 4 * cw, 246, "4 disagreements", "middle", fill=ORANGE))
    return svg("Values of two quadratic polynomials modulo 7 that agree at two of six points", 264, body)


def views() -> str:
    body = heading("The word as a list of values and as a polynomial",
                   "Boxes hold exponents of alpha, a dash is the element 0, and beta is alpha cubed.", W)
    x0, cw = 270, 62
    word = [value(MESSAGE, x) for x in BETA]
    rows = (
        (92, "message coefficients", [f"f{i}" for i in range(5)], MESSAGE + [0, 0], {3: ORANGE, 4: ORANGE}),
        (172, "word, the values of f", [f"c{i}" for i in range(5)], word, {}),
        (252, "the word as a polynomial", [f"power {j}" for j in range(5)], [value(word, x) for x in BETA],
         {1: ORANGE, 2: ORANGE}))
    for y, label, tops, row, colours in rows:
        body.append(text(x0 - 16, y + 18, label, "end"))
        body += [text(x0 + (i + 0.5) * cw, y - 7, t, "middle", fill=TEXT3, size=11) for i, t in enumerate(tops)]
        body += cells(x0, y, cw, shown(row), colours, h=28)
    for y, note in ((120, "put in the powers of beta"), (200, "put in the powers of beta again")):
        body.append(line(150, y - 2, 150, y + 48, arrow=True))
        body.append(text(160, y + 26, note, size=11, fill=TEXT3, anchor="start"))
    body.append(text(W / 2, 308, "The two coefficients held at 0 return as the zeros beta and beta squared.", "middle",
                     fill=ORANGE))
    return svg("One Reed-Solomon word seen as values and as a polynomial with two consecutive zeros", 326, body)


def encoders() -> str:
    body = heading("One message, three codewords of the same code",
                   "The message is alpha, 1, alpha squared, with exponents 1, 0, 2. Boxes hold exponents.", W)
    x0, cw = 330, 54
    systematic = divide([0, 0] + MESSAGE, SMALL_G)[1] + MESSAGE
    keep = {2: GREEN, 3: GREEN, 4: GREEN}
    body += [text(x0 + (i + 0.5) * cw, 88, str(i), "middle", mono=True, size=11, fill=TEXT3) for i in range(5)]
    body.append(text(x0 - 16, 88, "position", "end", size=11, fill=TEXT3))
    for y, label, row, colours in (
            (100, "values of the message polynomial", [value(MESSAGE, x) for x in BETA], {}),
            (142, "message times g(x)", times(MESSAGE, SMALL_G), {}),
            (184, "remainder, then the message", systematic, keep)):
        body.append(text(x0 - 16, y + 18, label, "end"))
        body += cells(x0, y, cw, shown(row), colours, h=28)
    body.append(text(x0 + cw, 232, "check symbols", "middle", size=11, fill=TEXT3))
    body.append(text(x0 + 3.5 * cw, 232, "message symbols", "middle", size=11, fill=GREEN))
    return svg("Three encodings of one message by the length-5 Reed-Solomon code over GF(16)", 250, body)


def zero_runs() -> str:
    body = heading("Column multipliers slide the run of zeros",
                   "Length 15 and k = 11 over GF(16). Shaded boxes are the exponents of the four zeros.", W)
    x0, cw = 200, 27
    body.append(text(x0 - 14, 86, "exponent j", "end", size=11, fill=TEXT3))
    body += [text(x0 + (j + 0.5) * cw, 86, str(j), "middle", mono=True, size=11, fill=TEXT3) for j in range(15)]
    f = [EXP[(5 * i) % 15] for i in range(11)]
    for k, b in enumerate((0, 1, 2, 13)):
        y = 98 + 36 * k
        word = [0] * 15
        for i in range(15):
            word[i] = times([EXP[i * (1 - b) % 15]], [value(f, EXP[i])])[0]
        held = [j for j in range(15) if value(word, EXP[j]) == 0]
        body.append(text(x0 - 14, y + 17, f"first zero b = {b}", "end"))
        body += cells(x0, y, cw, ["0" if j in held else "" for j in range(15)], {j: CYAN for j in held}, h=24)
    return svg("Positions of the four consecutive zeros for four choices of column multipliers", 256, body)


def alignment() -> str:
    body = heading("Where a burst starts decides how many symbols it touches",
                   "Bits in 4-bit symbols. The burst is shaded, and touched symbols are counted.", W)
    x0, cw = 176, 27
    y = 92
    for length in (5, 6):
        body.append(text(x0 - 14, y - 10, f"{length}-bit burst", "end", weight_="600"))
        for start in range(4):
            colour = ORANGE if touched(start, length, 4) > 2 else GREEN
            body.append(text(x0 - 14, y + 16, f"starts at bit {start}", "end", size=11))
            body += cells(x0, y, cw, [""] * 12, {j: colour for j in range(start, start + length)}, h=22)
            body += [rect(x0 + 4 * s * cw, y, 4 * cw, 22, width=2) for s in range(3)]
            body.append(text(x0 + 12 * cw + 14, y + 16, f"{touched(start, length, 4)} symbols", fill=colour))
            y += 29
        y += 34
    return svg("Alignments of bursts of 5 and 6 bits against 4-bit symbols", y - 28, body)


def scattered() -> str:
    body = heading("Independent bit errors in three codes of 60 bits",
                   "Probability of more errors than the guarantee covers.", 680)
    x0, y0, x1, y1 = 90, 86, 440, 336

    def sx(p: float) -> float:
        return x0 + (math.log10(p) + 3) / 1.5 * (x1 - x0)

    def sy(v: float) -> float:
        return y1 - (math.log10(v) + 7) / 7 * (y1 - y0)

    body += axes(x0, y0, x1, y1, (0.001, 0.003, 0.01, 0.03), (1e-06, 1e-05, 0.0001, 0.001, 0.01, 0.1, 1), sx, sy,
                 "probability of a wrong bit", "probability")
    grid = [10 ** (-3 + 1.5 * i / 30) for i in range(31)]
    for colour, n, t, m, label, y in ((CYAN, 60, 2, 1, "binary, t = 2, 12 checks", 122),
                                      (ORANGE, 15, 2, 4, "RS, t = 2, 16 check bits", 146),
                                      (GREEN, 60, 3, 1, "binary, t = 3, 18 checks", 190)):
        body.append(wire([(sx(p), sy(beyond(n, t, 1 - (1 - p) ** m))) for p in grid], stroke=colour, width=2))
        body.append(line(454, y - 4, 472, y - 4, stroke=colour, width=2))
        body.append(text(478, y, label, size=11, fill=colour, anchor="start"))
    return svg("Probability of exceeding the guarantee against the bit error probability for three codes", 392, body, 680)


def shortening() -> str:
    body = heading("A (204,188) codeword inside a (255,239) codeword",
                   "Widths are in proportion to the number of bytes.", W)
    x0, scale = 65, 2
    parts = ((51, "51 zeros", RED), (188, "188 message bytes", GREEN), (16, "16", ORANGE))
    x = x0
    for count, label, colour in parts:
        w = count * scale
        body.append(rect(x, 100, w, 40, fill=BG2, stroke=colour, width=1.5))
        body.append(text(x + w / 2, 125, label, "middle", size=11, fill=colour))
        if count != 51:
            body.append(rect(x, 200, w, 40, fill=BG2, stroke=colour, width=1.5))
            body.append(text(x + w / 2, 225, label, "middle", size=11, fill=colour))
        x += w
    body.append(text(x0, 88, "encoded, first byte on the left", size=11, fill=TEXT3))
    body.append(text(x0 + 51, 164, "not sent", "middle", size=11, fill=RED))
    body.append(text(x, 88, "check bytes", "end", size=11, fill=ORANGE))
    body.append(line(x0 + 290, 146, x0 + 290, 194, arrow=True))
    body.append(text(x0 + 302, 174, "drop the zeros and send 204 bytes", size=11, fill=TEXT3))
    return svg("Shortening a Reed-Solomon code of length 255 to length 204", 262, body)


CHARTS = {
    "fig-64-1-two-polynomials.svg": agreement,
    "fig-64-2-values-and-coefficients.svg": views,
    "fig-64-3-encoders.svg": encoders,
    "fig-64-4-zero-runs.svg": zero_runs,
    "fig-64-5-burst-alignment.svg": alignment,
    "fig-64-6-scattered-bits.svg": scattered,
    "fig-64-7-shortening.svg": shortening,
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
