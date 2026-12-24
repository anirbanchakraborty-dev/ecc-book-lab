"""Draw the charts of chapter 59 of Error Correction Coding, "BCH Codes".

Needs Python 3.10 or later and nothing beyond the standard library. Run it from
the repository root:

    python3 python/ch59_charts.py --out figures

Every mark is placed from the values ch59_bch_codes.py computes, so a chart
cannot disagree with the numbers in the chapter. Without --out the files go to
the default folder of ch40_charts.py.
"""

import argparse
import os
from math import cos, pi, sin

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, line, rect, svg, text
from ch48_charts import heading
from ch49_charts import circle
from ch59_bch_codes import (EXP, FLIPPED, LOG, SENT, checks, correct, coset, family, mul, power, syndromes, word,
                            zero_set)

W = 640


def cells(x0: float, y: float, cw: float, values, colours: dict, h: float = 23) -> list:
    """A row of boxes. Columns named in colours are filled and drawn in that colour."""
    out = []
    for j, v in enumerate(values):
        c = colours.get(j)
        out.append(rect(x0 + j * cw, y, cw, h, fill=BG2 if c else "none", stroke=c or TEXT3))
        out.append(text(x0 + (j + 0.5) * cw, y + h / 2 + 4, str(v), "middle", mono=True, size=11, fill=c or ""))
    return out


def collision() -> str:
    body = heading("Errors at 0 and 1 against one error at 4",
                   "Each box holds an exponent of alpha. Column j belongs to position j of the word.", W)
    x0, cw = 130, 27
    body.append(text(x0 - 12, 86, "position", "end", fill=TEXT3, size=11))
    body += [text(x0 + (j + 0.5) * cw, 86, str(j), "middle", mono=True, size=11, fill=TEXT3) for j in range(15)]
    body += [text(574, 86, "0 and 1", "middle", fill=ORANGE, size=11), text(617, 86, "4", "middle", fill=CYAN, size=11)]
    for k, r in enumerate((1, 2, 3)):
        y = 98 + 34 * k
        body.append(text(x0 - 12, y + 16, ("alpha", "alpha squared", "alpha cubed")[k], "end", size=11))
        body += cells(x0, y, cw, [r * j % 15 for j in range(15)], {0: ORANGE, 1: ORANGE, 4: CYAN})
        pair, one = LOG[EXP[0] ^ EXP[r]], 4 * r % 15
        body += [text(574, y + 16, str(pair), "middle", mono=True, size=13, fill=ORANGE),
                 text(617, y + 16, str(one), "middle", mono=True, size=13, fill=CYAN)]
    body.append(text(30, 222, "The first two rows give the same sums, 4 and 8, for both patterns. The third row", size=12))
    body.append(text(30, 240, "gives 14 for the pair and 12 for the single error, and tells them apart.", size=12))
    return svg("Three rows of powers of alpha over 15 positions, and the sums for errors at 0 and 1 against an error at 4", 256, body, W)


def square_block() -> str:
    pick = (2, 5, 6, 11)
    body = heading("A word of weight 4 picks four columns of the check matrix",
                   "Each box holds an exponent of alpha. Rows 1 to 4 are the four consecutive zeros.", W)
    x0, cw = 130, 30
    body.append(text(x0 - 12, 86, "position", "end", fill=TEXT3, size=11))
    body += [text(x0 + (j + 0.5) * cw, 86, str(j), "middle", mono=True, size=11, fill=TEXT3) for j in range(15)]
    for r in range(1, 5):
        body.append(text(x0 - 12, 82 + 26 * (r - 1) + 26, f"zero {r}", "end", size=11))
        body += cells(x0, 92 + 26 * (r - 1), cw, [r * j % 15 for j in range(15)], {j: ORANGE for j in pick})
    bx, by, bw = 210, 256, 44
    for i, j in enumerate(pick):
        body.append(line(x0 + (j + 0.5) * cw, 196, bx + (i + 0.5) * bw, 248, stroke=ORANGE, arrow=True))
        for r in range(1, 5):
            y = by + 26 * (r - 1)
            body += [rect(bx + i * bw, y, bw, 23, fill=BG2, stroke=ORANGE),
                     text(bx + (i + 0.5) * bw, y + 16, str(r * j % 15), "middle", mono=True, size=11, fill=ORANGE)]
    body += [text(410, 290, "This square block has a nonzero", size=12), text(410, 308, "determinant for every choice of", size=12),
             text(410, 326, "four positions, so no word of", size=12), text(410, 344, "weight 4 is a codeword.", size=12)]
    return svg("Four rows of a check matrix with columns 2, 5, 6 and 11 marked and copied into a 4 by 4 block", 372, body, W)


def free_powers() -> str:
    body = heading("Zeros asked for and zeros that come free at length 15",
                   "Boxes are the exponents 1 to 14, one row for each number of errors t.", W)
    x0, cw = 90, 30
    body.append(text(x0 - 14, 86, "t", "end", fill=TEXT3, size=11))
    body += [text(x0 + (i + 0.5) * cw, 86, str(i + 1), "middle", mono=True, size=11, fill=TEXT3) for i in range(14)]
    body += [text(x0 + 14 * cw + 36, 86, "checks", "middle", fill=TEXT3, size=11), text(x0 + 14 * cw + 92, 86, "k", "middle", fill=TEXT3, size=11)]
    for t in (1, 2, 3, 4):
        y = 98 + 34 * (t - 1)
        Z = zero_set(15, 1, 2 * t + 1)
        body.append(text(x0 - 14, y + 16, str(t), "end", mono=True, size=12))
        for i in range(1, 15):
            c = CYAN if i in range(1, 2 * t, 2) else GREEN if i in Z else TEXT3
            body.append(rect(x0 + (i - 1) * cw + 2, y, cw - 4, 23, fill=c if c != TEXT3 else "none", stroke=c))
        body += [text(x0 + 14 * cw + 36, y + 16, str(len(Z)), "middle", mono=True, size=12),
                 text(x0 + 14 * cw + 92, y + 16, str(15 - len(Z)), "middle", mono=True, size=12)]
    y = 252
    for x, c, s in ((x0, CYAN, "odd exponent asked for"), (x0 + 200, GREEN, "comes with a coset")):
        body += [rect(x, y - 10, 14, 12, fill=c, stroke=c), text(x + 22, y, s, size=11)]
    return svg("Four rows of fourteen boxes that show which exponents are zeros of the codes for one to four errors", 268, body, W)


def hand_correction() -> str:
    r = SENT ^ word(FLIPPED)
    s1, s3 = syndromes(r)
    p = mul(s3 ^ power(s1, 3), power(s1, 14))
    values = [EXP[2 * j % 15] ^ mul(s1, EXP[j]) ^ p for j in range(15)]
    fixed = r ^ word(correct(r))
    assert fixed == SENT
    body = heading("Finding two errors in the (15,7) code",
                   "Position 14 is on the left, so the message bits come first.", W)
    x0, cw = 150, 31
    order = list(range(14, -1, -1))
    marks = {order.index(j): ORANGE for j in FLIPPED}
    body.append(text(x0 - 12, 86, "position", "end", fill=TEXT3, size=11))
    body += [text(x0 + (i + 0.5) * cw, 86, str(j), "middle", mono=True, size=11, fill=TEXT3) for i, j in enumerate(order)]
    rows = (("sent", [SENT >> j & 1 for j in order], {}), ("received", [r >> j & 1 for j in order], marks),
            ("quadratic", [("a" + str(LOG[values[j]])) if values[j] else "0" for j in order], marks),
            ("corrected", [fixed >> j & 1 for j in order], {i: GREEN for i in marks}))
    for k, (name, vals, colours) in enumerate(rows):
        y = 98 + 38 * k
        body.append(text(x0 - 12, y + 16, name, "end", size=12))
        body += cells(x0, y, cw, vals, colours)
    body.append(text(x0, 264, "In the third row a5 stands for the fifth power of alpha. The two places", size=11, fill=TEXT3))
    body.append(text(x0, 280, "where the quadratic is 0 are the two places in error.", size=11, fill=TEXT3))
    return svg("The sent word, the received word with errors at 3 and 11, the value of the quadratic at each position and the corrected word", 296, body, W)


def axes(x0, y0, x1, y1, xticks, yticks, sx, sy, xname, yname) -> list:
    out = [line(x0, y1, x1, y1), line(x0, y0, x0, y1)]
    for v in yticks:
        out += [line(x0, sy(v), x1, sy(v), stroke=TEXT3, width=0.4), text(x0 - 8, sy(v) + 4, str(v), "end", mono=True, size=11)]
    for v in xticks:
        out += [line(sx(v), y1, sx(v), y1 + 5), text(sx(v), y1 + 19, str(v), "middle", mono=True, size=11)]
    out += [text((x0 + x1) / 2, y1 + 38, xname, "middle", size=12), text(x0 - 40, y0 - 14, yname, size=12)]
    return out


def price() -> str:
    body = heading("Check bits of the length-63 codes against the limit 6t",
                   "The limit is met up to t = 4. After that, cosets are short or already used.", W)
    x0, y0, x1, y1 = 80, 100, 610, 340
    sx = lambda t: x0 + 30 + (t - 1) * 35.5
    sy = lambda c: y1 - c * 2.6
    body += axes(x0, y0, x1, y1, range(1, 16), range(0, 91, 15), sx, sy, "errors asked for, t", "check bits")
    body.append(line(sx(1), sy(6), sx(15), sy(90), stroke=ORANGE, width=1.6, dash="5 4"))
    pts = [(sx(t), sy(checks(6, t))) for t in range(1, 16)]
    for (a, b), (c, d) in zip(pts, pts[1:]):
        body.append(line(a, b, c, d, stroke=CYAN, width=1.6))
    body += [circle(x, y, 4, CYAN, CYAN) for x, y in pts]
    body += [text(sx(9) - 14, sy(66), "limit 6t", "end", fill=ORANGE, size=12), text(sx(12), sy(38), "check bits used", "middle", fill=CYAN, size=12)]
    return svg("Check bits of the narrow-sense codes of length 63 for 1 to 15 errors, below the line 6t", 392, body, W)


def three_distances() -> str:
    body = heading("Distance asked for and distance obtained at length 63",
                   "Every filled dot is a true minimum distance found by the script.", W)
    x0, y0, x1, y1 = 80, 100, 610, 340
    sx = lambda d: x0 + 25 + (d - 3) * 17.2
    sy = lambda d: y1 - d * 7
    body += axes(x0, y0, x1, y1, range(3, 32, 4), range(0, 33, 8), sx, sy, "distance asked for", "true distance")
    body.append(line(sx(3), sy(3), sx(31), sy(31), stroke=ORANGE, width=1.4, dash="5 4"))
    codes = family(63)
    for i, (delta, k, far, _) in enumerate(codes):
        if far > delta:
            body.append(line(sx(delta), sy(far), sx(far), sy(far), stroke=CYAN, width=2.4))
        for d in range(delta, far + 1, 2):
            body.append(circle(sx(d), sy(far), 4.5, CYAN, CYAN))
        body.append(text(sx(delta) - 8, sy(far) - 9, f"k={k}", "end" if delta > 3 else "middle", size=11))
    body.append(text(sx(24), sy(12.5), "obtained = asked for", "start", fill=ORANGE, size=12))
    return svg("True minimum distance against designed distance for the length-63 codes, with flat runs at 21, 27 and 31", 392, body, W)


def every_third() -> str:
    body = heading("The 21 powers of beta among the 63 powers of alpha",
                   "Large places are powers of beta. Numbers are exponents of beta.", W)
    cx, cy, rad = 200, 232, 122
    first, second = coset(1, 21), coset(3, 21)
    body.append(circle(cx, cy, rad, "none", TEXT3))
    for i in range(63):
        a = 2 * pi * i / 63
        x, y = cx + rad * sin(a), cy - rad * cos(a)
        if i % 3:
            body.append(circle(x, y, 1.8, TEXT3, TEXT3))
            continue
        j = i // 3
        c = CYAN if j in first else GREEN if j in second else TEXT3
        body += [circle(x, y, 6.5, c if c != TEXT3 else BG2, c),
                 text(cx + (rad + 21) * sin(a), cy - (rad + 21) * cos(a) + 4, str(j), "middle", mono=True, size=11)]
    x = 385
    rows = ((CYAN, "coset of 1, six zeros"), (GREEN, "coset of 3, three zeros"))
    for k, (c, s) in enumerate(rows):
        body += [circle(x + 6, 166 + 26 * k, 6.5, c, c), text(x + 22, 170 + 26 * k, s, size=12)]
    for k, s in enumerate(("Exponents 1, 2, 3 and 4 are all", "zeros, so the distance is at", "least 5 with 9 check bits.", "This is the (21,12) code.")):
        body.append(text(x, 234 + 18 * k, s, size=12))
    return svg("63 points on a circle with every third one enlarged and the nine zeros of the (21,12) code filled", 392, body, W)


CHARTS = {
    "fig-59-1-collision.svg": collision,
    "fig-59-2-square-block.svg": square_block,
    "fig-59-3-free-powers.svg": free_powers,
    "fig-59-4-hand-correction.svg": hand_correction,
    "fig-59-5-check-bits.svg": price,
    "fig-59-6-distances.svg": three_distances,
    "fig-59-7-every-third.svg": every_third,
}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=default_out(), help="folder for the SVG files")
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as fh:
            fh.write(draw())
        print(os.path.join(out, name))


if __name__ == "__main__":
    main()
