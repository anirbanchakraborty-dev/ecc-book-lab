"""Draw the figures of chapter 50 of Error Correction Coding, "Zeros, Idempotents and Cyclic Code Families".

Needs Python 3.10 or later and nothing beyond the standard library:

    python3 python/ch50_charts.py --out <folder>

Every value drawn comes from ch50_zeros_idempotents_and_cyclic_code_families.py:
the zero sets, the distances, the codewords and the matrix are computed by the
same functions that check them.

The fonts and the page's color tokens come from ch40_charts.py, which also stops
the program at any text that overlaps other text or leaves the figure.
"""

import argparse
import os
from itertools import combinations
from math import cos, pi, sin

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, fmt, line, rect, svg, text
from ch48_charts import heading, strip
from ch49_charts import circle
from ch50_zeros_idempotents_and_cyclic_code_families import (CHECK, INFO, arranged, bits, distance, even_and_odd,
                                                             generator, idempotent, residue_generator, root_bound,
                                                             rotations, squares, support, trace_word, union, value)

W = 640


def zero_sets() -> str:
    body = heading("The seven cyclic codes of length 7 and their zeros",
                   "A filled box marks an exponent i at which every codeword takes the value 0.", W)
    x0, y0, cw, step = 180, 92, 34, 30
    body += [text(x0 - 14, 78, "generator", "end", fill=TEXT3, size=11), text(500, 78, "dimension", "middle", fill=TEXT3, size=11),
             text(580, 78, "distance", "middle", fill=TEXT3, size=11)]
    body += [text(x0 + (i + 0.5) * cw, 78, str(i), "middle", mono=True, size=11) for i in range(7)]
    row = 0
    for size in range(4):
        for pick in combinations([0, 1, 3], size):
            Z = union(7, pick)
            if len(Z) == 7:
                continue
            g = generator(Z, 7)
            y = y0 + row * step
            body.append(text(x0 - 14, y + 16, bits(g), "end", mono=True, size=11))
            for i in range(7):
                body.append(rect(x0 + i * cw + 2, y, cw - 4, 22, fill=GREEN if i in Z else "none",
                                 stroke=GREEN if i in Z else TEXT3, width=1))
            body += [text(500, y + 16, str(7 - len(Z)), "middle", mono=True), text(580, y + 16, str(distance(g, 7)), "middle", mono=True)]
            row += 1
    return svg("Seven rows of seven boxes, one row for each cyclic code of length 7, with the boxes of its zeros filled", 306, body, W)


def ring(n: int, cx: float, cy: float, rad: float) -> list:
    return [(cx + rad * sin(2 * pi * i / n), cy - rad * cos(2 * pi * i / n)) for i in range(n)]


def pairs_on_ring() -> str:
    Z = union(17, [1])
    body = heading("Three pairs of zeros, each seven places after the one before",
                   "Filled places are the zeros of the (17,9) code.", W)
    cx, cy, rad = 320, 220, 125
    pts, out = ring(17, cx, cy, rad), ring(17, cx, cy, rad + 25)
    body.append(circle(cx, cy, rad, "none", TEXT3))
    for a, b in ((1, 2), (8, 9), (15, 16)):
        (x1, y1), (x2, y2) = pts[a], pts[b]
        body.append(line(x1, y1, x2, y2, stroke=ORANGE, width=9))
    mid = [((pts[a][0] + pts[a + 1][0]) / 2, (pts[a][1] + pts[a + 1][1]) / 2) for a in (1, 8, 15)]
    for (x1, y1), (x2, y2), name, lx, ly in ((mid[0], mid[1], "add 7", 372, 232), (mid[1], mid[2], "add 7", 268, 232)):
        dx, dy = x2 - x1, y2 - y1
        d = (dx * dx + dy * dy) ** 0.5
        body += [line(x1 + 14 * dx / d, y1 + 14 * dy / d, x2 - 16 * dx / d, y2 - 16 * dy / d, stroke=ORANGE, arrow=True),
                 text(lx + (14 if lx > cx else -14), ly, name, "start" if lx > cx else "end", size=11, fill=ORANGE)]
    for i in range(17):
        body += [circle(*pts[i], 7, GREEN if i in Z else BG2, GREEN if i in Z else TEXT3),
                 text(out[i][0], out[i][1] + 4, str(i), "middle", mono=True, size=11)]
    return svg("The exponents 0 to 16 on a circle with the eight zeros filled and the pairs 1 2, 8 9 and 15 16 joined by arrows", 385, body, W)


def roos_columns() -> str:
    Z = union(21, [1, 3, 7, 9])
    body = heading("Seven pairs in steps of 4, with one pair missing",
                   "Green boxes are zeros of the (21,7) code. Only the pair 19 20 is not a pair of zeros.", W)
    x0, cw = 26, 28
    for i in range(21):
        hot = i in Z
        body += [rect(x0 + i * cw, 72, cw - 3, 24, fill=BG2 if hot else "none", stroke=GREEN if hot else TEXT3, width=1.4 if hot else 0.8),
                 text(x0 + i * cw + (cw - 3) / 2, 88, str(i), "middle", mono=True, size=11, fill=GREEN if hot else "")]
    body.append(text(x0, 118, "exponents 0 to 20", fill=TEXT3, size=11))
    x1, step = 130, 68
    body += [text(x1 - 16, 170, "b", "end", size=12), text(x1 - 16, 204, "b + 1", "end", size=12)]
    for j in range(7):
        b = (3 + 4 * j) % 21
        whole = b in Z and (b + 1) % 21 in Z
        for a in (0, 1):
            v = (b + a) % 21
            hot = v in Z
            body += [rect(x1 + j * step, 154 + 34 * a, 44, 24, fill=BG2 if hot else "none", stroke=GREEN if hot else ORANGE,
                          width=1.4, dash="" if hot else "3 3"),
                     text(x1 + j * step + 22, 170 + 34 * a, str(v), "middle", mono=True, size=12, fill=GREEN if hot else ORANGE)]
        body.append(text(x1 + j * step + 22, 236, "in B" if whole else "missing", "middle", size=11, fill=GREEN if whole else ORANGE))
        if j:
            body.append(line(x1 + j * step - 22, 183, x1 + j * step - 4, 183, stroke=TEXT3, arrow=True))
    return svg("The exponents 0 to 20 with 14 zeros marked, and below them seven pairs b and b + 1 for b equal to 3, 7, 11, 15, 19, 2 and 6",
               256, body, W)


def idempotent_values() -> str:
    body = heading("Two idempotents of length 15 and their values",
                   "Blue boxes are coefficients equal to 1, and green boxes are values equal to 0.", W)
    x0, cw = 150, 31
    body += [text(x0 + (i + 0.5) * cw, 76, str(i), "middle", mono=True, size=11, fill=TEXT3) for i in range(15)]
    y = 88
    for e, name in ((idempotent(generator(union(15, [1]), 15), 15), "zeros at C1"), (sum(1 << i for i in (3, 6, 9, 12)), "exponents in C3")):
        c = [e >> i & 1 for i in range(15)]
        v = [value(e, i, 15) for i in range(15)]
        body += strip(x0, y, cw, "coefficient", c, [i for i in range(15) if c[i]], CYAN)
        body += strip(x0, y + 32, cw, "value", v, [i for i in range(15) if not v[i]], GREEN)
        body.append(text(x0 + 7.5 * cw, y + 76, name, "middle", size=11, fill=TEXT3))
        y += 100
    return svg("Coefficients and values of two idempotents of length 15, with coefficients equal to 1 and values equal to 0 marked", 276, body, W)


def residues() -> str:
    Q = squares(23)
    body = heading("Squares and nonsquares modulo 23",
                   "Filled places are the squares. Each line joins a residue to its negative.", W)
    cx, cy, rad = 320, 232, 140
    pts, out = ring(23, cx, cy, rad), ring(23, cx, cy, rad + 25)
    for r in range(1, 12):
        body.append(line(*pts[r], *pts[23 - r], stroke=TEXT3, width=0.8, dash="3 3"))
    for i in range(23):
        hot = i in Q
        body += [circle(*pts[i], 8, GREEN if hot else (BG2 if i else TEXT3), GREEN if hot else (ORANGE if i else TEXT3)),
                 text(out[i][0], out[i][1] + 4, str(i), "middle", mono=True, size=11)]
    return svg("The residues 0 to 22 on a circle with the 11 nonzero squares filled and a line from each residue to its negative", 412, body, W)


def golay_matrix() -> str:
    rows = arranged()
    body = heading("The extended length-23 code after its positions are reordered",
                   "Rows carry message positions, columns check positions. Position 23 is the parity bit.", W)
    x0, y0, cw, ch = 170, 92, 32, 24
    body += [text(x0 + (j + 0.5) * cw, 80, str(p), "middle", mono=True, size=11, fill=CYAN) for j, p in enumerate(CHECK)]
    for i, r in enumerate(rows):
        body.append(text(x0 - 12, y0 + i * ch + 16, str(INFO[i]), "end", mono=True, size=11, fill=ORANGE))
        for j, v in enumerate(r):
            border = i == 11 or j == 11
            on = v == "1"
            colour = TEXT3 if border else GREEN
            body.append(rect(x0 + j * cw + 1, y0 + i * ch + 1, cw - 2, ch - 2, fill=colour if on else "none", stroke=colour, width=0.8))
    return svg("A 12 by 12 matrix of filled and empty boxes in which each of the first 11 rows is the one above moved one place left", 392, body, W)


def square_root() -> str:
    data = [(p, root_bound(p, p % 4 == 3), min(even_and_odd(residue_generator(p), p))) for p in (7, 17, 23, 31, 41, 47)]
    body = heading("Distances of the first six quadratic-residue codes",
                   "Circles are the true distances. Squares are the values the square-root bound guarantees.", W)
    x0, y0, sx, sy = 90, 330, 10, 21
    for d in range(1, 13, 2):
        body += [line(x0, y0 - d * sy, x0 + 500, y0 - d * sy, stroke=TEXT3, width=0.5, dash="2 4"),
                 text(x0 - 10, y0 - d * sy + 4, str(d), "end", mono=True, size=11)]
    body += [line(x0, y0, x0 + 500, y0), line(x0, y0, x0, y0 - 12 * sy), text(x0, 70, "distance", "middle", size=11),
             text(x0 + 250, y0 + 40, "length p", "middle")]
    curve = " ".join(f"{fmt(x0 + p * sx)},{fmt(y0 - p ** 0.5 * sy)}" for p in range(0, 50))
    body += [f'<polyline points="{curve}" fill="none" stroke="{TEXT3}" stroke-width="1.2"/>',
             text(x0 + 395, y0 - 4.1 * sy, "square root of p", size=11, fill=TEXT3)]
    for p, b, d in data:
        x = x0 + p * sx
        body += [text(x, y0 + 18, str(p), "middle", mono=True, size=11), rect(x - 7, y0 - b * sy - 7, 14, 14, stroke=ORANGE, width=1.6),
                 circle(x, y0 - d * sy, 4, CYAN)]
    return svg("True distance and square-root bound against length for quadratic-residue codes of lengths 7, 17, 23, 31, 41 and 47", 386, body, W)


def simplex() -> str:
    t = trace_word(15)
    body = heading("The 15 nonzero codewords of the (15,4) simplex code",
                   "Each row is the one above moved one place to the left, and has eight 1s.", W)
    x0, y0, cw, ch = 130, 82, 26, 19
    body += [text(x0 + (j + 0.5) * cw, 74, str(14 - j), "middle", mono=True, size=10, fill=TEXT3) for j in range(15)]
    for i, c in enumerate(rotations(t, 15)):
        body.append(text(x0 - 12, y0 + i * ch + 14, str(i), "end", mono=True, size=10, fill=TEXT3))
        for j, v in enumerate(bits(c, 15)):
            on = v == "1"
            body.append(rect(x0 + j * cw + 1, y0 + i * ch + 1, cw - 2, ch - 2, fill=CYAN if on else "none", stroke=CYAN if on else TEXT3, width=0.7))
        body.append(text(x0 + 15 * cw + 26, y0 + i * ch + 14, str(len(support(c))), "middle", mono=True, size=10))
    body.append(text(x0 + 15 * cw + 26, 74, "weight", "middle", size=10, fill=TEXT3))
    return svg("A grid of 15 rows and 15 columns showing the nonzero words of the simplex code, each row a shift of the first", 380, body, W)


CHARTS = {
    "fig-50-1-zeros.svg": zero_sets,
    "fig-50-2-pairs.svg": pairs_on_ring,
    "fig-50-3-missing-pair.svg": roos_columns,
    "fig-50-4-idempotents.svg": idempotent_values,
    "fig-50-5-residues.svg": residues,
    "fig-50-6-golay-matrix.svg": golay_matrix,
    "fig-50-7-square-root-bound.svg": square_root,
    "fig-50-8-simplex.svg": simplex,
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=default_out())
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as fh:
            fh.write(draw())
        print(os.path.join(out, name))


if __name__ == "__main__":
    main()
