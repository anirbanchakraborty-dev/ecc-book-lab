"""Draw the figures of chapter 101 of Error Correction Coding, "LDPC Codes and Tanner Graphs".

    python3 python/ch101_charts.py                  # writes the figures into the website's folder
    python3 python/ch101_charts.py --out figures    # writes them somewhere else

Every matrix and every count is computed by ch101_ldpc_codes_and_tanner_graphs.py or read from
data/ch101/. It needs Python 3.10 or later and its standard library only.
"""

import argparse
from pathlib import Path

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, line, rect, svg, text, wire
from ch48_charts import heading
from ch58_charts import Axes, key, path
from ch101_ldpc_codes_and_tanner_graphs import HAMMING, SMALL, columns, echelon, matrix20, record, supports

LETTERS = "ABCD"


def circle(x, y, r, label="", colour="currentColor", width=1.4):
    out = [f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{BG2}" stroke="{colour}" stroke-width="{width}"/>']
    return out + ([text(x, y + 4, label, "middle", mono=True)] if label else [])


def square(x, y, half, label="", colour="currentColor", width=1.4):
    out = [rect(x - half, y - half, 2 * half, 2 * half, fill=BG2, stroke=colour, width=width)]
    return out + ([text(x, y + 4, label, "middle", mono=True)] if label else [])


def written(rows, n, x0, y0, cell, hot):
    """A small matrix with its zeros and ones, the marked ones boxed."""
    out = [text(x0 + (j + 0.5) * cell, y0 - 10, str(j + 1), "middle", fill=TEXT3, size=11) for j in range(n)]
    for i, row in enumerate(rows):
        y = y0 + i * cell
        out.append(text(x0 - 12, y + cell / 2 + 4, LETTERS[i], "end", fill=TEXT3, size=11))
        for j in range(n):
            if (i, j) in hot:
                out.append(rect(x0 + j * cell + 3, y + 3, cell - 6, cell - 6, fill=BG2, stroke=GREEN, width=2))
            one = j in row
            out.append(text(x0 + (j + 0.5) * cell, y + cell / 2 + 4, str(int(one)), "middle", mono=True, size=13,
                            fill="" if one else TEXT3, weight_="600" if one else ""))
    return out + [rect(x0, y0, n * cell, len(rows) * cell, stroke=TEXT3)]


def graph(rows, bit_xs, check_xs, top, bottom, hot):
    """Bit nodes above, check nodes below. The marked edges are thick."""
    edges = [(i, j) for i, row in enumerate(rows) for j in row]
    out = [line(bit_xs[j], top, check_xs[i], bottom, GREEN if (i, j) in hot else "currentColor",
                3.2 if (i, j) in hot else 1.1) for i, j in sorted(edges, key=lambda e: e in hot)]
    for j, x in enumerate(bit_xs):
        out += circle(x, top, 13, str(j + 1))
    for i, x in enumerate(check_xs):
        out += square(x, bottom, 13, LETTERS[i])
    return out


def small():
    hot = {(1, 3)}
    body = heading("Four checks on six bits", "The boxed one in row B, column 4 is the thick edge between B and 4.")
    body += written(SMALL, 6, 52, 98, 33, hot)
    body += [text(151, 256, "12 ones", "middle")]
    body += graph(SMALL, [334 + 54 * j for j in range(6)], [361 + 72 * i for i in range(4)], 106, 216, hot)
    body += [text(469, 80, "bit nodes", "middle", fill=TEXT3, size=11),
             text(469, 256, "check nodes, 12 edges", "middle")]
    return svg("A matrix of four rows and six columns beside its Tanner graph", 272, body)


def dots(rows, n, x0, y0, cw, ch, colour):
    out = [line(x0 + j * cw, y0, x0 + j * cw, y0 + len(rows) * ch, TEXT3, 0.3) for j in range(1, n)]
    out += [line(x0, y0 + i * ch, x0 + n * cw, y0 + i * ch, TEXT3, 0.3) for i in range(1, len(rows))]
    out += [rect(x0 + j * cw + 1.5, y0 + i * ch + 1.5, cw - 3, ch - 3, fill=colour, stroke="none")
            for i, row in enumerate(rows) for j in row]
    return out + [rect(x0, y0, n * cw, len(rows) * ch)]


def gallager():
    body = heading("Gallager's construction for n = 20", "A filled cell is a one. Every block holds one in each column.")
    x0, y0, cw, ch = 96, 88, 22, 16
    body += [text(x0 + (j + 0.5) * cw, y0 - 8, str(j), "middle", fill=TEXT3, size=10) for j in range(20)]
    rows = matrix20()
    body += dots(rows, 20, x0, y0, cw, ch, GREEN)
    body += [text(x0 - 10, y0 + (i + 0.5) * ch + 4, str(i + 1), "end", fill=TEXT3, size=10) for i in range(15)]
    for b, note in enumerate(("in order", "permuted", "permuted")):
        y = y0 + 5 * b * ch
        body += [text(x0 + 20 * cw + 12, y + 36, f"block {b + 1}"), text(x0 + 20 * cw + 12, y + 52, note, fill=TEXT3, size=11)]
        if b:
            body.append(line(x0 - 28, y, x0 + 20 * cw + 70, y, ORANGE, 1.8, "6 4"))
    return svg("A check matrix of fifteen rows and twenty columns in three blocks", 346, body)


def two_matrices():
    sparse = matrix20()
    dense = supports(echelon(sparse), 20)
    body = heading("Two check matrices of one code", "A filled cell is a one. Both matrices have the same 128 code words.")
    body += dots(sparse, 20, 30, 88, 13.5, 13.5, GREEN) + dots(dense, 20, 340, 88, 13.5, 13.5, ORANGE)
    body += [text(165, 76, "built by Gallager's method", "middle"), text(475, 76, "after elimination", "middle"),
             text(165, 312, "15 rows, 60 ones", "middle"), text(165, 330, "no cycle of length 4", "middle"),
             text(475, 312, "13 rows, 50 ones", "middle"), text(475, 330, "53 cycles of length 4", "middle")]
    return svg("A sparse check matrix beside the reduced echelon matrix of the same code", 344, body)


def views():
    cols = columns(HAMMING, 7)
    order = sorted(range(7), key=lambda j: (len(cols[j]), j))
    looks = {1: (CYAN, "4 3"), 2: (GREEN, ""), 3: (ORANGE, "")}
    x0, wide = 68, 504
    body = heading("Seven bit nodes and their twelve edges", "The number in a box names the bit.")
    body += [text(x0, 82, "one box for each node"), text(x0, 196, "one box for each edge")]
    at = 0
    for place, j in enumerate(order):
        d = len(cols[j])
        colour, dash = looks[d]
        body += [rect(x0 + place * wide / 7 + 2, 92, wide / 7 - 4, 30, fill=BG2, stroke=colour, width=2, dash=dash),
                 text(x0 + (place + 0.5) * wide / 7, 112, str(j + 1), "middle", mono=True)]
        for _ in range(d):
            body += [rect(x0 + at * wide / 12 + 2, 206, wide / 12 - 4, 30, fill=BG2, stroke=colour, width=2, dash=dash),
                     text(x0 + (at + 0.5) * wide / 12, 226, str(j + 1), "middle", mono=True)]
            at += 1
    nodes = edges = 0
    for d in (1, 2, 3):
        number = sum(len(c) == d for c in cols)
        body += [text(x0 + (nodes + number / 2) * wide / 7, 144, f"degree {d}", "middle", size=11),
                 text(x0 + (nodes + number / 2) * wide / 7, 160, f"{number} of 7", "middle", size=11),
                 text(x0 + (edges + number * d / 2) * wide / 12, 258, f"degree {d}", "middle", size=11),
                 text(x0 + (edges + number * d / 2) * wide / 12, 274, f"{number * d} of 12", "middle", size=11)]
        nodes, edges = nodes + number, edges + number * d
    return svg("The bits of a small matrix counted by node and by edge", 288, body)


def four_cycle():
    hot = {(0, 0), (0, 3), (1, 0), (1, 3)}
    body = heading("Two columns that share two rows", "The four boxed ones are the four thick edges.")
    body += written(HAMMING, 7, 52, 104, 33, hot)
    body += graph(HAMMING, [350 + 43 * j for j in range(7)], [393 + 86 * i for i in range(3)], 106, 216, hot)
    body += [text(167, 246, "columns 1 and 4, rows A and B", "middle", size=11),
             text(479, 256, "1, A, 4, B and back to 1", "middle", size=11)]
    return svg("A cycle of length four in a matrix and in its graph", 272, body)


def histogram():
    ax = Axes(10, 70, 0, 8, left=70, right=616, top=76, bottom=286)
    body = heading("Cycles of length four in random matrices", "Column weight 3, row weight 6, 10,000 matrices at each length")
    body += ax.frame([(v, str(v)) for v in range(10, 71, 10)], [(v, str(v)) for v in range(0, 9, 2)],
                     "cycles of length four in one matrix", "percent of the matrices")
    for n, colour, dash, y in ((96, ORANGE, "", 96), (1008, GREEN, "6 4", 116)):
        seen = {c[1]: c[2] for c in record("counts") if c[0] == n}
        body.append(path([(ax.x(v), ax.y(seen.get(v, 0) / 100)) for v in range(12, 69)], colour, dash, 1.8))
        body += key(490, y, "", colour, f"n = {n}", dash)
    return svg("How often each number of short cycles came up at two lengths", 340, body)


def tree():
    xs = [112 + 35 * i for i in range(15)]
    checks = [xs[2], xs[7], xs[12]]
    ys = (84, 142, 206, 262)
    body = heading("The surroundings of one bit", "Column weight 3, row weight 6, drawn as far as distance 3")
    body += [line(xs[7], ys[0], x, ys[1]) for x in checks]
    for i, x in enumerate(xs):
        body.append(line(checks[i // 5], ys[1], x, ys[2]))
        body += [line(x, ys[2], x + s, ys[3]) for s in (-8.5, 8.5)]
    body += circle(xs[7], ys[0], 11, colour=GREEN, width=2.4)
    for x in checks:
        body += square(x, ys[1], 10)
    for x in xs:
        body += circle(x, ys[2], 9)
        for s in (-8.5, 8.5):
            body += square(x + s, ys[3], 6)
    body += [text(14, y + 4, s, size=11) for y, s in zip(ys, ("1 bit", "3 checks", "15 bits", "30 checks"))]
    body.append(text(357, 300, "The next level holds 150 bits.", "middle"))
    return svg("The tree of checks and bits around one bit node", 314, body)


def hardware():
    body = heading("One module for each node, one track for each edge", "The code of the first figure, 12 edges")
    top, bottom, first, gap = 108, 316, 124, 15
    ports = {}
    for j in range(6):
        x = 34 + 98 * j
        body += [rect(x, 66, 82, top - 66, fill=BG2, width=1.4), text(x + 41, 91, f"bit {j + 1}", "middle")]
        for s, i in enumerate(columns(SMALL, 6)[j]):
            ports[i, j] = x + 26 + 30 * s
    for i, row in enumerate(SMALL):
        x = 38 + 148 * i
        body += [rect(x, bottom, 120, 42, fill=BG2, width=1.4), text(x + 60, bottom + 26, f"check {LETTERS[i]}", "middle")]
        for s, j in enumerate(row):
            ports[i, j, "check"] = x + 15 + 45 * s
    edges = sorted((k for k in ports if len(k) == 2), key=lambda k: ports[k])
    for t, (i, j) in enumerate(edges):
        y = first + gap * t
        hot = (i, j) == (1, 3)
        body.append(wire([(ports[i, j], top), (ports[i, j], y), (ports[i, j, "check"], y), (ports[i, j, "check"], bottom)],
                         stroke=GREEN if hot else "currentColor", width=3 if hot else 1.1))
    return svg("Bit modules and check modules joined by one track for each edge", 372, body)


CHARTS = {
    "fig-101-1-small-graph.svg": small,
    "fig-101-2-gallager-matrix.svg": gallager,
    "fig-101-3-two-matrices.svg": two_matrices,
    "fig-101-4-node-and-edge-views.svg": views,
    "fig-101-5-cycle-of-four.svg": four_cycle,
    "fig-101-6-short-cycle-counts.svg": histogram,
    "fig-101-7-tree-around-a-bit.svg": tree,
    "fig-101-8-one-track-per-edge.svg": hardware,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", maxsplit=1)[0])
    parser.add_argument("--out", type=Path, default=default_out(), help="folder for the figures")
    options = parser.parse_args()
    options.out.mkdir(parents=True, exist_ok=True)
    for name, draw in CHARTS.items():
        (options.out / name).write_text(draw(), encoding="utf-8", newline="\n")
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
