"""Write the eight figures of chapter 75 of Error Correction Coding as SVG files.

    python3 python/ch75_charts.py
    python3 python/ch75_charts.py --out figures

The decoded arrays are computed here with the decoders of
ch75_product_and_concatenated_codes.py, and the two simulated curves are read from
data/ch75/simulation.txt. Rectangles stand for encoders, decoders and the channel,
which are modules and no single logic component. Inside the hub that holds both this
repository and the book's website, the default output folder is the site's figure
folder for the book. In a clone of this repository alone it is a folder named
figures in the working directory.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, line, r, rect, svg, text, wire
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch75_product_and_concatenated_codes import EXTENDED, HAMMING, read_record, swap

W = 640


def cell(x, y, size, value, colour="", hot=False):
    """One place of an array. A hot place is filled, outlined and printed in bold."""
    return [rect(x, y, size, size, fill=BG2 if hot else "none", stroke=colour if hot else TEXT3,
                 width=1.8 if hot else 0.6),
            text(x + size / 2, y + size / 2 + 4, str(value), "middle", mono=True, size=12 if size > 24 else 11,
                 fill=colour if hot else "", weight_="600" if hot else "")]


def square():
    out = heading("A coded square, and what its parities see",
                  "outlined bits were flipped, and lines with odd parity are named", W)
    full = [[1, 0, 1, 0], [0, 1, 1, 0], [1, 1, 1, 1], [0, 0, 1, 1]]
    panels = ((70, "one error, found", {(1, 2)}), (390, "four errors, unseen", {(0, 1), (0, 3), (2, 1), (2, 3)}))
    for x0, name, flips in panels:
        out.append(text(x0 + 72, 78, name, "middle", weight_="600"))
        work = [[full[i][j] ^ ((i, j) in flips) for j in range(4)] for i in range(4)]
        for i in range(4):
            for j in range(4):
                out += cell(x0 + 36 * j, 92 + 36 * i, 36, work[i][j], RED, (i, j) in flips)
        out += [line(x0 + 108, 92, x0 + 108, 236, "currentColor", 1.6), line(x0, 200, x0 + 144, 200, "currentColor", 1.6)]
        for i in range(4):
            odd = sum(work[i]) % 2
            out.append(text(x0 + 154, 114 + 36 * i, "odd" if odd else "even", size=11, fill=RED if odd else TEXT3,
                            weight_="600" if odd else ""))
        for j in range(4):
            odd = sum(row[j] for row in work) % 2
            out.append(text(x0 + 18 + 36 * j, 254, "odd" if odd else "even", "middle", size=11,
                            fill=RED if odd else TEXT3, weight_="600" if odd else ""))
    return svg("A four by four coded square with one error and with four errors", 272, out, W)


def grid(x0, y0, size, lines, start):
    """An array of wrong bits. A disc is an error of the channel and a ring one that the decoder added."""
    n = len(lines)
    out = [rect(x0 + size * j, y0 + size * i, size, size, fill="none", stroke=TEXT3, width=0.5)
           for i in range(n) for j in range(n)]
    for i in range(n):
        for j in range(n):
            if lines[i] >> j & 1:
                old = start[i] >> j & 1
                out.append(mark(x0 + size * (j + 0.5), y0 + size * (i + 0.5), "disc" if old else "ring",
                                RED if old else ORANGE))
    return out


def two_passes():
    out = heading("Four errors that two passes turn into nine",
                  "the (7,4,3) Hamming code on the rows, then on the columns", W)
    start = [3, 3, 0, 0, 0, 0, 0]
    rows = [HAMMING[w] for w in start]
    cols = swap([HAMMING[w] for w in swap(rows)])
    for x0, name, lines in ((40, "received", start), (250, "after the rows", rows), (460, "after the columns", cols)):
        out.append(text(x0 + 70, 76, name, "middle", weight_="600"))
        out += grid(x0, 88, 20, lines, start)
    out += [line(192, 158, 238, 158, "currentColor", 1.2, arrow=True), line(402, 158, 448, 158, "currentColor", 1.2, arrow=True)]
    out += [mark(170, 254, "disc", RED), text(182, 258, "error of the channel"),
            mark(350, 254, "ring", ORANGE), text(362, 258, "error added by the decoder")]
    return svg("Two passes of a product decoder on a square of four errors", 274, out, W)


def more_passes():
    out = heading("A pattern that a third pass clears, and one that no pass clears",
                  "the (8,4,4) code on the rows and on the columns, errors shown", W)
    start = [0b101, 0, 0, 0b100100, 0, 0, 0, 0]
    second = swap([EXTENDED[w] for w in swap([EXTENDED[w] for w in start])])
    third = [EXTENDED[w] for w in second]
    stall = [0b1010, 0, 0, 0, 0b1010, 0, 0, 0]
    same = swap([EXTENDED[w] for w in swap([EXTENDED[w] for w in stall])])
    if same != stall:
        raise SystemExit("the square is expected to stall")
    size = 15
    names = ("received", "after pass 2", "after pass 3", "a square stays")
    for k, lines in enumerate((start, second, third, stall)):
        x0 = 24 + 156 * k
        out.append(text(x0 + 60, 76, names[k], "middle", weight_="600"))
        out += grid(x0, 88, size, lines, start if k < 3 else stall)
        out.append(text(x0 + 60, 226, f"{sum(bin(w).count('1') for w in lines)} errors", "middle", fill=TEXT3))
    for k in range(2):
        out.append(line(24 + 156 * k + 125, 148, 24 + 156 * (k + 1) - 6, 148, "currentColor", 1.2, arrow=True))
    out.append(line(478, 66, 478, 232, TEXT3, 0.8, "3 3"))
    return svg("Passes of the product decoder on two patterns of four errors", 244, out, W)


def simulated_passes():
    rows, _ = read_record()
    ax = Axes(4, 16, -3, 0, left=70, right=616, top=20, bottom=290)
    out = ax.frame([(v, str(v)) for v in range(4, 17, 2)],
                   [(-3, r("10^-3")), (-2, r("10^-2")), (-1, r("10^-1")), (0, "1")],
                   "errors in the 64 places", "share of words still wrong")
    series = ((2, "disc", RED, "after 2 passes", ""), (3, "square", ORANGE, "after 3 passes", ""),
              (4, "ring", GREEN, "after 4 passes", ""), (5, "open", CYAN, "at the end", "3 3"))
    for col, shape, colour, _, dash in series:
        points = [(ax.x(v[0]), ax.y(math.log10(v[col] / v[1]))) for v in rows]
        out.append(path(points, colour, dash))
        out += [mark(x, y, shape, colour) for x, y in points]
    for k, (_, shape, colour, name, dash) in enumerate(series):
        out += key(440, 219 + 18 * k, shape, colour, name, dash)
    return svg("Share of random patterns still wrong after two, three, four and more passes", 336, out, W)


def box(x, y, w, h, first, second=""):
    out = [rect(x, y, w, h, fill=BG2, stroke="currentColor", width=1.2)]
    if second:
        return out + [text(x + w / 2, y + h / 2 - 3, first, "middle"), text(x + w / 2, y + h / 2 + 14, second, "middle")]
    return out + [text(x + w / 2, y + h / 2 + 4, first, "middle")]


def chain():
    out = heading("Two codes, one inside the other", "the inner decoder may pass a reliability along with each symbol", W)
    out += box(110, 84, 110, 46, "outer", "encoder") + box(330, 84, 110, 46, "inner", "encoder")
    out += box(510, 134, 100, 46, "channel")
    out += box(330, 184, 110, 46, "inner", "decoder") + box(110, 184, 110, 46, "outer", "decoder")
    out += [line(30, 107, 110, 107, "currentColor", 1.2, arrow=True), text(66, 98, "message", "middle", size=11),
            line(220, 107, 330, 107, "currentColor", 1.2, arrow=True), text(274, 98, "N symbols", "middle", size=11),
            wire([(440, 107), (560, 107), (560, 134)], arrow=True), text(498, 98, "nN bits", "middle", size=11),
            wire([(560, 180), (560, 207), (440, 207)], arrow=True),
            line(330, 200, 220, 200, "currentColor", 1.2, arrow=True), text(274, 191, "N symbols", "middle", size=11),
            line(330, 218, 220, 218, "currentColor", 1.2, arrow=True),
            text(274, 234, "reliabilities", "middle", size=11, fill=ORANGE),
            line(110, 207, 30, 207, "currentColor", 1.2, arrow=True), text(66, 198, "message", "middle", size=11)]
    return svg("Outer and inner encoders, the channel and the two decoders", 252, out, W)


def circle_points(cx, cy, rad, keep, names):
    out = [f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{rad:.1f}" fill="none" stroke="{TEXT3}" stroke-width="0.7"'
           ' stroke-dasharray="3 3"/>']
    for k in range(8):
        x, y = cx + rad * math.cos(math.pi * k / 4), cy - rad * math.sin(math.pi * k / 4)
        if k in keep:
            out.append(mark(x, y, "disc", GREEN))
            if names:
                out.append(text(cx + (rad + 14) * math.cos(math.pi * k / 4),
                                cy + 4 - (rad + 14) * math.sin(math.pi * k / 4), str(k), "middle", mono=True, size=11))
        else:
            out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="1.5" fill="{TEXT3}"/>')
    return out


def partition():
    out = heading("Eight points split into four and into two",
                  "filled points belong to the subset, and the label bit is on the branch", W)
    out += circle_points(320, 108, 34, range(8), True)
    for a, x in ((0, 180), (1, 460)):
        out += circle_points(x, 206, 28, range(a, 8, 2), False)
        out.append(line(320 + (-40 if a == 0 else 40), 134, x + (30 if a == 0 else -30), 178, "currentColor", 1.0, arrow=True))
        out.append(text(232 if a == 0 else 408, 150, str(a), "middle", mono=True))
        for b in range(2):
            x1 = x + (-70 if b == 0 else 70)
            start = a + 2 * b
            out += circle_points(x1, 300, 24, (start, start + 4), False)
            out.append(line(x + (-20 if b == 0 else 20), 232, x1 + (10 if b == 0 else -10), 272, "currentColor", 1.0, arrow=True))
            out.append(text(x + (-46 if b == 0 else 46), 250, str(b), "middle", mono=True))
    for y, name in ((112, "0.586"), (210, "2"), (304, "4")):
        out.append(text(20, y, name, mono=True))
    out.append(text(20, 78, "squared distance", size=11, fill=TEXT3))
    return svg("The set partition of eight equally spaced points on a circle", 340, out, W)


def stages():
    out = heading("Decoding one level at a time", "each decision chooses the subset in which the next level looks", W)
    ys = (76, 146, 216)
    names = (("decoder of", "level 1"), ("decoder of", "level 2"), ("decoder of", "level 3"))
    out += [text(24, 122, "received"), text(24, 137, "values")]
    out.append(line(90, 99, 90, 239, "currentColor", 1.2))
    for k, y in enumerate(ys):
        out += box(230, y, 120, 46, *names[k])
        out.append(line(90, y + 23, 230, y + 23, "currentColor", 1.2, arrow=True))
        out.append(line(350, y + 23, 560, y + 23, "currentColor", 1.2, arrow=True))
        out.append(text(568, y + 27, "abc"[k], mono=True))
    out += [wire([(420, 99), (420, 134), (270, 134), (270, 146)], arrow=True),
            wire([(420, 169), (420, 204), (270, 204), (270, 216)], arrow=True),
            wire([(470, 99), (470, 210), (310, 210), (310, 216)], arrow=True)]
    out += [f'<circle cx="{x}" cy="{y}" r="2.6" fill="currentColor"/>' for x, y in ((420, 99), (420, 169), (470, 99), (90, 169))]
    return svg("A multistage decoder with three levels", 284, out, W)


def simulated_levels():
    _, rows = read_record()
    ax = Axes(3, 6, -4, -0.8, left=70, right=616, top=20, bottom=270)
    out = ax.frame([(v, str(v)) for v in range(3, 7)], [(v, r(f"10^{v}")) for v in range(-4, 0)],
                   "Eb/N0 in dB", "word error rate")
    for col, shape, colour, name, y in ((2, "disc", RED, "level by level", 62), (3, "square", GREEN, "joint decision", 84)):
        points = [(ax.x(v[0]), ax.y(math.log10(v[col] / v[1]))) for v in rows]
        out.append(path(points, colour))
        out += [mark(px, py, shape, colour) for px, py in points]
        out += key(440, y, shape, colour, name)
    return svg("Word error rates of the (16,11,4) code decoded level by level and jointly", 316, out, W)


CHARTS = {
    "fig-75-1-coded-square.svg": square,
    "fig-75-2-two-passes.svg": two_passes,
    "fig-75-3-more-passes.svg": more_passes,
    "fig-75-4-simulated-passes.svg": simulated_passes,
    "fig-75-5-concatenated-chain.svg": chain,
    "fig-75-6-circle-partition.svg": partition,
    "fig-75-7-multistage-decoder.svg": stages,
    "fig-75-8-levels-against-joint.svg": simulated_levels,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", default=default_out(), help="folder to write into")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        body = draw()
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(body)
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
