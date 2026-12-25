"""Draw the figures of chapter 98 of Error Correction Coding, "Case Study: Turbo in 3G and 4G".

    python3 python/ch98_charts.py                # writes into the site's public/ folder
    python3 python/ch98_charts.py --out figures  # writes somewhere else

Every place, bank and position that is drawn is computed with the functions of the number script, and the
simulated points come from the records in data/ch98/.
"""

import argparse
import math
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dff, dot, line, rect, sub, svg, text, wire,
                         xor_left, xor_right)
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch77_charts import mux
from ch98_case_study_turbo_in_3g_and_4g import buffer, lte, permuted_rows, records, select, umts


def encoder():
    """The recursive encoder that UMTS and LTE share."""
    body = heading("The eight-state encoder of UMTS and LTE",
                   "two of these encoders form the code, and the second one reads the permuted message")
    body += [text(8, 171, "message"), wire([(62, 167), (90, 167)]), mux(90, 152, 26, 60),
             text(98, 171, "0", mono=True, size=11), text(98, 201, "1", mono=True, size=11),
             text(103, 128, "tail", "middle"), wire([(103, 134), (103, 157)]),
             wire([(116, 182), (169, 182)]), dot(140, 182), wire([(140, 182), (140, 80), (574, 80)], True),
             text(579, 84, "bit x"), *xor_right(190, 190), wire([(210, 190), (250, 190)]), dot(228, 190),
             text(228, 208, "w", "middle"), *dff(250, 178), *dff(330, 178), *dff(410, 178),
             wire([(294, 190), (330, 190)]), wire([(374, 190), (410, 190)]), wire([(454, 190), (480, 190)]),
             dot(312, 190), dot(392, 190), dot(480, 190), text(312, 208, sub("s", "1"), "middle"),
             text(392, 181, sub("s", "2"), "middle"), text(488, 194, sub("s", "3"))]
    body += [wire([(228, 190), (228, 112), (409, 112)]), wire([(312, 190), (312, 128), (409, 128)]),
             *xor_right(430, 120), wire([(450, 120), (519, 120)]), wire([(480, 190), (480, 136), (519, 136)]),
             *xor_right(540, 128), wire([(560, 128), (574, 128)], True), text(579, 132, "parity z")]
    body += [*xor_left(330, 280), wire([(392, 190), (392, 272), (351, 272)]), wire([(480, 190), (480, 288), (351, 288)]),
             wire([(310, 280), (62, 280), (62, 197), (90, 197)]), dot(150, 280), wire([(150, 280), (150, 198), (169, 198)]),
             text(230, 272, "feedback", "middle", TEXT3)]
    return svg("The recursive eight-state encoder with its tail switch", 316, body)


def grid(left, top, cell, rows, hot, colour):
    body = []
    for r, row in enumerate(rows):
        for c, v in enumerate(row):
            on = (r, c) in hot
            body += [rect(left + cell * c, top + 26 * r, cell, 26, BG2 if on else "none", TEXT3, 0.8),
                     text(left + cell * (c + 0.5), top + 26 * r + 17, str(v), "middle", mono=True, size=11,
                          fill=colour if on else "")]
    return body


def rectangle():
    """The rectangle of block length 40 as written and as read."""
    body = heading("Forty places in the rectangle of UMTS", "shaded: the ten places of the first two columns read")
    written = [[8 * r + c for c in range(8)] for r in range(5)]
    read = permuted_rows(40)
    first = set(umts(40)[:10])
    body += [text(140, 76, "written along the rows", "middle"), text(500, 76, "after both permutations", "middle"),
             *grid(28, 104, 28, written, {(v // 8, v % 8) for v in first}, GREEN),
             *grid(388, 104, 28, read, {(r, c) for r in range(5) for c in (0, 1)}, GREEN),
             line(264, 169, 378, 169, arrow=True), text(320, 144, "permute each row,", "middle", TEXT3, size=11),
             text(320, 160, "then the rows", "middle", TEXT3, size=11),
             line(402, 84, 402, 102, GREEN, 1.4, arrow=True), line(430, 84, 430, 102, GREEN, 1.4, arrow=True),
             text(500, 254, "read down the columns", "middle", TEXT3)]
    return svg("The interleaver rectangle of UMTS for block length 40", 268, body)


def banks():
    """The banks that four units read at block length 40."""
    body = heading("Four units, four banks, forty places",
                   "each box: the bank that the unit reads. Shaded: a bank read twice in one step")
    left, cell = 110, 50
    body += [text(left - 12, 78, "step", "end", TEXT3)]
    body += [text(left + cell * (j + 0.5), 78, str(j), "middle", TEXT3, True, 11) for j in range(10)]
    for top, name, pi, colour in ((112, "interleaver of UMTS", umts(40), RED), (266, "interleaver of LTE", lte(40), RED)):
        rows = [[pi[j + 10 * t] // 10 for j in range(10)] for t in range(4)]
        hot = {(t, j) for t in range(4) for j in range(10) if [row[j] for row in rows].count(rows[t][j]) > 1}
        body += [text(left, top - 10, name, weight_="600"), *grid(left, top, cell, rows, hot, colour)]
        body += [text(left - 12, top + 26 * t + 17, f"unit {t}", "end", TEXT3) for t in range(4)]
    return svg("Banks read by four decoding units with the interleavers of UMTS and LTE", 384, body)


def curve(ax, points, colour, shape, dash=""):
    shown = [(ax.x(x), ax.y(math.log10(y))) for x, y in points]
    return [path(shown, colour, dash), *[mark(x, y, shape, colour) for x, y in shown]]


def rates(code, k, floor=6):
    """Block error rates of one code, points with fewer than floor wrong blocks left out."""
    return [(row[2], row[4] / row[6]) for row in records("errors") if row[:2] == [code, k] and row[4] >= floor]


def log_axes(x0, x1, low, xticks):
    ax = Axes(x0, x1, low, 0, 70, 610, 66, 330)
    names = [(e, "1" if e == 0 else f'10<tspan dy="-5" font-size="9">{e}</tspan>') for e in range(low, 1)]
    return ax, ax.frame(xticks, names, "Eb/N0 in dB", "")


def mobile():
    """UMTS and LTE interleavers behind the same encoders."""
    body = heading("Two interleavers behind the same encoders", "block error rate of UMTS (discs) and LTE (squares), rate near 1/3")
    ax, frame = log_axes(0, 4.4, -6, [(x, str(x)) for x in range(5)])
    body += frame
    for k, colour in ((5056, GREEN), (1024, CYAN), (40, ORANGE)):
        body += curve(ax, rates(0, k), colour, "disc") + curve(ax, rates(1, k), colour, "square", "5 4")
    body += [text(ax.x(0.12), ax.y(-4.4), "k = 5056", fill=GREEN), text(ax.x(1.5), ax.y(-3.9), "k = 1024", fill=CYAN),
             text(ax.x(3.2), ax.y(-1.9), "k = 40", fill=ORANGE)]
    return svg("Block error rates with the interleavers of UMTS and LTE", 376, body)


def ring():
    """The circular buffer of one block of forty bits."""
    places, _ = buffer(40)
    body = heading("The circular buffer for a block of 40 bits",
                   "192 positions in reading order, 48 to a line, 60 of them empty")
    left, cell = 32, 12
    colours = (GREEN, CYAN, ORANGE)
    chosen = select(40, 0, 80)
    sent = {n for n, p in enumerate(places) if p in chosen}
    for n, p in enumerate(places):
        x, y = left + cell * (n % 48), 84 + 62 * (n // 48)
        body.append(rect(x, y, cell, 20, "none" if p is None else colours[p[0]], TEXT3, 0.6))
        if n in sent:
            body.append(line(x, y + 25, x + cell, y + 25, RED, 3))
    for version, at in enumerate((4, 52, 100, 148)):
        x, y = left + cell * 4.5, 84 + 62 * (at // 48)
        body += [line(x, y - 15, x, y - 2, arrow=True), text(x + 8, y - 6, f"version {version} starts at {at}", size=11)]
    for x, colour, name in ((32, colours[0], "message stream"), (172, colours[1], "parity 1"), (272, colours[2], "parity 2"),
                            (372, "none", "empty")):
        body += [rect(x, 332, 12, 14, colour, TEXT3, 0.6), text(x + 18, 344, name, size=11)]
    body += [line(446, 339, 466, 339, RED, 3), text(472, 344, "80 bits, version 0", size=11)]
    return svg("The circular buffer of LTE for block length 40 with its four starting positions", 362, body)


def space():
    """The code of CCSDS beside the code of LTE."""
    body = heading("Sixteen states for deep space, eight for telephones", "block error rate after eight iterations")
    ax, frame = log_axes(-0.4, 1.2, -5, [(x / 10, f"{x / 10:.1f}") for x in range(-4, 13, 2)])
    body += frame
    for code, k, colour, shape in ((3, 8920, GREEN, "disc"), (1, 6144, CYAN, "square"), (2, 1784, ORANGE, "disc"),
                                   (1, 1792, RED, "square")):
        body += curve(ax, rates(code, k), colour, shape)
    for y, colour, shape, name in ((244, GREEN, "disc", "CCSDS, k = 8920, rate 1/6"),
                                   (264, CYAN, "square", "LTE, k = 6144, rate 1/3"),
                                   (298, ORANGE, "disc", "CCSDS, k = 1784, rate 1/3"),
                                   (318, RED, "square", "LTE, k = 1792, rate 1/3")):
        body += key(84, y, shape, colour, name)
    return svg("Block error rates of the turbo codes of CCSDS and LTE", 376, body)


CHARTS = {
    "fig-98-1-encoder.svg": encoder,
    "fig-98-2-rectangle.svg": rectangle,
    "fig-98-3-banks.svg": banks,
    "fig-98-4-mobile-errors.svg": mobile,
    "fig-98-5-circular-buffer.svg": ring,
    "fig-98-6-deep-space-errors.svg": space,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=default_out(), help="folder the figures are written to")
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        body = draw()
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(body)
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
