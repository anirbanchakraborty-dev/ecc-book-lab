"""Draw the figures of chapter 77 of Error Correction Coding, "Soft and Product
Decoder Architecture".

    python3 python/ch77_charts.py                # writes into the site's public/ folder
    python3 python/ch77_charts.py --out figures  # writes somewhere else

The values in the network figure and the bars of the schedule are computed here by
the functions of the number script and by the formulas of the chapter. Gates have
the distinctive shapes of IEEE Std 91-1984, a register has the clock wedge, a
multiplexer is a trapezoid, a comparator is marked COMP, a counter CTR and a memory
RAM. Plain rectangles are modules.
"""

import argparse
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dot, fmt, line, rect, svg, text, wire,
                         xor_right)
from ch48_charts import heading
from ch77_soft_and_product_decoder_architecture import LEVELS, tournament


def module(x, y, w, h, *lines, fill=BG2):
    out = [rect(x, y, w, h, fill, "currentColor", 1.5)]
    first = y + h / 2 + 4 - 8 * (len(lines) - 1)
    return out + [text(x + w / 2, first + 16 * k, s, "middle") for k, s in enumerate(lines)]


def register(x, y, w, h, *lines):
    low = y + h - 14
    wedge = (f'<path d="M{fmt(x)} {fmt(low - 7)}L{fmt(x + 10)} {fmt(low)}L{fmt(x)} {fmt(low + 7)}" '
             f'fill="none" stroke="currentColor" stroke-width="1.2"/>')
    return module(x, y, w, h, *lines) + [wedge]


def mux(x, y, w, h):
    """A multiplexer pointing right, output at the middle of its right edge."""
    return (f'<path d="M{fmt(x)} {fmt(y)}L{fmt(x + w)} {fmt(y + 10)}V{fmt(y + h - 10)}L{fmt(x)} {fmt(y + h)}z" '
            f'fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')


def or_right(cx, cy):
    """An OR gate pointing right: inputs meet it near cx - 16 at cy - 8 and cy + 8, output at cx + 20."""
    return (f'<path d="M{fmt(cx - 20)} {fmt(cy - 16)}Q{fmt(cx - 10)} {fmt(cy)} {fmt(cx - 20)} {fmt(cy + 16)}'
            f'H{fmt(cx - 6)}Q{fmt(cx + 10)} {fmt(cy + 16)} {fmt(cx + 20)} {fmt(cy)}'
            f'Q{fmt(cx + 10)} {fmt(cy - 16)} {fmt(cx - 6)} {fmt(cy - 16)}z" '
            f'fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')


def datapath():
    body = heading("One soft decoder with one hard decoder in it", "Received values enter once, and the patterns are then tested one per clock")
    body += module(130, 62, 150, 44, "least reliable", "positions")
    body += module(130, 122, 150, 40, "syndrome of z")
    body += module(130, 214, 150, 50, "RAM", "word in process")
    body += module(330, 86, 120, 52, "test pattern", "and its syndrome")
    body += module(500, 86, 110, 52, "hard decoder")
    body += module(500, 176, 110, 44, "discrepancy")
    body += module(330, 176, 120, 44, "smallest so far")
    body += [text(14, 88, "received"), text(14, 104, "values"), wire([(78, 84), (130, 84)], True)]
    body += [dot(100, 84), wire([(100, 84), (100, 142), (130, 142)], True), dot(100, 142),
             wire([(100, 142), (100, 239), (130, 239)], True)]
    body += [wire([(280, 84), (305, 84), (305, 102), (330, 102)], True),
             wire([(280, 142), (305, 142), (305, 124), (330, 124)], True),
             wire([(450, 112), (500, 112)], True), wire([(555, 138), (555, 176)], True),
             wire([(500, 198), (450, 198)], True)]
    body += [wire([(350, 220), (350, 238), (379, 238)]), wire([(280, 254), (379, 254)])]
    body += xor_right(400, 246)
    body += [wire([(420, 246), (500, 246)], True), text(508, 250, "decided word"),
             text(344, 236, "flips", "end"),text(318, 270, "z", "middle", mono=True)]
    return svg("Data path of a soft decoder", 284, body)


def cell():
    body = heading("Cell j of the serial sorter", "All cells see the new value in the same clock")
    body.append(rect(112, 60, 496, 262, "none", TEXT3, 1, 0, "3 3"))
    body += [text(14, 94, "cell j - 1"), wire([(84, 90), (170, 90)]),
             text(14, 134, "new value"), wire([(84, 130), (170, 130)]), mux(170, 72, 32, 76),
             text(176, 95, "1", mono=True), text(176, 135, "0", mono=True),
             text(14, 184, "room j - 1"), wire([(90, 180), (186, 180), (186, 143)])]
    body += [wire([(202, 110), (270, 110)])]
    body += register(270, 78, 100, 72, "value and", "position")
    body += [text(320, 144, "EN", "middle", mono=True, size=10)]
    body += [wire([(370, 110), (626, 110)], True), text(500, 100, "to cell j + 1", "middle"), dot(400, 110),
             wire([(400, 110), (400, 210), (430, 210)])]
    body += [dot(136, 130), wire([(136, 130), (136, 242), (430, 242)])]
    body += [rect(430, 190, 70, 72, BG2, "currentColor", 1.5), text(465, 206, "COMP", "middle", mono=True, size=11),
             text(436, 222, "P", mono=True, size=11), text(436, 254, "Q", mono=True, size=11),
             text(495, 238, "P&gt;Q", "end", mono=True, size=11)]
    body += [wire([(500, 234), (536, 234)], stroke=GREEN, width=2), text(524, 176, "empty or start", "middle"),
             wire([(520, 182), (520, 218), (536, 218)]), or_right(552, 226),
             wire([(572, 226), (590, 226), (590, 300), (320, 300), (320, 150)], stroke=GREEN, width=2),
             text(450, 292, "room j", "middle", weight_="600")]
    return svg("One cell of the serial sorter", 336, body)


def network():
    body = heading("The two smallest of seven values", "Each vertical line puts the smaller of its two values on the upper wire")
    values = [(abs(x), i) for i, x in enumerate(LEVELS, 1)]
    top, step = 76, 30
    ys = [top + step * k for k in range(7)]
    x0, x1 = 90, 560
    for y in ys:
        body.append(line(x0, y, x1, y))
    for y, (a, i) in zip(ys, values):
        body.append(text(x0 - 8, y + 4, f"{a}@{i}", "end", mono=True))
    elements = tournament(7, 2)
    columns = {}
    level = [0] * 7
    for k, (a, b) in enumerate(elements):
        if k == 6:
            level = [3] * 7
        here = max(level[a], level[b]) + 1
        level[a] = level[b] = here
        x = 130 + 62 * (here - 1) + (56 if here > 3 else 0)
        columns.setdefault(here, x)
        colour = GREEN if k < 6 else CYAN
        body.append(line(x, ys[a], x, ys[b], colour, 2))
        body += [dot(x, ys[a], colour, 4), dot(x, ys[b], colour, 4)]
        if values[a] > values[b]:
            values[a], values[b] = values[b], values[a]
        if k == 5:
            body += [text(300, ys[q] - 5, f"{v}@{i}", "middle", mono=True, size=11) for q, (v, i) in enumerate(values)]
    for q in range(2):
        body.append(text(x1 + 8, ys[q] + 4, "{}@{}".format(*values[q]), mono=True, weight_="600"))
    if values[:2] != [(1, 2), (2, 5)]:
        raise SystemExit("the network fails")
    base = ys[-1] + 30
    body += [text(192, base, "first pass, 6 elements", "middle", fill=GREEN, weight_="600"),
             text(434, base, "second pass, 5 elements", "middle", fill=CYAN, weight_="600")]
    return svg("Compare-and-swap network for the two smallest of seven values", int(base + 16), body)


def gray():
    body = heading("Patterns in Gray order", "One column of H is added to the syndrome in each clock")
    body += register(40, 82, 90, 56, "CTR", "p bits")
    body += module(180, 82, 90, 56, "lowest 0", "of count")
    body += [wire([(130, 110), (180, 110)]), wire([(270, 110), (316, 110), (316, 166)])]
    body.append(mux(300, 160, 32, 116))
    for k in range(4):
        y = 180 + 25 * k
        body += [text(176, y + 4, f"column {k + 1}", "end"), wire([(184, y), (300, y)]), text(306, y + 4, str(k), mono=True, size=11)]
    body += [wire([(332, 218), (399, 218)]), text(362, 210, "change", "middle", size=11)]
    body += xor_right(420, 210)
    body += [wire([(440, 210), (480, 210)])]
    body += register(480, 176, 80, 70, "syndrome")
    body += [wire([(560, 210), (626, 210)], True), text(596, 202, "out", "middle"), dot(580, 210),
             wire([(580, 210), (580, 146), (380, 146), (380, 202), (399, 202)], stroke=GREEN, width=2),
             text(480, 138, "syndrome of the last pattern", "middle", fill=GREEN)]
    return svg("Circuit that forms the syndromes in Gray order", 296, body)


def banking():
    n = 4
    body = heading("A four by four array in four memories", "Each place (i, j) is stored in bank (i + j) mod 4 at address i")
    x0, y0, c = 70, 100, 40
    for i in range(n):
        body.append(text(x0 - 10, y0 + c * i + 25, f"i={i}", "end", mono=True))
        body.append(text(x0 + c * i + 20, y0 - 8, f"j={i}", "middle", mono=True))
        for j in range(n):
            on = j == 1
            body.append(rect(x0 + c * j, y0 + c * i, c, c, BG2 if on else "none", GREEN if on else "currentColor", 2.5 if on else 1))
            body.append(text(x0 + c * j + 20, y0 + c * i + 25, str((i + j) % n), "middle", mono=True, size=14, weight_="600" if on else ""))
    body.append(text(x0 + 80, y0 + 184, "bank of each place", "middle"))
    left, w = 330, 66
    for b in range(n):
        x = left + 72 * b
        body.append(text(x + w / 2, y0 - 8, f"RAM {b}", "middle", mono=True))
        for a in range(n):
            j = (b - a) % n
            on = j == 1
            body.append(rect(x, y0 + c * a, w, c, BG2 if on else "none", GREEN if on else "currentColor", 2.5 if on else 1))
            body.append(text(x + w / 2, y0 + c * a + 25, f"({a},{j})", "middle", mono=True, weight_="600" if on else ""))
    for a in range(n):
        body.append(text(left - 10, y0 + c * a + 25, f"{a}", "end", mono=True))
    body += [text(left - 10, y0 - 8, "addr", "end", mono=True), text(left + 141, y0 + 184, "places held by each memory", "middle"),
             text(320, y0 + 210, "Column 1, outlined heavily, has one place in each memory.", "middle", fill=GREEN)]
    return svg("Diagonal banking of a square array", 326, body)


def schedule():
    gap, total = 2048, 8352
    memories = -(-(2 * gap + total) // gap)
    engines = -(-total // gap)
    if (memories, engines) != (7, 5):
        raise SystemExit("the schedule changed")
    body = heading("Seven array memories in turn", "One block arrives every 2,048 clocks and needs 8,352 clocks of decoding")
    x0, unit, y0, h, last = 86, 44, 74, 26, 12
    for m in range(memories):
        body.append(text(x0 - 10, y0 + m * (h + 8) + 17, f"RAM {m + 1}", "end", mono=True))
    for block in range(last):
        y = y0 + (block % memories) * (h + 8)
        parts = [(block, 1, "in", "none", CYAN), (block + 1, total / gap, f"block {block + 1}, engine {block % engines + 1}", BG2, GREEN),
                 (block + 1 + total / gap, 1, "out", "none", ORANGE)]
        for start, length, name, fill, colour in parts:
            if start >= last:
                continue
            end = min(start + length, last)
            body.append(rect(x0 + unit * start, y, unit * (end - start), h, fill, colour, 1.5))
            if 0.6 * 11 * len(name) < unit * (end - start) - 4:
                body.append(text(x0 + unit * (start + end) / 2, y + 17, name, "middle", size=11))
    base = y0 + memories * (h + 8) + 4
    body.append(line(x0, base, x0 + unit * last, base))
    for k in range(0, last + 1, 2):
        body += [line(x0 + unit * k, base, x0 + unit * k, base + 5), text(x0 + unit * k, base + 19, str(k), "middle", mono=True, size=11)]
    body.append(text(x0 + unit * last / 2, base + 38, "time in units of 2,048 clocks", "middle"))
    return svg("Schedule of the array memories", int(base + 50), body)


def staircase():
    body = heading("A staircase of blocks", "Every row across a step and every column down a step is a codeword")
    s, x, y = 62, 60, 66
    corners = []
    for k in range(6):
        corners.append((x + s * ((k + 1) // 2), y + s * (k // 2)))
    for k, (a, b) in enumerate(corners):
        body.append(rect(a, b, s, s, BG2 if k else "none", "currentColor", 1.5))
        side = (a + 20, b + 20)
        body.append(text(*side, f"B{k}", "middle", mono=True))
    (a1, b1), (a2, b2) = corners[1], corners[2]
    row, column = b1 + 38, a1 + 40
    body += [line(corners[0][0], row, a1 + s, row, GREEN, 3), line(column, b1, column, b2 + s, CYAN, 3), dot(column, row, ORANGE, 5)]
    # outline of the window B1 to B4
    g = 5
    a4, b4 = corners[4]
    points = [(a1 - g, b1 - g), (a1 + s + g, b1 - g), (a1 + s + g, b2 - g), (a4 + s + g, b2 - g), (a4 + s + g, b4 + s + g),
              (a4 - g, b4 + s + g), (a4 - g, b4 + g), (a1 - g, b4 + g), (a1 - g, b1 - g)]
    path = "M" + "L".join(f"{fmt(p)} {fmt(q)}" for p, q in points)
    body.append(f'<path d="{path}" fill="none" stroke="{TEXT3}" stroke-width="1.5" stroke-dasharray="3 3"/>')
    keys = [(GREEN, "word of the pair B0, B1"), (CYAN, "word of the pair B1, B2")]
    for k, (colour, s_) in enumerate(keys):
        body += [line(352, 100 + 26 * k, 382, 100 + 26 * k, colour, 3), text(392, 104 + 26 * k, s_)]
    body += [dot(367, 152, ORANGE, 5), text(392, 156, "symbol shared by both words"),
             line(352, 178, 382, 178, TEXT3, 1.5, "3 3"), text(392, 182, "window of four blocks"),
             text(352, 220, "B0 is known. When the window"), text(352, 238, "moves, B1 leaves as decided"),
             text(352, 256, "output and B5 enters.")]
    return svg("Staircase code with a decoding window", 276, body)


CHARTS = {
    "fig-77-1-soft-decoder-data-path.svg": datapath,
    "fig-77-2-sorter-cell.svg": cell,
    "fig-77-3-selection-network.svg": network,
    "fig-77-4-gray-syndrome.svg": gray,
    "fig-77-5-diagonal-banks.svg": banking,
    "fig-77-6-memory-schedule.svg": schedule,
    "fig-77-7-staircase-window.svg": staircase,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", default=default_out(), help="folder to write into")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as handle:
            handle.write(draw())
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
