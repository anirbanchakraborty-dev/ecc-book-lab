"""Write the seven figures of chapter 68 of Error Correction Coding as SVG files.

    python3 python/ch68_charts.py
    python3 python/ch68_charts.py --out figures

The numbers drawn come from the cycle model of
ch68_chien_forney_and_pipelined_decoders.py: the starting contents of the search
registers, the clocks at which the words of RS(255,239) enter and leave a decoder with
fifteen lanes, the gate counts of six searches and of the solvers beside them, and the
contents of the longer array for two erasures. The program stops when one of them no
longer agrees with the drawing. The two circuits of constants and the block diagrams
show structure only. The drawing functions come from ch40_charts.py, which also stops
the program at any text that overlaps other text or runs past the edge. Inside the hub
that holds both this repository and the book's website, the default output folder is the
site's figure folder for the book. In a clone of this repository alone it is a folder
named figures in the working directory.
"""

import argparse
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, RED, TEXT3, bus_mark, default_out, dot, line, nor_right, r, rect, sub,
                         svg, text, wire, xor_right)
from ch48_charts import and_right, heading
from ch59_charts import axes
from ch66_rs_encoder_and_syndrome_architectures import F16
from ch68_chien_forney_and_pipelined_decoders import (F256, TWO, Search, decoder, least_cells, received, solve,
                                                      syndromes, whole)


def expect(what: str, computed, drawn) -> None:
    if computed != drawn:
        raise SystemExit(f"{what} changed: {computed}")


def block(x: float, y: float, w: float, h: float, *lines, stroke: str = "currentColor") -> list:
    top = y + h / 2 + 4 - 8 * (len(lines) - 1)
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3, stroke=stroke),
            *(text(x + w / 2, top + 16 * i, s, "middle", size=11) for i, s in enumerate(lines))]


def register(x: float, y: float, w: float, h: float, label: str) -> list:
    """A block with the clock wedge of a register at the left end of its lower edge."""
    return [*block(x, y, w, h, label), wire([(x + 5, y + h), (x + 10, y + h - 7), (x + 15, y + h)])]


def note(x: float, y: float, s: str, anchor: str = "middle") -> str:
    return text(x, y, s, anchor, size=11, fill=TEXT3)


def power(v: int) -> str:
    if v == 0:
        return "0"
    e = F16.log[v]
    return "1" if e == 0 else "alpha" if e == 1 else r(f"alpha^{e}")


def search_row() -> str:
    lam, high, _ = solve(F16, syndromes(F16, TWO, 2, 1))
    unit = Search(F16, 15, 1, 2, 1, lam[:3], high)
    expect("first contents", [F16.log[v] for v in unit.r + unit.w], [1, 13, 14, 13, 9])
    expect("exponents", unit.steps + unit.shifts, [0, 1, 2, 5, 6])
    w = 660
    body = heading("The search for t = 2 and b = 1, one position a clock",
                   "Left: the contents in the first clock of the opening example", w)
    table = [(104, sub("r", "0"), unit.r[0], None), (166, sub("r", "2"), unit.r[2], "alpha^2"),
             (228, sub("r", "1"), unit.r[1], "alpha"), (316, sub("w", "0"), unit.w[0], "alpha^5"),
             (378, sub("w", "1"), unit.w[1], "alpha^6")]
    for y, name, value, constant in table:
        body.append(text(74, y + 4, power(value), "end", size=11))
        body += register(110, y - 15, 50, 30, name)
        if constant is None:
            continue
        body += block(210, y - 15, 70, 30, r("x " + constant))
        body += [wire([(160, y), (210, y)], arrow=True), dot(304, y),
                 wire([(280, y), (304, y), (304, y - 27), (88, y - 27), (88, y), (110, y)], arrow=True)]
    body += xor_right(380, 135) + xor_right(460, 181) + xor_right(380, 347)
    body += [wire([(160, 104), (340, 104), (340, 127), (359, 127)]),
             wire([(304, 166), (340, 166), (340, 143), (359, 143)]),
             wire([(400, 135), (420, 135), (420, 173), (439, 173)]),
             wire([(304, 228), (420, 228), (420, 189), (439, 189)]), dot(420, 228),
             wire([(480, 181), (516, 181)], arrow=True), wire([(420, 228), (516, 228)], arrow=True),
             wire([(304, 316), (340, 316), (340, 339), (359, 339)]),
             wire([(304, 378), (340, 378), (340, 355), (359, 355)]),
             wire([(400, 347), (516, 347)], arrow=True)]
    body += [text(524, 178, "sum of all terms", size=11), note(524, 193, "0 at an error", "start"),
             text(524, 232, "odd term", size=11), text(524, 351, "sum of the high part", size=11)]
    return svg("Chien search for t = 2 with four constant multipliers and three adders", 412, body, w)


def four_lanes() -> str:
    w = 660
    body = heading("One coefficient in a search with four lanes",
                   "Every lane multiplies the same register by its own constant", w)
    body += block(26, 180, 92, 36, r("x alpha^-kn"))
    body += [text(72, 158, "coefficient k", "middle", size=11), wire([(72, 164), (72, 180)], arrow=True)]
    body.append(f'<path d="M166 168L226 184V222L166 238z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')
    body += [text(204, 207, "mux", "middle", size=11), text(174, 202, "1", "middle", mono=True, size=10),
             text(174, 226, "0", "middle", mono=True, size=10), *register(272, 180, 54, 46, sub("r", "k"))]
    body += [wire([(118, 198), (166, 198)], arrow=True), wire([(226, 203), (272, 203)], arrow=True),
             wire([(196, 256), (196, 230)]), note(196, 269, "load")]
    body.append(line(326, 203, 370, 203))
    ys = [92, 164, 236, 308]
    body.append(line(370, ys[0], 370, ys[3]))
    for j, y in enumerate(ys, 1):
        body += block(400, y - 16, 84, 32, r(f"x alpha^{'' if j == 1 else j}k"))
        body += [wire([(370, y), (400, y)], arrow=True), wire([(484, y), (540, y)], arrow=True),
                 text(548, y - 2, f"lane {j}", size=11), note(548, y + 14, f"position n-4c-{j}", "start")]
    body.append(dot(370, 203))
    body += [dot(512, 308, RED),
             wire([(512, 308), (512, 356), (142, 356), (142, 222), (166, 222)], arrow=True, stroke=RED, width=2),
             text(330, 374, "back to the register, four positions further on", "middle", size=11, fill=RED)]
    return svg("One register feeding the constant multipliers of four lanes, the last of which feeds back", 390, body, w)


def value_path() -> str:
    w = 660
    body = heading("From the sums of one lane to a corrected symbol",
                   "Dashed lines are rows of registers, one clock apart", w)
    body += [text(20, 104, "sum of all terms", size=11), text(20, 174, "odd sum", size=11),
             text(20, 244, "high sum", size=11)]
    body += [*nor_right(207, 100), *bus_mark(170, 100, "m"), text(207, 130, "zero test", "middle", size=10, fill=TEXT3)]
    body += block(172, 154, 70, 32, "inverse") + block(300, 204, 80, 40, "multiplier")
    body += [and_right(464, 184), text(464, 216, "m AND gates,", "middle", size=10, fill=TEXT3),
             text(464, 229, "one for each bit", "middle", size=10, fill=TEXT3), *bus_mark(506, 184, "m")]
    body += [wire([(130, 100), (188, 100)]), wire([(76, 170), (172, 170)], arrow=True),
             wire([(242, 170), (270, 170), (270, 216), (300, 216)], arrow=True),
             wire([(82, 240), (250, 240), (250, 234), (300, 234)], arrow=True),
             wire([(233, 100), (424, 100), (424, 176), (444, 176)]),
             wire([(380, 224), (408, 224), (408, 192), (444, 192)])]
    body += xor_right(560, 192)
    body += [wire([(484, 184), (539, 184)]), wire([(580, 192), (640, 192)], arrow=True),
             wire([(410, 290), (520, 290), (520, 200), (539, 200)]), text(402, 294, "symbol from the memory", "end", size=11),
             text(612, 180, "output", "middle", size=11)]
    for i, x in enumerate((150, 284, 394)):
        body += [line(x, 72, x, 256, stroke=CYAN, width=1.6, dash="6 4"),
                 text(x, 66, f"clock {i + 1}", "middle", size=11, fill=CYAN)]
    return svg("Zero test, inverter and multiplier of the value path with three rows of registers", 312, body, w)


def stages() -> str:
    w = 660
    body = heading("The four stages of a decoder and the memory beside them",
                   "W is the number of clocks in one word, and O the clocks of the solver", w)
    xs = [92, 226, 360, 494]
    names = [("syndrome", "cells"), ("solver",), ("search and", "values"), ("correction",)]
    for x, lines in zip(xs, names):
        body += block(x, 90, 98, 52, *lines)
    body += [text(14, 108, "p symbols", size=11), wire([(16, 116), (92, 116)], arrow=True)]
    for a, b in zip(xs, xs[1:]):
        body.append(wire([(a + 98, 116), (b, 116)], arrow=True))
    body += [wire([(592, 116), (646, 116)], arrow=True), text(620, 108, "output", "middle", size=11)]
    body += [note(141, 162, "W clocks"), note(275, 162, "O clocks"), note(409, 162, "W clocks"), note(543, 80, "W clocks")]
    body += [dot(60, 116), rect(226, 196, 232, 44, fill=BG2, width=1.5),
             text(342, 222, "memory for the received symbols", "middle", size=11),
             wire([(60, 116), (60, 218), (226, 218)], arrow=True),
             wire([(458, 218), (524, 218), (524, 142)], arrow=True)]
    body += [wire([(440, 142), (440, 176), (560, 176), (560, 142)], arrow=True, stroke=ORANGE, width=1.6),
             text(566, 180, "verdict", size=11, fill=ORANGE)]
    return svg("Syndrome cells, solver, search and correction in a row, with a memory for the received word", 262, body, w)


def words_in_flight() -> str:
    words = [received({3 * w + 1: 1}, 255) for w in range(4)]
    release = decoder(F256, 255, 8, 0, 15, words, 1, 3, False)[0]
    hold = decoder(F256, 255, 8, 0, 15, words, 1, 3, True)[0]
    expect("first and last clocks", [release[0][0], release[16][0], hold[0][0], hold[16][0]], [36, 52, 53, 69])
    w, x0, step = 660, 176, 5.2
    body = heading("Four words of RS(255,239) at 15 symbols a clock",
                   "17 clocks a word, 16 clocks in the solver, 3 clocks in the value path", w)
    rows = [("word enters, syndromes", 0, 17), ("solver", 17, 16), ("search", 33, 17),
            ("output, not waiting", 36, 17), ("output after the verdict", 53, 17)]
    colours = [CYAN, GREEN, ORANGE, TEXT3]
    sx = lambda c: x0 + c * step
    for i, (label, first, length) in enumerate(rows):
        y = 74 + 38 * i
        body.append(text(x0 - 12, y + 16, label, "end", size=11))
        for k in range(4):
            a = first + 17 * k
            b = min(a + length, 90)
            if a >= 90:
                continue
            body.append(rect(sx(a), y, (b - a) * step - 1, 24, fill=BG2, stroke=colours[k], width=2))
            body.append(text(sx((a + b) / 2), y + 16, f"{'word ' if b - a > 8 else ''}{k + 1}", "middle", size=11, fill=colours[k]))
    base = 74 + 38 * 5
    body.append(line(x0, base, sx(90), base))
    for c in range(0, 91, 10):
        body += [line(sx(c), base, sx(c), base + 5), text(sx(c), base + 18, str(c), "middle", size=11)]
    body.append(text(sx(45), base + 38, "clock", "middle", size=12))
    return svg("Clocks in which four words occupy the stages of a decoder", base + 50, body, w)


def gates() -> str:
    widths = (1, 3, 5, 15, 17, 51)
    search = [sum(whole(F256, 255, 8, 0, p)[1:]) for p in widths]
    expect("gates of the searches", search, [396, 1307, 2320, 7243, 8221, 25485])
    solver = []
    for p in widths:
        units = -(-16 // (255 // p))
        solver.append(units * least_cells(8, 255 // p * units) * 2 * 141)
    expect("gates of the solvers", solver, [564, 1410, 2538, 7050, 14100, 28200])
    w, x0, y0, x1, y1 = 640, 84, 96, 610, 330
    body = heading("Search and solver for RS(255,239)", "Two-input gates of the search, and of the solver's general multipliers", w)
    sy = lambda v: y1 - v * 234 / 30000
    body += axes(x0, y0, x1, y1, [], range(0, 30001, 10000), lambda v: v, sy, "symbols a clock", "gates")
    for i, p in enumerate(widths):
        c = x0 + 46 + 87 * i
        for dx, v, colour in ((-33, search[i], CYAN), (1, solver[i], ORANGE)):
            body.append(rect(c + dx, sy(v), 32, y1 - sy(v), fill=colour, stroke=colour))
            body.append(text(c + dx + (12 if dx < 0 else 20), sy(v) - 6, str(v), "middle", size=10))
        body.append(text(c, y1 + 18, str(p), "middle", size=11))
    body += [rect(120, 104, 12, 12, fill=CYAN, stroke=CYAN), text(138, 114, "search, with the sum of the high part", size=11),
             rect(120, 126, 12, 12, fill=ORANGE, stroke=ORANGE), text(138, 136, "solver, 141 gates for a multiplier", size=11)]
    return svg("Gates of the search and of the solver for six numbers of symbols a clock", 384, body, w)


def erasure_array() -> str:
    pattern = {3: F16.a(5), 6: F16.a(2), 10: F16.a(9)}
    trace: list = []
    solve(F16, syndromes(F16, pattern, 2, 1), (6, 10), True, trace)
    names = [[("-" if v == 0 else str(F16.log[v])) for v in cells] for cells in trace]
    expect("last row", " ".join(names[4]), "14 9 10 - 7 11 0 11 -")
    w, x0, cw = 660, 176, 42
    body = heading("Two erasures and one error in an array of nine cells",
                   "Contents as exponents of alpha, with a dash for the element 0", w)
    labels = ["start", r("times 1 + alpha^6 x"), r("times 1 + alpha^10 x"), "ordinary clock", "ordinary clock"]
    for i in range(9):
        body.append(note(x0 + cw * i + cw / 2, 72, str(i)))
    body.append(note(x0 - 12, 72, "cell", "end"))
    for k, row in enumerate(names):
        y = 82 + 36 * k
        body.append(text(x0 - 12, y + 19, labels[k], "end", size=11))
        for i, v in enumerate(row):
            colour = "currentColor"
            if k == 4:
                colour = ORANGE if i < 4 else GREEN
            body.append(rect(x0 + cw * i, y, cw, 28, fill=BG2, stroke=colour, width=2 if k == 4 else 1))
            body.append(text(x0 + cw * i + cw / 2, y + 19, v, "middle", mono=True, size=12))
        body.append(text(x0 + cw * 9 + 12, y + 19, ("", "erasure", "erasure", "k = -1", "k = 0")[k], size=11))
    body += [text(x0 + 2 * cw, 282, "high part", "middle", size=11, fill=ORANGE),
             text(x0 + 6.5 * cw, 282, "errata locator", "middle", size=11, fill=GREEN)]
    return svg("Contents of the array during two erasure clocks and two ordinary clocks", 300, body, w)


CHARTS = {
    "fig-68-1-search-row.svg": search_row,
    "fig-68-2-four-lanes.svg": four_lanes,
    "fig-68-3-value-path.svg": value_path,
    "fig-68-4-stages.svg": stages,
    "fig-68-5-words-in-flight.svg": words_in_flight,
    "fig-68-6-gates.svg": gates,
    "fig-68-7-erasure-array.svg": erasure_array,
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
