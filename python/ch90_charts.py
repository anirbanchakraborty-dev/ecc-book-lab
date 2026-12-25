"""Draw the figures of chapter 90 of Error Correction Coding, "Lab: Viterbi Design Space".

    python3 python/ch90_charts.py --out figures

The numbers come from ch90_lab_viterbi_design_space.py and through it from the records in data/ch90/.
It needs Python 3.10 or later and its standard library.
"""

import argparse
import json
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dot, line, rect, svg, text, wire
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch77_charts import module, mux, register
from ch90_lab_viterbi_design_space import (
    DATA, DEPTHS, DESIGNS, FLIP_FLOP, PRICES, WIDTHS, area, cost, losses, number, rate, rates, sweep, unbeaten)

LOOK = {2: ("disc", RED, "2 3"), 3: ("square", ORANGE, "6 3"), 4: ("triangle", GREEN, ""), 5: ("ring", CYAN, "10 3")}
DESIGN = json.loads((DATA / "gates.json").read_text())["designs"]
POINTS = rates()


def knobs():
    body = heading("One decoder and three choices", "The names above a wire give its width in bits, for one tick per clock")
    body += module(110, 84, 110, 56, "branch metric", "unit")
    body += module(270, 84, 120, 56, "path metrics", "64 units")
    body += module(450, 84, 130, 56, "survivor memory", "and traceback")
    body += module(270, 172, 310, 36, "memory of marks, 2 bits for each tick")
    body += [wire([(30, 112), (110, 112)], True), wire([(220, 112), (270, 112)], True),
             wire([(390, 112), (450, 112)], True), wire([(580, 112), (626, 112)], True)]
    body += [text(68, 104, "2q", "middle", mono=True), text(245, 104, "4q", "middle", mono=True),
             text(420, 104, "64", "middle", mono=True), text(603, 104, "1", "middle", mono=True)]
    body += [text(30, 132, "values"), text(626, 132, "bit", "end")]
    body += [wire([(30, 190), (270, 190)], True), text(160, 182, "valid, last", "middle"), wire([(580, 190), (626, 190)], True)]
    for x, w, name, first, second, colour in (
            (30, 180, "width of the values", "q = 2, 3, 4, 5", "w = 5, 6, 8, 9", GREEN),
            (230, 180, "ticks per clock", "1 (radix 2)", "2 (radix 4, two forms)", ORANGE),
            (430, 180, "depth of the groups", "32, 48, 64, 96 ticks", "192 bits for each tick", CYAN)):
        body += [rect(x, 236, w, 74, "none", colour, 1.5), text(x + w / 2, 256, name, "middle", weight_="600"),
                 text(x + w / 2, 277, first, "middle", mono=True, size=11),
                 text(x + w / 2, 297, second, "middle", mono=True, size=11)]
    return svg("The decoder and the three choices of the lab", 326, body)


def quantizers():
    ax = Axes(0.45, 3.05, math.log10(0.35), math.log10(6), top=64, bottom=330)
    ys = [(math.log10(v), str(v)) for v in (0.4, 0.6, 1, 2, 4, 6)]
    body = ax.frame([(v / 2, f"{v / 2:g}") for v in range(1, 7)], ys,
                    "largest value times step, in units of the pulse", "wrong bits per 1,000 message bits")
    for i, (q, rows) in enumerate(sweep().items()):
        shape, colour, dash = LOOK[q]
        top = 2 ** (q - 1) - 1
        points = [(ax.x(top * r[0] / 100), ax.y(math.log10(r[1] / 400000))) for r in rows]
        body.append(path(points, colour, dash))
        body += [mark(x, y, shape, colour) for x, y in points]
        body += key(70 + 140 * i, 24, shape, colour, f"q = {q}", dash)
    return svg("Error rate against the largest value that a quantizer can give", 382, body)


def start():
    body = heading("A two-tick unit at the start of a block", "Drawn for one of the paths 1, 2 and 3. Path 0 has no multiplexers")
    body += register(90, 68, 96, 62, "path", "metrics")
    body += register(90, 158, 96, 46, "forced")
    body += register(90, 232, 96, 62, "sums of", "two costs")
    body += [wire([(20, 172), (90, 172)], True), text(50, 165, "known", "middle", mono=True, size=11)]
    body += [mux(280, 62, 36, 74), mux(280, 226, 36, 74)]
    for y, name in ((80, "path i"), (118, "path 0"), (244, "path i"), (282, "path 0")):
        body += [wire([(186, y), (280, y)], True), text(230, y - 6, name, "middle", size=11)]
    for y, bit in ((84, "0"), (122, "1"), (248, "0"), (286, "1")):
        body.append(text(289, y, bit, "middle", mono=True, size=10))
    body += [wire([(186, 181), (298, 181), (298, 131)], True), wire([(298, 181), (298, 231)], True), dot(298, 181)]
    body += module(392, 114, 104, 134, "acs4", "smallest of", "four sums")
    body += [wire([(316, 99), (354, 99), (354, 154), (392, 154)], True),
             wire([(316, 263), (354, 263), (354, 208), (392, 208)], True)]
    body += register(540, 110, 86, 58, "metric", "of state s")
    body += register(540, 194, 86, 58, "dropped", "bits")
    body += [wire([(496, 128), (540, 128)], True), wire([(496, 216), (540, 216)], True)]
    return svg("The known start in a unit that takes two ticks", 316, body)


def curves():
    ax = Axes(2.4, 5.1, -6.5, -1.7, top=84, bottom=360)
    body = ax.frame([(v / 2, f"{v / 2:g}") for v in range(5, 11)],
                    [(-k, f'10<tspan dy="-5" font-size="9">-{k}</tspan>') for k in range(2, 7)],
                    "Eb/N0 in dB", "bit error rate")
    chosen = ((0, "unrounded, whole walk", "ring", "currentColor", ""), (number(4, 64), "4/64", "triangle", GREEN, ""),
              (number(3, 48), "3/48", "square", ORANGE, "6 3"), (number(4, 32), "4/32", "open", GREEN, "2 3"),
              (number(2, 48), "2/48", "disc", RED, "2 3"))
    places = ((70, 22), (300, 22), (420, 22), (300, 44), (420, 44))
    for (d, label, shape, colour, dash), (x, y) in zip(chosen, places):
        points = [(ax.x(p["db"]), ax.y(math.log10(rate(p, d)[0] / 1e5))) for p in POINTS]
        body.append(path(points, colour, dash))
        body += [mark(a, b, shape, colour) for a, b in points]
        body += key(x, y, shape, colour, label, dash)
    return svg("Bit error rate of five decoders", 412, body)


def depth():
    lost = losses(POINTS, 1e-4)
    ax = Axes(26, 102, 0, 1.5, top=64, bottom=330)
    body = ax.frame([(t, str(t)) for t in DEPTHS], [(v / 4, f"{v / 4:g}") for v in range(7)],
                    "ticks in a group", "loss in dB at a bit error rate of 0.0001")
    for i, q in enumerate(WIDTHS):
        shape, colour, dash = LOOK[q]
        points = [(ax.x(t), ax.y(lost[q, t])) for t in DEPTHS]
        body.append(path(points, colour, dash))
        body += [mark(x, y, shape, colour) for x, y in points]
        body += key(70 + 140 * i, 24, shape, colour, f"q = {q}", dash)
    return svg("Loss against the depth of the groups for four widths", 382, body)


def shares():
    ax = Axes(0, 21, 0, 40000, top=64, bottom=330)
    left, right, _, bottom = ax.box
    body = ax.frame([], [(v, f"{v:,}") for v in range(0, 40001, 10000)], "", "area in gates, with a memory bit at one gate")
    for i, (q, t) in enumerate(DESIGNS):
        f = cost(DESIGN, "one", q, t)
        x = ax.x(0.6 + i + 1.35 * (i // 4))
        low = 0
        for value, colour, opacity in ((f["two_input"], GREEN, 0.75), (FLIP_FLOP * f["flip_flops"], ORANGE, 0.9),
                                       (f["memory_bits"], CYAN, 0.45)):
            body.append(rect(x, ax.y(low + value), 20, ax.y(low) - ax.y(low + value), colour, "none", 0)
                        .replace("<rect ", f'<rect fill-opacity="{opacity}" ', 1))
            low += value
        body.append(text(x + 10, bottom + 17, str(t), "middle", size=11))
        if i % 4 == 1:
            body.append(text(x + 24, bottom + 36, f"q = {q}", "middle"))
    for x, colour, opacity, name in ((70, GREEN, 0.75, "gates"), (190, ORANGE, 0.9, "flip-flops, 4 gates each"),
                                     (410, CYAN, 0.45, "memory bits, 1 gate each")):
        body += [rect(x, 13, 14, 12, colour, "none", 0).replace("<rect ", f'<rect fill-opacity="{opacity}" ', 1),
                 text(x + 21, 24, name)]
    return svg("What the area of each design is made of", 382, body)


def front():
    lost = losses(POINTS, 1e-4)
    body = []
    for price, top in ((PRICES[0], 64), (PRICES[1], 344)):
        low, high = (9400, 24000) if price < 1 else (13500, 39000)
        ax = Axes(low, high, math.log10(0.01), math.log10(2.6), right=608, top=top, bottom=top + 196)
        gap = 2000 if price < 1 else 5000
        first = 10000 if price < 1 else 15000
        name = "a memory bit costs a quarter of a gate" if price < 1 else "a memory bit costs one gate"
        body += ax.frame([(v, f"{v:,}") for v in range(first, high + 1, gap)],
                         [(math.log10(v), f"{v:g}") for v in (0.02, 0.05, 0.1, 0.2, 0.5, 1)],
                         f"area in gates, where {name}", "loss in dB at a bit error rate of 0.0001")
        areas = {k: area(cost(DESIGN, "one", *k), price) for k in DESIGNS}
        best = unbeaten(areas, lost)
        at = {k: (ax.x(areas[k]), ax.y(math.log10(lost[k]))) for k in DESIGNS}
        stairs = []
        for k in best:
            if stairs:
                stairs.append((at[k][0], stairs[-1][1]))
            stairs.append(at[k])
        body.append(path(stairs, TEXT3, "3 3"))
        for k in DESIGNS:
            shape, colour, _ = LOOK[k[0]]
            body.append(mark(*at[k], shape, colour))
            if k in best or k == (4, 64):
                dx, dy = (-19, 15) if k in best else (22, -5)
                body.append(text(at[k][0] + dx, at[k][1] + dy, f"{k[0]}/{k[1]}", "middle", mono=True, size=11,
                                 fill="" if k in best else TEXT3))
    for i, q in enumerate(WIDTHS):
        body += [mark(90 + 140 * i, 20, *LOOK[q][:2]), text(102 + 140 * i, 24, f"q = {q}")]
    return svg("Loss against area for two prices of a memory bit", 592, body)


def two_ticks():
    ax = Axes(0, 110, 0, 60000, top=88, bottom=350)
    body = ax.frame([(v, str(v)) for v in range(0, 101, 20)], [(v, f"{v:,}") for v in range(0, 60001, 10000)],
                    "ticks per 1,000 levels of logic", "area in gates, with a memory bit at one gate")
    for q, colour, dx in ((3, ORANGE, 0), (4, GREEN, 0)):
        one, tree, six = (cost(DESIGN, form, q, 64) for form in ("one", "tree", "six"))
        for f, ticks, copies, shape in ((one, 1, 1, "disc"), (one, 2, 2, "square"), (tree, 2, 1, "triangle"), (six, 2, 1, "ring")):
            body.append(mark(ax.x(1000 * ticks / f["depth"]), ax.y(copies * area(f, 1)), shape, colour))
        body += [rect(70 + 150 * (q - 3), 13, 14, 12, colour, "none", 0), text(91 + 150 * (q - 3), 24, f"design {q}/64")]
    for x, shape, name in ((70, "disc", "one tick"), (180, "square", "two decoders"), (320, "triangle", "two ticks, tree"),
                           (470, "ring", "two ticks, six")):
        body += [mark(x + 7, 46, shape, "currentColor"), text(x + 19, 50, name)]
    return svg("Area against the ticks that a level of logic allows", 402, body)


CHARTS = {"three-choices": knobs, "steps": quantizers, "two-tick-start": start, "error-rates": curves,
          "depth": depth, "area-shares": shares, "loss-and-area": front, "two-ticks": two_ticks}


def main():
    parser = argparse.ArgumentParser(description="Draw the figures of chapter 90.")
    parser.add_argument("--out", default=default_out())
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for k, (name, chart) in enumerate(CHARTS.items(), 1):
        with open(os.path.join(out, f"fig-90-{k}-{name}.svg"), "w", encoding="utf-8") as handle:
            handle.write(chart())
        print(f"wrote fig-90-{k}-{name}.svg")


if __name__ == "__main__":
    main()
