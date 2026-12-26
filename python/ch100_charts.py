"""Draw the figures of chapter 100 of Error Correction Coding.

    python3 python/ch100_charts.py                writes them to the folder of the website
    python3 python/ch100_charts.py --out FOLDER   writes them to another folder

Every point comes from the records in data/ch100/, read by ch100_lab_turbo_convergence.py.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, line, svg, text, wire
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch77_charts import module
from ch100_lab_turbo_convergence import (COUNTS, CURVES, LONG, PATHS, SHORT, UNIT, WHOLE, llr_of_one, loss, rate, rows,
                                         staircase, values)

RED = "var(--red,#a1211f)"
VIOLET = "var(--violet,#6b3fa0)"


def powers(first, last):
    return [(e, "1" if e == 0 else f'10<tspan dy="-5" font-size="9">\u2212{-e}</tspan>') for e in range(first, last + 1)]


def curve(ax, points, colour, shape="", dash="", width=1.5):
    at = [(ax.x(x), ax.y(y)) for x, y in points]
    return [path(at, colour, dash, width)] + ([mark(x, y, shape, colour) for x, y in at] if shape else [])


def bench():
    body = heading("Every decoder of a run gets the same received values", "one run of the lab, with three of its decoders")
    body += [*module(20, 128, 118, 60, "message,", "LTE turbo code"), *module(178, 128, 118, 60, "Gaussian", "noise"),
             *module(362, 72, 142, 44, "reference,", "floating point"), *module(362, 136, 142, 44, "whole blocks,", "integers"),
             *module(362, 200, 142, 44, "windows,", "integers"), *module(544, 128, 84, 60, "compare", "the blocks"),
             line(138, 158, 176, 158, arrow=True), line(296, 158, 360, 158, arrow=True),
             wire([(328, 158), (328, 94), (360, 94)], True), wire([(328, 158), (328, 222), (360, 222)], True),
             '<circle cx="328" cy="158" r="3" fill="currentColor"/>',
             line(504, 158, 542, 158, arrow=True), wire([(504, 94), (586, 94), (586, 126)], True),
             wire([(504, 222), (586, 222), (586, 190)], True),
             wire([(79, 188), (79, 266), (610, 266), (610, 190)], True), text(330, 259, "sent message", "middle", size=11)]
    return svg("One message with its noise goes to every decoder of a run, and the wrong blocks are compared",284, body)


def iterations():
    body = heading("Block error rate after every iteration", "solid: floating point on whole blocks, dashed: the unit of the project")
    looks = ((RED, "disc"), (ORANGE, "square"), (CYAN, "ring"), (GREEN, "triangle"))
    for k, ratios, left, right in ((1024, (0.4, 0.6, 0.8, 1.0), 66, 316), (6144, (0.2, 0.3, 0.4, 0.5), 376, 626)):
        ax = Axes(1, 16, -4, 0, left, right, 88, 330)
        body.append(text((left + right) / 2, 76, f"k = {k:,}", "middle", weight_="600"))
        body += ax.frame([(i, str(i)) for i in (1, 4, 8, 12, 16)], powers(-4, 0), "iterations", "rate")
        for i, (ratio, (colour, shape)) in enumerate(zip(ratios, looks)):
            for name, dash in (("F", ""), (UNIT, "5 3")):
                points = [(n, math.log10(rate(("series", k, ratio), name, n))) for n in range(1, 17)
                          if rate(("series", k, ratio), name, n) >= 1e-4]
                body += curve(ax, points, colour, "", dash)
                body += [mark(ax.x(x), ax.y(y), shape, colour) for x, y in points if x % 2 == 0]
            body += key(left + 8 + (i % 2) * 122, 394 + 20 * (i // 2), shape, colour, f"{ratio} dB")
    return svg("Block error rates after one to sixteen iterations for two block lengths, four Eb/N0 values and two decoders",428, body)


def windows():
    body = heading("Loss against the window length", "distance from floating point on whole blocks, with 95% intervals")
    looks = (("k", "kept metrics", GREEN, "square", ""), ("t", "training", CYAN, "disc", "6 3"), ("w", "whole block", ORANGE, "", "3 3"))
    for run, ratio, left, right in ((SHORT, 0.8, 66, 316), (LONG, 0.5, 376, 626)):
        ax = Axes(2.7, 7.3, 0, 0.2, left, right, 88, 320)
        body.append(text((left + right) / 2, 76, f"k = {run[1]:,} at {ratio} dB", "middle", weight_="600"))
        body += ax.frame([(e, str(2 ** e)) for e in range(3, 8)], [(v / 20, f"{v / 20:.2f}") for v in range(5)], "places in a window",
                         "loss, dB")
        for start, label, colour, shape, dash in looks:
            if start == "w":
                found = loss(run, ratio, WHOLE)[0]
                body += curve(ax, [(2.7, found), (7.3, found)], colour, "", dash)
                continue
            points = []
            for e in range(3, 8):
                name = f"{start}{2 ** e}:8:6:8:11"
                found = loss(run, ratio, name) if name in COUNTS[*run, ratio] else None
                if found and found[2] <= 0.2:
                    points.append((e, found[0]))
                    body.append(line(ax.x(e), ax.y(found[1]), ax.x(e), ax.y(found[2]), colour, 1.5))
            body += curve(ax, points, colour, shape, dash) if len(points) > 1 else [mark(ax.x(x), ax.y(y), shape, colour) for x, y in points]
    for i, (_, label, colour, shape, dash) in enumerate(looks):
        body += key(130 + 140 * i, 388, shape, colour, label, dash)
    return svg("Loss in dB of windowed decoders against the window length for kept metrics and for training",402, body)


def steps():
    ax = Axes(-1.1, 4.1, -2.1, 0, 74, 616, 72, 320)
    body = heading("How the step was chosen", "k = 1,024 at 0.8 dB, 28,800 blocks that no other result uses")
    body += ax.frame([(math.log2(g), str(g)) for g in (0.5, 1, 2, 4, 8, 16)], powers(-2, 0), "steps between 0 and a sent level",
                     "block error rate")
    table = {}
    for bits, gain, count, blocks in rows("steps.txt"):
        if bits == "F":
            floor = math.log10(int(count) / int(blocks))
        else:
            table.setdefault(bits, []).append((math.log2(float(gain)), math.log10(int(count) / int(blocks))))
    body += curve(ax, [(-1.1, floor), (4.1, floor)], "currentColor", "", "3 3")
    body.append(text(ax.x(-1) + 4, ax.y(floor) - 7, "floating point"))
    for i, (bits, colour, shape) in enumerate((("3", RED, "triangle"), ("4", ORANGE, "square"), ("5", CYAN, "ring"), ("6", GREEN, "disc"))):
        body += curve(ax, table[bits], colour, shape)
        body += key(100 + 130 * i, 386, shape, colour, f"{bits} bits")
    return svg("Block error rate against the number of steps between zero and a sent level for received values of 3 to 6 bits",400, body)


def chart():
    ax = Axes(0, 1, 0, 1, 66, 440, 72, 446)
    ticks = [(v / 5, f"{v / 5:.1f}") for v in range(6)]
    body = heading("Transfer curves at 0.4 dB", "one decoder of the LTE code, k = 6,144, extrinsic information from the histogram")
    body += ax.frame(ticks, ticks, "prior information in bits", "extrinsic")
    body.append(path([(ax.x(0), ax.y(0)), (ax.x(1), ax.y(1))], TEXT3, "3 3"))
    looks = (("L", "log-MAP", GREEN, "disc", ""), ("F", "max-log-MAP", CYAN, "ring", ""), ("w:3:4:6:9", "4-bit values", VIOLET, "", "6 3"),
             ("e64:8:6:8:11", "equal, 64", ORANGE, "square", ""), ("e32:8:6:8:11", "equal, 32", RED, "triangle", ""),
             ("e16:8:6:8:11", "equal, 16", "currentColor", "", "2 3"))
    for i, (name, label, colour, shape, dash) in enumerate(looks):
        points = [(x, y) for x, y, _ in CURVES[name, 0.4]]
        body += curve(ax, points, colour, "", dash)
        body += [mark(ax.x(x), ax.y(y), shape, colour) for x, y in points[::3] if shape]
        body += key(462, 120 + 26 * i, shape, colour, label, dash)
    body.append(text(ax.x(0.12), ax.y(0.07) + 4, "diagonal", size=11, fill=TEXT3))
    return svg("Transfer curves of six constituent decoders at 0.4 dB with the diagonal",494, body)


def loop():
    body = heading("The stairs of the chart and the real loop at 0.4 dB", "information of the extrinsic values after every half iteration")
    for name, title, left, right in (("F", "max-log-MAP, whole blocks", 66, 316), ("e32:8:6:8:11", "equal metrics, 32 places", 376, 626)):
        ax = Axes(1, 16, 0, 1, left, right, 88, 320)
        body.append(text((left + right) / 2, 76, title, "middle", weight_="600"))
        body += ax.frame([(i, str(i)) for i in (1, 4, 8, 12, 16)], [(v / 5, f"{v / 5:.1f}") for v in range(6)], "half iterations", "bits")
        body += curve(ax, list(enumerate(staircase(name, 0.4, 16), 1)), "currentColor", "", "3 3")
        for k, colour, shape in ((6144, GREEN, "disc"), (1024, ORANGE, "open")):
            body += curve(ax, [(h, p[0]) for h, p in enumerate(PATHS[k, name], 1)], colour, shape)
    body += key(110, 388, "", "currentColor", "stairs of the chart", "3 3") + key(292, 388, "disc", GREEN, "loop, k = 6,144") + key(
        450, 388, "open", ORANGE, "loop, k = 1,024")
    return svg("Information after each half iteration in the chart and in the loop for two decoders",402, body)


def claims():
    ax = Axes(0, 9, 0, 9, 66, 400, 72, 406)
    ticks = [(v, str(v)) for v in range(0, 10, 3)]
    body = heading("What a value claims and what the counts say", "k = 6,144 at 0.4 dB, extrinsic values inside the loop")
    body += ax.frame(ticks, ticks, "claimed LLR", "LLR of the counts")
    body.append(path([(ax.x(0), ax.y(0)), (ax.x(9), ax.y(9))], TEXT3, "3 3"))
    body.append(text(ax.x(6.9), ax.y(8.1), "equal", "end", size=11, fill=TEXT3))
    unit = llr_of_one(6144, 0.4) / 8
    looks = (("L", 4, "log-MAP, 4th half", GREEN, "disc"), ("F", 1, "max-log, 1st half", ORANGE, "square"),
             ("F", 4, "max-log, 4th half", CYAN, "ring"), (UNIT, 4, "the unit, 4th half", RED, "triangle"))
    for i, (name, half, label, colour, shape) in enumerate(looks):
        points = [(unit * j, math.log(good / bad)) for j, (good, bad) in sorted(values(name, half).items()) if bad >= 100 and j % 3 == 0]
        body += curve(ax, [p for p in points if p[0] <= 9 and p[1] <= 9], colour, shape)
        body += key(424, 130 + 26 * i, shape, colour, label)
    return svg("The LLR that extrinsic values claim against the LLR that the counts of right and wrong values give",454, body)


FIGURES = (("bench", bench), ("iterations", iterations), ("windows", windows), ("steps", steps), ("transfer-curves", chart),
           ("chart-and-loop", loop), ("claims", claims))


def main():
    arguments = argparse.ArgumentParser()
    arguments.add_argument("--out", default=default_out())
    out = arguments.parse_args().out
    os.makedirs(out, exist_ok=True)
    for number, (slug, draw) in enumerate(FIGURES, 1):
        name = f"fig-100-{number}-{slug}.svg"
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as file:
            file.write(draw())
        print(name)


if __name__ == "__main__":
    main()
