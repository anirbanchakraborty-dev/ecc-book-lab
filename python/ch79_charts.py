"""Draw the figures of chapter 79 of Error Correction Coding, "Project: A Chase
Decoder".

    python3 python/ch79_charts.py                # writes into the site's public/ folder
    python3 python/ch79_charts.py --out figures  # writes somewhere else

The four patterns of the first figure and their weights are computed here, the bars
of the schedule follow from the formulas of the chapter, and the points of the last
figure are read from data/ch79/simulation.txt. The circuits are drawn by hand after
hdl/chase/. Gates have the distinctive shapes of IEEE Std 91-1984, a register has
the clock wedge, a comparator is marked COMP and a memory RAM. Plain rectangles are
modules.
"""

import argparse
import math
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dot, line, rect, svg, text, wire, xor_right)
from ch48_charts import and_right, heading
from ch77_charts import module, or_right, register
from ch79_project_chase_decoder import DATA, wilson


def patterns():
    labels = [5, 7, 6, 3, 4, 2, 1, 0]
    values = [-6, -2, 5, 1, 7, 4, 3, 6]
    body = heading("Four trials on one received word", "T marks a trial flip and E a flip of the hard decoder")
    x0, c = 150, 46
    rows = [("label", labels), ("received value", [f"{v:+d}" for v in values]),
            ("hard decision", [int(v < 0) for v in values])]
    for k, (name, row) in enumerate(rows):
        y = 62 + 30 * k
        body.append(text(x0 - 12, y + 18, name, "end"))
        for i, v in enumerate(row):
            body += [rect(x0 + c * i, y, c, 26, "none", TEXT3, 0.8),
                     text(x0 + c * (i + 0.5), y + 18, str(v), "middle", mono=True)]
    s0 = 5 ^ 7
    body.append(text(x0 + 8 * c + 14, 174, "weight"))
    for k, tested in enumerate(([], [3], [3, 7], [7])):
        y = 182 + 32 * k
        s = s0
        for x in tested:
            s ^= x
        fixed = [s] if len(tested) % 2 else None
        win = k == 1
        body.append(text(x0 - 12, y + 18, ["no trial flip", "flip 3", "flip 3 and 7", "flip 7"][k], "end",
                         weight_="600" if win else ""))
        weight = 0
        for i, x in enumerate(labels):
            mark = "T" if x in tested else "E" if fixed and x in fixed else ""
            on = win and mark
            body.append(rect(x0 + c * i, y, c, 26, BG2 if mark else "none", GREEN if on else TEXT3, 2 if on else 0.8))
            if mark:
                body.append(text(x0 + c * (i + 0.5), y + 18, mark, "middle", mono=True, weight_="600", fill=GREEN if on else ""))
                weight += abs(values[i])
        body.append(text(x0 + 8 * c + 14, y + 18, str(weight) if fixed else "none", mono=True,
                         weight_="600" if win else "", fill=GREEN if win else ""))
    return svg("Four trials of a Chase decoder on one received word", 322, body)


def datapath():
    body = heading("The parts of the decoder", "Everything left of the pattern generator takes one value per clock")
    body += [text(14, 88, "value"), wire([(54, 84), (90, 84)], True)]
    body += module(90, 62, 120, 44, "hard decision,", "reliability")
    body += module(270, 62, 130, 44, "least reliable", "positions")
    body += module(270, 126, 130, 44, "syndrome")
    body += module(270, 190, 130, 44, "RAM", "reliabilities")
    body += module(270, 254, 130, 44, "RAM", "hard decisions")
    body += module(460, 62, 150, 44, "pattern and its", "syndrome")
    body += module(460, 126, 150, 44, "two-error decoder")
    body += module(460, 190, 150, 44, "weight and winner")
    body += [wire([(210, 84), (270, 84)], True), dot(240, 84), dot(240, 148), dot(240, 212),
             wire([(240, 84), (240, 148), (270, 148)], True), wire([(240, 148), (240, 212), (270, 212)], True),
             wire([(240, 212), (240, 276), (270, 276)], True)]
    body += [wire([(400, 76), (460, 76)], True), wire([(400, 148), (430, 148), (430, 94), (460, 94)], True),
             wire([(535, 106), (535, 126)], True), wire([(535, 170), (535, 190)], True),
             wire([(400, 212), (460, 212)], True)]
    body += [wire([(400, 284), (499, 284)]), wire([(480, 234), (480, 268), (499, 268)])]
    body += xor_right(520, 276)
    body += [wire([(540, 276), (590, 276)], True), text(596, 280, "bit"), text(488, 254, "flips")]
    return svg("Block diagram of the Chase decoder", 316, body)


def syndrome():
    body = heading("Eleven syndrome bits from one bit per clock", "The parity bit arrives last and moves the upper register alone")
    body += [text(14, 326, "hard decision"), wire([(40, 312), (40, 118)])]
    names = [("parity", None), ("S1", "times a"), ("S3", "times a^3")]
    for k, (name, factor) in enumerate(names):
        y = 110 + 96 * k
        body += [wire([(40, y + 8), (269, y + 8)])]
        if k:
            body.append(dot(40, y + 8))
        body += [and_right(210, y - 20)]
        body += [wire([(230, y - 20), (244, y - 20), (244, y - 8), (269, y - 8)])]
        body += xor_right(290, y)
        body += [wire([(310, y), (360, y)])]
        body += register(360, y - 25, 90, 50, name)
        body += [wire([(450, y), (530, y)], True), dot(480, y)]
        if factor:
            label = "times a" if k == 1 else 'times a<tspan dy="-4" font-size="9">3</tspan>'
            body += [wire([(480, y), (480, y - 44), (76, y - 44), (76, y - 26), (90, y - 26)])]
            body += module(90, y - 40, 74, 28, label)
            body += [wire([(164, y - 26), (190, y - 26)])]
            body += [text(405, y + 21, "EN", "middle", mono=True, size=10), wire([(405, y + 42), (405, y + 25)], True),
                     text(414, y + 42, "not last")]
        else:
            body += [wire([(480, y), (480, y - 44), (180, y - 44), (180, y - 26), (190, y - 26)])]
        body += [wire([(178, y - 14), (190, y - 14)])]
        if k:
            body.append(dot(178, y - 14))
        body.append(text(536, y + 4, ["1 bit", "5 bits", "5 bits"][k]))
    body += [wire([(178, 334), (178, 96)]), text(178, 350, "not first", "middle")]
    return svg("Syndrome circuit of the extended code", 360, body)


def solver():
    body = heading("Two error positions without a search", "Upper half, first clock. Lower half, second clock.")
    body += [text(14, 100, "S1"), wire([(34, 96), (80, 96)]), dot(60, 96)]
    body += module(80, 76, 70, 40, "square")
    body += [wire([(150, 88), (180, 88)])]
    body += module(180, 74, 90, 44, "field", "multiplier")
    body += [wire([(60, 96), (60, 138), (165, 138), (165, 106), (180, 106)]), wire([(270, 96), (320, 96)]), dot(292, 96)]
    body += module(320, 76, 80, 40, "field", "inverter")
    body += [text(14, 180, "S3"), wire([(34, 176), (319, 176)]), wire([(292, 96), (292, 160), (319, 160)])]
    body += xor_right(340, 168)
    body += [wire([(400, 96), (420, 96), (420, 122), (440, 122)]), wire([(360, 168), (420, 168), (420, 142), (440, 142)])]
    body += module(440, 110, 90, 44, "field", "multiplier")
    body += [wire([(530, 132), (590, 132)], True), text(596, 136, "k", mono=True)]
    body.append(line(14, 212, 626, 212, TEXT3, 1, "3 3"))
    body += register(40, 236, 70, 50, "k")
    body += register(40, 316, 70, 50, "S1")
    body += module(150, 241, 110, 40, "half-trace")
    body += [wire([(110, 261), (150, 261)]), wire([(260, 261), (330, 261)]), text(295, 253, "y", "middle", mono=True)]
    body += module(330, 249, 90, 44, "field", "multiplier")
    body += [wire([(110, 341), (479, 341)]), dot(300, 341), wire([(300, 341), (300, 281), (330, 281)])]
    body += [wire([(420, 271), (530, 271)]), dot(455, 271), wire([(455, 271), (455, 325), (479, 325)])]
    body += xor_right(500, 333)
    body += [wire([(520, 333), (530, 333)])]
    body += register(530, 246, 70, 50, "x1") + register(530, 308, 70, 50, "x2")
    return svg("Closed form circuit for two error positions", 380, body)


def winner():
    body = heading("The winner and its load condition", "A new candidate loads when it is lighter than the one held")
    for y, label in ((82, "r of x1"), (100, "r of x2"), (118, "cells")):
        body += [text(14, y + 4, label), wire([(68, y), (100, y)], True)]
    body += module(100, 72, 80, 56, "adder")
    body += [wire([(180, 100), (210, 100)])]
    body += register(210, 72, 80, 56, "weight")
    body += [wire([(290, 100), (520, 100)]), dot(320, 100), wire([(320, 100), (320, 186), (350, 186)])]
    body += register(520, 72, 90, 56, "winner")
    body += [text(565, 124, "EN", "middle", mono=True, size=10)]
    body += [rect(350, 168, 66, 68, BG2, "currentColor", 1.5), text(383, 182, "COMP", "middle", mono=True, size=11),
             text(355, 198, "P", mono=True, size=11), text(355, 222, "Q", mono=True, size=11),
             text(412, 212, "P&lt;Q", "end", mono=True, size=11)]
    body += [wire([(610, 100), (628, 100), (628, 310), (320, 310), (320, 218), (350, 218)]),
             text(470, 304, "weight of the held candidate", "middle")]
    body += [wire([(416, 208), (438, 208)], stroke=GREEN, width=2), wire([(430, 254), (430, 224), (438, 224)]),
             or_right(452, 216), text(430, 268, "none yet", "middle")]
    body += [wire([(472, 216), (486, 216)], stroke=GREEN, width=2), wire([(478, 272), (478, 232), (486, 232)]),
             and_right(506, 224), text(478, 286, "found", "middle")]
    body += [wire([(526, 224), (545, 224)], stroke=GREEN, width=2), wire([(537, 254), (537, 240), (545, 240)]),
             or_right(558, 232), text(537, 268, "first pattern", "middle")]
    body += [wire([(578, 232), (592, 232), (592, 150), (565, 150), (565, 128)], True, stroke=GREEN, width=2)]
    return svg("Weight, comparison and winner register", 324, body)


def schedule():
    n = 16                                           # patterns, p = 4
    body = heading("Three words without a gap, four positions tested", "Writing in clock t replaces a label that was read before")
    x0, scale = 128, 3.0
    colours = [GREEN, CYAN, ORANGE]
    rows = ["receive", "search", "send", "bank 0 written", "bank 0 read", "bank 1 written", "bank 1 read"]
    top, step = 66, 30
    for k, name in enumerate(rows):
        body.append(text(x0 - 10, top + step * k + 15 + (12 if k > 2 else 0), name, "end"))

    def bar(k, start, length, word, label=True):
        y = top + step * k + (12 if k > 2 else 0)
        body.append(rect(x0 + scale * start, y, scale * length, 20, BG2, colours[word], 2))
        if label:
            body.append(text(x0 + scale * (start + length / 2), y + 15, f"word {word + 1}", "middle", size=11, fill=colours[word]))

    for word in range(3):
        s = 32 * word
        out = 37 + n
        bar(0, s, 32, word)
        bar(1, s + 33, n + 4, word)
        bar(2, s + out + 1, 32, word)
        bank = word % 2
        bar(3 + 2 * bank, s, 32, word)
        bar(4 + 2 * bank, s + out, 32, word)
    base = top + step * 7 + 16
    body.append(line(x0, base, x0 + scale * 160, base))
    for t in range(0, 161, 32):
        body += [line(x0 + scale * t, base, x0 + scale * t, base + 5),
                 text(x0 + scale * t, base + 19, str(t), "middle", mono=True, size=11)]
    body.append(text(x0 + scale * 80, base + 38, "clock, counted from the first value of word 1", "middle"))
    return svg("Schedule of three words and of the two banks of hard decisions", int(base + 50), body)


def rates():
    lines = (DATA / "simulation.txt").read_text().splitlines()
    c = {name: int(value) for name, value in (s.split() for s in lines)}
    n = c["words"]
    body = heading("Wrong words at 4 dB on the same noise", "200,000 words, bars show 95 percent intervals")
    x0, x1, low, high = 210, 600, math.log10(0.005), math.log10(0.2)

    def at(v):
        return x0 + (math.log10(v) - low) / (high - low) * (x1 - x0)

    for v in (0.005, 0.01, 0.02, 0.05, 0.1, 0.2):
        body += [line(at(v), 62, at(v), 200, TEXT3, 0.6, "3 3"), text(at(v), 218, str(v), "middle", mono=True, size=11)]
    body.append(text((x0 + x1) / 2, 238, "share of wrong words, logarithmic scale", "middle"))
    for k, (name, label, colour) in enumerate((("hard", "hard decision", "currentColor"),
                                              ("chase", "Chase, real numbers", CYAN),
                                              ("built", "Chase, 5-bit values", GREEN))):
        y = 84 + 44 * k
        rate = c[name + "_wrong"] / n
        a, b = wilson(c[name + "_wrong"], n)
        body += [text(x0 - 14, y + 4, label, "end"), line(at(a), y, at(b), y, colour, 2.5),
                 line(at(a), y - 7, at(a), y + 7, colour, 2), line(at(b), y - 7, at(b), y + 7, colour, 2),
                 dot(at(rate), y, colour, 3), text(at(b) + 12, y + 4, f"{rate:.4f}", mono=True, fill="" if colour == "currentColor" else colour)]
    return svg("Word error rates of three decoders on the same noise", 250, body)


CHARTS = {
    "fig-79-1-four-trials.svg": patterns,
    "fig-79-2-decoder-parts.svg": datapath,
    "fig-79-3-syndrome-circuit.svg": syndrome,
    "fig-79-4-two-error-circuit.svg": solver,
    "fig-79-5-winner-circuit.svg": winner,
    "fig-79-6-word-schedule.svg": schedule,
    "fig-79-7-word-error-rates.svg": rates,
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
