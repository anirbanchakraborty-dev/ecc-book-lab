"""Write the eight figures of chapter 86 of Error Correction Coding as SVG files.

    python3 python/ch86_charts.py
    python3 python/ch86_charts.py --out figures

Every value drawn comes from ch86_viterbi_decoder_architecture.py: the labels of the butterflies, the
difference 15 on circles of 16 and of 32 places, the spread of the path metrics in one run of noise and
strong zeros, and the error rates from the counts in data/ch86/. Registers carry a clock wedge, a
multiplexer is a trapezoid and a comparator is a box marked COMP. A figure is corrected by fixing that
script and running this one again, never by editing its output. Inside the hub that holds both this
repository and the book's website, the default output folder is the site's figure folder for the book. In
a clone of this repository alone it is a folder named figures in the working directory.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dot, line, rect, svg, text, wire
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch77_charts import module, mux, register
from ch86_viterbi_decoder_architecture import (
    CODES, SEVEN, SMALL, free_distance, interval, least_weights, noise_track, output, rates, read_counts,
    strong_zeros, tick, branches, costs)


def loop():
    body = heading("The loop of a Viterbi decoder", "One tick for each clock, 64 states")
    body += [text(14, 141, "y1, y2", mono=True), line(62, 137, 78, 137, arrow=True)]
    body += module(80, 112, 104, 50, "branch metric", "unit")
    body.append(line(184, 137, 204, 137, arrow=True))
    body += register(206, 112, 86, 50, "branch", "metrics")
    body.append(line(292, 137, 328, 137, arrow=True))
    body += module(330, 100, 146, 74, "64 units that add,", "compare, select")
    body.append(line(476, 137, 512, 137, GREEN, 2, arrow=True))
    body += register(514, 112, 86, 50, "path", "metrics")
    body.append(wire([(600, 137), (622, 137), (622, 214), (403, 214), (403, 176)], True, GREEN, 2))
    body += [line(403, 100, 403, 80, arrow=True), text(403, 72, "decision bits", "middle")]
    body += [text(184, 196, "more registers here", "middle", fill=TEXT3),
             text(184, 212, "only delay the output", "middle", fill=TEXT3),
             text(500, 236, "a register added in this loop", "middle", fill=GREEN),
             text(500, 252, "costs a clock more for each tick", "middle", fill=GREEN)]
    return svg("Branch metrics enter through a register, and the path metrics go round a loop", 268, body)


def butterfly():
    body = heading("Two states lead to two states", "The bits of a state stand newest first")
    pairs = [output(SEVEN, 2 * s + d) for s in (4, 36) for d in (0, 1)]
    if pairs != [3, 0, 0, 3]:
        raise SystemExit("the labels of butterfly 4 changed")
    for left, names, labels, title in (
            (16, ("2j", "2j + 1", "j", "j + 32"), ("c", "not c", "not c", "c"), "butterfly j of 64 states"),
            (336, ("001000", "001001", "000100", "100100"), ("11", "00", "00", "11"), "j = 4, generators 171 and 133")):
        body.append(text(left + 144, 74, title, "middle", weight_="600"))
        for k, (x, y) in enumerate(((left, 100), (left, 212), (left + 212, 100), (left + 212, 212))):
            body += [rect(x, y, 76, 32, BG2, width=1.5), text(x + 38, y + 20, names[k], "middle", mono=True)]
        a, b = left + 76, left + 210
        for y1, y2, colour, dash in ((116, 116, CYAN, ""), (116, 228, ORANGE, "3 3"), (228, 116, ORANGE, "3 3"),
                                     (228, 228, CYAN, "")):
            body.append(line(a, y1, b, y2, colour, 1.6, dash, True))
        body += [text(left + 144, 108, labels[0], "middle", CYAN, True),
                 text(left + 144, 246, labels[3], "middle", CYAN, True),
                 text(left + 122, 142, labels[1], "start", ORANGE, True),
                 text(left + 122, 212, labels[2], "start", ORANGE, True)]
    body += [text(54, 276, "tick t", "middle", fill=TEXT3), text(266, 276, "tick t + 1", "middle", fill=TEXT3),
             text(374, 276, "tick t", "middle", fill=TEXT3), text(586, 276, "tick t + 1", "middle", fill=TEXT3)]
    return svg("A butterfly of the trellis with its two labels", 290, body)


def select():
    body = heading("Add, compare and select for one state", "Every metric is a word of w bits")
    for y, k in ((96, 0), (236, 1)):
        body += [text(16, y + 4, f"path metric {k}"), text(16, y + 32, f"branch metric {k}"),
                 line(130, y, 158, y, arrow=True), line(130, y + 28, 158, y + 28, arrow=True)]
        body += module(160, y - 14, 74, 56, "adder")
    body += [wire([(234, 110), (420, 110), (420, 165), (438, 165)], True), text(300, 102, "sum 0", "middle"),
             wire([(234, 250), (420, 250), (420, 215), (438, 215)], True), text(300, 268, "sum 1", "middle"),
             dot(254, 110), wire([(254, 110), (254, 170), (284, 170)], True),
             dot(254, 250), wire([(254, 250), (254, 210), (284, 210)], True)]
    body += [rect(286, 148, 92, 84, BG2, width=1.5), text(332, 164, "COMP", "middle", weight_="600"),
             text(292, 178, "P", mono=True), text(292, 214, "Q", mono=True), text(372, 194, "P&gt;Q", "end", mono=True)]
    body += [mux(440, 140, 44, 100), text(446, 169, "0", mono=True), text(446, 219, "1", mono=True)]
    body += [wire([(378, 190), (396, 190), (396, 290), (462, 290), (462, 237)], True),
             dot(462, 290), line(462, 290, 506, 290, arrow=True), line(484, 190, 506, 190, arrow=True)]
    body += register(508, 165, 90, 50, "path metric")
    body += register(508, 266, 90, 48, "decision")
    body += [line(598, 190, 626, 190, arrow=True), line(598, 290, 626, 290, arrow=True)]
    body.append(text(16, 338, "P&gt;Q is read from the highest bit of the difference sum 1 - sum 0, taken in w bits.", fill=TEXT3))
    return svg("Two adders, a comparator and a multiplexer", 352, body)


def circles():
    metrics, _ = strong_zeros(SMALL, 3, 20)
    _, _, gaps = tick(branches(SMALL), metrics, costs(3, 3))
    gap = gaps[0]
    if gap != 15:
        raise SystemExit("the difference drawn on the circles changed")
    body = heading("A difference of 15 on two circles", "Sum 1 is 15 larger than sum 0")
    for cx, w in ((168, 4), (472, 5)):
        places, cy, radius = 1 << w, 190, 88

        def at(n, r):
            angle = 2 * math.pi * n / places
            return cx + r * math.sin(angle), cy - r * math.cos(angle)

        body.append(text(cx, 74, f"{w} bits, {places} places", "middle", weight_="600"))
        ahead = [at(n / 4, radius) for n in range(0, 4 * (places // 2 - 1) + 1)]
        behind = [at(n / 4, radius) for n in range(4 * (places // 2), 4 * (places - 1) + 1)]
        body += [path(ahead, GREEN, "", 4), path(behind, ORANGE, "3 3", 4)]
        for n in range(places):
            x, y = at(n, radius)
            body.append(dot(x, y, r_=2))
        for n in sorted({0, places // 4, places // 2, 3 * places // 4, gap}):
            x, y = at(n, radius + 16)
            body.append(text(x, y + 4, str(n), "middle", mono=True, size=11, weight_="600" if n in (0, gap) else ""))
        for n in (0, gap):
            x, y = at(n, radius)
            body.append(dot(x, y, r_=5))
        verdict = "behind sum 0, taken as smaller" if gap >= places // 2 else "ahead of sum 0, taken as larger"
        body += [text(cx, 188, "sum 1 is read as", "middle"), text(cx, 204, verdict.split(",")[0], "middle"),
                 text(cx, 318, "wrong" if gap >= places // 2 else "right", "middle", weight_="600")]
    body += key(120, 346, "", GREEN, "read as larger")
    body += key(360, 346, "", ORANGE, "read as smaller", "3 3")
    return svg("The same difference is misread with 16 places and read correctly with 32", 360, body)


def spread():
    track, _ = noise_track()
    far, wide = 3 * max(least_weights(SEVEN)), 3 * free_distance(SEVEN)
    plot = Axes(0, 240, 0, 40, 64, 620, 74, 330)
    body = heading("How far apart the path metrics are", "Generators 171 and 133, seven levels, values up to 3")
    body += plot.frame([(v, str(v)) for v in range(0, 241, 40)], [(v, str(v)) for v in range(0, 41, 10)],
                       "Tick", "Difference")
    for bound, colour, label in ((36, TEXT3, "36, from the memory alone"), (wide, GREEN, f"{wide}, bound on two compared sums"),
                                 (far, CYAN, f"{far}, bound on the spread")):
        body += [line(plot.x(0), plot.y(bound), plot.x(240), plot.y(bound), colour, 1.4, "3 3"),
                 text(plot.x(4), plot.y(bound) - 5, label, fill=colour)]
    body.append(line(plot.x(200), plot.y(0), plot.x(200), plot.y(22), TEXT3, 0.8))
    body.append(path([(plot.x(t + 1), plot.y(v[1])) for t, v in enumerate(track)], GREEN, "", 1.2))
    body.append(path([(plot.x(t + 1), plot.y(v[0])) for t, v in enumerate(track)], CYAN, "", 1.8))
    body += [text(plot.x(100), plot.y(1.2), "noise at 3 dB", "middle", fill=TEXT3),
             text(plot.x(220), plot.y(1.2), "strong zeros", "middle", fill=TEXT3)]
    body += key(110, 392, "", CYAN, "largest less smallest path metric")
    body += key(390, 392, "", GREEN, "largest compared difference")
    return svg("The spread stays below its bound in noise and reaches it in strong zeros", 404, body)


def radix():
    body = heading("Two ticks in one step for one state", "Four sums, six comparisons at once")
    for i in range(4):
        y = 76 + 58 * i
        body += [text(16, y + 13, f"path metric {i:02b}"), text(16, y + 31, f"two-tick cost {i:02b}"),
                 line(128, y + 9, 150, y + 9, arrow=True), line(128, y + 27, 150, y + 27, arrow=True)]
        body += module(152, y, 64, 36, "adder")
        body += [line(216, y + 18, 428, y + 18, arrow=True), dot(238 + 12 * i, y + 18),
                 wire([(238 + 12 * i, y + 18), (238 + 12 * i, 330 + 10 * i), (300, 330 + 10 * i)], True)]
        body.append(text(436, y + 22, f"{i:02b}", mono=True))
    body += [mux(430, 74, 56, 214)]
    # the labels of the inputs stand on the multiplexer, so they are drawn after it
    labels = [s for s in body if s.startswith("<text") and 'x="436"' in s]
    body = [s for s in body if s not in labels] + labels
    body += [rect(302, 316, 66, 58, BG2, width=1.5), text(335, 340, "COMP", "middle", weight_="600"),
             text(335, 358, "six pairs", "middle", size=11), line(368, 345, 394, 345, arrow=True)]
    body += module(396, 322, 82, 46, "find the", "smallest")
    body += [wire([(478, 345), (506, 345), (506, 308), (458, 308), (458, 284)], True), dot(506, 345),
             line(506, 345, 522, 345, arrow=True), line(486, 181, 522, 181, arrow=True)]
    body += register(524, 156, 92, 50, "path metric")
    body += register(524, 320, 92, 50, "two decision", "bits")
    return svg("Four adders, six comparators and a multiplexer with four inputs", 388, body)


NAMES = ((1, 3, "seven levels", ORANGE, "square"), (2, -4, "eight odd levels", GREEN, "open"),
         (3, 7, "fifteen levels", CYAN, "disc"))


def steps():
    rows = read_counts("steps.txt")
    plot = Axes(0.1, 0.7, 0, 1.4, 64, 620, 74, 330)
    body = heading("The step decides how well a quantizer does", "Generators 171 and 133 at 3 dB, 200,000 blocks of 1,000 bits")
    body += plot.frame([(v / 10, f"{v / 10:.1f}") for v in range(1, 8)], [(v / 5, f"{v / 5:.1f}") for v in range(8)],
                       "Step, where a noiseless pulse is 1", "Bit errors in 1,000 bits")
    plain = int(rows[0][4]) / int(rows[0][2])
    body += [line(plot.x(0.1), plot.y(plain), plot.x(0.7), plot.y(plain), TEXT3, 1.4),
             text(plot.x(0.69), plot.y(plain) + 16, "unrounded values", "end", fill=TEXT3)]
    for i, top, name, colour, shape in NAMES:
        points = [(plot.x(float(r[1])), plot.y(int(r[8]) / int(r[2]))) for r in rows if int(r[0]) == top]
        body.append(path(points, colour))
        body += [mark(x, y, shape, colour) for x, y in points]
        body += key(90 + 180 * (i - 1), 392, shape, colour, name)
    return svg("Bit error rate against the step for three quantizers", 404, body)


def curves():
    plot = Axes(2, 4.5, -6, -1.7, 74, 620, 74, 350)
    body = heading("The price of a few bits for each value", "Generators 171 and 133, blocks of 1,000 message bits")
    body += plot.frame([(v / 2, f"{v / 2:.1f}") for v in range(4, 10)],
                       [(v, f'10<tspan dy="-5" font-size="9">{v}</tspan>') for v in range(-6, -1)], "Eb/N0 in dB", "Bit error rate")
    series = [(NAMES[k][0], *NAMES[k][2:]) for k in range(3)] + [(0, "unrounded", TEXT3, "ring")]
    for k, (i, name, colour, shape) in enumerate(series):
        points = [(plot.x(x), plot.y(math.log10(interval(c[i], words, 1000)[0]))) for x, words, c in rates()]
        body.append(path(points, colour))
        body += [mark(x, y, shape, colour) for x, y in points]
        body += key(100, 262 + 22 * k, shape, colour, name)
    return svg("Bit error rates of the decoder with unrounded and with quantized values", 400, body)


CHARTS = {"loop": loop, "butterfly": butterfly, "add-compare-select": select, "wrapped-difference": circles,
          "metric-spread": spread, "radix-4": radix, "quantizer-step": steps, "quantized-error-rates": curves}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", default=default_out(), help="output folder")
    out = parser.parse_args().out
    if [name for name, _ in CODES][-1] != "171/133":
        raise SystemExit("the list of codes changed")
    os.makedirs(out, exist_ok=True)
    for k, (name, chart) in enumerate(CHARTS.items(), 1):
        file = os.path.join(out, f"fig-86-{k}-{name}.svg")
        with open(file, "w", encoding="utf-8") as handle:
            handle.write(chart())
        print(f"wrote fig-86-{k}-{name}.svg")


if __name__ == "__main__":
    main()
