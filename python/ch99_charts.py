"""Draw the figures of chapter 99 of Error Correction Coding.

    python3 python/ch99_charts.py                writes them to the folder of the website
    python3 python/ch99_charts.py --out FOLDER   writes them to another folder

The trellis, the waveform and the bounds come from the reference model tb/turbo/siso_model.py through
ch99_project_max_log_map_siso.py, and the costs and error rates from the records in data/ch99/.
"""

import argparse
import json
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dot, line, rect, svg, text, wire
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch77_charts import module, mux, register
from ch99_project_max_log_map_siso import DATA, FAR, NAMES, V, Q, errors, example, small_run
from siso_model import BRANCHES, bounds


def signed(value):
    return str(value).replace("-", "\u2212")


def window():
    alpha, full, cut = example()
    xs, r = [100, 200, 300, 400, 500], 13

    def y(s):
        return 104 + 34 * s
    body = heading("The first window of the example", "Forward metrics in front of places 0 to 3, backward metrics behind place 3")
    lines, marked = [], []
    for t in range(4):
        for s, u, n, z in BRANCHES:
            if alpha[t][s] < FAR / 2:
                continue
            x0, y0, x1, y1 = xs[t], y(s), xs[t + 1], y(n)
            size = math.hypot(x1 - x0, y1 - y0)
            dx, dy = r * (x1 - x0) / size, r * (y1 - y0) / size
            ends = [(x0 + dx, y0 + dy), (x1 - dx, y1 - dy)]
            if t == 3 and (s, n) in ((1, 4), (1, 0)):
                marked.append(path(ends, GREEN if u == 0 else ORANGE, "6 3" if u else "", 3))
            else:
                lines.append(path(ends, TEXT3, "4 3" if u else "", 1))
    body += lines + marked
    for t in range(4):
        body.append(text((xs[t] + xs[t + 1]) / 2, 76, f"{signed(V[t])}, {signed(Q[t])}", "middle", mono=True))
    body.append(text(12, 76, "v, q"))
    body.append(text(500, 76, "zeros", "middle"))
    body.append(text(580, 76, "kept", "middle"))
    for s in range(8):
        body.append(text(44, y(s) + 4, f"{s:03b}", "end", mono=True))
        for t in range(5):
            value = cut[4][s] if t == 4 else alpha[t][s]
            body.append(f'<circle cx="{xs[t]}" cy="{y(s)}" r="{r}" fill="{BG2}" stroke="currentColor" stroke-width="1.2"/>')
            body.append(text(xs[t], y(s) + 4, "-" if value < FAR / 2 else signed(value), "middle", mono=True, size=11))
        body += [rect(562, y(s) - 12, 36, 24, "none", CYAN, 1.2), text(580, y(s) + 4, signed(full[4][s]), "middle", mono=True, size=11)]
    body += [text(xs[t], 374, f"place {t}" if t < 4 else "window ends", "middle", TEXT3, size=11) for t in range(5)]
    body += key(60, 400, "", TEXT3, "message bit 0") + key(214, 400, "", TEXT3, "message bit 1", "4 3")
    body += key(372, 400, "", GREEN, "best for 0") + key(500, 400, "", ORANGE, "best for 1", "6 3")
    return svg("Trellis of a window of four places with its metrics", 414, body)


def unit():
    body = heading("The SISO unit", "One place enters for each clock, one value leaves for each clock")
    body += [mux(120, 64, 30, 66), text(12, 118, "known start"), line(84, 114, 118, 114, arrow=True),
             *module(190, 72, 100, 50, "forward", "step"), line(150, 97, 188, 97, arrow=True),
             *register(330, 72, 90, 50, "metrics"), line(290, 97, 328, 97, arrow=True),
             wire([(420, 97), (440, 97), (440, 54), (102, 54), (102, 80), (118, 80)], True)]
    body += [text(12, 164, "v, q, tag"), wire([(74, 160), (240, 160), (240, 124)], True), dot(200, 160),
             line(200, 160, 200, 200, arrow=True), dot(165, 97), line(165, 97, 165, 200, arrow=True)]
    body += [*module(130, 202, 130, 50, "window bank", "32 places"), *module(12, 300, 100, 50, "control"),
             text(12, 268, "valid, last,", size=11), text(12, 282, "fresh, half", size=11), line(36, 286, 36, 298, arrow=True),
             wire([(100, 300), (100, 227), (128, 227)], True), line(62, 350, 62, 374, arrow=True), text(62, 390, "ready", "middle")]
    body += [*module(490, 190, 116, 56, "extrinsic", "value"), line(260, 215, 488, 215, arrow=True),
             text(300, 207, "metrics, v, q, tag", size=11), dot(380, 215), line(380, 215, 380, 323, arrow=True),
             line(548, 190, 548, 158, GREEN, 2, arrow=True), text(548, 148, "e, bit, tag, valid, last", "middle", size=11)]
    body += [mux(250, 300, 34, 100), text(214, 344, "known start", "end"), line(218, 340, 248, 340, arrow=True),
             text(214, 366, "zeros", "end"), line(218, 362, 248, 362, arrow=True),
             *module(330, 325, 100, 50, "backward", "step"), line(284, 350, 328, 350, arrow=True),
             *register(480, 325, 90, 50, "metrics"), line(430, 350, 478, 350, arrow=True),
             wire([(570, 350), (590, 350), (590, 290), (232, 290), (232, 318), (248, 318)], True),
             dot(306, 350), wire([(306, 350), (306, 270), (548, 270), (548, 248)], True)]
    body += [*module(300, 412, 130, 50, "kept metrics", "2 x 192 entries"), dot(454, 350),
             wire([(454, 350), (454, 437), (432, 437)], True),
             wire([(300, 437), (232, 437), (232, 384), (248, 384)], True)]
    body += [line(135, 148, 135, 128, arrow=True), text(129, 146, "open", "end", size=11),
             line(267, 258, 267, 302, arrow=True), text(261, 267, "first, last, fresh", "end", size=11),
             line(365, 484, 365, 464, arrow=True), text(373, 482, "window number, half", size=11)]
    return svg("Forward step, window bank, backward step, kept metrics and output of the unit", 496, body)


def recursion():
    body = heading("New forward metric of state 000", "The path from the register back to the register takes one clock")
    for y, name, branch in ((110, "metric 000", "v + q"), (250, "metric 001", "0")):
        body += [text(12, y - 8, name), text(12, y + 20, branch), line(84, y - 12, 112, y - 12, arrow=True),
                 line(84, y + 16, 112, y + 16, arrow=True), *module(114, y - 28, 74, 56, "adder", "11 bits")]
    body += [wire([(188, 110), (352, 110), (352, 155), (384, 155)], True), dot(212, 110),
             wire([(212, 110), (212, 170), (242, 170)], True),
             wire([(188, 250), (352, 250), (352, 205), (384, 205)], True), dot(212, 250),
             wire([(212, 250), (212, 212), (242, 212)], True)]
    body += [rect(244, 144, 90, 92, BG2, width=1.5), text(300, 164, "COMP", "middle", weight_="600"),
             text(252, 176, "P", mono=True), text(252, 218, "Q", mono=True), text(326, 218, "P&lt;Q", "end", mono=True),
             wire([(334, 214), (344, 214), (344, 276), (404, 276), (404, 227)], True), text(412, 272, "selects 1", size=11)]
    body += [mux(386, 130, 40, 100), text(392, 159, "0", mono=True), text(392, 209, "1", mono=True),
             line(426, 180, 478, 180, arrow=True), *register(480, 154, 100, 52, "metric 000"),
             wire([(580, 180), (604, 180), (604, 312), (440, 312)], True),
             text(432, 316, "to the adders of states 000 and 100", "end", size=11)]
    return svg("Two adders, a comparator, a multiplexer and a register", 332, body)


def clocks():
    inputs, ready, out = small_run()
    x0, c, count = 106, 18, len(ready)
    names = ("place offered", "ready", "place read", "e", "place of e")
    body = heading("Two blocks on the pins of the small unit", "Blocks of 7 places, windows of 4, both blocks fresh, a gap in the second")

    def bus(n, low, value, colour):
        return [rect(x0 + c * n, low - 18, c, 18, BG2, colour, 1), text(x0 + c * n + c / 2, low - 5, signed(value), "middle", mono=True, size=10)]
    for n in range(count):
        body.append(text(x0 + c * n + c / 2, 70, str(n), "middle", TEXT3, True, 9))
    for n in range(count + 1):
        body.append(line(x0 + c * n, 78, x0 + c * n, 78 + 34 * len(names), TEXT3, 0.5, "2 4"))
    body.append(text(12, 70, "clock", fill=TEXT3))
    low = [106 + 34 * k for k in range(len(names))]
    for name, y in zip(names, low):
        body.append(text(x0 - 10, y - 5, name, "end"))
    for n, offer in enumerate(inputs):
        if offer:
            body += bus(n, low[0], offer[2], CYAN)
        if out[n]:
            _, e, _, tag = out[n]
            body += bus(n - 5, low[2], tag, TEXT3) + bus(n, low[3], e, GREEN) + bus(n, low[4], tag, GREEN)
    points = []
    for n, v in enumerate(ready):
        points += [(x0 + c * n, low[1] - 18 * v), (x0 + c * (n + 1), low[1] - 18 * v)]
    body.append(path(points, ORANGE, width=2))
    return svg("Offered places, ready and extrinsic values over 29 clocks", 264, body)


def sizes():
    b = bounds(344, 127, 31)
    rows = (("forward metrics", "forward"), ("backward metrics", "backward"), ("paths in the forward step", "forward_step"),
            ("paths in the backward step", "backward_step"), ("sums for the output", "sums"), ("extrinsic value", "extrinsic"))
    body = heading("Largest differences inside the unit", "Values of up to 127 and 31, start value 344")
    left, scale = 206, 0.35

    def x(v):
        return left + scale * v
    for limit, name in ((511, "10 bits"), (1023, "11 bits")):
        body += [line(x(limit), 84, x(limit), 304, ORANGE, 1.6, "5 3"), text(x(limit), 76, f"{name}, {limit:,}", "middle", ORANGE)]
    for k, (name, what) in enumerate(rows):
        y = 92 + 34 * k
        body += [text(left - 10, y + 15, name, "end"), rect(left, y, scale * b[what], 22, GREEN, GREEN, 0),
                 text(x(b[what]) + 8, y + 15, str(b[what]), mono=True, size=11)]
    body.append(line(left, 84, left, 304))
    return svg("Bounds on six kinds of differences beside the largest values of 10 and 11 bits", 320, body)


def cost():
    designs = json.loads((DATA / "gates.json").read_text())["designs"]
    whole = designs["siso_unit"]
    body = heading("What each part costs", "Two-input gates and flip-flops of the unit, memories not included")
    for i, (title, what, left, colour) in enumerate((("gates", "two_input", 130, GREEN), ("flip-flops", "flip_flops", 400, CYAN))):
        total = whole[what]
        parts = [("two metric steps", 2 * designs["metric_step"][what]), ("extrinsic value", designs["extrinsic_value"][what])]
        parts.append(("remainder", total - sum(p[1] for p in parts)))
        body.append(text(left, 74, f"{title}, {total:,} in all", weight_="600"))
        for k, (name, value) in enumerate(parts):
            y, width = 88 + 36 * k, 150 * value / total
            body += [rect(left, y, max(width, 0.8), 22, colour, colour, 0),
                     text(left + width + 8, y + 15, f"{value:,}, {100 * value / total:.1f} %", mono=True, size=11)]
            if i == 0:
                body.append(text(left - 10, y + 15, name, "end"))
    return svg("Gates and flip-flops of the three parts of the unit", 208, body)


def error_rates():
    body = heading("Block error rates after eight iterations", "LTE turbo code with its tail bits, signals +1 and \u22121 in Gaussian noise")
    looks = ((CYAN, "disc", "6 3"), (ORANGE, "open", ""), (GREEN, "square", ""))
    ticks = [(e, f'10<tspan dy="-5" font-size="9">{e}</tspan>'.replace("-3", "\u22123").replace("-2<", "\u22122<").replace("-1<", "\u22121<"))
             for e in (-3, -2, -1)] + [(0, "1")]
    for k, left, right, low, high in ((1024, 70, 320, 0.35, 1.05), (6144, 376, 626, 0.15, 0.65)):
        plot = Axes(low, high, -3.2, 0, left, right, 88, 330)
        points = [p for p in errors() if p[0] == k]
        body.append(text((left + right) / 2, 76, f"k = {k:,}", "middle", weight_="600"))
        body += plot.frame([(p[1], f"{p[1]:.1f}") for p in points], ticks, "Eb/N0 in dB", "block error rate")
        for d, (colour, shape, dash) in enumerate(looks):
            at = [(plot.x(p[1]), plot.y(math.log10(p[2][d] / p[4]))) for p in points]
            body += [path(at, colour, dash), *[mark(x, y, shape, colour) for x, y in at]]
    for x, name, (colour, shape, dash) in zip((60, 250, 420), NAMES, looks):
        label = {"floating point": "floating point", "integers": "integers", "unit": "integers and windows"}[name]
        body += key(x, 394, shape, colour, label, dash)
    return svg("Block error rate over Eb/N0 of three decoders for two block lengths", 410, body)


def loop():
    body = heading("The turbo decoder around the unit", "The unit is a circuit, and the other parts are lines of the C and Python programs")
    body += [*module(20, 96, 130, 60, "channel values", "y, parity, tail"), *module(20, 226, 130, 60, "extrinsic values", "k entries"),
             *module(212, 96, 96, 60, "adder and", "limiter"), rect(390, 96, 130, 90, BG2, GREEN, 2.5),
             text(455, 136, "SISO unit", "middle", weight_="600"), text(455, 154, "k + 40 clocks", "middle"),
             *module(212, 180, 116, 48, "addresses", "in order, permuted")]
    body += [line(150, 112, 210, 112, arrow=True), text(158, 104, "y", mono=True),
             wire([(150, 246), (180, 246), (180, 140), (210, 140)], True), text(188, 252, "e", mono=True),
             line(308, 126, 388, 126, arrow=True), text(340, 118, "v", mono=True),
             wire([(85, 96), (85, 68), (455, 68), (455, 94)], True), text(270, 84, "parity and tail values", "middle", size=11),
             wire([(212, 204), (110, 204)]), dot(110, 204), line(110, 204, 110, 158, arrow=True), line(110, 204, 110, 224, arrow=True),
             wire([(328, 204), (420, 204), (420, 188)], True), text(352, 198, "tag", mono=True)]
    body += [wire([(500, 186), (500, 272), (152, 272)], True), text(420, 264, "tag, the address to write", "middle", size=11),
             wire([(520, 160), (560, 160), (560, 312), (85, 312), (85, 288)], True, GREEN, 2), text(570, 240, "e", mono=True),
             line(520, 116, 584, 116, arrow=True), text(590, 120, "bit", mono=True)]
    return svg("Memories, adder, addresses and the unit in the loop of a turbo decoder", 332, body)


CHARTS = {
    "window": window,
    "sizes": sizes,
    "unit": unit,
    "step": recursion,
    "clocks": clocks,
    "loop": loop,
    "cost": cost,
    "error-rates": error_rates,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default=default_out(), help="folder for the SVG files")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for k, (name, chart) in enumerate(CHARTS.items(), 1):
        with open(os.path.join(out, f"fig-99-{k}-{name}.svg"), "w", encoding="utf-8") as handle:
            handle.write(chart())
        print(f"wrote fig-99-{k}-{name}.svg")


if __name__ == "__main__":
    main()
