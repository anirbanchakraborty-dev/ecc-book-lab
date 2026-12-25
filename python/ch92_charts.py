"""Draw the figures of chapter 92 of Error Correction Coding, "Log-MAP, Max-Log-MAP and SOVA".

    python3 python/ch92_charts.py                # writes into the site's public/ folder
    python3 python/ch92_charts.py --out figures  # writes somewhere else

Every metric and curve that is drawn is computed with the functions of the number script, and the
simulated points come from the records in data/ch92/.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dot, line, rect, svg, text, wire
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch77_charts import module, mux
from ch81_charts import STATES
from ch83_the_viterbi_algorithm import NAMES, paired
from ch91_bcjr_and_map_decoding import RECEIVED, recursive
from ch92_log_map_max_log_map_and_sova import (
    FOUR, POINTS, UNIT, WEAK, best_factors, bins, constant, correction, entries, errors, hard, looked_up, passes,
    ratio_of, star)

WIDE = 740


def opened():
    """The four logarithms on a scale, and the sums on a scale one hundred times finer."""
    names = ("000", "001", "010", "011")
    body = heading("Four logarithms and the logarithm of the sum", "The words of messages 000 to 011")
    x = lambda v: 60 + (v - 6) * 54
    body += [line(40, 100, 606, 100)]
    body += [part for v in range(6, 17, 2) for part in (line(x(v), 100, x(v), 105), text(x(v), 121, str(v), "middle"))]
    for name, d in zip(names, FOUR):
        v = d * UNIT
        body += [mark(x(v), 100, "disc", CYAN), text(x(v), 86, f"{v:.3f}", "middle", mono=True),
                 text(x(v), 68, name, "middle", mono=True, fill=TEXT3)]
    total = d = 7 * UNIT
    for other in (6, 4, 3):
        total = star(total, other * UNIT)
    table, short = entries(8, 0.5, 16), 7 * UNIT
    for other in (6, 4, 3):
        short += looked_up(short - other * UNIT, table, 0.5)
    z = lambda v: 60 + (v - 15.36) * 3400
    body += [text(16, 162, "The end of the scale, enlarged", weight_="600"), line(40, 226, 606, 226)]
    body += [part for i in range(5) for v in (15.36 + 0.04 * i,)
             for part in (line(z(v), 226, z(v), 231), text(z(v), 247, f"{v:.2f}", "middle"))]
    for v, shape, colour, label in ((d, "disc", CYAN, "largest alone"), (total, "square", GREEN, "exact"),
                                    (short, "tri", ORANGE, "by table")):
        body += [mark(z(v), 226, shape, colour), text(z(v), 210, f"{v:.3f}", "middle", mono=True),
                 text(z(v), 192, label, "middle")]
    return svg("Four logarithms and the logarithm of the sum of their numbers", 262, body)


def corrected():
    axes = Axes(0, 5, 0, 0.8, top=78, bottom=320)
    body = heading("The correction and two ways to store it", "Added to the larger of two numbers")
    body += axes.frame([(v, str(v)) for v in range(6)], [(v / 10, f"{v / 10:.1f}") for v in range(0, 9, 2)],
                       "difference d of the two numbers", "correction")
    table = entries(8, 0.5, 16)
    steps = []
    for i in range(10):
        value = looked_up(0.5 * i, table, 0.5)
        steps += [(axes.x(0.5 * i), axes.y(value)), (axes.x(0.5 * (i + 1)), axes.y(value))]
    flat = [(axes.x(d), axes.y(v)) for d, v in ((0, constant(0)), (1.5, constant(1.5)), (1.5, 0), (5, 0))]
    body.append(path(flat, ORANGE, "6 4"))
    body.append(path(steps, CYAN))
    body.append(path([(axes.x(i / 50), axes.y(correction(i / 50))) for i in range(251)], GREEN, "", 2.2))
    body.append(rect(350, 88, 256, 70, BG2, rx=3, stroke=BG2))
    for y, colour, dash, label in ((104, GREEN, "", "exact, ln(1 + exp(-d))"), (126, CYAN, "", "table of eight entries"),
                                   (148, ORANGE, "6 4", "constant 0.5 up to d = 1.5")):
        body += key(360, y, "", colour, label, dash)
    return svg("The correction as a curve, as a table and as one constant", 374, body)


def operation():
    """One max-star operation as blocks: the larger number on top, the correction below."""
    body = heading("One max-star operation", "The lower path is what max-log-MAP leaves out")
    body += [text(16, 104, "a", mono=True), text(16, 164, "b", mono=True)]
    body += [line(28, 100, 246, 100, arrow=True), line(28, 160, 246, 160, arrow=True)]
    body += [mux(248, 80, 40, 100), text(254, 104, "0", mono=True), text(254, 164, "1", mono=True)]
    body += [dot(60, 100), dot(84, 160), dot(108, 100), dot(132, 160)]
    body += [rect(150, 200, 78, 62, BG2, width=1.5), text(189, 216, "COMP", "middle", weight_="600"),
             text(156, 232, "P", mono=True), text(156, 252, "Q", mono=True), text(222, 242, "P&lt;Q", "end", mono=True)]
    body += [wire([(108, 100), (108, 228), (148, 228)], True), wire([(132, 160), (132, 248), (148, 248)], True),
             wire([(228, 238), (268, 238), (268, 177)], True)]
    body += [wire([(60, 100), (60, 306), (148, 306)], True), wire([(84, 160), (84, 326), (148, 326)], True)]
    body += module(150, 292, 118, 48, "absolute", "difference")
    body += [line(268, 316, 326, 316, arrow=True), text(297, 308, "d", "middle", mono=True)]
    body += module(328, 292, 108, 48, "table", "ln(1 + exp(-d))")
    body += [wire([(436, 316), (470, 316), (470, 150), (498, 150)], True)]
    body += [line(288, 130, 498, 130, arrow=True), text(380, 122, "max(a, b)", "middle", mono=True)]
    body += module(500, 112, 66, 56, "adder")
    body += [line(566, 140, 588, 140, arrow=True), text(592, 144, "max*", mono=True)]
    return svg("One max-star operation drawn as blocks", 360, body)


def grid(title, note, received):
    left, step, top, gap = 112, 118, 122, 60
    place = lambda t, s: (left + step * t, top + gap * STATES.index(s))
    body = heading(title, note, WIDE)
    body += [text(22, 92, "state", fill=TEXT3)]
    body += [text(28, place(0, s)[1] + 4, NAMES[s], mono=True) for s in STATES]
    body += [text(left + step * (t + 0.5), 92, pair, "middle", mono=True, size=13)
             for t, pair in enumerate(paired(received).split())]
    body += [text(left + step * (t + 0.5), 72, "read", "middle", fill=TEXT3, size=11) for t in range(5)]
    body += [text(left + step * t, 340, f"tick {t}", "middle", fill=TEXT3) for t in range(6)]
    return place, body


def route(message):
    """The states of the path of a three-bit message, start and tail included."""
    states = [0]
    for t, rows in enumerate(recursive(3)):
        states += [b for a, b, u, _, _ in rows if a == states[-1] and (t > 2 or u == message[t])]
    return states


def both_passes():
    forward, backward, _ = passes(recursive(3), 3, hard(RECEIVED), max)
    place, body = grid("Two passes with a maximum", "In each state the best agreements before it and after it", RECEIVED)
    best, other = route((1, 0, 1)), route((0, 0, 0))
    for t, rows in enumerate(recursive(3)):
        for a, b, u, x, y in rows:
            p, q = place(t, a), place(t + 1, b)
            chosen = (best[t], best[t + 1]) == (a, b)
            second = (other[t], other[t + 1]) == (a, b)
            colour, width = (GREEN, 2.8) if chosen else (ORANGE, 2.8) if second else (TEXT3, 0.9)
            body.append(line(p[0] + 30, p[1], q[0] - 30, q[1], colour, width, "" if u else "5 4"))
    for t in range(6):
        for s in forward[t]:
            x, y = place(t, s)
            body += [rect(x - 30, y - 13, 60, 26, BG2, rx=12),
                     text(x, y + 4, f"{forward[t][s]} + {backward[t][s]}", "middle", mono=True, size=11)]
    x = 40
    for label, colour, width, dash in (("message 101, 8", GREEN, 2.8, ""), ("message 000, 7", ORANGE, 2.8, ""),
                                       ("input bit 0", TEXT3, 1.2, "5 4"), ("input bit 1", TEXT3, 1.2, "")):
        body += [line(x, 368, x + 30, 368, colour, width, dash), text(x + 38, 372, label)]
        x += 72 + 7 * len(label) + 16
    return svg("Best metrics before and after each state of the small trellis", 390, body, WIDE)


def two_merges():
    """The three paths that decide the first bit's reliability on the second received word."""
    place, body = grid("Two merges that decide the first bit", "Agreements on each path, up to the state",
                       WEAK)
    for t, rows in enumerate(recursive(3)):
        for a, b, *_ in rows:
            p, q = place(t, a), place(t + 1, b)
            body.append(line(p[0], p[1], q[0], q[1], TEXT3, 0.6))
    forward, _, _ = passes(recursive(3), 3, hard(WEAK), max)
    for message, colour, dash, shift in (((1, 0, 0), ORANGE, "3 3", 3), ((0, 0, 1), CYAN, "6 4", -3), ((0, 0, 0), GREEN, "", 0)):
        states = route(message)
        for t in range(5):
            if message == (1, 0, 0) and t > 2 or message == (0, 0, 1) and t < 2:
                continue
            p, q = place(t, states[t]), place(t + 1, states[t + 1])
            body.append(line(p[0], p[1], q[0], q[1], colour, 2.8, dash))
    for t in range(6):
        for s in forward[t]:
            x, y = place(t, s)
            body.append(f'<circle cx="{x}" cy="{y}" r="5" fill="{BG2}" stroke="currentColor" stroke-width="1.2"/>')
    a, b = place(3, 2), place(5, 0)
    body += [rect(a[0] + 14, a[1] - 34, 118, 24, BG2, rx=3), text(a[0] + 73, a[1] - 18, "4 over 3, by 1", "middle", size=11)]
    body += [rect(b[0] - 62, b[1] + 74, 96, 24, BG2, rx=3), text(b[0] - 14, b[1] + 90, "8 over 7, by 1", "middle", size=11)]
    x = 24
    for label, colour, dash in (("kept to the end, 000", GREEN, ""), ("dropped at tick 5, 001", CYAN, "6 4"),
                                ("dropped at tick 3, 100", ORANGE, "3 3")):
        body += [line(x, 368, x + 30, 368, colour, 2.8, dash), text(x + 38, 372, label)]
        x += 56 + 7 * len(label) + 26
    return svg("Three paths and two merges on the small trellis", 390, body, WIDE)


def ratios():
    table = errors()
    axes = Axes(-0.15, 4.15, 1.0, 1.25, top=84, bottom=330)
    body = heading("Wrong bits compared with log-MAP", "1,000 random bits and two tail ticks, on the same noise")
    body += axes.frame([(p, str(p)) for p in POINTS], [(1 + i / 20, f"{1 + i / 20:.2f}") for i in range(6)],
                       "Eb/N0 in decibels, tail included", "wrong bits over those of log-MAP")
    for name, shape, colour, dash in (("half", "tri", TEXT3, "6 4"), ("max", "disc", ORANGE, ""), ("double", "open", CYAN, "3 3"),
                                      ("constant", "square", CYAN, ""), ("table", "ring", GREEN, "")):
        points = [(axes.x(p), axes.y(ratio_of(table[p, name], table[p, "log"])[0])) for p in POINTS]
        body.append(path(points, colour, dash))
        body += [mark(x, y, shape, colour) for x, y in points]
    body.append(rect(408, 88, 210, 100, BG2, rx=3, stroke=BG2))
    for i, (shape, colour, dash, label) in enumerate((
            ("tri", TEXT3, "6 4", "log-MAP, half the scale"), ("disc", ORANGE, "", "max-log-MAP and SOVA"),
            ("open", CYAN, "3 3", "log-MAP, twice the scale"), ("square", CYAN, "", "constant correction"),
            ("ring", GREEN, "", "table of eight entries"))):
        body += key(416, 104 + 19 * i, shape, colour, label, dash)
    return svg("Wrong bits of five decoders divided by those of log-MAP", 384, body)


def calibrated():
    table = bins()
    axes = Axes(0, 9, -4.2, 0, top=84, bottom=340)
    body = heading("Share of extrinsic values with the wrong sign", "At 0 dB, in bins of width 1")
    body += axes.frame([(v, str(v)) for v in range(10)],
                       [(-e, f'10<tspan dy="-5" font-size="9">{-e}</tspan>' if e else "1") for e in range(5)],
                       "magnitude of the extrinsic value", "share in the bin")
    stated = [(axes.x(i + 0.5), axes.y(math.log10(table[0, "log", i][2] / table[0, "log", i][0]))) for i in range(9)]
    body.append(path(stated, "currentColor", "6 4"))
    for name, shape, colour in (("sova1", "tri", CYAN), ("max", "disc", ORANGE), ("log", "ring", GREEN)):
        points = [(axes.x(i + 0.5), axes.y(math.log10(table[0, name, i][1] / table[0, name, i][0]))) for i in range(9)]
        if name != "log":
            body.append(path(points, colour))
        body += [mark(x, y, shape, colour) for x, y in points]
    body.append(rect(430, 95, 176, 88, BG2, rx=3, stroke=BG2))
    for y, shape, colour, dash, label in ((110, "tri", CYAN, "", "SOVA, first rule"), (131, "disc", ORANGE, "", "max-log-MAP"),
                                          (152, "", "currentColor", "6 4", "stated share")):
        body += key(440, y, shape, colour, label, dash)
    body += [mark(453, 169, "ring", GREEN), text(473, 173, "log-MAP")]
    return svg("Stated and observed shares of wrong signs of three decoders", 394, body)


def factors():
    table = best_factors()
    axes = Axes(-0.15, 4.15, 0.6, 1.1, top=84, bottom=310)
    body = heading("The factor with the smallest average loss", "For the extrinsic values, found anew at each point")
    body += axes.frame([(p, str(p)) for p in POINTS], [(v / 10, f"{v / 10:.1f}") for v in range(6, 12)],
                       "Eb/N0 in decibels, tail included", "factor")
    for name, shape, colour, dash in (("log", "ring", GREEN, "6 4"), ("max", "disc", ORANGE, ""), ("sova1", "tri", CYAN, "")):
        points = [(axes.x(p), axes.y(table[p, name][0])) for p in POINTS]
        body.append(path(points, colour, dash))
        body += [mark(x, y, shape, colour) for x, y in points]
    body.append(rect(430, 223, 176, 66, BG2, rx=3, stroke=BG2))
    for y, shape, colour, dash, label in ((238, "ring", GREEN, "6 4", "log-MAP"), (259, "disc", ORANGE, "", "max-log-MAP"),
                                          (280, "tri", CYAN, "", "SOVA, first rule")):
        body += key(440, y, shape, colour, label, dash)
    return svg("The best factor for three decoders at five noise levels", 364, body)


CHARTS = {
    "fig-92-1-four-logarithms.svg": opened,
    "fig-92-2-correction.svg": corrected,
    "fig-92-3-max-star.svg": operation,
    "fig-92-4-two-passes.svg": both_passes,
    "fig-92-5-two-merges.svg": two_merges,
    "fig-92-6-wrong-bits.svg": ratios,
    "fig-92-7-stated-and-observed.svg": calibrated,
    "fig-92-8-factor.svg": factors,
}


def main():
    parser = argparse.ArgumentParser(description="Draw the figures of chapter 92.")
    parser.add_argument("--out", default=default_out(), help="the folder to write into")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        body = draw()
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(body)
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
