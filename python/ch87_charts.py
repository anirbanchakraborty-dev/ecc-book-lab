"""Write the eight figures of chapter 87 of Error Correction Coding as SVG files.

    python3 python/ch87_charts.py
    python3 python/ch87_charts.py --out figures

Every value drawn comes from ch87_survivor_memory_and_high_speed_viterbi.py: the decision bits and the
traceback of the worked run, the order in which the three banks are written and read, the survivors of a run
of the code 5/7 with wrong bits, and the error rates from the counts in data/ch87/. Registers carry a clock
wedge and a multiplexer is a trapezoid. A figure is corrected by fixing that script and running this one
again, never by editing its output. Inside the hub that holds both this repository and the book's website,
the default output folder is the site's figure folder for the book. In a clone of this repository alone it
is a folder named figures in the working directory.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dot, line, rect, svg, text, wire
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch77_charts import module, mux, register
from ch87_survivor_memory_and_high_speed_viterbi import (
    RECEIVED, SMALL, decisions, flipped, hard, merge, read_counts, trace)

STATES = ("00", "01", "10", "11")


def exchange():
    body = heading("Register exchange for the code 5/7", "Depth 5, one row for each state")
    centres = [126 + 80 * s for s in range(4)]
    for x, label in ((95, "2 ticks ago"), (306, "3 ticks ago"), (516, "4 ticks ago")):
        body.append(text(x, 66, label, "middle", fill=TEXT3))
    for s, y in enumerate(centres):
        body += [text(12, y + 4, f"d{STATES[s]}", mono=True), line(38, y, 58, y, arrow=True)]
        for x in (60, 271, 481):
            body += register(x, y - 22, 70, 44, STATES[s])
        body += [mux(212, y - 24, 32, 48), mux(422, y - 24, 32, 48), line(244, y, 269, y, arrow=True),
                 line(454, y, 479, y, arrow=True), line(551, y, 574, y, arrow=True)]
        for x in (228, 438):
            body += [line(x, y - 44, x, y - 21, CYAN, arrow=True), text(x + 6, y - 32, f"d{STATES[s]}", fill=CYAN, mono=True)]
    for left, right in ((130, 210), (341, 420)):
        for a, y in enumerate(centres):
            lane = left + 18 + 13 * a
            ends = [centres[s] + (10 if a % 2 else -10) for s in range(4) if (2 * s + a % 2) % 4 == a]
            reach = [y, *ends]
            body += [line(left, y, lane, y), line(lane, min(reach), lane, max(reach))]
            body += [line(lane, e, right, e, arrow=True) for e in ends]
            body += [dot(lane, v) for v in reach if min(reach) < v < max(reach)]
    body += [mux(576, 90, 34, 312), line(610, 246, 632, 246, arrow=True), text(636, 236, "bit", "end"),
             line(593, 424, 593, 400, CYAN, arrow=True), text(584, 422, "state before the chosen one", "end", CYAN)]
    return svg("Three registers and two multiplexers for each of four states", 436, body)


def run():
    words, _, _ = decisions(SMALL, hard(RECEIVED), start=0)
    states = trace(words, 5, 0, 2, 6)[::-1]
    body = heading("The decisions of the run and the way back", "Code 5/7, each circle holds the bit dropped by a state")
    xs, ys = [100 + 82 * t for t in range(7)], [92 + 46 * s for s in range(4)]
    for s, y in enumerate(ys):
        body.append(text(20, y + 4, f"state {STATES[s]}"))
    for t in range(6, 0, -1):
        x1, y1, x0, y0 = xs[t], ys[states[t]], xs[t - 1], ys[states[t - 1]]
        far = math.hypot(x1 - x0, y1 - y0)
        ux, uy = (x0 - x1) / far, (y0 - y1) / far
        body.append(line(x1 + 14 * ux, y1 + 14 * uy, x0 - 17 * ux, y0 - 17 * uy, GREEN, 2, arrow=True))
    reach = {0}
    for t in range(1, 7):
        reach = {(4 * b + a) >> 1 for a in reach for b in (0, 1)}
        for s, y in enumerate(ys):
            on = states[t] == s
            body.append(f'<circle cx="{xs[t]}" cy="{y}" r="13" fill="{BG2}" stroke="{GREEN if on else TEXT3}" '
                        f'stroke-width="{2 if on else 1}"/>')
            body.append(text(xs[t], y + 4, str(words[t - 1][s]) if s in reach else "-", "middle", mono=True,
                             weight_="600" if on else ""))
    body.append(dot(xs[0], ys[0], GREEN, 5))
    for t in range(7):
        body.append(text(xs[t], 268, "start" if t == 0 else f"tick {t}", "middle", fill=TEXT3))
        if t:
            body.append(text(xs[t], 292, str(states[t] >> 1), "middle", mono=True, weight_="600"))
    body.append(text(20, 292, "bit read"))
    return svg("The traceback follows the stored decision bits from tick 6 to the start", 306, body)


def banks():
    body = heading("Three banks and what each block of ticks does", "Block 3 is written where block 0 is being read")
    for k in range(7):
        x = 78 + 79 * k
        body.append(text(x + 39, 68, f"block {k}", "middle", weight_="600"))
        for b in range(3):
            y = 78 + 94 * b
            body.append(rect(x, y, 79, 94, "none", TEXT3))
            if b == k % 3:
                rising, colour, dash, words = k // 3 % 2 == 0, GREEN, "", [(f"write {k}", GREEN)]
                if k >= 3:
                    words.append((f"decode {k - 3}", ORANGE))
            elif k >= 1 and b == (k - 1) % 3:
                rising, colour, dash, words = (k - 1) // 3 % 2 == 1, CYAN, "3 3", [(f"trace {k - 1}", CYAN)]
            else:
                rising, colour, dash, words = None, TEXT3, "", [(f"keep {k - 2}", TEXT3)] if k >= 2 else []
            body += [text(x + 6, y + 14 + 15 * i, s, fill=c, size=11) for i, (s, c) in enumerate(words)]
            if rising is not None:
                low, high = y + 86, y + 40
                body.append(line(x + 8, low if rising else high, x + 70, high if rising else low, colour, 1.8, dash, True))
                if k >= 3 and b == k % 3:
                    body.append(line(x + 8, (low if rising else high) - 5, x + 62, (high if rising else low) - 5 + (6 if rising else -6),
                                     ORANGE, 1.4, "6 3"))
    for b in range(3):
        body.append(text(14, 128 + 94 * b, f"bank {b}"))
    body += [text(14, 380, "Time runs to the right in each cell, and the address grows upward.", fill=TEXT3)]
    return svg("Seven blocks of ticks on three banks with writing, tracing and decoding", 392, body)


SPAN, SHOWN = 24, 9


def meeting():
    words, _, _ = decisions(SMALL, flipped(1200))
    last = next(t for t in range(200, 1200) if merge(words, t, 2, 150) == SHOWN)
    return words, last


def common():
    words, last = meeting()
    body = heading("The survivors of four states share their past", f"Code 5/7, bits wrong with probability 0.06, ticks {last - SPAN + 1} to {last + 1}")
    xs, ys = [80 + 22 * t for t in range(SPAN + 1)], [90 + 46 * s for s in range(4)]
    for s, y in enumerate(ys):
        body.append(text(16, y + 4, f"state {STATES[s]}", size=11))
        body += [dot(x, y, TEXT3, 1.6) for x in xs]
    drawn = set()
    for s in range(4):
        states = trace(words, last, s, 2, SPAN)
        for h in range(SPAN):
            step = (h, states[h], states[h + 1])
            if step not in drawn:
                drawn.add(step)
                shared = h >= SHOWN
                body.append(line(xs[SPAN - h], ys[states[h]], xs[SPAN - h - 1], ys[states[h + 1]],
                                 GREEN if shared else ORANGE, 2.4 if shared else 1.5))
    x = xs[SPAN - SHOWN]
    body += [line(x, 74, x, 244, TEXT3, 1, "3 3"), text(x - 8, 262, "one path", "end", GREEN),
             text(x + 8, 262, f"four survivors, {SHOWN} ticks", "start", ORANGE)]
    body += [text(xs[0], 286, str(last - SPAN + 1), "middle", mono=True), text(xs[-1], 286, str(last + 1), "middle", mono=True),
             text((xs[0] + xs[-1]) / 2, 286, "tick", "middle", fill=TEXT3)]
    return svg("Survivors traced back from four states meet in one state", 300, body)


def depth():
    plot = Axes(0, 250, -4, -0.7, 74, 620, 74, 340)
    body = heading("Error rate against decision depth", "Generators 171 and 133, 48,000,000 bits for each point")
    body += plot.frame([(v, str(v)) for v in range(0, 251, 50)],
                       [(v, f'10<tspan dy="-5" font-size="9">{v}</tspan>') for v in range(-4, 0)], "Decision depth in ticks", "Bit error rate")
    place = 0
    for file, point, name, colour, shapes in (("depth.txt", 3.0, "rate 1/2, 3 dB", GREEN, ("disc", "ring")),
                                              ("seventh.txt", 5.0, "rate 7/8, 5 dB", ORANGE, ("square", "open"))):
        rows = [r for r in read_counts(file) if r[0] == point]
        whole = next(r for r in rows if r[1] == 0)
        level = plot.y(math.log10(whole[3] / whole[2]))
        body.append(line(plot.x(0), level, plot.x(250), level, colour, 1, "3 3"))
        for i, start in enumerate(("best state", "state 0")):
            points = [(r[1], math.log10(r[3 + 3 * i] / r[2])) for r in rows if r[1] and r[3 + 3 * i] < 0.1 * r[2] and r[1] <= 250]
            body.append(path([(plot.x(x), plot.y(y)) for x, y in points], colour))
            body += [mark(plot.x(x), plot.y(y), shapes[i], colour) for x, y in points if x % 12 == 0]
            body += key(80 + 280 * i, 402 + 20 * place, shapes[i], colour, f"{name}, from {start}")
        place += 1
    return svg("Four curves fall to the error rates of the whole decoders", 436, body)


def window():
    body = heading("Blocks of one stream on four decoders", "Drawn to scale for 64 kept ticks, 36 before and 42 after")
    left, scale = 90, 1.6
    first, size, front, back = 36, 64, 36, 42

    def x(t):
        return left + scale * t

    body.append(text(14, 85, "stream"))
    for k in range(4):
        body += [rect(x(first + size * k), 68, scale * size, 26, BG2), text(x(first + size * k + size / 2), 85, f"block {k + 1}", "middle")]
    for k in range(4):
        y, a = 114 + 42 * k, first + size * k
        body += [text(14, y + 17, f"decoder {k + 1}"), rect(x(a - front), y, scale * front, 26, "none", CYAN, 1.5, dash="3 3"),
                 rect(x(a), y, scale * size, 26, BG2, GREEN, 2), rect(x(a + size), y, scale * back, 26, "none", ORANGE, 1.5, dash="6 3")]
        body += [text(x(a - front / 2), y + 17, str(front), "middle", CYAN, True), text(x(a + size / 2), y + 17, f"keep {size}", "middle", GREEN),
                 text(x(a + size + back / 2), y + 17, str(back), "middle", ORANGE, True)]
    body += key(24, 306, "", CYAN, "metrics settle", "3 3") + key(230, 306, "", GREEN, "bits kept") + key(410, 306, "", ORANGE, "survivors merge", "6 3")
    return svg("Four overlapping windows, each keeping the bits of its middle part", 320, body)


def ahead():
    body = heading("One tick in the loop, or k ticks", "Green is the loop, where a register costs a clock for each pass")
    for y, first, outer, held, inner, note in (
            (78, ("branch metrics", "of one tick"), None, ("one", "matrix"), ("add and select", "over 2 states"), "a new tick at each pass"),
            (216, ("branch metrics", "of k ticks"), ("products of", "matrices"), ("product", "of k ticks"), ("add and select", "over 2 to 64 states"),
             "k new ticks at each pass")):
        body += module(12, y, 112, 50, *first)
        if outer:
            body += [line(124, y + 25, 142, y + 25, arrow=True)] + module(144, y, 92, 50, *outer)
            body += [line(236, y + 25, 254, y + 25, arrow=True), text(190, y + 70, "registers are", "middle", fill=TEXT3),
                     text(190, y + 86, "free here", "middle", fill=TEXT3)]
        else:
            body.append(line(124, y + 25, 254, y + 25, arrow=True))
        body += register(256, y, 84, 50, *held)
        body.append(line(340, y + 25, 360, y + 25, arrow=True))
        body += module(362, y, 140, 50, *inner)
        body.append(line(502, y + 25, 526, y + 25, GREEN, 2, arrow=True))
        body += register(528, y, 80, 50, "path", "metrics")
        body.append(wire([(608, y + 25), (626, y + 25), (626, y + 80), (432, y + 80), (432, y + 52)], True, GREEN, 2))
        body.append(text(530, y + 98, note, "middle", fill=GREEN))
    return svg("Look-ahead moves the work of k ticks out of the loop", 330, body)


def digits():
    body = heading("Digits that leave at their own clocks", "One tick to a row, the most significant digit on the left")
    xs, ys = [98 + 138 * p for p in range(4)], [84 + 92 * n for n in range(3)]
    for p, x in enumerate(xs):
        body.append(text(x + 46, 70, f"digit {p}", "middle", fill=TEXT3))
    for n, y in enumerate(ys):
        body.append(text(16, y + 26, f"tick {n}"))
        for p, x in enumerate(xs):
            body += module(x, y, 92, 42, f"clock {2 * n + p}")
            if p < 3:
                body += [line(x + 92, y + 21, x + 136, y + 21, ORANGE, 1.6, arrow=True), text(x + 113, y + 14, "1", "middle", ORANGE, True)]
            if n < 2:
                body += [line(x + 30, y + 42, x + 30, y + 90, CYAN, 1.6, arrow=True), text(x + 20, y + 72, "2", "middle", CYAN, True)]
                if p < 3:
                    body += [wire([(xs[p + 1] + 12, y + 42), (xs[p + 1] + 12, y + 62), (x + 70, y + 62), (x + 70, y + 90)], True, GREEN, 1.6),
                             text(x + 113, y + 76, "1", "middle", GREEN, True)]
    body += key(20, 352, "", CYAN, "a digit to its own place")
    body += key(230, 352, "", GREEN, "a digit to the place above")
    body += key(440, 352, "", ORANGE, "the flag of two sums")
    return svg("Three ticks of four digits, with the clock at which each digit is made", 366, body)


CHARTS = {"register-exchange": exchange, "traceback-run": run, "three-banks": banks, "survivors-merge": common,
          "error-against-depth": depth, "parallel-windows": window, "look-ahead": ahead, "digit-clocks": digits}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", default=default_out(), help="output folder")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for k, (name, chart) in enumerate(CHARTS.items(), 1):
        file = os.path.join(out, f"fig-87-{k}-{name}.svg")
        with open(file, "w", encoding="utf-8") as handle:
            handle.write(chart())
        print(f"wrote fig-87-{k}-{name}.svg")


if __name__ == "__main__":
    main()
