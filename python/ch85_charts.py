"""Draw the figures of chapter 85 of Error Correction Coding, "Sequential and Threshold Decoding".

    python3 python/ch85_charts.py                # writes into the site's public/ folder
    python3 python/ch85_charts.py --out figures  # writes somewhere else

Every bit, path value, vote position and rate that is drawn is computed with the functions of the number
script or here from the formula in the text, and the simulated points come from the counts in data/ch85/.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dff, dot, line, rect, sub, svg, text, wire, xor_left, xor_right
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch85_sequential_and_threshold_decoding import (
    LEVELS, RECEIVED, SMALL, SYSTEMATIC, TAPS, VALUES, crossover, cutoff_hard, cutoff_soft, digits,
    ended_word, exponent, records, running, stack_decode, step)


def code_tree():
    record = []
    answer, _, _ = stack_decode(SMALL, RECEIVED, VALUES, record)
    values = {p: v for stack in record for v, p in stack}
    best = answer + (0, 0)
    body = heading("The code tree and the paths that the search enters", "a branch up is message bit 0, a branch down is message bit 1", 720)

    def at(p):
        head_, spread = p[:4], 2 ** (4 - min(len(p), 4))
        first = int(digits(head_) or "0", 2) * spread
        return 50 + 104 * len(p), 104 + 22 * (first + (spread - 1) / 2)

    states = {(): 0}
    prefixes = [()]
    for p in prefixes:
        if len(p) < 4:
            options = (0, 1)
        elif p == best[: len(p)] and len(p) < 6:
            options = (0,)
        else:
            options = ()
        for bit in options:
            a, b, states[p + (bit,)] = step(SMALL, states[p], bit)
            q = p + (bit,)
            prefixes.append(q)
            (x0, y0), (x1, y1) = at(p), at(q)
            chosen, entered = q == best[: len(q)], q in values
            colour, width = (GREEN, 2.4) if chosen else ("currentColor", 1.3) if entered else (TEXT3, 0.6)
            body.append(line(x0, y0, x1, y1, colour, width))
            if entered:
                xm, ym = (x0 + x1) / 2 - 2, (y0 + y1) / 2
                body.append(text(xm, ym + (13 if bit and len(p) < 4 else -5), f"{a}{b}", "end", TEXT3, True, 10))
    for p, v in values.items():
        x, y = at(p)
        body.append(dot(x, y, GREEN if p == best[: len(p)] else "currentColor", 3.5))
        below = p and p[-1] == 1 and len(p) < 5
        body.append(text(x, y + (17 if below else -8), str(v), "middle", mono=True, size=11, weight_="600"))
    for t in range(6):
        body.append(text(102 + 104 * t, 80, digits(RECEIVED[2 * t : 2 * t + 2]), "middle", mono=True, size=12, weight_="600"))
    body.append(text(24, 80, "received", size=11, fill=TEXT3))
    return svg("The code tree of the small code with the paths that the stack algorithm enters", 460, body, 720)


def path_values():
    ax = Axes(0, 6, -20, 1, left=70, right=600, top=84, bottom=330)
    body = heading("The value of a path along the received word", "the right path stays near zero and the wrong path falls")
    body += ax.frame([(t, str(t)) for t in range(7)], [(v, str(v)) for v in range(-20, 1, 5)], "branches in the path", "value of the path")
    for message, colour, shape in (((1, 0, 1, 1), GREEN, "disc"), ((0, 0, 0, 0), ORANGE, "square")):
        values = [0] + running(ended_word(SMALL, message), RECEIVED, VALUES)
        spots = [(ax.x(t), ax.y(v)) for t, v in enumerate(values)]
        body.append(path(spots, colour, width=2))
        body += [mark(x, y, shape, colour) for x, y in spots[1:]]
    body += key(100, 290, "disc", GREEN, "path of 1011 and its tail")
    body += key(100, 310, "square", ORANGE, "path of 0000 and its tail")
    return svg("Values of two paths of the small code against the number of branches", 380, body)


def lowest_value():
    ax = Axes(0, 8, -10, 2, left=70, right=600, top=84, bottom=330)
    y = tuple(int(c) for c in "0001010001000000")
    body = heading("Why the search returns the wrong one of two paths", "received word 00 01 01 00 01 00 00 00, systematic code with memory 4")
    body += ax.frame([(t, str(t)) for t in range(9)], [(v, str(v)) for v in range(-10, 3, 2)], "branches in the path", "value of the path")
    for message, colour, shape in (((1, 0, 0, 0), ORANGE, "square"), ((0, 1, 0, 1), GREEN, "disc")):
        values = [0] + running(ended_word(SYSTEMATIC, message), y, VALUES)
        spots = [(ax.x(t), ax.y(v)) for t, v in enumerate(values)]
        body.append(path(spots, colour, width=2))
        body += [mark(a, b, shape, colour) for a, b in spots[1:]]
    body += key(330, 302, "disc", GREEN, "returned, message 0101")
    body += key(330, 318, "square", ORANGE, "nearest word, message 1000")
    return svg("Values of the nearest path and of the returned path for one received word", 380, body)


def work_tail():
    ax = Axes(math.log10(300), 5, -6, 0, left=80, right=600, top=84, bottom=350)
    body = heading("How often a word needs more than N steps", "memory 31, 256 message bits and 31 tail bits, limit of 100,000 steps")
    xs = [(math.log10(v), f"{v:,}") for v in (300, 1000, 3000, 10000, 30000, 100000)]
    ys = [(-k, "1" if k == 0 else f"0.{'0' * (k - 1)}1") for k in range(7)]
    body += ax.frame(xs, ys, "N, steps", "share of words")
    series = ((0.06, ORANGE, "triangle"), (0.045, CYAN, "square"), (0.03, GREEN, "disc"))
    rows = {float(row[0]): [int(x) for x in row[1:]] for row in records("work.txt")}
    for i, (p, colour, shape) in enumerate(series):
        frames, over = rows[p][0], rows[p][6:]
        rho = exponent(p)
        anchor = math.log10(over[LEVELS.index(5000)] / frames)
        guide = [(ax.x(math.log10(n)), ax.y(anchor - rho * math.log10(n / 5000))) for n in (1500, 100000)]
        body.append(path(guide, TEXT3, "4 3", 1.4))
        body += [mark(ax.x(math.log10(n)), ax.y(math.log10(c / frames)), shape, colour) for n, c in zip(LEVELS, over)]
        body += key(100, 270 + 13.5 * i, shape, colour, f"crossover {p}, line of slope -{rho:.2f}")
    return svg("Share of simulated words that need more than N steps, on logarithmic scales", 400, body)


def capacity_hard(p):
    return 1 + p * math.log2(p) + (1 - p) * math.log2(1 - p) if 0 < p < 1 else 1.0


def capacity_soft(ratio):
    """Two-level input at +-1 with noise variance 1 / (2 ratio), by the trapezoidal rule."""
    sigma = math.sqrt(1 / (2 * ratio))
    total, n = 0.0, 4000
    for i in range(n + 1):
        z = -8 + 16 * i / n
        y = 1 + sigma * z
        exponent_ = -2 * y / sigma**2
        loss = math.log2(1 + math.exp(exponent_)) if exponent_ < 700 else exponent_ / math.log(2)
        total += loss * math.exp(-z * z / 2) / math.sqrt(2 * math.pi) * (16 / n) * (0.5 if i in (0, n) else 1)
    return 1 - total


def cutoff_curves():
    ax = Axes(-2, 7, 0.2, 1, left=70, right=610, top=84, bottom=350)
    body = heading("Capacity and cutoff rate", "two-level input with Gaussian noise, energy per message bit at rate one half")
    body += ax.frame([(v, str(v)) for v in range(-2, 8)], [(v / 10, f"0.{v}" if v < 10 else "1") for v in range(2, 11, 2)], "energy per message bit over noise density, dB", "message bits per sent bit")
    body.append(line(ax.x(-2), ax.y(0.5), ax.x(7), ax.y(0.5), "currentColor", 1))
    grid = [-2 + 0.1 * i for i in range(91)]
    ratio = lambda d: 0.5 * 10 ** (d / 10)
    curves = ((lambda d: capacity_soft(ratio(d)), GREEN, "", "disc", "capacity, soft values", 0.19),
              (lambda d: capacity_hard(crossover(ratio(d))), CYAN, "", "square", "capacity, hard decisions", 1.77),
              (lambda d: cutoff_soft(ratio(d)), GREEN, "4 3", "ring", "cutoff rate, soft values", 2.46),
              (lambda d: cutoff_hard(crossover(ratio(d))), CYAN, "4 3", "open", "cutoff rate, hard decisions", 4.59))
    for i, (f, colour, dash, shape, label, crossing) in enumerate(curves):
        assert abs(f(crossing) - 0.5) < 0.002, (label, f(crossing))
        body.append(path([(ax.x(d), ax.y(f(d))) for d in grid if f(d) >= 0.2], colour, dash, 2))
        body.append(mark(ax.x(crossing), ax.y(0.5), shape, colour))
        body.append(text(ax.x(crossing), ax.y(0.5) + (18 if i > 1 else -10), f"{crossing}", "start" if i > 1 else "end", mono=True, size=11))
        body += key(90, 108 + 20 * i, shape, colour, label)
    return svg("Capacity and cutoff rate against the signal-to-noise ratio, for soft values and hard decisions", 400, body)


def threshold_decoder():
    body = heading("Threshold decoder with syndrome feedback", "taps 0, 1, 4 and 6, one message bit decided at every clock tick", 760)
    # The message register and the taps that repeat the encoder.
    top, xs = 88, [130 + 84 * i for i in range(6)]
    level = top + 12
    body.append(text(12, level - 8, "received message bit", size=11))
    body.append(wire([(12, level), (xs[0], level)]))
    for i, x in enumerate(xs):
        body += dff(x, top)
        if i:
            body.append(wire([(xs[i - 1] + 44, level), (x, level)]))
    row = 186
    # The chain of gates runs to the left, from the tap at delay 6 to the tap at delay 0.
    gates = (404, 158, 74)
    taps = (xs[3] + 64, xs[0] + 64, 116)
    last = xs[5] + 64
    body.append(wire([(xs[5] + 44, level), (672, level)]))
    body.append(wire([(last, level), (last, row + 8), (gates[0] + 21, row + 8)]))
    body.append(dot(last, level))
    for i, (cx, tap) in enumerate(zip(gates, taps)):
        body.append(wire([(tap, level), (tap, row - 8), (cx + 21, row - 8)]))
        body.append(dot(tap, level))
        body += xor_left(cx, row)
        if i:
            body.append(wire([(gates[i - 1] - 20, row), (cx + 34, row), (cx + 34, row + 8), (cx + 21, row + 8)]))
    # The received parity turns the repeated parity into the syndrome.
    low = 278
    body.append(wire([(gates[2] - 20, row), (30, row), (30, low - 8), (53, low - 8)]))
    body.append(wire([(12, low + 8), (53, low + 8)]))
    body.append(text(12, low + 26, "received parity bit", size=11))
    body += xor_right(74, low)
    # The syndrome register, with a gate for the feedback in front of stages 1, 3 and 6.
    feedback = (142, 334, 582)
    stages = (174, 238, 366, 430, 494, 614)
    body.append(wire([(94, low), (feedback[0] - 18, low)]))
    links = ((feedback[0] + 20, stages[0]), (stages[0] + 44, stages[1]), (stages[1] + 44, feedback[1] - 18),
             (feedback[1] + 20, stages[2]), (stages[2] + 44, stages[3]), (stages[3] + 44, stages[4]),
             (stages[4] + 44, feedback[2] - 18), (feedback[2] + 20, stages[5]))
    body += [wire([(a, low), (b, low)]) for a, b in links]
    for x in stages:
        body += dff(x, low - 12)
    bus = 222
    # The taps of the syndrome, the vote and the feedback line.
    vote_x, vote_y = 676, 350
    tapped = (107, stages[1] + 54, stages[4] + 50, stages[5] + 50)
    names = (sub("s", "t"), sub("s", "t-2"), sub("s", "t-5"), sub("s", "t-6"))
    body.append(wire([(stages[5] + 44, low), (tapped[3], low)]))
    for i, x in enumerate(tapped):
        y = vote_y + 50 - 13 * i
        body.append(wire([(x, low), (x, y), (vote_x, y)], stroke=GREEN, width=1.8))
        if i < 3:
            body.append(dot(x, low, GREEN, 3))
        body.append(text(x - 6 if i == 3 else x + 6, low + 62, names[i], "end" if i == 3 else "start", mono=True, size=11))
    body.append(rect(vote_x, vote_y, 48, 62, BG2, GREEN, 1.8))
    body.append(text(vote_x + 24, vote_y + 35, "&gt; n/2", "middle", mono=True, size=11))
    out = vote_x + 48
    body.append(wire([(out, vote_y + 31), (746, vote_y + 31), (746, bus), (feedback[0] - 30, bus), (feedback[0] - 30, low - 8), (feedback[0] - 21, low - 8)], stroke=ORANGE, width=1.8))
    for cx in feedback[1:]:
        body.append(wire([(cx - 30, bus), (cx - 30, low - 8), (cx - 21, low - 8)], stroke=ORANGE, width=1.8))
        body.append(dot(cx - 30, bus, ORANGE, 3))
    for cx in feedback:
        body += xor_right(cx, low - 4)
    # The last gate corrects the message bit that leaves the register.
    body.append(wire([(646, bus), (646, level + 16), (672, level + 16)], stroke=ORANGE, width=1.8))
    body.append(dot(646, bus, ORANGE, 3))
    body += xor_right(693, level + 8)
    body.append(wire([(713, level + 8), (750, level + 8)], arrow=True))
    body.append(text(750, level - 18, "decided bit", "end", size=11))
    return svg("Circuit of a threshold decoder with syndrome feedback for the taps 0, 1, 4 and 6", 430, body, 760)


def spread_bursts():
    spread, ticks, decided = 2, 16, 1
    taps = [spread * a for a in TAPS]
    used = {(1, decided + a) for a in taps} | {(0, decided + a - b) for a in taps for b in taps if a >= b}
    cell, left, tops = 34, 92, (92, 130)
    hit = {(i % 2, i // 2) for i in list(range(4)) + list(range(28, 32))}
    body = heading("Two bursts that one vote does not see together", "taps 0, 2, 8 and 12, bursts of 4 bits, 24 clean bits between them", 660)
    for r, name in enumerate(("message", "parity")):
        body.append(text(left - 8, tops[r] + 21, name, "end"))
        for t in range(ticks):
            bad, vote = (r, t) in hit, (r, t) in used
            body.append(rect(left + cell * t + 2, tops[r], cell - 4, 32, BG2 if vote else "none", GREEN if vote else TEXT3, 2.4 if vote else 0.8))
            if bad:
                body.append(text(left + cell * t + cell / 2, tops[r] + 21, "X", "middle", ORANGE, True, 14, "600"))
    for t in range(ticks):
        body.append(text(left + cell * (t + 0.5), 82, str(t), "middle", TEXT3, True, 11))
        body.append(text(left + cell * (t + 0.5), 180, "even" if t % 2 == 0 else "odd", "middle", TEXT3 if t % 2 == 0 else "", size=10))
    body.append(text(left - 8, 82, "tick", "end", TEXT3, size=11))
    body.append(text(left - 8, 180, "class", "end", TEXT3, size=11))
    body += [rect(left, 202, 18, 16, BG2, GREEN, 2.4), text(left + 26, 215, "bit in a check of the vote on message bit 1")]
    body += [text(left + 370, 215, "X", "start", ORANGE, True, 14, "600"), text(left + 386, 215, "bit inside a burst")]
    return svg("Two bursts and the received bits that one vote of the spread code uses", 236, body, 660)


CHARTS = {
    "fig-85-1-code-tree": code_tree,
    "fig-85-2-path-values": path_values,
    "fig-85-3-lowest-value": lowest_value,
    "fig-85-4-work-tail": work_tail,
    "fig-85-5-cutoff-rate": cutoff_curves,
    "fig-85-6-threshold-decoder": threshold_decoder,
    "fig-85-7-spread-bursts": spread_bursts,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", default=default_out(), help="folder for the SVG files")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name + ".svg"), "w", encoding="utf-8") as f:
            f.write(draw())
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
