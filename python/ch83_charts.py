"""Draw the figures of chapter 83 of Error Correction Coding, "The Viterbi Algorithm".

    python3 python/ch83_charts.py                # writes into the site's public/ folder
    python3 python/ch83_charts.py --out figures  # writes somewhere else

Every metric, survivor, probability and curve that is drawn is computed with the functions of the
number script, and the simulated points come from the counts in data/ch83/.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, line, rect, svg, text
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch81_charts import STATES, ZERO
from ch81_convolutional_encoders_and_trellises import first_returns, tick
from ch82_distance_and_catastrophic_encoders import q_function
from ch83_the_viterbi_algorithm import (
    NAMES, SENT, SEVEN, SMALL, SOFT, TOP, bounds, encode, exact, flipped, interval, limits, messages,
    paired, price, pulses, records, snr, trace, viterbi)

RECEIVED = flipped(encode(SENT, SMALL), (1, 8))
R = 13


def node(x, y, label="", colour="currentColor", bold=False):
    out = [f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{R}" fill="{BG2}" stroke="{colour}"'
           f' stroke-width="{2.4 if bold else 1.2}"/>']
    if label != "":
        out.append(text(x, y + 4, str(label), "middle", mono=True, weight_="600" if bold else ""))
    return out


def edge(p, q, colour="currentColor", width=1.2, dash=""):
    """A branch between two nodes, from rim to rim."""
    d = math.dist(p, q)
    ux, uy = (q[0] - p[0]) / d, (q[1] - p[1]) / d
    return line(p[0] + R * ux, p[1] + R * uy, q[0] - R * ux, q[1] - R * uy, colour, width, dash)


def grid(t, state, left=86, step=88, top=112, gap=66):
    return left + step * t, top + gap * STATES.index(state)


def frame(title, note, word):
    body = heading(title, note)
    body += [text(18, grid(0, s)[1] + 4, NAMES[s], mono=True) for s in STATES]
    body.append(text(18, 84, "state", fill=TEXT3))
    body += [text(grid(t, 0)[0] + 44, 84, pair, "middle", mono=True, size=13)
             for t, pair in enumerate(paired(word).split())]
    body += [text(grid(t, 0)[0], 356, f"time {t}" if t == 0 else str(t), "middle", fill=TEXT3)
             for t in range(7)]
    return body


def branches():
    """The branches of the ended trellis as (time, state before, state after, bit, pair)."""
    live = {0}
    for t in range(6):
        after = set()
        for s in sorted(live):
            for bit in ((0, 1) if t < 4 else (0,)):
                a, b, n = tick(s, bit, *SMALL)
                after.add(n)
                yield t, s, n, bit, (a, b)
        live = after


def branch_distances():
    body = frame("How far each branch is from the received pair",
                 "Received pairs above, a dashed line for message bit 0 and a solid line for 1", RECEIVED)
    labels, nodes = [], {(0, 0)}
    for t, s, n, bit, pair in branches():
        p, q = grid(t, s), grid(t + 1, n)
        body.append(edge(p, q, dash="" if bit else ZERO))
        nodes.add((t + 1, n))
        f = (0.3, 0.24, 0.76)[abs(STATES.index(s) - STATES.index(n))]
        x, y = p[0] + f * (q[0] - p[0]), p[1] + f * (q[1] - p[1])
        labels += [rect(x - 6, y - 8, 12, 16, BG2, "none"),
                   text(x, y + 4, str(price(pair, pulses(RECEIVED)[2 * t:2 * t + 2])), "middle", mono=True)]
    for t, s in sorted(nodes):
        body += node(*grid(t, s))
    return svg("The trellis of four message bits and two tail bits, with the Hamming distance of every branch"
               " from the received pair", 372, body + labels)


def survivors():
    table, kept, _, _ = viterbi(pulses(RECEIVED), SMALL, 4)
    _, states = trace(kept, 0, 2)
    body = frame("One survivor for each state at each time",
                 "Metrics in the circles, the traced path in heavy green, message bit 0 dashed", RECEIVED)
    for t, drop in enumerate(kept):
        for s in range(4):
            if drop[s] is None:
                continue
            before = (s << 1 | drop[s]) & 3
            chosen = states[t] == before and states[t + 1] == s
            body.append(edge(grid(t, before), grid(t + 1, s), GREEN if chosen else "currentColor",
                             3.2 if chosen else 1.1, "" if s >> 1 else ZERO))
    for t, metrics in enumerate(table):
        for s, value in enumerate(metrics):
            if value is not None:
                on = states[t] == s
                body += node(*grid(t, s), value, GREEN if on else "currentColor", on)
    return svg("The surviving branch into every state, with metrics in the circles and the best path from"
               " time 0 to time 6 drawn heavily", 372, body)


def discard():
    """Two paths that meet in state 10 at time 3, and the same continuation of both."""
    values = pulses(RECEIVED)
    first, second = encode((1, 0, 1), SMALL)[:6], encode((0, 0, 1), SMALL)[:6]
    rest = encode(SENT, SMALL)[6:]
    a, b, c = price(first, values[:6]), price(second, values[:6]), price(rest, values[6:])
    body = heading("Two paths into state 10 at time 3", "Whatever follows is added to both metrics")
    left, meet, end = (90, 0), (330, 130), (560, 130)
    up, down = (left[0], 80), (left[0], 180)
    body += [line(up[0] + 13, up[1] + 3, meet[0] - 14, meet[1] - 6, GREEN, 2.6),
             line(down[0] + 13, down[1] - 3, meet[0] - 14, meet[1] + 6),
             line(meet[0] + 13, 130, end[0] - 14, 130, "currentColor", 1.6)]
    body += node(*up) + node(*down) + node(*meet) + node(*end)
    body += [text(90, 126, "state 00", "middle", mono=True), text(90, 142, "time 0", "middle", fill=TEXT3)]
    body += [text(212, 82, f"message starts 101, metric {a}", "middle", fill=GREEN, weight_="600"),
             text(190, 210,f"message starts 001, metric {b}", "middle"),
             text(330, 162, "state 10", "middle", mono=True), text(330, 178, "time 3", "middle", fill=TEXT3),
             text(560, 162, "state 00", "middle", mono=True), text(560, 178, "time 6", "middle", fill=TEXT3),
             text(445, 118, f"message ends in 1, adds {c}", "middle"),
             text(465, 210,f"totals {a} + {c} = {a + c} and {b} + {c} = {b + c}", "middle", weight_="600")]
    return svg("A path of metric 1 and a path of metric 4 meet in one state and continue along the same branches",
               226, body)


def soft_example():
    body = heading("The same twelve values, read hard and soft",
                   "A bar points up for a 0 and down for a 1, and its length is the reliability")
    x0, step, zero, unit = 150, 39, 142, 48
    body += [line(x0 - 14, zero, x0 + 12 * step - 10, zero)]
    words = [("1011, sent", encode(SENT, SMALL), GREEN), ("1111", encode((1, 1, 1, 1), SMALL), ORANGE)]
    for i, y in enumerate(SOFT):
        x = x0 + step * i
        top = zero - max(y, 0) * unit
        body.append(rect(x - 7, top, 14, abs(y) * unit, BG2, "currentColor"))
        body.append(text(x, zero - y * unit + (15 if y < 0 else -6), f"{y:.1f}", "middle", mono=True, size=11))
    for r, (name, word, colour) in enumerate(words):
        y = 252 + 34 * r
        body.append(text(20, y, name, fill=colour, weight_="600"))
        for i, bit in enumerate(word):
            x = x0 + step * i
            if (SOFT[i] < 0) != (bit == 1):
                body.append(rect(x - 11, y - 15, 22, 21, "none", colour, 1.8))
            body.append(text(x, y, str(bit), "middle", mono=True))
    body.append(text(320, 318, "Boxed bits are contradicted by the received value", "middle", fill=TEXT3))
    return svg("Twelve received values as bars, above the output bits of the messages 1011 and 1111", 332, body)


def tails():
    ended, _, bare, _, _ = exact([(m, encode(m, SMALL)) for m in messages(4)])
    plot = Axes(0, 4, 0, 0.16, 74, 620, 70, 270)
    body = heading("The last bits need the tail", "Four message bits, generators 5 and 7, channel error rate 0.1")
    body += plot.frame([(i + 0.5, f"bit {i + 1}") for i in range(4)],
                       [(v / 100, f"{v / 100:.2f}") for v in (0, 4, 8, 12, 16)], "Message bit",
                       "Error probability")
    for i in range(4):
        for values, shift, fill, colour in ((ended, -34, GREEN, GREEN), (bare, 2, BG2, ORANGE)):
            x, y = plot.x(i + 0.5) + shift, plot.y(values[i])
            body += [rect(x, y, 32, plot.y(0) - y, fill, colour, 1.5),
                     text(x + 16, y - 5, f"{values[i]:.3f}", "middle", mono=True, size=11)]
    body += [rect(110, 84, 14, 12, GREEN, GREEN), text(131, 94, "with the tail, traced from state 00"),
             rect(110, 106, 14, 12, BG2, ORANGE), text(131, 116, "without it, traced from the best state")]
    return svg("Error probability of each of four message bits with a tail and without one", 322, body)


def events():
    message = (0, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0)
    body = heading("Two error events", "The sent path stays in state 00, and the decoded path leaves it twice")
    states, weights, s = [0], [], 0
    for bit in message:
        a, b, s = tick(s, bit, *SMALL)
        states.append(s)
        weights.append(a + b)

    def place(t, state):
        return 74 + 50 * t, 100 + 48 * STATES.index(state)

    body += [text(18, place(0, s)[1] + 4, NAMES[s], mono=True) for s in STATES]
    body += [edge(place(t, 0), place(t + 1, 0), "currentColor", 1.4, "3 3") for t in range(11)]
    for t in range(11):
        if states[t] or states[t + 1]:
            body.append(edge(place(t, states[t]), place(t + 1, states[t + 1]), ORANGE, 2.8))
    for t in range(12):
        for state in {0, states[t]}:
            on = state == states[t] and (state or t in (1, 4, 5, 9))
            body += node(*place(t, state), "", ORANGE if on else "currentColor", bool(on))
        body.append(text(place(t, 0)[0], 278, f"time {t}" if t == 0 else str(t), "middle", fill=TEXT3))
    first, second = sum(weights[1:4]), sum(weights[5:9])
    body += [text(place(2.5, 0)[0], 304, f"weight {first}, one wrong bit", "middle"),
             text(place(7, 0)[0], 304, f"weight {second}, two wrong bits", "middle")]
    return svg("A sent path along state 00 and a decoded path that leaves it at time 1 and at time 5", 318, body)


def curves(name, code, title):
    m = code[2]
    # near its limit the series converges slowly, so the curves sum twice as many weights as the tables
    a, c, _ = first_returns(*code, 2 * TOP)
    rate = 1000 / (2 * (1000 + m))
    soft_from, _, hard_from = limits(math.sqrt(a[TOP] / a[TOP - 2]))
    floor = -7
    plot = Axes(0, 8, floor, 0, 74, 620, 70, 350)
    body = heading(title, "1,000 message bits and the tail, hard and soft decisions")
    body += plot.frame([(v, str(v)) for v in range(9)],
                       [(v, f'10<tspan dy="-5" font-size="9">{v}</tspan>' if v else "1") for v in range(floor, 1)],
                       "Eb/N0 in dB", "Bit error rate")
    grid_x = [i / 50 for i in range(401)]

    def curve(rates, colour, dash="", width=1.5):
        points = [(plot.x(x), plot.y(math.log10(y))) for x, y in rates if floor <= math.log10(y) <= 0]
        return path(points, colour, dash, width)

    body.append(curve([(x, q_function(math.sqrt(2 * snr(x)))) for x in grid_x], TEXT3, "", 1.1))
    for label, start, colour, shape in (("hard", hard_from, ORANGE, "square"), ("soft", soft_from, CYAN, "disc")):
        both = [(x, bounds((a, c), label, rate, x)) for x in grid_x]
        body.append(curve([(x, b[1]) for x, b in both if x > start + 0.05], colour))
        body.append(curve([(x, b[2]) for x, b in both], colour, "3 3"))
        for x, point in records(name).items():
            got, _ = interval(point[label], point["words"], 1000)
            if point[label][3] >= 100 and got >= 10 ** floor:
                body.append(mark(plot.x(x), plot.y(math.log10(got)), shape, colour))
    y = 412
    body += [mark(87, y - 4, "square", ORANGE), text(107, y, "hard, simulated"),
             mark(87, y + 16, "disc", CYAN), text(107, y + 20, "soft, simulated")]
    body += key(250, y, "", "currentColor", "bound") + key(250, y + 20, "", "currentColor", "free-distance term", "3 3")
    body += [line(450, y - 4, 476, y - 4, TEXT3, 1.1), text(483, y, "no coding")]
    return svg(f"Bit error rate against Eb/N0 for the {title[0].lower() + title[1:]}, simulations beside bounds",
               y + 34, body)


def small_curves():
    return curves("small", SMALL, "Code with generators 5 and 7")


def seven_curves():
    return curves("seven", SEVEN, "Code with generators 171 and 133")


CHARTS = {
    "fig-83-1-branch-distances.svg": branch_distances,
    "fig-83-2-two-paths-meet.svg": discard,
    "fig-83-3-survivors-and-traceback.svg": survivors,
    "fig-83-4-hard-and-soft.svg": soft_example,
    "fig-83-5-last-bits.svg": tails,
    "fig-83-6-error-events.svg": events,
    "fig-83-7-small-code-rates.svg": small_curves,
    "fig-83-8-large-code-rates.svg": seven_curves,
}


def main():
    parser = argparse.ArgumentParser(description="Draw the figures of chapter 83.")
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
