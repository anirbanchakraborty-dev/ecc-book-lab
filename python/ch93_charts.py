"""Draw the figures of chapter 93 of Error Correction Coding, "Turbo Codes and Iterative Decoding".

    python3 python/ch93_charts.py                # writes into the site's public/ folder
    python3 python/ch93_charts.py --out figures  # writes somewhere else

Every bit and value that is drawn is computed with the functions of the number script, and the
simulated points come from the records in data/ch93/.
"""

import argparse
import math
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dff, dot, line, rect, svg, text, wire, xor_left,
                         xor_right)
from ch48_charts import heading, strip
from ch58_charts import Axes, key, mark, path
from ch77_charts import module, mux
from ch93_turbo_codes_and_iterative_decoding import (MESSAGE, ORDER, bit_rate, encode, example, limit, listed, loop,
                                                     rate_of, step)


def encoder():
    """The two encoders with the interleaver, and the circuit inside each of them."""
    body = heading("One message, two encoders", "above: the turbo encoder, below: the circuit of each encoder")
    body += [text(12, 84, "message"), wire([(66, 80), (450, 80)], True), text(458, 84, "k message bits"),
             dot(90, 80), wire([(90, 80), (90, 122), (260, 122)], True), dot(90, 122),
             wire([(90, 122), (90, 172), (120, 172)], True), *module(120, 152, 100, 40, "interleaver"),
             wire([(220, 172), (260, 172)], True), *module(260, 102, 120, 40, "encoder 1"),
             *module(260, 152, 120, 40, "encoder 2"), wire([(380, 122), (450, 122)], True),
             wire([(380, 172), (450, 172)], True), text(458, 126, "k + 2 parity, 2 tail bits"),
             text(458, 176, "k + 2 parity, 2 tail bits"), line(12, 212, 628, 212, TEXT3, 0.8, "3 3")]
    body += [text(12, 294, "message"), wire([(66, 290), (110, 290)]), mux(110, 272, 26, 60),
             text(119, 294, "0", mono=True, size=11), text(119, 318, "1", mono=True, size=11),
             text(123, 246, "tail", "middle"), wire([(123, 251), (123, 277)]),
             wire([(136, 302), (194, 302)]), dot(160, 302), wire([(160, 302), (160, 240), (572, 240)], True),
             text(578, 244, "bit sent"), *xor_right(215, 310), wire([(235, 310), (300, 310)]), dot(262, 310),
             text(248, 303, "w", "middle"), *dff(300, 298), wire([(344, 310), (400, 310)]), dot(372, 310),
             *dff(400, 298), wire([(444, 310), (472, 310), (472, 278), (519, 278)]), dot(472, 310),
             text(322, 366, "newer", "middle"), text(422, 366, "older", "middle"),
             wire([(262, 310), (262, 262), (519, 262)]), *xor_right(540, 270), wire([(560, 270), (582, 270)], True),
             text(588, 274, "parity"), *xor_left(330, 400),
             wire([(372, 310), (372, 392), (351, 392)]), wire([(472, 310), (472, 408), (351, 408)]),
             wire([(310, 400), (90, 400), (90, 314), (110, 314)]), dot(180, 400),
             wire([(180, 400), (180, 318), (194, 318)])]
    return svg("A turbo encoder and the circuit of one of its two encoders", 430, body)


def opening():
    """The message, the permutation, and the bits of both encoders."""
    second = [MESSAGE[j] for j in ORDER]
    body = heading("Four message bits encoded twice", "shaded: the two tail ticks of each encoder")
    left, cell = 180, 68
    for top, bits, rows in ((70, MESSAGE, (0, 1, 2)), (236, second, (0, 1, 2))):
        parity, tail, states = encode(bits)
        lines = ("message bit, tail bit", "state after the tick", "parity bit")
        values = ([*bits, *tail], [f"{s:02b}" for s in states[1:]], parity)
        for row in rows:
            y = top + 28 * row
            body.append(text(left - 12, y + 18, lines[row], "end", TEXT3))
            for t, v in enumerate(values[row]):
                body += [rect(left + cell * t, y, cell, 26, BG2 if t >= 4 else "none", TEXT3, 0.8),
                         text(left + cell * t + cell / 2, y + 18, str(v), "middle", mono=True)]
    for t, j in enumerate(ORDER):
        body.append(line(left + cell * (j + 0.5), 156, left + cell * (t + 0.5), 234, GREEN, 1.5, arrow=True))
    body += [text(left + 6 * cell + 10, 88, "encoder 1"), text(left + 6 * cell + 10, 254, "encoder 2"),
             text(left - 12, 200, "interleaver", "end", GREEN)]
    return svg("The message 1011 in both encoders with the interleaver between them", 340, body, 680)


def one_iteration():
    """The values passed in the first iteration of the example."""
    values = example()
    first = loop(values, ORDER, max, 1)[0]
    if [int(v < 0) for v in first["final"]] != list(MESSAGE):
        raise SystemExit("the example no longer ends in the message")
    body = heading("One iteration of the example", "max-log-MAP, message order on the left and interleaved order on the right")
    body += [text(80, 76, "message values", "middle"), text(80, 94, listed(values[0]), "middle", mono=True, size=11),
             wire([(80, 102), (80, 136)], True),
             text(540, 76, "message values", "middle"),
             text(540, 94, listed(values[0][j] for j in ORDER), "middle", mono=True, size=11),
             wire([(540, 102), (540, 136)], True),
             *module(20, 136, 120, 60, "decoder 1", listed(first["out1"]).replace("-", "\u2212")),
             *module(480, 136, 120, 60, "decoder 2", listed(first["out2"]).replace("-", "\u2212")),
             *module(255, 146, 110, 40, "interleaver"), *module(255, 246, 110, 40, "deinterleaver"),
             wire([(140, 166), (255, 166)], True, GREEN), wire([(365, 166), (480, 166)], True, GREEN),
             wire([(540, 196), (540, 266), (365, 266)], True, GREEN), wire([(255, 266), (80, 266), (80, 196)], True, GREEN),
             text(197, 158, listed(first["ext1"]), "middle", GREEN, True, 11),
             text(422, 158, listed(first["given"]), "middle", GREEN, True, 11),
             text(452, 258, listed(first["ext2"]), "middle", GREEN, True, 11),
             text(168, 258, listed(first["prior"]), "middle", GREEN, True, 11),
             text(197, 184, "extrinsic", "middle", GREEN), text(422, 184, "prior", "middle", GREEN),
             text(452, 284, "extrinsic", "middle", GREEN), text(168, 284, "prior", "middle", GREEN),
             text(320, 322, "Output of decoder 2 in message order", "middle"),
             text(320, 340, listed(first["final"]) + "  decides 1011", "middle", mono=True, size=11)]
    return svg("The loop of two decoders with the values of the first iteration", 358, body)


def responses():
    """Parity bits after one 1, and after two ones at the distances 3 and 2."""
    ticks = 14
    body = heading("What the encoder does with one 1 and with two", "parity bits of an encoder without a tail, shaded where they are 1")
    for top, ones, label in ((74, (0,), "one 1"), (158, (0, 3), "distance 3"), (242, (0, 2), "distance 2")):
        state, parity, states = 0, [], []
        for t in range(ticks):
            state, p = step(state, int(t in ones))
            parity.append(p)
            states.append(f"{state:02b}")
        note = "ends in state 00" if state == 0 else "never returns to 00"
        body += [text(12, top + 28, label, weight_="600"),
                 *strip(196, top, 30, "message", [int(t in ones) for t in range(ticks)]),
                 *strip(196, top + 23, 30, "state", states),
                 *strip(196, top + 46, 30, "parity", parity, [t for t, p in enumerate(parity) if p]),
                 text(12, top + 46, note, fill=TEXT3, size=11)]
    return svg("Parity responses to one 1 and to two ones at two distances", 326, body)


def powers(low, high):
    return [(e, "1" if e == 0 else f'10<tspan dy="-5" font-size="9">{e}</tspan>') for e in range(low, high + 1)]


def curve(ax, k, points, decoder, iteration, shape, colour, dash="", bars=True):
    """One simulated curve, with bars for the 95% intervals from whole messages."""
    dots, body = [], []
    for db in points:
        rate, half = bit_rate(k, db, decoder, iteration)
        x, y = ax.x(db), ax.y(math.log10(rate))
        dots.append((x, y))
        if bars and rate > half:
            low, high = ax.y(math.log10(rate - half)), ax.y(math.log10(rate + half))
            if low - high > 9:
                body += [line(x, low, x, high, colour, 1.2), line(x - 3, low, x + 3, low, colour, 1.2),
                         line(x - 3, high, x + 3, high, colour, 1.2)]
    return [path(dots, colour, dash), *body, *(mark(x, y, shape, colour) for x, y in dots)]


GRID = (0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0)


def by_iteration():
    ax = Axes(-0.1, 2.1, -6, 0, bottom=330)
    body = ax.frame([(v / 2, f"{v / 2:.1f}") for v in range(5)], powers(-6, 0), "Eb/N0 in dB", "bit error rate")
    body.append(rect(82, 206, 128, 112, BG2, BG2, rx=3))
    for n, (i, shape, colour, dash) in enumerate(((1, "disc", RED, ""), (2, "open", ORANGE, "6 4"), (3, "tri", CYAN, ""),
                                                  (5, "ring", GREEN, "6 4"), (10, "square", GREEN, ""))):
        body += curve(ax, 1000, GRID, 0, i, shape, colour, dash)
        body += key(92, 226 + 21 * n, shape, colour, f"iteration {i}", dash)
    return svg("Bit error rate against Eb/N0 after 1, 2, 3, 5 and 10 iterations", 384, body)


def by_length():
    ax = Axes(-0.7, 3.1, -7, 0, bottom=350)
    body = ax.frame([(v / 2, f"{v / 2:.1f}") for v in range(-1, 7)], powers(-7, 0), "Eb/N0 in dB", "bit error rate")
    edge = limit(rate_of(65536))
    body += [line(ax.x(edge), 24, ax.x(edge), 350, RED, 1.5, "3 3"), rect(396, 30, 218, 94, BG2, BG2, rx=3)]
    for n, (k, points, i, shape, colour, dash) in enumerate((
            (100, (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0), 10, "disc", ORANGE, ""),
            (1000, GRID, 10, "ring", GREEN, "6 4"),
            (10000, (0.0, 0.2, 0.4, 0.6, 0.8, 2.0), 20, "square", CYAN, ""),
            (65536, (0.0, 0.1, 0.2, 0.3, 0.4, 0.5), 20, "tri", GREEN, ""))):
        body += curve(ax, k, points, 0, i, shape, colour, dash)
        body += key(406, 47 + 17 * n, shape, colour, f"k = {k}, {i} iterations", dash)
    body += key(406, 115, "", RED, "limit for k = 65536", "3 3")
    return svg("Bit error rate against Eb/N0 for four block lengths, with the capacity limit", 404, body)


def by_decoder():
    ax = Axes(-0.1, 2.1, -6, 0, bottom=330)
    body = ax.frame([(v / 2, f"{v / 2:.1f}") for v in range(5)], powers(-6, 0), "Eb/N0 in dB", "bit error rate")
    body.append(rect(82, 226, 206, 92, BG2, BG2, rx=3))
    for n, (d, shape, colour, dash, label) in enumerate(((3, "disc", RED, "", "full output passed on"),
                                                         (1, "open", ORANGE, "6 4", "max-log-MAP"),
                                                         (2, "tri", CYAN, "", "max-log-MAP, factor 0.75"),
                                                         (0, "ring", GREEN, "6 4", "log-MAP"))):
        body += curve(ax, 1000, GRID, d, 10, shape, colour, dash)
        body += key(92, 246 + 21 * n, shape, colour, label, dash)
    return svg("Bit error rate after 10 iterations for four ways of decoding", 384, body)


CHARTS = {
    "fig-93-1-two-encoders.svg": encoder,
    "fig-93-2-opening-message.svg": opening,
    "fig-93-3-one-iteration.svg": one_iteration,
    "fig-93-4-responses.svg": responses,
    "fig-93-5-iterations.svg": by_iteration,
    "fig-93-6-decoders.svg": by_decoder,
    "fig-93-7-block-lengths.svg": by_length,
}


def main():
    parser = argparse.ArgumentParser(description="Draw the figures of chapter 93.")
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
