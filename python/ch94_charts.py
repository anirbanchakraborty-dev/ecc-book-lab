"""Draw the figures of chapter 94 of Error Correction Coding, "Interleavers and Error Floors".

    python3 python/ch94_charts.py                # writes into the site's public/ folder
    python3 python/ch94_charts.py --out figures  # writes somewhere else

Every bit and count that is drawn is computed with the functions of the number script or read from
the records in data/ch94/, and so are the simulated points.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, line, rect, svg, text
from ch48_charts import heading, strip
from ch58_charts import Axes, key, mark, path
from ch93_charts import powers
from ch94_interleavers_and_error_floors import (K, SMALL_QPP, SMALL_RANDOM, encode, estimates, light, measured, message,
                                                places, qpp, records)

STYLES = (("a new random order for each message", "open", TEXT3), ("one random order", "disc", RED),
          ("S-random, S = 20", "tri", ORANGE), ("QPP", "square", GREEN))


def orders():
    """The random order, the S-random order and the quadratic one."""
    return [row[2:] for row in records("orders")] + [qpp(K, 31, 64)]


def opening():
    """The message, both encoders and the two orders of the opening."""
    bits, cell, left = message(8, (0, 3)), 28, 190
    body = heading("One message read in two orders", "shaded where a bit is 1")

    def ones(values):
        return [i for i, v in enumerate(values) if v]

    def coder(y, name, read):
        parity, tail, _ = encode(read)
        return [*strip(left, y, cell, f"{name}: parity bits", parity, ones(parity), CYAN),
                *strip(left + 11 * cell, y, cell, "", tail, ones(tail), ORANGE),
                text(left + 13 * cell + 8, y + 16, "tail inputs", size=11, fill=TEXT3)]

    body += strip(left, 62, cell, "message", bits, ones(bits), GREEN) + coder(92, "encoder 1", bits)
    for y, name, order in ((140, "order A", (5, 2, 1, 7, 3, 4, 8, 6)), (246, "order B", (5, 2, 1, 7, 3, 8, 4, 6))):
        read = [bits[j - 1] for j in order]
        body += strip(left, y, cell, f"{name}: place read", order, ones(read), GREEN)
        body += strip(left, y + 30, cell, "bit read", read, ones(read), GREEN)
        body += coder(y + 60, "encoder 2", read)
    return svg("One message of eight bits read in two orders, with the parity bits and tail inputs of both encoders", 344, body)


def returning():
    """The distances of the pairs that return in both encoders, for three permutations."""
    top, side = 60, 176
    body = heading("Pairs that return to state 00 in both encoders", "a dot marks distances that at least one pair of places has")
    for n, (order, (name, _, colour)) in enumerate(zip(orders(), STYLES[1:])):
        x0, y0, place = 52 + n * 200, 252, places(order)
        found = {(a, abs(place[i + a] - place[i])) for a in range(3, top + 1, 3) for i in range(K - a)}
        found = sorted((a, d) for a, d in found if d % 3 == 0 and d <= top)
        scale = side / (top + 3)
        body += [rect(x0, y0 - side, side, side, "none", TEXT3, 0.8), text(x0 + side / 2, 66, name, "middle", weight_="600")]
        if n == 1:
            body.append(rect(x0, y0 - 21 * scale, 21 * scale, 21 * scale, BG2, TEXT3, 0.8))
        moves = "".join(f"M{x0 + a * scale:.1f} {y0 - d * scale:.1f}h0" for a, d in found)
        if found:
            body.append(f'<path d="{moves}" fill="none" stroke="{colour}" stroke-width="4" stroke-linecap="round"/>')
        for v in (0, 20, 40, 60):
            body.append(text(x0 + v * scale, y0 + 17, str(v), "middle", size=11))
            if n == 0:
                body.append(text(x0 - 6, y0 - v * scale + 4, str(v), "end", size=11))
    body.append(text(320, 290, "across: distance in the message, up: distance in encoder 2", "middle"))
    return svg("Distances of the pairs that return in both encoders for three permutations of 1024 places", 304, body)


def crossed():
    """A word of weight 20 of the S-random permutation, at the actual places of its ones."""
    place, ones = places(orders()[1]), (12, 15, 780, 783)
    body = heading("Two pairs that exchange partners", "the ones of a word of weight 20 for the S-random order, S = 20")
    upper = dict(zip(ones, (120, 210, 430, 520)))
    lower = dict(zip(sorted(place[i] for i in ones), (120, 210, 430, 520)))
    for y, name, spots in ((96, "encoder 1", upper), (226, "encoder 2", lower)):
        body += [text(12, y + 4, name, weight_="600"), line(92, y, 238, y, TEXT3, 1), line(402, y, 548, y, TEXT3, 1),
                 line(248, y, 392, y, TEXT3, 1, "2 5")]
        xs = sorted(spots.values())
        for a, b in ((xs[0], xs[1]), (xs[2], xs[3])):
            body.append(line(a, y, b, y, GREEN, 4))
    for n, i in enumerate(ones):
        colour = CYAN if n < 2 else ORANGE
        body.append(line(upper[i], 104, lower[place[i]], 218, colour, 1.4))
        body += [mark(upper[i], 96, "disc", colour), text(upper[i], 82, str(i + 1), "middle", mono=True),
                 mark(lower[place[i]], 226, "disc", colour), text(lower[place[i]], 250, str(place[i] + 1), "middle", mono=True)]
    body += [text(320, 280, "Places are counted from 1. Each green stretch is a pair at distance 3 and adds 4 ones.", "middle", TEXT3, size=12)]
    return svg("Two pairs of ones at distance 3 whose partners are exchanged by the S-random permutation", 296, body)


def spectra():
    """How many light words with at most four ones each permutation has."""
    ax = Axes(9.5, 30.5, -0.25, 3, bottom=300)
    body = ax.frame([(w, str(w)) for w in range(10, 31, 2)], [(0, "1"), (1, "10"), (2, "100"), (3, "1000")],
                    "weight of the code word", "number of code words")
    for i, (name, shape, colour) in enumerate(STYLES[1:], 1):
        number = {}
        for v, w, n in light(i):
            if v <= 4:
                number[w] = number.get(w, 0) + n
        for w, n in sorted(number.items()):
            x, y = ax.x(w + (i - 2) * 0.24), ax.y(math.log10(n))
            body += [line(x, 300, x, y, colour, 1.4), mark(x, y, shape, colour)]
        body += key(82, 26 + 21 * i, shape, colour, name)
    return svg("Numbers of code words of weight 10 to 30 from messages with at most four ones for three permutations", 350, body)


def memories():
    """Which memory each of four decoders needs at each tick, for two orders of 16 bits."""
    cell = 46
    body = heading("Four decoders reading 16 bits from four memories", "each cell names the bit read and the memory that holds it")
    for n, (order, name) in enumerate(((SMALL_QPP, "x + 6x² modulo 16"), (SMALL_RANDOM, "one random order"))):
        x0, y0 = 108 + n * 298, 96
        body += [text(x0 + 2 * cell, 72, name, "middle", weight_="600")]
        for j in range(4):
            body.append(text(x0 + (j + 0.5) * cell, 90, f"tick {j}", "middle", TEXT3, size=11))
            need = [order[j + 4 * t] // 4 for t in range(4)]
            for t in range(4):
                clash = need.count(need[t]) > 1
                x, y = x0 + j * cell, y0 + t * cell
                body += [rect(x, y, cell, cell, BG2 if clash else "none", RED if clash else TEXT3, 1.6 if clash else 0.8),
                         text(x + cell / 2, y + 20, str(order[j + 4 * t]), "middle", mono=True),
                         text(x + cell / 2, y + 37, f"M{need[t]}", "middle", mono=True, fill=RED if clash else GREEN)]
        for t in range(4):
            body.append(text(x0 - 8, y0 + (t + 0.5) * cell + 4, f"decoder {t}", "end", TEXT3, size=11))
    body.append(text(320, 306, "Red cells share a memory with another cell of the same tick.", "middle", TEXT3))
    return svg("Memories that four decoders need at each of four ticks for a quadratic and for a random order of 16 bits", 322, body)


def rates(bit):
    """Simulated rates with 95% intervals, and the estimates from the light words."""
    low = -9 if bit else -5
    ax = Axes(0.4, 2.1, low, 0, bottom=330)
    body = ax.frame([(v / 2, f"{v / 2:.1f}") for v in range(1, 5)], powers(low, 0), "Eb/N0 in dB",
                    "bit error rate" if bit else "block error rate")
    for i, (name, shape, colour) in enumerate(STYLES):
        dots, bars = [], []
        for row in (r for r in records("block") if r[0] == i):
            db, values = row[1] / 10, measured(row)
            rate, half = values[2:] if bit else values[:2]
            x, y = ax.x(db), ax.y(math.log10(rate))
            dots.append((x, y))
            if rate > half and ax.y(math.log10(rate - half)) - ax.y(math.log10(rate + half)) > 9:
                a, b = ax.y(math.log10(rate - half)), ax.y(math.log10(rate + half))
                bars += [line(x, a, x, b, colour, 1.2), line(x - 3, a, x + 3, a, colour, 1.2), line(x - 3, b, x + 3, b, colour, 1.2)]
        guess = [(ax.x(1.3 + t / 20), ax.y(math.log10(estimates(i, 1.3 + t / 20)[bit]))) for t in range(15)]
        body += [path(guess, colour, "3 4"), path(dots, colour), *bars, *(mark(x, y, shape, colour) for x, y in dots)]
    body.append(rect(74, 330 - 118, 276, 110, BG2, BG2, rx=3))
    for i, (name, shape, colour) in enumerate(STYLES):
        body += key(82, 232 + 20 * i, shape, colour, name)
    body += key(82, 312, "", TEXT3, "estimate from the light words", "3 4")
    return svg(f"{'Bit' if bit else 'Block'} error rates of four permutations of 1024 bits with the estimates from light code words", 384, body)


CHARTS = {
    "fig-94-1-two-orders.svg": opening,
    "fig-94-2-returning-pairs.svg": returning,
    "fig-94-3-crossed-pairs.svg": crossed,
    "fig-94-4-light-words.svg": spectra,
    "fig-94-5-memories.svg": memories,
    "fig-94-6-block-error-rates.svg": lambda: rates(0),
    "fig-94-7-bit-error-rates.svg": lambda: rates(1),
}


def main():
    parser = argparse.ArgumentParser(description="Draw the figures of chapter 94.")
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
