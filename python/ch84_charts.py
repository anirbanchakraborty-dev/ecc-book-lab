"""Draw the figures of chapter 84 of Error Correction Coding, "Puncturing and Tail-Biting".

    python3 python/ch84_charts.py                # writes into the site's public/ folder
    python3 python/ch84_charts.py --out figures  # writes somewhere else

Every bit, distance, metric, path and bound that is drawn is computed with the functions of the number
script, and the simulated points come from the counts in data/ch84/.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, line, rect, svg, text
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch81_charts import STATES
from ch83_charts import edge, node
from ch84_puncturing_and_tail_biting import (
    BAD_WORD, DATA, FAMILIES, SENT, SEVEN, SMALL, bound, bitten, branches, by_position, circular, encode,
    exact, free_distance, least, pattern, pulses, wrap)

VIOLET = "var(--violet,#6b3fa0)"


def deleted_bits():
    """The ended word of 1011 as two rows of output bits, with the deleted places dashed."""
    word, rows = encode(SENT, SMALL), pattern("10/11")
    left, cell = 214, 62
    body = heading("One output bit in four is not sent", "message 1011 and its tail 00, generators 5 and 7")
    body.append(text(left - 24, 78, "register input", "end"))
    names = ("output of 5", "output of 7")
    sent = []
    for t in range(6):
        x = left + cell * t
        body.append(text(x + 22, 78, str((SENT + (0, 0))[t]), "middle", mono=True, size=14))
        for i in range(2):
            y, bit = 96 + 42 * i, word[2 * t + i]
            keep = rows[i][t % 2]
            body.append(rect(x, y, 44, 30, BG2 if keep else "none", GREEN if keep else ORANGE,
                             1.6 if keep else 1.2, 3, "" if keep else "4 3"))
            body.append(text(x + 22, y + 20, str(bit), "middle", mono=True, size=14, fill="" if keep else ORANGE))
            if keep:
                sent.append(bit)
    for i in range(2):
        body.append(text(left - 24, 116 + 42 * i, names[i], "end"))
    for t in range(0, 6, 2):
        x = left + cell * t
        body += [line(x, 182, x + 106, 182, TEXT3), text(x + 53, 200, "one period", "middle", fill=TEXT3)]
    body.append(text(left - 24, 238, "sent", "end"))
    for i, bit in enumerate(sent):
        x = left + 40 * i
        body += [rect(x, 218, 30, 30, BG2, GREEN, 1.6, 3), text(x + 15, 238, str(bit), "middle", mono=True, size=14)]
    body += [rect(left, 268, 22, 14, BG2, GREEN, 1.6, 3), text(left + 30, 280, "sent"),
             rect(left + 90, 268, 22, 14, "none", ORANGE, 1.2, 3, "4 3"), text(left + 120, 280, "deleted")]
    return svg("The twelve output bits of the ended word and the nine that are sent", 296, body)


def endless_message():
    """The weight sent for the message 101010... under three patterns."""
    body = heading("One pattern sends almost nothing for an endless message",
                   "total weight sent after each tick for the message 101010..., generators 5 and 7")
    ax = Axes(0, 16, 0, 12, left=70, right=470, top=84, bottom=320)
    body += ax.frame([(t, str(t)) for t in range(0, 17, 4)], [(v, str(v)) for v in range(0, 13, 2)],
                     "tick", "weight sent")
    for name, label, colour, shape in (("1/1", "nothing deleted", CYAN, "disc"), ("10/11", "", GREEN, "square"),
                                       ("11/10", "pattern 11/10", ORANGE, "triangle")):
        rows = pattern(name)
        p, s, total, points = len(rows[0]), 0, 0, [(0, 0)]
        for t in range(16):
            a, b, s = branches(SMALL)[s][1 - t % 2]
            total += a * rows[0][t % p] + b * rows[1][t % p]
            points.append((t + 1, total))
        spots = [(ax.x(x), ax.y(y)) for x, y in points]
        body.append(path(spots, colour))
        body += [mark(x, y, shape, colour) for x, y in spots[::2 if name == "10/11" else 1]]
        if label:
            body.append(text(spots[-1][0] + 14, spots[-1][1] + 4, label))
        else:
            body.append(text(spots[-1][0] + 14, spots[-1][1] + 22, "and pattern 10/11"))
    return svg("Total weight sent for the message 101010... with no deletion and under two patterns", 368, body)


def work():
    """Comparisons per message bit of the merged and of the punctured trellis with 64 states."""
    body = heading("Merging the ticks makes the work grow", "comparisons for each message bit, 64 states")
    ax = Axes(1.5, 7.5, 5, 11, left=70, right=600, top=84, bottom=300)
    body += ax.frame([(p, f"{p}/{p + 1}") for p in range(2, 8)],
                     [(v, str(2 ** v)) for v in range(5, 12)], "rate", "comparisons")
    merged = [(ax.x(p), ax.y(math.log2(64 * (2 ** p - 1) / p))) for p in range(2, 8)]
    flat = [(ax.x(p), ax.y(6)) for p in range(2, 8)]
    body += [path(merged, ORANGE), path(flat, GREEN)]
    for (x, y), p in zip(merged, range(2, 8)):
        body += [mark(x, y, "triangle", ORANGE),
                 text(x - 9, y - 10 if p > 2 else y + 5, f"{64 * (2 ** p - 1) / p:.0f}", "end")]
    body += [mark(x, y, "square", GREEN) for x, y in flat]
    body.append(text(flat[-1][0], flat[-1][1] - 11, "64", "middle"))
    body += key(90, 106, "triangle", ORANGE, "trellis built for the rate")
    body += key(90, 142, "square", GREEN, "trellis of the mother code")
    return svg("Comparisons for each message bit against the rate for two kinds of trellis", 350, body)


def nested():
    """The four nested patterns of the code with generators 171 and 133."""
    body = heading("Each pattern keeps a part of the one before it", "generators 171 and 133, period 4")
    before = None
    for i, name in enumerate(FAMILIES[SEVEN]):
        rows, x0 = pattern(name), 66 + 146 * i
        kept = sum(map(sum, rows))
        for r in range(2):
            for t in range(4):
                x, y, keep = x0 + 27 * t, 76 + 32 * r, rows[r][t]
                fresh = before is not None and before[r][t] and not keep
                body.append(rect(x, y, 23, 27, BG2 if keep else "none", GREEN if keep else ORANGE if fresh else TEXT3,
                                 2 if fresh else 1.4 if keep else 0.8, 2, "" if keep else "4 3"))
                body.append(text(x + 11.5, y + 18, str(keep), "middle", mono=True, size=13,
                                 fill="" if keep else ORANGE if fresh else TEXT3))
        body += [text(x0 + 52, 164, f"rate 4/{kept}", "middle", weight_="600"),
                 text(x0 + 52, 182, f"distance {free_distance(rows, SEVEN)[0]}", "middle")]
        before = rows
    body += [text(56, 95, "171", "end"), text(56, 127, "133", "end")]
    body += [rect(66, 202, 22, 14, "none", ORANGE, 2, 2, "4 3"), text(96, 214, "deleted at this step"),
             rect(266, 202, 22, 14, "none", TEXT3, 0.8, 2, "4 3"), text(296, 214, "deleted earlier")]
    return svg("Four nested patterns of period 4 with their rates and free distances", 232, body)


def last_bits():
    """The least weight of a path with a wrong bit at each place, with and without the tail."""
    body = heading("Without a tail the last bits lose their protection",
                   "lightest wrong path with an error at each message bit, generators 171 and 133")
    ax = Axes(0, 33, 0, 12, left=70, right=616, top=84, bottom=290)
    body += ax.frame([(t, str(t)) for t in (1, 8, 16, 24, 32)], [(v, str(v)) for v in range(0, 13, 2)],
                     "place of the message bit", "weight")
    tailed, cut = by_position(SEVEN, 32, True), by_position(SEVEN, 32, False)
    for values, up, colour, shape in ((tailed, 5, GREEN, "square"), (cut, -5, ORANGE, "triangle")):
        body += [mark(ax.x(t + 1), ax.y(v) - (up if tailed[t] == cut[t] else 0), shape, colour)
                 for t, v in enumerate(values)]
    body += [mark(98, 238, "square", GREEN), text(110, 242, "with the tail"),
             mark(98, 262, "triangle", ORANGE), text(110, 266, "truncated")]
    return svg("Weight of the lightest wrong path for each of 32 message bits, truncated and with a tail", 340, body)


def spots_of(x0, dx, y0, dy, count):
    return {(t, s): (x0 + dx * t, y0 + dy * STATES.index(s)) for t in range(count) for s in range(4)}


def walk(bits, start):
    """States and output pairs of the path that takes the bits from the given state."""
    states, out, s = [start], [], start
    for bit in bits:
        a, b, s = branches(SMALL)[s][bit]
        states.append(s)
        out.append(f"{a}{b}")
    return states, out


def closed_path():
    """The tail-biting path of 1011 on the trellis of four ticks."""
    body = heading("The path of 1011 ends in the state in which it began", "generators 5 and 7, four ticks")
    at = spots_of(110, 125, 92, 56, 5)
    for t in range(4):
        for s in range(4):
            for bit in (0, 1):
                body.append(edge(at[t, s], at[t + 1, branches(SMALL)[s][bit][2]], TEXT3, 0.7))
    states, out = walk(SENT, circular(SENT, 2))
    for t in range(4):
        p, q = at[t, states[t]], at[t + 1, states[t + 1]]
        body.append(edge(p, q, GREEN, 2.8))
        body += [text((p[0] + q[0]) / 2, 316, out[t], "middle", mono=True),
                 text((p[0] + q[0]) / 2, 294, str(SENT[t]), "middle", mono=True)]
    for (t, s), (x, y) in at.items():
        hot = states[t] == s
        body += node(x, y, "", GREEN if hot else "currentColor", hot)
    for s in range(4):
        body.append(text(84, 96 + 56 * STATES.index(s), f"{s:02b}", "end", mono=True))
    body += [text(84, 294, "message", "end"), text(84, 316, "output", "end")]
    return svg("Trellis of four ticks with the closed path of the message 1011", 332, body)


def distances():
    """Least distance of the tail-biting codes against the message length."""
    body = heading("A long enough block reaches the free distance", "least distance of the tail-biting code")
    ax = Axes(0, 41, 0, 12, left=70, right=616, top=84, bottom=320)
    body += ax.frame([(k, str(k)) for k in (2, 6, 9, 16, 20, 25, 32, 40)], [(v, str(v)) for v in range(0, 13, 2)],
                     "message bits in the block", "least distance")
    for code, low, high, d, colour, shape in ((SMALL, 2, 20, 5, CYAN, "disc"), (SEVEN, 6, 40, 10, GREEN, "square")):
        body.append(line(ax.x(low), ax.y(d), ax.x(high), ax.y(d), colour, 1, "6 4"))
        spots = [(ax.x(k), ax.y(least(code, k)[0])) for k in range(low, high + 1)]
        body += [path(spots, colour, width=0.8)] + [mark(x, y, shape, colour) for x, y in spots]
    body += key(90, 108, "square", GREEN, "generators 171 and 133") + key(330, 108, "disc", CYAN, "generators 5 and 7")
    body += key(400, 305, "", TEXT3, "free distance, 5 or 10", "6 4")
    return svg("Least distance of two tail-biting codes for each message length", 368, body)


def wrong_circle():
    """The two passes of the wrap-around decoder on the received word that defeats it."""
    y = pulses([int(c) for c in BAD_WORD])
    log = wrap(y, SMALL)[3]
    price, best = exact(y, SMALL)
    body = heading("The decoder stops on a closed path that is not the nearest",
                   f"generators 5 and 7, received {' '.join(BAD_WORD[i:i + 2] for i in range(0, 10, 2))}")
    dx, dy = 104, 48
    for number, (metrics, start, end, bits) in enumerate(log):
        top = 100 + 252 * number
        at = spots_of(74, dx, top, dy, 6)
        before = [0] * 4 if number == 0 else log[number - 1][0]
        states, right = walk(bits, start)[0], walk(best, circular(best, 2))[0]
        body.append(text(74, top - 28, f"Pass {number + 1}", "middle", weight_="600"))
        for t in range(5):
            for s in range(4):
                for bit in (0, 1):
                    body.append(edge(at[t, s], at[t + 1, branches(SMALL)[s][bit][2]], TEXT3, 0.5))
            body.append(edge(at[t, right[t]], at[t + 1, right[t + 1]], ORANGE, 2.2, "6 4"))
            body.append(edge(at[t, states[t]], at[t + 1, states[t + 1]], GREEN, 2.8))
        for (t, s), (x, yy) in at.items():
            label = before[s] if t == 0 else metrics[s] if t == 5 else ""
            hot = states[t] == s
            body += node(x, yy, label, GREEN if hot else "currentColor", hot)
        for s in range(4):
            body.append(text(48, top + 4 + dy * STATES.index(s), f"{s:02b}", "end", mono=True))
        for t in range(5):
            body.append(text(74 + dx * (t + 0.5), top + 3 * dy + 32, BAD_WORD[2 * t:2 * t + 2], "middle", mono=True))
    body += key(74, 566, "", GREEN, "best path of the pass")
    body += key(330, 566, "", ORANGE, f"nearest closed path, distance {price}", "6 4")
    return svg("Two passes of the wrap-around decoder on a received word of ten bits", 582, body)


def simulated():
    """Message error rates of the code with 64 states and 32 message bits."""
    rows = [list(map(int, row.split())) for row in (DATA / "seven.txt").read_text(encoding="utf-8").splitlines()
            if not row.startswith("#")]
    body = heading("The tail is paid in energy, the open end in errors",
                   "message error rate, generators 171 and 133, 32 message bits, soft decisions")
    ax = Axes(0.8, 5.2, -6, 0, left=74, right=616, top=84, bottom=420)
    body += ax.frame([(v, str(v)) for v in range(1, 6)],
                     [(v, f'10<tspan dy="-5" font-size="9">{v}</tspan>' if v else "1") for v in range(-6, 1)],
                     "energy per message bit over noise density, in decibels", "error rate")
    series = ((0, "truncated", ORANGE, "triangle"), (1, "tail of zeros", CYAN, "disc"),
              (3, "tail-biting, wrap-around", VIOLET, "open"), (2, "tail-biting, exact", GREEN, "square"))
    for tail, colour in ((True, CYAN), (False, GREEN)):
        curve = [(v / 20, bound(SEVEN, 32, tail, v / 20)[0]) for v in range(20, 101)]
        body.append(path([(ax.x(x), ax.y(math.log10(p))) for x, p in curve if 1e-6 <= p <= 1], colour, "5 4", 1))
    for i, label, colour, shape in series:
        spots = [(ax.x(row[0]), ax.y(math.log10(row[2 + 3 * i] / row[1]))) for row in rows if row[2 + 3 * i]]
        if i != 3:
            body.append(path(spots, colour))
        body += [mark(x + (7 if i == 3 else 0), y, shape, colour) for x, y in spots]
    for (i, label, colour, shape), y in zip(series, (318, 338, 358, 378)):
        if i == 3:
            body += [mark(103, y - 4, shape, colour), text(123, y, label)]
        else:
            body += key(90, y, shape, colour, label)
    body += key(90, 398, "", TEXT3, "union bounds", "5 4")
    return svg("Message error rates of four decoders against the signal-to-noise ratio, with two bounds", 468, body)


CHARTS = {
    "fig-84-1-deleted-bits.svg": deleted_bits,
    "fig-84-2-endless-message.svg": endless_message,
    "fig-84-3-work-by-rate.svg": work,
    "fig-84-4-nested-patterns.svg": nested,
    "fig-84-5-last-bits.svg": last_bits,
    "fig-84-6-closed-path.svg": closed_path,
    "fig-84-7-distance-by-length.svg": distances,
    "fig-84-8-wrong-circle.svg": wrong_circle,
    "fig-84-9-simulated-rates.svg": simulated,
}


def main():
    parser = argparse.ArgumentParser(description="Draw the figures of chapter 84.")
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
