"""Draw the figures of chapter 76 of Error Correction Coding, "Hybrid ARQ".

    python3 python/ch76_charts.py
    python3 python/ch76_charts.py --out /tmp/charts

Eight figures, written as SVG into the website's figure folder. The numbers in
them come from ch76_hybrid_arq.py and from the record of the simulation.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, line, rect, svg, text
from ch58_charts import Axes, key, mark, path
from ch76_hybrid_arq import (COPY_1, COPY_2, FIRST, SECOND, USES, WORDS, encode, goodput, information,
                             least, ratio, read_record, residual, union)

W = 640


def strip(x, y, values, size=24, colour="", hot=()):
    """A row of cells, the hot ones filled, outlined and bold."""
    out = []
    for i, v in enumerate(values):
        on = i in hot
        out += [rect(x + i * size, y, size, size, fill=BG2 if on else "none", stroke=colour if on else TEXT3,
                     width=1.8 if on else 0.6),
                text(x + (i + 0.5) * size, y + size / 2 + 4, str(v), "middle", mono=True, size=12,
                     fill=colour if on else "", weight_="600" if on else "")]
    return out


def two_rounds():
    word = encode("1011")
    received = word[:8]
    received[1] ^= 1
    received[4] ^= 1
    out = [text(20, 24, "sender", weight_="600"), text(380, 24, "receiver", weight_="600"),
           text(20, 52, "word of 1011, first eight bits")]
    out += strip(20, 62, word[:8])
    out += [line(224, 74, 370, 74, arrow=True), text(296, 66, "round 1", "middle")]
    out += [text(380, 52, "two bits arrive wrong")]
    out += strip(380, 62, received, colour=RED, hot=(1, 4))
    out += [text(380, 108, "four words lie at distance 2"),
            line(370, 128, 224, 128, RED, 1.2, "5 3", arrow=True), text(296, 120, "NACK", "middle", fill=RED),
            text(20, 154, "the four bits held back")]
    out += strip(20, 164, word[8:], colour=GREEN, hot=(0, 1, 2, 3))
    out += [line(224, 176, 370, 176, arrow=True), text(296, 168, "round 2", "middle")]
    out += [text(380, 154, "eight kept, four new")]
    out += strip(380, 164, received + word[8:], size=20, colour=GREEN, hot=(8, 9, 10, 11))
    out += [text(380, 208, "one word at distance 2, next at 4"),
            line(370, 228, 224, 228, GREEN, 1.2, "5 3", arrow=True), text(296, 220, "ACK", "middle", fill=GREEN),
            text(380, 232, "message 1011")]
    return svg("Eight bits that cannot be repaired, a refusal, and four more bits that settle the word", 250, out, W)


STYLES = (("disc", ORANGE, "6 3"), ("square", GREEN, ""), ("open", CYAN, "2 3"))
NAMES = ("parity (8,7), plain ARQ", "type I, (8,4,4) code", "(7,4) correction alone")


def throughput_curves():
    ax = Axes(-3, math.log10(0.3), 0, 0.9, left=70, right=616, top=34, bottom=300)
    out = ax.frame([(math.log10(p), f"{p:g}") for p in (0.001, 0.003, 0.01, 0.03, 0.1, 0.3)],
                   [(v / 10, f"{v / 10:.1f}") for v in range(0, 10, 3)], "bit error probability", "correct throughput")
    span = -3 - math.log10(0.3)
    for k, ((_, rate, use), (shape, colour, dash), name) in enumerate(zip(USES, STYLES, NAMES)):
        logs = [-3 - span * i / 80 for i in range(81)]
        points = [(ax.x(v), ax.y(goodput(rate, use, 10 ** v))) for v in logs]
        out.append(path(points, colour, dash))
        out += [mark(px, py, shape, colour) for px, py in points[8 * k // 3::16]]
        out += key(100, 234 + 20 * k, shape, colour, name, dash)
    for p, rate, use, label in ((0.0592131, *USES[2][1:], "0.0592"), (3 / 35, *USES[1][1:], "0.0857")):
        x = ax.x(math.log10(p))
        y = ax.y(goodput(rate, use, p))
        out += [line(x, y, x, 300, TEXT3, 0.8, "2 2"), text(x - 5 if p < 0.07 else x + 5, 292, label,
                                                          "end" if p < 0.07 else "start", mono=True, size=11)]
    return svg("Correct throughput of three uses of a short code against the bit error probability", 346, out, W)


def residual_curves():
    ax = Axes(-3, -1, -8, 0, left=70, right=616, top=34, bottom=300)
    out = ax.frame([(math.log10(p), f"{p:g}") for p in (0.001, 0.003, 0.01, 0.03, 0.1)],
                   [(v, f"1e{v}" if v else "1") for v in range(-8, 1, 2)], "bit error probability",
                   "share of accepted words that are wrong")
    for k, ((_, _, use), (shape, colour, dash), name) in enumerate(zip(USES, STYLES, NAMES)):
        points = [(ax.x(-3 + i / 40), ax.y(math.log10(residual(use, 10 ** (-3 + i / 40))))) for i in range(81)]
        out.append(path(points, colour, dash))
        out += [mark(px, py, shape, colour) for px, py in points[8 * k // 3::16]]
        out += key(390, 252 + 18 * k, shape, colour, name, dash)
    out += [line(70, ax.y(-3), 616, ax.y(-3), RED, 1, "8 3"), text(610, ax.y(-3) + 14, "limit 0.001", "end", fill=RED)]
    return svg("Share of wrong words among the accepted ones for three uses of a short code", 346, out, W)


def copies():
    truth = encode("1011")[:6]
    total = [a + b for a, b in zip(COPY_1, COPY_2)]
    out = []
    for r, (name, values, verdict) in enumerate((("copy 1", COPY_1, "decoded 1100"), ("copy 2", COPY_2, "decoded 1001"),
                                                 ("sum", total, "decoded 1011"))):
        middle = 100 + 116 * r
        good = r == 2
        out += [text(16, middle - 4, name, weight_="600"), text(16, middle + 14, verdict, fill=GREEN if good else RED),
                line(130, middle, 624, middle)]
        for i, v in enumerate(values):
            x = 150 + 80 * i
            wrong = (v < 0) != (truth[i] == 1)
            colour = RED if wrong else GREEN
            h = abs(v) * 14
            out += [rect(x, middle - h if v > 0 else middle, 36, h, fill="none" if wrong else BG2, stroke=colour,
                         width=1.6, dash="4 2" if wrong else ""),
                    text(x + 42, middle - 6 if v > 0 else middle + 15, f"{v:.1f}", mono=True, size=11, fill=colour)]
    out += [text(16, 28, "bit sent")]
    out += [text(168 + 80 * i, 28, str(b), "middle", mono=True, weight_="600") for i, b in enumerate(truth)]
    out += [text(130, 400, "dashed outline: the sign of the value gives the wrong bit")]
    return svg("Two received copies of six bits and their sum", 416, out, W)


def nested():
    out = [text(20, 28, "bit"), text(480, 28, "bits"), text(530, 28, "rate"), text(580, 28, "distance")]
    out += [text(75 + 32 * i + 16, 28, str(i + 1), "middle", mono=True, size=11) for i in range(12)]
    rows = ((6, "2/3"), (7, "4/7"), (8, "1/2"), (10, "2/5"), (12, "1/3"))
    before = 0
    for r, (n, rate) in enumerate(rows):
        y = 42 + 38 * r
        for i in range(12):
            sent, new = i < n, before <= i < n
            out.append(rect(75 + 32 * i, y, 32, 24, fill=BG2 if sent else "none", stroke=GREEN if new else TEXT3,
                            width=1.8 if new else 0.6, dash="" if sent else "2 3"))
            if sent:
                out.append(text(91 + 32 * i, y + 16, "new" if new else "kept", "middle", size=10,
                                fill=GREEN if new else TEXT3))
        out += [text(490, y + 16, str(n), "middle", mono=True), text(542, y + 16, rate, "middle", mono=True),
                text(604, y + 16, str(least(range(n))), "middle", mono=True, weight_="600")]
        before = n
    return svg("Five nested puncturing patterns of the (12,4,6) code", 240, out, W)


def two_informations():
    ax = Axes(-10, 9, 0, 2, left=70, right=616, top=34, bottom=300)
    out = ax.frame([(v, str(v)) for v in range(-9, 10, 3)], [(v / 2, f"{v / 2:.1f}") for v in range(5)],
                   "signal-to-noise ratio of each value, dB", "bits of information from two values")
    grid = [-10 + i / 4 for i in range(77)]
    curves = ((lambda g: 2 * information(g), "square", GREEN, "", "two different bits"),
              (lambda g: information(2 * g), "disc", ORANGE, "6 3", "one bit sent twice"),
              (information, "", TEXT3, "2 3", "one value alone"))
    for k, (f, shape, colour, dash, name) in enumerate(curves):
        points = [(ax.x(v), ax.y(f(ratio(v)))) for v in grid]
        out.append(path(points, colour, dash))
        if shape:
            out += [mark(px, py, shape, colour) for px, py in points[4 * k::12]]
        out += key(96, 54 + 18 * k, shape, colour, name, dash)
    return svg("Mutual information from two different bits and from one bit sent twice", 346, out, W)


def measured():
    ax = Axes(-2.3, 4.3, -3.5, 0, left=70, right=616, top=34, bottom=310)
    out = ax.frame([(v, str(v)) for v in (-2, 0, 2, 4)], [(v, f"1e{v}" if v else "1") for v in range(-3, 1)],
                   "signal-to-noise ratio of each value, dB", "share of words decoded wrongly")
    rows = read_record()
    curves = ((FIRST, 2, "disc", RED, "6 3", "bits 1 to 6"), (SECOND, 3, "triangle", TEXT3, "2 3", "bits 7 to 12 alone"),
              (FIRST * 2, 4, "open", ORANGE, "8 3", "bits 1 to 6, twice"),
              (FIRST + SECOND, 5, "square", GREEN, "", "bits 1 to 12"))
    for k, (places, column, shape, colour, dash, name) in enumerate(curves):
        logs = [(v / 20, math.log10(union(places, ratio(v / 20)))) for v in range(-46, 87)]
        out.append(path([(ax.x(a), ax.y(b)) for a, b in logs if b <= 0], colour, dash, 1))
        for row in rows:
            share = row[column] / row[1]
            half = 1.96 * math.sqrt(share * (1 - share) / row[1])
            x = ax.x(row[0])
            out += [line(x, ax.y(math.log10(share - half)), x, ax.y(math.log10(share + half)), colour, 1.2),
                    mark(x, ax.y(math.log10(share)), shape, colour)]
        out += key(92, 210 + 17 * k, shape, colour, name, dash)
    return svg("Simulated word error rates of one piece, a repeated piece and two pieces", 356, out, W)


def circular():
    left, scale = 40, 560 / 66
    out = [text(left, 30, "buffer of 66 blocks, base graph 1", weight_="600"),
           rect(left, 72, 20 * scale, 34, fill=BG2), rect(left + 20 * scale, 72, 46 * scale, 34),
           text(left + 10 * scale, 93, "message, 20 blocks", "middle", size=11),
           text(left + 43 * scale, 93, "parity, 46 blocks", "middle", size=11)]
    for version, start, colour in ((0, 0, CYAN), (1, 17, ORANGE), (2, 33, GREEN), (3, 56, RED)):
        x = left + start * scale
        y = 160 + 34 * version
        out += [line(x, 58, x, y, colour, 1, "3 3"), text(x + 3, 62, str(start), mono=True, size=11, fill=colour)]
        length = 12000 / 384
        end = start + length
        out.append(rect(x, y - 8, (min(end, 66) - start) * scale, 16, fill=BG2, stroke=colour, width=1.6))
        out.append(text(x + 8, y + 4, f"version {version}", size=11, fill=colour))
        if end > 66:
            out += [rect(left, y - 8, (end - 66) * scale, 16, fill=BG2, stroke=colour, width=1.6),
                    text(left + (end - 66) * scale + 8, y + 4, "wraps to the start", size=11, fill=colour)]
    out += [text(328, 128, "bits sent, 31.25 blocks each", size=11)]
    return svg("The circular buffer of 5G NR and the starting points of its four redundancy versions", 286, out, W)


CHARTS = {
    "fig-76-1-two-rounds.svg": two_rounds,
    "fig-76-2-throughput.svg": throughput_curves,
    "fig-76-3-residual.svg": residual_curves,
    "fig-76-4-two-copies.svg": copies,
    "fig-76-5-nested-patterns.svg": nested,
    "fig-76-6-information.svg": two_informations,
    "fig-76-7-simulated.svg": measured,
    "fig-76-8-circular-buffer.svg": circular,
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
