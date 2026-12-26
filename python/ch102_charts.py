"""Draw the figures of chapter 102 of Error Correction Coding, "Erasure Decoding and Bit Flipping".

    python3 python/ch102_charts.py                  # writes the figures into the website's folder
    python3 python/ch102_charts.py --out figures    # writes them somewhere else

Every decoder run is computed by ch102_erasure_decoding_and_bit_flipping.py and every count is read from
data/ch102/. It needs Python 3.10 or later and its standard library only.
"""

import argparse
import math
from pathlib import Path

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dff, dot, line, rect, svg, text, wire, xor_right
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch74_charts import majority
from ch80_lab_soft_decision_gain import wilson
from ch101_charts import circle, square
from ch102_erasure_decoding_and_bit_flipping import EIGHT, FOUR, PAIRS, ones, peel, read, run


def unknown(x, y, r):
    """A bit node whose bit is missing."""
    return [f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{BG2}" stroke="{ORANGE}" stroke-width="2" stroke-dasharray="3 3"/>',
            text(x, y + 4, "?", "middle", fill=ORANGE, mono=True)]


def filling():
    body = heading("Three missing bits, filled in one at a time", "A dashed node is missing. The thick edges belong to the check that fills one in.")
    sent, missing = 0b110011, 0b010011
    steps, _ = peel(FOUR, missing)
    titles = ["bits 1, 2 and 5 are missing"] + [f"{'ABCD'[i]} fills in bit {j + 1}" for i, j in steps]
    for n, title in enumerate(titles):
        x0, y0 = 30 + 310 * (n % 2), 78 + 176 * (n // 2)
        used = steps[n - 1] if n else (None, None)
        if n:
            missing &= ~(1 << used[1])
        body.append(text(x0 + 135, y0, title, "middle", weight_="600"))
        bit_x = [x0 + 10 + 50 * j for j in range(6)]
        check_x = [x0 + 45 + 60 * i for i in range(4)]
        for i, row in sorted(enumerate(FOUR), key=lambda e: e[0] == used[0]):
            for j in ones(row):
                body.append(line(bit_x[j], y0 + 44, check_x[i], y0 + 118, GREEN if i == used[0] else TEXT3, 2.8 if i == used[0] else 1))
        for j in range(6):
            body.append(text(bit_x[j], y0 + 26, str(j + 1), "middle", fill=TEXT3, size=11))
            if missing >> j & 1:
                body += unknown(bit_x[j], y0 + 44, 12)
            else:
                body += circle(bit_x[j], y0 + 44, 12, str(sent >> j & 1), GREEN if j == used[1] else "currentColor", 2.4 if j == used[1] else 1.4)
        for i in range(4):
            body += square(check_x[i], y0 + 118, 12, "ABCD"[i], GREEN if i == used[0] else "currentColor", 2.4 if i == used[0] else 1.4)
    return svg("Four states of a small graph while three missing bits are filled in one at a time", 400, body)


def stopped():
    body = heading("Bits 2, 3 and 4 of the (8, 4) code are missing", "Rows A to D each see none of them or at least two. The sum of A and C sees one.")
    missing = 0b1110
    rows = EIGHT + [EIGHT[0] ^ EIGHT[2]]
    names = ["A", "B", "C", "D", "A+C"]
    bit_x = [75 + 70 * j for j in range(8)]
    check_x = [80, 195, 310, 425, 560]
    thick = []
    for i, row in enumerate(rows):
        for j in ones(row):
            hot = missing >> j & 1
            colour = GREEN if i == 4 else ORANGE
            (thick if hot else body).append(line(bit_x[j], 100, check_x[i], 220, colour if hot else TEXT3, 2.6 if hot else 0.8, "3 3" if i == 4 and not hot else ""))
    body += thick
    for j, x in enumerate(bit_x):
        body.append(text(x, 78, str(j + 1), "middle", fill=TEXT3, size=11))
        body += unknown(x, 100, 13) if missing >> j & 1 else circle(x, 100, 13)
    for i, x in enumerate(check_x):
        half = 13 if i < 4 else 17
        body += square(x, 220 if i < 4 else 220, half, names[i], GREEN if i == 4 else "currentColor", 2.2 if i == 4 else 1.4)
        seen = (rows[i] & missing).bit_count()
        body.append(text(x, 258, f"sees {seen}", "middle", fill=GREEN if i == 4 else "", weight_="600" if i == 4 else ""))
    return svg("Tanner graph of an (8, 4) code with a stopping set of three bits and one added check that breaks it", 276, body)


def bars(axes, points, colour):
    """The 95 per cent intervals of the points as upright strokes."""
    return [line(axes.x(x), axes.y(math.log10(low)), axes.x(x), axes.y(math.log10(high)), colour, 1.2) for x, low, high in points]


def series(axes, data, shape, colour, dash=""):
    """data holds (x, wrong, words). A point with no wrong word has no place on the axis."""
    data = [d for d in data if d[1]]
    at = [(axes.x(x), axes.y(math.log10(k / n))) for x, k, n in data]
    return ([path(at, colour, dash)] + bars(axes, [(x, max(wilson(k, n)[0], 10 ** axes.lim[2]), wilson(k, n)[1]) for x, k, n in data], colour)
            + [mark(x, y, shape, colour) for x, y in at])


def erasures():
    body = heading("Peeling and solving on the (3, 6) code of length 1008", "200,000 words a point, the same erased bits for both, 95 per cent intervals")
    axes = Axes(0.35, 0.51, -5, 0, left=70, right=616, top=70, bottom=320)
    body += axes.frame([(v / 100, f"0.{v}") for v in range(36, 51, 2)], [(e, f"1e{e}" if e else "1") for e in range(-5, 1)],
                       "share of the bits that is erased", "share of the words with a bit still missing")
    data = read("erasure")
    body += series(axes, [(v[0] / 100, v[2], v[1]) for v in data], "disc", ORANGE)
    body += series(axes, [(v[0] / 100, v[3], v[1]) for v in data], "square", CYAN, "6 3")
    limit = axes.x(502 / 1008)
    body += [line(limit, 70, limit, 320, GREEN, 1.4, "3 3"), text(limit - 8, 292, "0.498", "end", fill=GREEN)]
    body += key(120, 376, "disc", ORANGE, "peeling") + key(300, 376, "square", CYAN, "solving the equations", "6 3")
    return svg("Word error rates of peeling and of solving the equations against the share of erased bits", 392, body)


def rounds():
    body = heading("Bits 1 and 2 are wrong, three decoders", "Pairs and matchings code, one row for each round, a filled cell is a wrong bit")
    for n, (name, title, note) in enumerate((("F", "every bit over half", "comes back for ever"), ("S", "one bit at a time", "right after 2 steps"),
                                             ("A", "algorithm A", "right after 3 rounds"))):
        x0, y0, cell = 44 + 204 * n, 104, 11
        seen = run(name, PAIRS, 15, 0b11)[:6]
        body.append(text(x0 + 7.5 * cell, 74, title, "middle", weight_="600"))
        for j in (0, 4, 9, 14):
            body.append(text(x0 + (j + 0.5) * cell, 96, str(j + 1), "middle", fill=TEXT3, size=10))
        for r, x in enumerate(seen):
            y = y0 + 20 * r
            body.append(text(x0 - 8, y + 10, str(r), "end", fill=TEXT3, size=10))
            for j in range(15):
                body.append(rect(x0 + j * cell, y, cell, 13, RED if x >> j & 1 else BG2, TEXT3, 0.7))
        body.append(text(x0 + 7.5 * cell, 248, note, "middle", fill=TEXT3))
    return svg("The wrong bits round by round under three decoders that start from the same two errors", 264, body)


def extrinsic():
    body = heading("A message leaves out what came along its own edge", "The thick arrow is the message. The grey edge brought the bit that it ignores.")
    body.append(text(160, 78, "from a bit to a check", "middle", weight_="600"))
    body.append(text(480, 78, "from a check to a bit", "middle", weight_="600"))
    x, y = 160, 150
    body += [line(x, 96, x, y - 16, arrow=True), text(x + 10, 112, "received bit")]
    for cx, label in ((60, "B"), (160, "C")):
        body.append(line(cx, 232, x + (cx - x) * 0.22, y + 18, arrow=True))
    body.append(line(268, 226, x + 24, y + 10, TEXT3, 1.2, "3 3"))
    body.append(line(x + 14, y + 20, 246, 236, GREEN, 2.4, arrow=True))
    body += circle(x, y, 15, "7")
    for cx, label in ((60, "B"), (160, "C"), (262, "A")):
        body += square(cx, 247, 13, label, GREEN if label == "A" else "currentColor", 2.2 if label == "A" else 1.4)
    body.append(text(160, 288, "received bit, unless enough others disagree", "middle"))
    x, y = 480, 226
    for j, bx in enumerate((380, 420, 460, 500, 540)):
        body.append(line(bx, 146, x + (bx - x) * 0.2, y - 16, arrow=True))
        body += circle(bx, 132, 13, str(j + 1))
    body.append(line(608, 149, x + 26, y - 1, TEXT3, 1.2, "3 3"))
    body.append(line(x + 18, y - 13, 587, 146, GREEN, 2.4, arrow=True))
    body += circle(602, 132, 13, "6", GREEN, 2.2)
    body += square(x, y, 14, "A")
    body.append(text(480, 288, "the sum of the other five", "middle"))
    return svg("The message from a bit node and the message from a check node, each formed from all other edges", 304, body)


def noise():
    body = heading("Five decoders on the binary symmetric channel", "200,000 words a point, the same errors for all, at most 50 rounds")
    data = read("noise")
    look = (("F", "open", TEXT3, "2 2"), ("M", "disc", ORANGE, ""), ("S", "ring", RED, "6 3"), ("A", "square", CYAN, ""), ("B", "triangle", GREEN, "8 3"))
    panels = ((3, 58, 306, 0.0085, 0.0365, range(10, 36, 5), "(3, 6), length 1008, A and B are the same"),
              (5, 366, 614, 0.0185, 0.0415, range(20, 41, 5), "(5, 10), length 1000"))
    for wc, left, right, x0, x1, ticks, title in panels:
        axes = Axes(x0, x1, -5, 0, left=left, right=right, top=106, bottom=328)
        body += axes.frame([(v / 1000, f"{v / 1000:.3f}") for v in ticks], [(e, f"1e{e}" if e else "1") for e in range(-5, 1)],
                           "share of the bits that is wrong", "" if wc == 5 else "share of words not corrected")
        body.append(text((left + right) / 2, 72, title, "middle", weight_="600"))
        for i, (name, shape, colour, dash) in enumerate(look):
            if (wc, name) != (3, "B"):
                body += series(axes, [(v[1] / 1000, v[3 + 6 * i], v[2]) for v in data if v[0] == wc], shape, colour, dash)
    names = ("flip all", "flip most", "serial", "A", "B")
    for x, name, (_, shape, colour, dash) in zip((50, 170, 300, 410, 490), names, look):
        body += key(x, 384, shape, colour, name, dash)
    return svg("Word error rates of five hard-decision decoders on two codes", 398, body)


def hardware():
    body = [text(20, 24, "A check node with three edges", weight_="600")]
    a, b, c = 92, 108, 140
    for name, y, end in (("a", a, 149), ("b", b, 149)):
        body += [text(30, y + 4, name, mono=True), wire([(44, y), (end, y)])]
    body += [text(30, c + 4, "c", mono=True), wire([(44, c), (214, c), (214, 116), (229, 116)])]
    body += xor_right(170, 100) + [wire([(190, 100), (229, 100)])] + xor_right(250, 108)
    body += [wire([(270, 108), (310, 108)]), dot(310, 108), text(300, 72, "sum of all", "end", size=11)]
    body.append(wire([(409, 76), (310, 76), (310, 172), (409, 172)]))
    body += [dot(310, 124), wire([(310, 124), (409, 124)])]
    body += [dot(80, a), wire([(80, a), (80, 48), (370, 48), (370, 92), (409, 92)])]
    body += [dot(104, b), wire([(104, b), (104, 158), (370, 158), (370, 140), (409, 140)])]
    body += [dot(128, c), wire([(128, c), (128, 188), (409, 188)])]
    for cy, label in ((84, "back along a: b + c"), (132, "back along b: a + c"), (180, "back along c: a + b")):
        body += xor_right(430, cy) + [wire([(450, cy), (486, cy)], arrow=True), text(494, cy + 4, label)]
    body.append(text(20, 236, "A bit node with three edges, algorithm A", weight_="600"))
    rails = {"y": 150, "a": 180, "b": 210, "c": 240}
    body += dff(70, 262) + [text(20, 278, "received", size=11), wire([(62, 274), (70, 274)]), wire([(114, 274), (150, 274)])]
    for name, y in (("a", 326), ("b", 356), ("c", 386)):
        body += [text(66, y + 4, name, mono=True), wire([(80, y), (rails[name], y)])]
    uses = (("ybc", "to a"), ("yac", "to b"), ("yab", "to c"), ("abc", "decision"))
    tops = [262, 326, 390, 454]
    taps = {name: [] for name in rails}
    for (names, label), top in zip(uses, tops):
        body += majority(310, top, 62, 48)
        for k, name in enumerate(names):
            y = top + 12 + 12 * k
            taps[name].append(y)
            body.append(wire([(rails[name], y), (310, y)]))
        if label != "decision":
            body += [wire([(372, top + 12), (420, top + 12)])] + dff(420, top) + [wire([(464, top + 12), (500, top + 12)], arrow=True), text(508, top + 16, label)]
        else:
            body += [wire([(372, top + 24), (500, top + 24)], arrow=True), text(508, top + 28, label)]
    starts = {"y": 274, "a": 326, "b": 356, "c": 386}
    for name, x in rails.items():
        ys = sorted(taps[name] + [starts[name]])
        body.append(wire([(x, ys[0]), (x, ys[-1])]))
        body += [dot(x, y) for y in ys[1:-1]]
    return svg("Gates of a check node and of a bit node that pass single bits", 516, body)


CHARTS = {
    "fig-102-1-filling-in.svg": filling,
    "fig-102-2-stopping-set.svg": stopped,
    "fig-102-3-peeling-and-solving.svg": erasures,
    "fig-102-4-round-by-round.svg": rounds,
    "fig-102-5-extrinsic-rule.svg": extrinsic,
    "fig-102-6-five-decoders.svg": noise,
    "fig-102-7-gates-of-the-nodes.svg": hardware,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", maxsplit=1)[0])
    parser.add_argument("--out", type=Path, default=default_out(), help="folder for the figures")
    options = parser.parse_args()
    options.out.mkdir(parents=True, exist_ok=True)
    for name, draw in CHARTS.items():
        (options.out / name).write_text(draw(), encoding="utf-8", newline="\n")
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
