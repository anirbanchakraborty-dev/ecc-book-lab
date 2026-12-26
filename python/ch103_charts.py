"""Draw the figures of chapter 103 of Error Correction Coding, "Belief Propagation".

    python3 python/ch103_charts.py                  # writes the figures into the website's folder
    python3 python/ch103_charts.py --out figures    # writes them somewhere else

Every message is computed by ch103_belief_propagation.py and every count is read from data/ch103/. It
needs Python 3.10 or later and its standard library only.
"""

import argparse
import math
from pathlib import Path

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dot, line, rect, svg, text, wire, xor_right
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch80_lab_soft_decision_gain import wilson
from ch101_charts import circle, square
from ch101_ldpc_codes_and_tanner_graphs import SMALL
from ch103_belief_propagation import CHAIN, OPEN, TREE, exact, iterate, phi, read, table

RATIOS = [4 * y for y in OPEN]


def signed(v, digits=3):
    return f"{v:+.{digits}f}"


def iteration():
    body = heading("One iteration on the graph of six bits and four checks",
                   "Each check answers a bit from the ratios of its other two bits.")
    _, back, totals = iterate(SMALL, RATIOS, 1)[0]
    bit_x = [140 + 90 * j for j in range(6)]
    check_x = [185, 320, 455, 545]
    for i, row in enumerate(SMALL):
        for j in row:
            body.append(line(bit_x[j], 118, check_x[i], 216, GREEN if j == 1 else TEXT3, 2.4 if j == 1 else 1))
    body.append(text(10, 92, "received", fill=TEXT3))
    for j, x in enumerate(bit_x):
        hot = j == 1
        body.append(text(x, 92, signed(RATIOS[j], 1), "middle", mono=True, fill=ORANGE if hot else ""))
        body += circle(x, 118, 13, str(j + 1), GREEN if hot else "currentColor", 2.4 if hot else 1.4)
    for i, x in enumerate(check_x):
        body += square(x, 216, 13, "ABCD"[i])
    for y, label in ((262, "one check"), (284, "the other"), (314, "total"), (336, "decision")):
        body.append(text(10, y, label, fill=TEXT3))
    body.append(line(96, 294, 624, 294, TEXT3, 0.8))
    for j, x in enumerate(bit_x):
        seen = [i for i, row in enumerate(SMALL) if j in row]
        colour = GREEN if j == 1 else ""
        for y, i in zip((262, 284), seen):
            body.append(text(x, y, f"{'ABCD'[i]} {signed(back[i, j])}", "middle", mono=True, size=11, fill=colour))
        body.append(text(x, 314, signed(totals[j]), "middle", mono=True, fill=colour, weight_="600"))
        body.append(text(x, 336, str(int(totals[j] < 0)), "middle", mono=True, fill=colour))
    return svg("The messages and the totals of one iteration of belief propagation on a graph of six bits", 352, body)


def rules():
    body = heading("The two rules, each leaving out the edge it answers",
                   "Check A answers bit 2 in iteration 1, and bit 2 answers check A in iteration 2.")
    steps = iterate(SMALL, RATIOS, 2)
    body += [wire([(60, 110), (147, 159)], arrow=True), wire([(60, 230), (147, 181)], arrow=True),
             line(270, 178, 186, 178, ORANGE, 1.4, "3 3"), wire([(184, 162), (268, 162)], arrow=True)]
    body += circle(60, 110, 14, "1") + circle(60, 230, 14, "3") + circle(284, 170, 14, "2") + square(166, 170, 16, "A")
    body += [text(84, 104, signed(RATIOS[0], 1), mono=True), text(84, 246, signed(RATIOS[2], 1), mono=True),
             text(226, 150, signed(steps[0][1][0, 1]), "middle", mono=True, fill=GREEN),
             text(226, 198, signed(RATIOS[1], 1), "middle", mono=True, fill=ORANGE),
             text(226, 214, "left out", "middle", fill=ORANGE, size=11)]
    body.append(line(326, 70, 326, 262, TEXT3, 0.6))
    body += [wire([(470, 100), (470, 152)], arrow=True), wire([(376, 170), (451, 170)], arrow=True),
             wire([(486, 162), (580, 162)], arrow=True), line(582, 178, 486, 178, ORANGE, 1.4, "3 3")]
    body += circle(470, 170, 16, "2") + square(362, 170, 14, "C") + square(598, 170, 14, "A")
    body += [text(470, 92, f"received {signed(RATIOS[1], 1)}", "middle"),
             text(414, 160, signed(steps[0][1][2, 1]), "middle", mono=True),
             text(534, 150, signed(steps[1][0][0, 1]), "middle", mono=True, fill=GREEN),
             text(534, 198, signed(steps[0][1][0, 1]), "middle", mono=True, fill=ORANGE),
             text(534, 214, "left out", "middle", fill=ORANGE, size=11)]
    return svg("The check rule and the bit rule, each leaving out what the answered edge brought", 272, body)


def reach():
    body = heading("What the total of bit 1 has counted on a graph without cycles",
                   "Three checks lie on the way from bit 1 to bit 7, so three iterations are enough.")
    ratios = [4 * y for y in TREE]
    truth = exact(CHAIN, ratios)[0]
    bit_x = [56 + 88 * j for j in range(7)]
    for i, row in enumerate(CHAIN):
        for j in row:
            body.append(line(bit_x[j], 114, bit_x[row[1]], 188, TEXT3, 1.2))
        body += square(bit_x[row[1]], 188, 13, "ABC"[i])
    for j, x in enumerate(bit_x):
        body.append(text(x, 88, signed(ratios[j], 1), "middle", mono=True))
        body += circle(x, 114, 13, str(j + 1), GREEN if j == 0 else "currentColor", 2.4 if j == 0 else 1.4)
    for t, step in enumerate(iterate(CHAIN, ratios, 3)):
        y, right = 246 + 36 * t, bit_x[CHAIN[t][2]]
        body += [line(bit_x[0], y, right, y, GREEN, 2.4), line(bit_x[0], y - 5, bit_x[0], y + 5, GREEN, 2.4),
                 line(right, y - 5, right, y + 5, GREEN, 2.4),
                 text(bit_x[0] + 8, y - 8, f"iteration {t + 1}, total {step[2][0]:.3f}")]
    body.append(text(320, 344, f"sum over all 16 code words {truth[0]:.3f}", "middle", fill=GREEN))
    return svg("The part of a chain of three checks that the total of bit 1 has counted after each iteration", 356, body)


def growth():
    body = heading("The ratio of bit 1 on the graph with cycles", "The opening word, iterated without the stopping test")
    steps = iterate(SMALL, RATIOS, 20)
    axes = Axes(0, 20, 0, 80, left=74, right=610, top=82, bottom=290)
    body += axes.frame([(v, str(v)) for v in range(0, 21, 5)], [(v, str(v)) for v in range(0, 81, 20)], "iteration", "size of the ratio")
    truth = abs(exact(SMALL, RATIOS)[0][0])
    body.append(line(axes.x(0), axes.y(truth), axes.x(20), axes.y(truth), GREEN, 2, "8 3"))
    at = [(axes.x(t), axes.y(abs(v))) for t, v in enumerate([RATIOS[0]] + [s[2][0] for s in steps])]
    body += [path(at, RED)] + [mark(x, y, "disc", RED) for x, y in at]
    body += key(100, 104, "disc", RED, "belief propagation") + key(100, 122,"", GREEN, f"sum over all 8 code words, {truth:.3f}", "8 3")
    return svg("The size of the ratio of bit 1 grows with every iteration and leaves the exact value behind", 342, body)


def function():
    body = heading("The function that turns a product into a sum", "It is its own inverse, so the curve is symmetric about the diagonal.")
    axes = Axes(0, 6, 0, 6, left=170, right=470, top=78, bottom=378)
    body += axes.frame([(v, str(v)) for v in range(7)], [(v, str(v)) for v in range(7)], "size of a ratio, x", "phi(x)")
    body.append(line(axes.x(0), axes.y(0), axes.x(6), axes.y(6), TEXT3, 0.8, "3 3"))
    body.append(path([(axes.x(x), axes.y(phi(x))) for x in (0.005 * 1.03 ** k for k in range(241)) if phi(x) <= 6 and x <= 6], GREEN, width=2.2))
    body += [mark(axes.x(k / 4), axes.y(table(k) / 4), "ring", ORANGE) for k in range(25) if table(k) <= 24]
    body += key(210, 107, "", GREEN, "exact") + key(210, 157, "ring", ORANGE, "table, 5 bits")
    return svg("The function phi with the entries of a lookup table on five-bit sizes", 430, body)


def series(axes, data, shape, colour, dash=""):
    """data holds (x, wrong, words). A point with no wrong word has no place on the axis."""
    at = [(axes.x(x), axes.y(math.log10(k / n)), k, n) for x, k, n in data if k]
    out = [path([p[:2] for p in at], colour, dash)]
    for x, y, k, n in at:
        low, high = wilson(k, n)
        out.append(line(x, axes.y(math.log10(max(low, 10 ** axes.lim[2]))), x, axes.y(math.log10(high)), colour, 1))
    return out + [mark(x, y, shape, colour) for x, y, _, _ in at]


def long_code():
    body = heading("Five decoders on the same received words", "(3, 6) code of length 1008 and dimension 506, 95 per cent intervals")
    rows = read("large")
    axes = Axes(0.8, 6.2, -5, 0, left=74, right=610, top=82, bottom=330)
    body += axes.frame([(v, str(v)) for v in range(1, 7)], [(e, f"1e{e}" if e else "1") for e in range(-5, 1)],
                       "Eb/N0 in dB", "share of words not decoded")
    look = (("flip most", "open", TEXT3, "3 3"), ("serial", "ring", ORANGE, "6 3"), ("A", "triangle", CYAN, "8 3"), ("belief propagation", "disc", GREEN, ""))
    for d, (name, shape, colour, dash) in enumerate(look):
        body += series(axes, [(r[0] / 100, r[8 + 6 * d], r[1]) for r in rows], shape, colour, dash)
        body += key((60, 190, 300, 380)[d], 396, shape, colour, name, dash)
    return svg("Word error rates of belief propagation and of three hard-decision decoders on one long code", 412, body)


def short_code():
    body = heading("Belief propagation beside the most likely word", "Code of length 20 and dimension 7, 95 per cent intervals")
    rows = read("small")
    axes = Axes(-0.3, 6.3, -3, 0, left=74, right=610, top=82, bottom=330)
    body += axes.frame([(v, str(v)) for v in (0, 2, 4, 6)], [(e, f"1e{e}" if e else "1") for e in range(-3, 1)],
                       "Eb/N0 in dB", "share of words")
    look = ((2, "disc", GREEN, "", "belief propagation, wrong"), (3, "ring", RED, "3 3", "wrong but valid"), (8, "square", CYAN, "8 3", "most likely, wrong"))
    for (at, shape, colour, dash, name), x in zip(look, (40, 270, 430)):
        body += series(axes, [(r[0] / 100, r[at], r[1]) for r in rows], shape, colour, dash)
        body += key(x, 396, shape, colour, name, dash)
    return svg("Word error rates of belief propagation and of maximum-likelihood decoding on a short code", 412, body)


def adder(x, y, w=48, h=48):
    """An adder, a rectangle with the qualifying symbol sigma drawn as a line."""
    cx, cy = x + w / 2, y + h / 2
    return [rect(x, y, w, h, fill=BG2), wire([(cx + 7, cy - 6), (cx + 7, cy - 9), (cx - 7, cy - 9), (cx + 1, cy), (cx - 7, cy + 9), (cx + 7, cy + 9), (cx + 7, cy + 6)], width=1.6)]


def node():
    body = heading("The path of one edge through a check node of weight 6", "The two sums of six are shared, and the rest is repeated for every edge.")
    body += [text(10, 118, "size"), wire([(10, 126), (86, 126)], arrow=True), rect(88, 102, 58, 48, fill=BG2), text(117, 130, "ROM", "middle"),
             wire([(146, 126), (236, 126)], arrow=True)]
    body += adder(238, 102)
    body += [wire([(262, 76), (262, 100)], arrow=True), text(272, 86, "from the ROMs of the other five edges", size=11, fill=TEXT3),
             text(320, 118, "sum of six", size=11), wire([(286, 126), (396, 126)], arrow=True)]
    body += adder(398, 102)
    body += [dot(180, 126), wire([(180, 126), (180, 176), (422, 176), (422, 152)], arrow=True), text(300, 192, "own share, subtracted", "middle", size=11),
             wire([(446, 126), (500, 126)], arrow=True), rect(502, 102, 58, 48, fill=BG2), text(531, 130, "ROM", "middle"),
             wire([(560, 126), (630, 126)], arrow=True), text(630, 118, "size", "end")]
    body += [text(10, 252, "sign"), wire([(10, 260), (241, 260)])] + xor_right(262, 252)
    body += [wire([(212, 244), (241, 244)]), text(206, 240, "other five signs", "end", size=11, fill=TEXT3),
             wire([(282, 252), (401, 252)]), text(292, 244, "parity of six", size=11)] + xor_right(422, 260)
    body += [dot(180, 260), wire([(180, 260), (180, 300), (380, 300), (380, 268), (401, 268)]), text(280, 316, "own sign, removed", "middle", size=11),
             wire([(442, 260), (630, 260)], arrow=True), text(630, 252, "sign", "end")]
    return svg("The size path and the sign path of one edge through a check node of weight six", 330, body)


CHARTS = {
    "fig-103-1-one-iteration.svg": iteration,
    "fig-103-2-extrinsic-rules.svg": rules,
    "fig-103-3-reach-on-a-chain.svg": reach,
    "fig-103-4-growing-ratios.svg": growth,
    "fig-103-5-phi-function.svg": function,
    "fig-103-6-long-code.svg": long_code,
    "fig-103-7-short-code.svg": short_code,
    "fig-103-8-check-node.svg": node,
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
