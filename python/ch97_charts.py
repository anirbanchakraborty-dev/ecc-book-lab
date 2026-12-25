"""Draw the figures of chapter 97 of Error Correction Coding, "Turbo Decoder Architecture".

    python3 python/ch97_charts.py                # writes into the site's public/ folder
    python3 python/ch97_charts.py --out figures  # writes somewhere else

Every value that is drawn is computed with the functions of the number script or read from the
records in data/ch97/. Registers carry the clock wedge, a multiplexer is a trapezoid and a comparator
is a box marked COMP. Other boxes are modules or memories.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dot, line, rect, svg, text, wire
from ch48_charts import heading, strip
from ch58_charts import Axes, key, mark, path
from ch77_charts import module, mux, register
from ch97_turbo_decoder_architecture import ERRORS, SENT, SMALL_Q, SMALL_V, STOPS, opening, schedule

VIOLET = "var(--violet,#6b3fa0)"


def signed(values):
    return [str(v).replace("-", "\u2212") for v in values]


def cut():
    total, _, _ = opening()
    x, step = 236, 44
    body = heading("Eight trellis steps cut after the fourth", "Negative outputs decide for a 1")
    rows = (("sent message bit", SENT, ()), ("message value", signed(SMALL_V), ()), ("parity value", signed(SMALL_Q), ()),
            ("output, whole trellis", signed(total["whole"]), ()),
            ("window from equal metrics", signed(total["equal"]), (3,)),
            ("window after two training steps", signed(total["trained"]), ()))
    for i, (label, values, marked) in enumerate(rows):
        body += strip(x, 66 + 34 * i + (12 if i > 2 else 0), step, label, values, marked, ORANGE)
    body.append(line(x + 4 * step, 58, x + 4 * step, 282, TEXT3, 1.2, "4 3"))
    y = 224
    body += [text(x + 4 * step + 14, y + 6, "backward recursion starts here", size=11),
             wire([(x + 6 * step, y + 38), (x + 4 * step + 6, y + 38)], True, VIOLET, 2),
             text(x + 6 * step + 8, y + 42, "training", fill=VIOLET, size=11)]
    return svg("Received values and outputs of a trellis of eight steps cut into two windows", 296, body)


def windows():
    body = []
    unit, tall = 10, 12
    for left, trained, title in ((58, True, "With training"), (386, False, "With kept values")):
        run = schedule(16, 1, 4, 0, trained)
        late, base = int(trained), 268

        def at(cycle, place):
            return left + unit * cycle, base - tall * place

        body.append(text(left + unit * run["cycles"] / 2, 26, title, "middle", size=13, weight_="600"))
        for n in range(5):
            x0, y0 = at(0, 4 * n)
            body += [line(x0, y0, x0 + unit * run["cycles"], y0, TEXT3, 0.4, "3 3"), text(x0 - 7, y0 + 4, str(4 * n), "end")]
        for n in range(0, run["cycles"] + 1, 4):
            x0, y0 = at(n, 0)
            body += [line(x0, y0, x0, y0 + 4), text(x0, y0 + 19, str(n), "middle")]
        body += [line(left, base, left + unit * run["cycles"], base), line(left, base, left, base - 16 * tall),
                 text(left + unit * run["cycles"] / 2, base + 38, "clock cycle", "middle"),
                 text(left - 40, base - 16 * tall - 14, "place")]
        for j in range(4):
            if trained:
                colour, dash = (TEXT3, "2 3") if j == 0 else (VIOLET, "6 3")
                body.append(path([at(4 * j, 4 * j + 4), at(4 * j + 4, 4 * j)], colour, dash, 2))
            body += [path([at(4 * (j + late), 4 * j), at(4 * (j + late) + 4, 4 * j + 4)], CYAN, "", 2),
                     path([at(4 * (j + late) + 4, 4 * j + 4), at(4 * (j + late) + 8, 4 * j)], GREEN, "", 3.2)]
    body += [*key(58, 336, "", CYAN, "forward"), *key(168, 336, "", GREEN, "backward and output"),
             *key(358, 336, "", VIOLET, "training", "6 3"), *key(468, 336, "", TEXT3, "loading only", "2 3")]
    return svg("Recursions over clock cycles and places for two window schedules", 350, body)


def starts():
    ax = Axes(2.7, 6.3, -2.2, 0, left=70, right=620, top=36, bottom=296)
    body = ax.frame([(n, str(2 ** n)) for n in (3, 4, 5, 6)], [(-2, "0.01"), (-1, "0.1"), (0, "1")],
                    "window length W in trellis steps", "block error rate")
    whole = ax.y(math.log10(ERRORS[1, 1.0, 8][0] / 84000))
    body.append(line(ax.box[0], whole, ax.box[1], whole, TEXT3, 1.4, "6 3"))
    for first, shape, colour, dash in ((2, "tri", ORANGE, ""), (10, "disc", CYAN, ""), (6, "square", GREEN, "3 3")):
        points = [(ax.x(3 + i), ax.y(math.log10(ERRORS[first + i, 1.0, 8][0] / 84000))) for i in range(4)]
        body += [path(points, colour, dash), *[mark(x, y, shape, colour) for x, y in points]]
    body += [*key(76, 362, "tri", ORANGE, "equal metrics"), *key(214, 362, "disc", CYAN, "kept values"),
             *key(338, 362, "square", GREEN, "training", "3 3"), *key(440, 362, "", TEXT3, "whole recursion", "6 3")]
    return svg("Block error rate over the window length for three kinds of starting metrics", 376, body)


def recursion():
    body = heading("New forward metric of one state", "The thick path has to be passed in every clock cycle")
    for y, k in ((110, 0), (250, 1)):
        body += [text(12, y - 8, f"metric {k}"), text(12, y + 20, f"branch {k}"),
                 wire([(76, y - 12), (106, y - 12)], True, GREEN, 2), line(76, y + 16, 106, y + 16, arrow=True)]
        body += module(108, y - 28, 70, 56, "adder")
    body += [wire([(178, 110), (334, 110), (334, 155), (354, 155)], True),
             wire([(178, 250), (334, 250), (334, 205), (354, 205)], True),
             dot(200, 110), wire([(200, 110), (200, 172), (228, 172)], True, GREEN, 2),
             dot(200, 250), wire([(200, 250), (200, 212), (228, 212)], True, GREEN, 2)]
    body += [rect(230, 150, 84, 84, BG2, width=1.5), text(272, 184, "COMP", "middle", weight_="600"),
             text(272, 204, "difference", "middle", size=11), mux(356, 130, 40, 100),
             text(362, 159, "0", mono=True), text(362, 209, "1", mono=True)]
    body += [wire([(314, 222), (322, 222), (322, 272), (376, 272), (376, 227)], True), text(384, 268, "larger sum", size=11),
             wire([(272, 234), (272, 318), (338, 318)], True, GREEN, 2), text(264, 306, "distance", "end", size=11)]
    body += module(340, 294, 110, 48, "table of", "corrections")
    body += module(456, 152, 68, 56, "adder")
    body += [wire([(450, 318), (490, 318), (490, 210)], True, GREEN, 2), line(396, 180, 454, 180, arrow=True),
             line(524, 180, 546, 180, GREEN, 2, arrow=True)]
    body += register(548, 156, 72, 50, "metric")
    body += [wire([(620, 180), (631, 180), (631, 372), (440, 372)], True),
             text(432, 376, "to the adders of the two states that follow, in the next cycle", "end", size=11)]
    return svg("Two adders, a comparator, a multiplexer, a table of corrections, an adder and a register", 392, body)


def double():
    body = heading("Two trellis steps in one clock cycle for one state", "Each pair of paths shares the state in the middle")
    centres = (90, 146, 222, 278)
    for i, y in enumerate(centres):
        body += [text(10, y - 6, f"metric {i}"), text(10, y + 18, f"two-step branch {i}"),
                 line(126, y - 10, 150, y - 10, arrow=True), line(126, y + 14, 150, y + 14, arrow=True)]
        body += module(152, y - 22, 70, 44, "adder")
    for top in (0, 2):
        a, b = centres[top], centres[top + 1]
        middle = (a + b) / 2
        body += [wire([(222, a), (246, a), (246, middle - 10), (272, middle - 10)], True),
                 wire([(222, b), (246, b), (246, middle + 10), (272, middle + 10)], True)]
        body += module(274, middle - 24, 86, 48, "join")
    body += [wire([(360, 118), (388, 118), (388, 174), (414, 174)], True),
             wire([(360, 250), (388, 250), (388, 194), (414, 194)], True), *module(416, 160, 86, 48, "join"),
             line(502, 184, 528, 184, arrow=True), *register(530, 158, 88, 52, "metric")]
    body.append(text(320, 330, "A join is a comparator, a multiplexer, a table of corrections and an adder.", "middle", fill=TEXT3))
    return svg("Four adders and a tree of three joins in front of a register", 346, body)


def decoder():
    body = [rect(108, 262, 522, 112, "none", TEXT3, 1.2, 3, "4 3"), text(372, 390, "one of eight equal units", "middle", fill=TEXT3)]
    body += module(10, 74, 86, 50, "address", "generator")
    for x, a, b in ((112, "parity values", "16 banks"), (292, "message values", "8 banks"), (476, "extrinsic values", "8 banks")):
        body += [*module(x, 74, 132, 50, a, b), line(x + 66, 44, x + 66, 72, arrow=True)]
    body += [wire([(53, 74), (53, 44), (542, 44)]), dot(178, 44), dot(358, 44), text(300, 34, "addresses", "middle")]
    body += [*module(292, 168, 316, 40, "permutation network"), line(358, 124, 358, 166, arrow=True),
             line(520, 124, 520, 166, arrow=True), line(576, 168, 576, 126, GREEN, 2, arrow=True)]
    body += [wire([(148, 124), (148, 300)], True), dot(148, 290), wire([(148, 290), (250, 290), (250, 300)], True),
             wire([(330, 208), (330, 236), (176, 236), (176, 300)], True), dot(176, 276),
             wire([(176, 276), (278, 276), (278, 300)], True)]
    for x, a, b in ((120, "input", "buffer"), (222, "forward", "recursion"), (324, "metric", "memory"),
                    (426, "backward", "recursion"), (532, "output", "")):
        lines = (a, b) if b else (a,)
        body += register(x, 302, 84, 50, *lines) if a in ("forward", "backward") else module(x, 302, 84, 50, *lines)
    body += [line(306, 327, 322, 327, arrow=True), wire([(366, 302), (366, 282), (556, 282), (556, 300)], True),
             line(510, 327, 530, 327, arrow=True), wire([(162, 352), (162, 364), (574, 364), (574, 354)], True),
             dot(490, 364), line(490, 364, 490, 354, arrow=True),
             wire([(592, 302), (592, 210)], True, GREEN, 2), text(584, 238, "4 pipeline registers", "end", size=11)]
    body += [*module(288, 408, 156, 40, "kept metrics"), wire([(256, 352), (256, 436), (286, 436)], True),
             wire([(288, 420), (272, 420), (272, 354)], True), wire([(444, 420), (456, 420), (456, 354)], True),
             wire([(472, 352), (472, 436), (446, 436)], True)]
    return svg("Memories, permutation network and one of eight units of the turbo decoder", 460, body)


def stopping():
    ax = Axes(0.4, 8.6, 0, 50, left=64, right=620, top=36, bottom=276)
    body = ax.frame([(n, str(n)) for n in range(1, 9)], [(n, str(n)) for n in range(0, 51, 10)],
                    "iterations made", "percent of the blocks")
    for rule, colour, shift in ((0, ORANGE, -22), (1, CYAN, 2)):
        for n, made in enumerate(STOPS[rule, 1.0][2:10], 1):
            top = ax.y(100 * made / 84000)
            if made:
                body.append(rect(ax.x(n) + shift, top, 20, 276 - top, BG2 if rule == 0 else colour, colour, 1.5))
    body += [rect(150, 330, 16, 12, BG2, ORANGE, 1.5), text(174, 341, "both decoders agree"),
             rect(370, 330, 16, 12, CYAN, CYAN, 1.5), text(394, 341, "check bits correct")]
    return svg("Shares of the blocks by the number of iterations made under two stopping rules", 356, body)


CHARTS = {
    "fig-97-1-cut-trellis.svg": cut,
    "fig-97-2-window-schedules.svg": windows,
    "fig-97-3-starting-metrics.svg": starts,
    "fig-97-4-recursion-unit.svg": recursion,
    "fig-97-5-double-step.svg": double,
    "fig-97-6-decoder.svg": decoder,
    "fig-97-7-stopping.svg": stopping,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=default_out(), help="folder the figures are written to")
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        body = draw()
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(body)
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
