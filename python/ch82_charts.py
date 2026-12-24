"""Draw the figures of chapter 82 of Error Correction Coding, "Distance and
Catastrophic Encoders".

    python3 python/ch82_charts.py                # writes into the site's public/ folder
    python3 python/ch82_charts.py --out figures  # writes somewhere else

Every output pair, distance, degree and mark that is drawn is computed with the
functions of the number script. The three matrices with two inputs are written
here again, and the drawing stops when one of them does not have the degrees
that the chapter gives it.
"""

import argparse
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, line, rect, svg, text
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch81_charts import PLACE, ZERO, circle, curve, loop
from ch81_convolutional_encoders_and_trellises import feedforward, over, tick, times
from ch82_distance_and_catastrophic_encoders import (
    column_distances,
    degree,
    free_distance,
    minors,
    row_degrees,
    search,
    shortest,
    zero_loop_states,
)


def cells(x0, y, cw, values, hot, colour):
    """One row of boxes, the marked ones filled and drawn in the given colour."""
    out = []
    for i, value in enumerate(values):
        on = hot(i, value)
        out += [rect(x0 + cw * i, y, cw, 28, BG2 if on else "none", TEXT3, 0.8),
                text(x0 + cw * (i + 0.5), y + 19, value, "middle", mono=True, size=14,
                     fill=colour if on else "", weight_="600" if on else "")]
    return out


def all_ones():
    body = heading("A message of ones through two encoders", "The coloured pairs contain a 1")
    x0, cw, n = 190, 52, 8
    body += [text(x0 + cw * (t + 0.5), 78, "tick 0" if t == 0 else str(t), "middle", fill=TEXT3) for t in range(n)]
    ones = [1] * n
    rows = [("message", [str(b) for b in ones], None)]
    rows += [(f"generators 5 and {b}", [f"{p}{q}" for p, q in feedforward(ones, 5, b, 2)[0]], colour)
             for b, colour in ((7, GREEN), (6, RED))]
    for k, (name, values, colour) in enumerate(rows):
        y = 90 + 44 * k
        body.append(text(x0 - 14, y + 19, name, "end"))
        body += cells(x0, y, cw, values, lambda i, v: colour is not None and "1" in v, colour or "")
    return svg("Three rows of eight boxes. The row of generators 5 and 7 has a 1 in every pair, and the row of"
               " generators 5 and 6 only in the first two", 220, body)


def column_curves():
    body = heading("Column distances", "Each curve ends at the free distance of its code and stays there")
    ax = Axes(0, 28, 0, 11, 64, 616, 88, 350)
    body += ax.frame([(j, str(j)) for j in range(0, 29, 4)], [(d, str(d)) for d in range(0, 12, 2)],
                     "index j of the last pair counted", "column distance")
    body.append(rect(76, 90, 206, 84, BG2, TEXT3, 0.8, 3))
    series = ((0o171, 0o133, 6, "disc", GREEN, "171 and 133"), (0o117, 0o155, 6, "ring", ORANGE, "117 and 155"),
              (5, 7, 2, "square", CYAN, "5 and 7"), (5, 6, 2, "triangle", RED, "5 and 6, catastrophic"))
    for i, (g1, g2, m, shape, colour, name) in enumerate(series):
        columns = column_distances(g1, g2, m, 29)
        if columns[-1] != free_distance(g1, g2, m):
            raise SystemExit(f"the curve of {name} has not reached the free distance")
        points = [(ax.x(j), ax.y(d)) for j, d in enumerate(columns)]
        body += [path(points, colour)] + [mark(x, y, shape, colour) for x, y in points]
        body += key(84, 106 + 20 * i, shape, colour, name)
    return svg("Four rising staircases against the index from 0 to 28. Two reach 10, one 5 and one 3", 398, body)


def diagram(g2, thick, colour, costs, extra):
    """The state diagram of generators 5 and g2, with chosen branches thick and a weight beside each state."""
    def label(x, y, s, bit, anchor="middle"):
        a, b, _ = tick(s, bit, 5, g2, 2)
        hot = (s, bit) in thick
        return text(x, y, f"{bit}/{a}{b}", anchor, mono=True, size=13, fill=colour if hot else "",
                    weight_="600" if hot else "")

    def look(s, bit):
        return {"colour": colour, "width": 2.3} if (s, bit) in thick else {}

    loops = {0: ((131, 189), ((80, 160), (80, 240)), (131, 211)), 3: ((509, 189), ((560, 160), (560, 240)), (509, 211))}
    body = [loop(*loops[0], ZERO), label(84, 205, 0, 0, "end"),
            curve((169, 188), (220, 130), (298, 108), **look(0, 1)), label(210, 126, 0, 1, "end"),
            curve((298, 292), (220, 270), (169, 212), dash=ZERO, **look(1, 0)), label(210, 286, 1, 0, "end"),
            curve((311, 125), (290, 200), (311, 275), dash=ZERO, **look(2, 0)), label(289, 205, 2, 0, "end"),
            curve((329, 275), (350, 200), (329, 125)), label(349, 205, 1, 1, "start"),
            curve((342, 108), (420, 130), (471, 188)), label(430, 128, 2, 1, "start"),
            curve((471, 212), (420, 270), (342, 292), dash=ZERO), label(430, 286, 3, 0, "start"),
            label(556, 205, 3, 1, "start")]
    if (3, 1) in thick:
        (a, b), ((c, d), (e, f)), (g, h) = loops[3]
        body.append(f'<path d="M{a} {b}C{c} {d} {e} {f} {g} {h}" fill="none" stroke="{colour}" stroke-width="2.3"'
                    f' marker-end="url(#ah)"/>')
    else:
        body.append(loop(*loops[3]))
    for s, (x, y) in PLACE.items():
        body += circle(x, y, f"{s:02b}", colour if s in extra else "currentColor")
    spots = {0: (150, 250, "middle"), 2: (320, 72, "middle"), 1: (320, 338, "middle"), 3: (490, 250, "middle")}
    for s, cost in costs.items():
        x, y, anchor = spots[s]
        body.append(text(x, y, f"weight {cost}", anchor, fill=colour, weight_="600"))
    body += [line(186, 370, 218, 370, dash=ZERO, width=1.4), text(226, 374, "message bit 0"),
             line(346, 370, 378, 370, width=1.4), text(386, 374, "message bit 1")]
    return body


def shortest_path():
    cost, settled = shortest(5, 7, 2, {0})
    body = heading("The shortest detour with generators 5 and 7", "Beside each state is the least weight that reaches it")
    body += diagram(7, {(0, 1), (2, 0), (1, 0)}, GREEN, dict(settled), {0, 1, 2})
    if cost != 5:
        raise SystemExit("the thick path no longer has the weight 5")
    return svg("The four states with weights 5 at 00, 2 at 10, 3 at 01 and 3 at 11. The thick path runs through"
               " 00, 10 and 01 back to 00", 392, body)


def zero_loop():
    if zero_loop_states(5, 6, 2) != {0, 3}:
        raise SystemExit("the loop without ones has moved")
    body = heading("A loop without ones, generators 5 and 6", "The encoder can stay in state 11 while it sends only zeros")
    body += diagram(6, {(3, 1)}, RED, {}, {3})
    return svg("The four states with their eight branches. The loop at state 11 is thick and carries message bit 1"
               " and the pair 00", 392, body)


def error_spread():
    body = heading("One wrong channel bit, read back by an inverse", "The channel bit of tick 2 is wrong, and the coloured message bits come out wrong")
    x0, cw, n = 270, 38, 9
    body += [text(x0 + cw * (t + 0.5), 78, "tick 0" if t == 0 else str(t), "middle", fill=TEXT3) for t in range(n)]
    error = [int(t == 2) for t in range(n)]
    rows = (("5 and 7, first output bit wrong", times(error, (1, 1), n), GREEN),
            ("5 and 7, second output bit wrong", times(error, (0, 1), n), GREEN),
            ("5 and 6, second output bit wrong", over(error, (1, 1), n), RED))
    for k, (name, wrong, colour) in enumerate(rows):
        y = 90 + 44 * k
        body.append(text(x0 - 14, y + 19, name, "end"))
        body += cells(x0, y, cw, [str(b) for b in wrong], lambda i, v: v == "1", colour)
    return svg("Three rows of nine boxes. Two bits are wrong in the first row, one in the second, and every bit from"
               " tick 2 on in the third", 220, body)


def degree_plane():
    body = heading("Three matrices of one code with two inputs", "The smallest degrees meet in the minimal matrix")
    ax = Axes(1, 4, 1, 4, 80, 440, 88, 360)
    body += ax.frame([(v, str(v)) for v in range(1, 5)], [(v, str(v)) for v in range(1, 5)],
                     "internal degree, from the minors", "external degree, from the rows")
    body += [line(ax.x(1), ax.y(1), ax.x(4), ax.y(4), CYAN, 1.5), line(ax.x(2), ax.y(1), ax.x(2), ax.y(4), ORANGE, 1.5, "3 3")]
    minimal = [[0b11, 0b10, 1], [0b10, 1, 1]]
    basic = [[0b11, 0b10, 1], [0b100, 0b101, 0b11]]
    reduced = [[1, 0b11, 0], [0b100, 0b101, 0b11]]
    for name, rows, stated, shape in (("minimal, 4 states", minimal, (2, 2), "disc"), ("basic, 8 states", basic, (2, 3), "square"),
                                      ("reduced, 8 states", reduced, (3, 3), "triangle")):
        inner, outer = max(map(degree, minors(rows))), sum(row_degrees(rows))
        if (inner, outer) != stated:
            raise SystemExit(f"{name}: degrees {inner} and {outer}")
        body += [mark(ax.x(inner), ax.y(outer), shape, GREEN),
                 text(ax.x(inner) + 14, ax.y(outer) + (-9 if inner != outer else 18), name, weight_="600")]
    body += [line(464, 140, 490, 140, CYAN, 1.5), text(498, 144, "both degrees equal"),
             text(498, 160, "(reduced)", fill=TEXT3), line(464, 190, 490, 190, ORANGE, 1.5, "3 3"),
             text(498, 194, "least internal"), text(498, 210, "degree (basic)", fill=TEXT3)]
    return svg("Three points on a plane of degrees. The minimal matrix lies at 2 and 2, where a diagonal and a vertical"
               " line cross, the basic one above it and the reduced one farther up the diagonal", 408, body)


def best_codes():
    body = heading("The best free distance for each constraint length", "Rate one half, every encoder of the set searched")
    ax = Axes(2, 9, 0, 14, 64, 616, 88, 330)
    body += ax.frame([(k, str(k)) for k in range(2, 10)], [(d, str(d)) for d in range(0, 15, 2)],
                     "constraint length K", "free distance")
    body.append(rect(76, 92, 266, 46, BG2, TEXT3, 0.8, 3))
    found = [search(m) for m in range(1, 9)]
    for i, (values, shape, colour, name) in enumerate((
            ([f[2] for f in found], "disc", GREEN, "all encoders that are not catastrophic"),
            ([f[5] for f in found], "open", ORANGE, "feedforward systematic encoders"))):
        points = [(ax.x(m + 2), ax.y(d)) for m, d in enumerate(values)]
        body += [path(points, colour)] + [mark(x, y, shape, colour) for x, y in points]
        body += key(84, 108 + 20 * i, shape, colour, name)
    return svg("Two rising curves against the constraint length from 2 to 9. One runs from 3 to 12 and the other from"
               " 3 to 8", 378, body)


CHARTS = {
    "fig-82-1-all-ones.svg": all_ones,
    "fig-82-2-column-distances.svg": column_curves,
    "fig-82-3-shortest-path.svg": shortest_path,
    "fig-82-4-zero-loop.svg": zero_loop,
    "fig-82-5-error-spread.svg": error_spread,
    "fig-82-6-degree-plane.svg": degree_plane,
    "fig-82-7-best-codes.svg": best_codes,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", default=default_out(), help="folder for the SVG files")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        body = draw()
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(body)
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
