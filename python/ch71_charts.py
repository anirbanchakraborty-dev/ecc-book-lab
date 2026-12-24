"""Write the seven figures of chapter 71 of Error Correction Coding as SVG files.

    python3 python/ch71_charts.py
    python3 python/ch71_charts.py --out figures

Gates, flip-flops and paths come from data/ch71/sweep.json, and clocks, model
rates and the list of unbeaten designs from the functions of
ch71_lab_decoder_design_space.py. The drawing functions and the gate symbols
come from ch40_charts.py, ch48_charts.py and ch58_charts.py. Gates have the
distinctive shapes of ANSI/IEEE Std 91-1984 and every register carries a clock
wedge. A field multiplier is a labelled rectangle, since the standard has no
shape of its own for one. Inside the hub that holds both this repository and the
book's website, the default output folder is the site's figure folder for the
book. In a clone of this repository alone it is a folder named figures in the
working directory.
"""

import argparse
import os

from ch40_charts import (W, BG2, CYAN, GREEN, ORANGE, RED, TEXT3, bus_mark, default_out, dff, dot, line, r, rect, svg, text,
                         wire, xor_right)
from ch48_charts import and_left, heading
from ch58_charts import Axes, mark, path
from ch71_lab_decoder_design_space import N, TWO, designs, latency, solver_clocks, unbeaten, unit, wait

ALL = designs()
GET = {x["name"]: x for x in ALL}


def expect(what, found, drawn):
    """Stop if a number written into a drawing no longer matches the records."""
    if found != drawn:
        raise SystemExit(f"{what}: the records give {found}, the figure says {drawn}")


def block(x, y, w, h, *lines, size=12):
    """A system block or a field unit: a rectangle with centred lines."""
    gap = 18 if any("dy=" in s for s in lines) else 16
    first = y + h / 2 + 4 - gap / 2 * (len(lines) - 1)
    return [rect(x, y, w, h, BG2, width=1.4, rx=3)] + [
        text(x + w / 2, first + gap * i, s, "middle", size=size) for i, s in enumerate(lines)]


def register(x, top, bottom, dash=""):
    """A register 16 wide that spans several wires, with the clock wedge on its left edge."""
    return [rect(x, top, 16, bottom - top, BG2, width=1.5, dash=dash),
            wire([(x, bottom - 14), (x + 8, bottom - 8), (x, bottom - 2)])]


def knobs():
    y = 96
    body = [line(14, y + 26, 96, y + 26, arrow=True), text(16, y + 16, "W symbols", size=11)]
    body += block(98, y, 104, 52, "syndrome", "unit") + block(248, y, 104, 52, "key equation", "solver")
    body += block(398, y, 104, 52, "search and", "value units") + block(548, y, 78, 52, "correct")
    for x in (202, 352, 502):
        body.append(line(x, y + 26, x + 44, y + 26, arrow=True))
    body += [dot(80, y + 26), wire([(80, y + 26), (80, 204), (246, 204)], True)]
    body += block(248, 180, 254, 48, "memory for the words", "still inside the decoder")
    body.append(wire([(502, 204), (587, 204), (587, y + 54)], True))
    body.append(wire([(587, y), (587, 66), (628, 66)], True))
    body.append(text(580, 56, "W symbols", "middle", size=11))
    for x, colour, a, b in ((150, CYAN, "Symbols a clock", "W = 1, 3, 5"), (300, ORANGE, "Solver cells", "P = 2 to 25"),
                            (450, GREEN, "Register rows", "none, one, all")):
        body += [text(x, 24, a, "middle", colour, weight_="600"), text(x, 42, b, "middle", colour, mono=True, size=11),
                 line(x, 50, x, y - 3, colour, 1.4, "3 3")]
    body.append(text(320, 254, "Fixed: RS(255,239), t = 8, eight bits a symbol, one clock, no reset between words", "middle",
                     TEXT3, size=11))
    return svg("The three quantities that the lab varies, marked on the blocks of the decoder", 268, body)


def places():
    for cut, ffs in ((1, 24), (2, 24), (4, 24), (8, 16)):
        expect(f"flip-flops of row {cut:04b}", unit("divider", cut=cut)[1], ffs)
    w, y, odd, high = 740, 56, 150, 182
    xs = [78, 210, 342, 474, 620]
    lines = [("squaring,", "field", "multiplier"), ("squaring,", "field", "multiplier"), ("3 squarings,", "field", "multiplier"),
             ("squaring,", "field", "multiplier,", "squaring"), ("field", "multiplier")]
    body = [line(56, 90, 76, 90, arrow=True), wire([(56, 90), (56, odd)]), dot(56, odd)]
    body += [line(56, odd, xs[3] + 40, odd), line(16, odd, 56, odd), line(16, high, 660, high),
             text(14, odd - 7, "odd", size=11), text(14, high - 7, "high", size=11)]
    for i in (1, 3):
        body.append(line(xs[i] + 40, odd, xs[i] + 40, 128, arrow=True))
    body += [dot(xs[1] + 40, odd), line(660, high, 660, 128, arrow=True)]
    for i, x in enumerate(xs):
        body += block(x, 54, 80, 72, *lines[i], size=11)
    for i, name in enumerate(("odd^3", "odd^7", "odd^63", "odd^254")):
        x0, x1 = xs[i] + 80, xs[i + 1]
        mid = (x0 + x1) / 2 - 8
        body.append(line(x0, 90, x1 - 2, 90, arrow=True))
        body += register(mid, 42, 204, "3 3")
        body += [text(mid + 8, 32, r(name), "middle", size=11), text(mid + 8, 222, f"place {i}", "middle", size=11, weight_="600"),
                 text(mid + 8, 238, f"{(24, 24, 24, 16)[i]} flip-flops", "middle", TEXT3, size=11)]
    body += [line(700, 90, 730, 90, arrow=True), text(718, 80, "value", "middle", size=11)]
    return svg("The value unit as a chain of field multipliers, with four places where a row of registers can stand", 252, body, w)


def rows():
    ax = Axes(0, 96, 0, 50, bottom=280)
    body = ax.frame([(v, str(v)) for v in range(0, 97, 16)], [(v, str(v)) for v in range(0, 51, 10)],
                    "flip-flops added", "gates on the longest path")
    shapes = [("ring", RED, "no row"), ("disc", ORANGE, "one row"), ("open", CYAN, "two rows"), ("triangle", GREEN, "three rows"),
              ("square", GREEN, "four rows")]
    for cut in range(16):
        k = f"{cut:b}".count("1")
        _, ff, depth = unit("divider", cut=cut)
        body.append(mark(ax.x(ff), ax.y(depth), *shapes[k][:2]))
    for cut, dx, dy, s, anchor in ((0, 10, 4, "43, no row", "start"), (8, 10, 4, "41, a row at place 3 alone", "start"),
                                   (6, 0, 20, "18, places 1 and 2", "middle"), (15, 0, 20, "11", "middle")):
        _, ff, depth = unit("divider", cut=cut)
        expect("path in a label", depth, int(s.split(",")[0]))
        body.append(text(ax.x(ff) + dx, ax.y(depth) + dy, s, anchor, size=11))
    body.append(rect(478, 32, 124, 104, "var(--bg-2,#f3eee3)", TEXT3, 0.8, 3))
    for i, (shape, colour, label) in enumerate(shapes):
        body += [mark(494, 46 + 19 * i, shape, colour), text(508, 50 + 19 * i, label)]
    return svg("Longest path of the value unit against the flip-flops added, for all sixteen choices of rows", 328, body)


def cell():
    body = heading("One of the 16 cells, for three symbols in a clock", "Every wire carries 8 bits except the first-row signal", W)
    for y, name, power in ((92, "symbol u0", "by x^2"), (152, "symbol u1", "by x")):
        body += [line(14, y, 104, y, arrow=True), text(14, y - 9, name, size=11)] + bus_mark(238, y, 8)
        body += block(106, y - 20, 116, 40, "field multiplier", r(power), size=11)
    body += [wire([(222, 92), (258, 92), (258, 102), (279, 102)]), wire([(222, 152), (258, 152), (258, 118), (279, 118)])]
    body += xor_right(300, 110)
    body += [wire([(320, 110), (335, 110), (335, 126), (349, 126)]),
             wire([(14, 210), (335, 210), (335, 142), (349, 142)]), text(14, 201, "symbol u2", size=11)]
    body += xor_right(370, 134) + [wire([(390, 134), (405, 134), (405, 150), (419, 150)])]
    body += xor_right(440, 158) + [line(460, 158, 500, 158)] + dff(500, 146)
    body += [line(544, 158, 622, 158, arrow=True), text(596, 148, "S", "middle", weight_="600"), dot(572, 158),
             wire([(572, 158), (572, 270), (548, 270)], True)] + bus_mark(480, 158, 8)
    body += block(430, 250, 116, 40, "field multiplier", r("by x^3"), size=11)
    body += [line(430, 270, 370, 270), and_left(350, 278),
             f'<circle cx="374" cy="286" r="4" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>',
             wire([(378, 286), (394, 286), (394, 318), (14, 318)]), text(14, 309, "first row of a word", size=11),
             wire([(330, 278), (316, 278), (316, 236), (405, 236), (405, 166), (419, 166)])]
    body.append(text(522, 212, "register", "middle", TEXT3, size=11))
    return svg("One syndrome cell that takes three symbols in a clock, with field multipliers, gates and a register", 332, body)


def timeline():
    body = []

    def panel(top, w, p, last, step):
        n, o = N // w, solver_clocks(p)
        d, c = latency(p, w), n - 1
        left, right = 96, 620

        def at(v):
            return left + v / last * (right - left)

        body.append(text(14, top, f"W = {w}, P = {p}: a word is {n} rows, the solver takes {o} clocks, the latency is {d}",
                         weight_="600"))
        stages = (("rows in", 0, n), ("solver", c + 2, c + 2 + o), ("search", c + o + 4, c + o + 4 + n), ("rows out", d, d + n))
        for i, (name, a, b) in enumerate(stages):
            y = top + 14 + 26 * i
            body.append(text(left - 8, y + 14, name, "end", size=11))
            for k, colour in ((0, GREEN), (1, ORANGE)):
                x0, x1 = at(a + k * n), at(b + k * n)
                body.append(rect(x0, y, x1 - x0, 20, BG2 if k == 0 else "none", colour, 1.4, 2, "" if k == 0 else "3 3"))
                body.append(text((x0 + x1) / 2, y + 14, f"word {k + 1}", "middle", colour, size=11))
        base = top + 122
        body.append(line(left, base, right, base))
        for v in range(0, last + 1, step):
            body.extend([line(at(v), base, at(v), base + 4), text(at(v), base + 18, str(v), "middle", size=11)])
        body.append(text(14, base + 18, "clock", size=11))

    panel(22, 1, 2, 1250, 250)
    panel(202, 3, 5, 425, 85)
    return svg("Where two words that follow each other are, clock by clock, in two decoders", 350, body)


STYLE = {"old": ("open", RED, "as in the project"), "none": ("triangle", ORANGE, "no row"), "one": ("ring", CYAN, "one row"),
         "all": ("disc", GREEN, "all rows")}


def rate():
    c = 5
    ax = Axes(4, 22, 0, 180, bottom=310)
    body = ax.frame([(v, str(v)) for v in range(4, 23, 3)], [(v, str(v)) for v in range(0, 181, 30)],
                    "two-input gates, in thousands", "symbols in 1,000 gate times, by the model")

    def at(x):
        return ax.x(x["gates"] / 1000), ax.y(1000 * x["w"] / (x["path"] + c))

    front = unbeaten(ALL, c, TWO)
    expect("front", front, ["1/2/none", "1/2/one", "1/2/all", "3/5/all", "5/9/all"])
    body.append(path([at(GET[k]) for k in front], TEXT3, "3 3", 1.1))
    body += [mark(*at(x), *STYLE[x["level"]][:2]) for x in ALL]
    for name, dx, dy, anchor in (("1/2/all", 36, 20, "middle"), ("3/5/all", 30, 20, "middle"), ("5/9/all", -8, -10, "middle")):
        x, y = at(GET[name])
        w, p, _ = name.split("/")
        body.append(text(x + dx, y + dy, f"W = {w}, P = {p}", anchor, size=11, weight_="600"))
    body.append(rect(78, 30, 154, 86, "var(--bg-2,#f3eee3)", TEXT3, 0.8, 3))
    for i, (shape, colour, label) in enumerate(STYLE.values()):
        body += [mark(94, 45 + 19 * i, shape, colour), text(108, 49 + 19 * i, label)]
    return svg("Model rate against gates for the 56 decoders, with the five that no other beats on both", 358, body)


def waits():
    c = 5
    ax = Axes(4, 22, 0, 21, bottom=310)
    body = ax.frame([(v, str(v)) for v in range(4, 23, 3)], [(v, str(v)) for v in range(0, 22, 3)],
                    "two-input gates, in thousands", "wait in thousands of gate times, by the model")
    for w, shape, colour in ((1, "disc", CYAN), (3, "square", GREEN), (5, "triangle", ORANGE)):
        line_ = sorted((x for x in ALL if x["w"] == w and x["level"] == "all"), key=lambda x: x["p"])
        pts = [(ax.x(x["gates"] / 1000), ax.y(wait(x, c) / 1000)) for x in line_]
        body += [path(pts, colour)] + [mark(*q, shape, colour) for q in pts]
        (x, y), (x2, y2) = pts[0], pts[-1]
        body += [text(x + 9, y - 6, f"W = {w}, P = {line_[0]['p']}", "start", colour, size=11, weight_="600"),
                 text(x2, y2 + (16 if w == 3 else -9), f"P = {line_[-1]['p']}", "middle", colour, size=11)]
    return svg("Model wait against gates for the sixteen decoders with all register rows", 358, body)


CHARTS = {"fig-71-1-three-knobs.svg": knobs, "fig-71-2-register-places.svg": places, "fig-71-3-path-and-rows.svg": rows,
          "fig-71-4-wide-syndrome-cell.svg": cell, "fig-71-5-two-words.svg": timeline, "fig-71-6-rate-and-gates.svg": rate,
          "fig-71-7-wait-and-gates.svg": waits}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=default_out())
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        body = draw()
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(body)
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
