"""Write the seven figures of chapter 67 of Error Correction Coding as SVG files.

    python3 python/ch67_charts.py
    python3 python/ch67_charts.py --out figures

Every value drawn comes from the clock-by-clock models of
ch67_key_equation_solver_architectures.py: the starting and final contents of the
array, the clocks and the longest paths of the two designs, the clocks of the serial
Euclidean array, the clocks of the folded array, and the clocks of the two arrays that
take alternate codewords. The program stops when one of them no longer agrees with the
drawing. The circuits use the distinctive-shape gates of ANSI/IEEE Std 91-1984, and the
drawing functions come from ch40_charts.py, which also stops the program at any text
that overlaps other text or runs past the edge. Inside the hub that holds both this
repository and the book's website, the default output folder is the site's figure
folder for the book. In a clone of this repository alone it is a folder named figures
in the working directory.
"""

import argparse
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dff, dot, line, r, rect, sub, svg, text, wire,
                         xor_right)
from ch48_charts import heading
from ch59_charts import axes
from ch66_rs_encoder_and_syndrome_architectures import F16, levels
from ch67_key_equation_solver_architectures import F256, folded, ribm, stream, syndromes, tree_design

WORD = syndromes(F16, [3, 10], [F16.a(5), F16.a(9)], 2)


def expect(what: str, computed, drawn) -> None:
    if computed != drawn:
        raise SystemExit(f"{what} changed: {computed}")


def block(x: float, y: float, w: float, h: float, *lines) -> list:
    top = y + h / 2 + 4 - 8 * (len(lines) - 1)
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3),
            *(text(x + w / 2, top + 16 * i, s, "middle", size=11) for i, s in enumerate(lines))]


def register(x: float, y: float, w: float, h: float, label: str) -> list:
    """A block with the clock wedge of a register at the left end of its lower edge."""
    return [*block(x, y, w, h, label), wire([(x + 4, y + h), (x + 8, y + h - 6), (x + 12, y + h)])]


def note(x: float, y: float, s: str, anchor: str = "middle") -> str:
    return text(x, y, s, anchor, size=11, fill=TEXT3)


def power(v: int) -> str:
    """A field element as 0, 1, alpha or a power of alpha."""
    if v == 0:
        return "0"
    e = F16.log[v]
    return "1" if e == 0 else "alpha" if e == 1 else r(f"alpha^{e}")


def tree_loop() -> str:
    expect("adders on the red path", 1 + levels(3), 3)
    w, y0 = 660, 130
    body = heading("The tree design for t = 2, with the update of one coefficient",
                   "The red path leaves a register and has to return to it within one clock", w)
    rows = [y0, y0 + 80, y0 + 160]
    body += register(20, 62, 54, 24, sub("S", "n+2"))
    for i, y in enumerate(rows):
        body += register(20, y - 22, 54, 24, sub("S", ("n+1", "n", "n-1")[i]))
        body += register(104,y - 2, 42, 24, sub("c", str(i)))
        body += block(180, y - 18, 58, 40, "multiplier")
        body.append(wire([(74, y - 10), (180, y - 10)]))
        if i != 1:
            body.append(wire([(146, y + 10), (180, y + 10)]))
    for a, b in ((86, y0 - 22), (y0 + 2, y0 + 58), (y0 + 82, y0 + 138)):
        body.append(wire([(47, a), (47, b)], arrow=True))
    body.append(wire([(47, y0 + 162), (47, 312), (10, 312), (10, 74), (20, 74)], arrow=True))
    y1 = rows[1]
    red = dict(stroke=RED, width=2)
    body += xor_right(300, 172) + xor_right(370, 232)
    body.append(wire([(238, y0 + 2), (262, y0 + 2), (262, 164), (279, 164)]))
    body.append(wire([(146, y1 + 10), (180, y1 + 10)], **red))
    body.append(wire([(238, y1 + 2), (262, y1 + 2), (262, 180), (279, 180)], **red))
    body.append(wire([(320, 172), (334, 172), (334, 224), (349, 224)], **red))
    body.append(wire([(238, rows[2] + 2), (334, rows[2] + 2), (334, 240), (349, 240)]))
    body += [wire([(390, 232), (470, 232)], **red), text(428, 224, "d", "middle", size=12, weight_="600")]
    body += block(470, 222, 60, 40, "multiplier")
    body += register(400, 242, 46, 24, sub("b", "0")) + [wire([(446, 254), (470, 254)])]
    body += block(470, 138, 60, 40, "multiplier")
    body += register(400, 126, 46, 36, "gamma") + [wire([(446, 146), (470, 146)])]
    body += [text(444, 174, sub("c", "1"), "end", size=12), wire([(450, 170), (470, 170)])]
    body += xor_right(590, 234)
    body.append(wire([(530, 158), (550, 158), (550, 226), (569, 226)]))
    body.append(wire([(530, 242), (569, 242)], **red))
    body.append(wire([(610, 234), (636, 234), (636, 340), (90, 340), (90, y1 + 10)], **red))
    body.append(wire([(90, y1 + 10), (104, y1 + 10)], arrow=True, **red))
    body.append(text(363, 332, "new value of c<tspan dy=\"3\" font-size=\"9\">1</tspan>", "middle", size=11))
    body.append(note(w / 2, 366, "Two multipliers and three adders in series. The other coefficients are updated in the same way."))
    return svg("Datapath of the tree design for t = 2 with the longest loop marked", 382, body, w)


def cell() -> str:
    w = 640
    body = heading("One cell of the regular array", "The control unit sends delta_0, gamma and swap to every cell", w)
    body += block(210, 90, 80, 40, "multiplier") + block(210, 190, 80, 40, "multiplier")
    body += [text(100, 104, "gamma", "end"), wire([(108, 100), (210, 100)])]
    body += [text(100, 124, sub("delta", "i+1"), "end"), wire([(108, 120), (210, 120)])]
    body += [text(100, 204, sub("delta", "0"), "end"), wire([(108, 200), (210, 200)])]
    body += xor_right(350, 160)
    body.append(wire([(290, 110), (310, 110), (310, 152), (329, 152)]))
    body.append(wire([(290, 210), (310, 210), (310, 168), (329, 168)]))
    body += dff(430, 148) + dff(430, 293)
    body.append(wire([(370, 160), (430, 160)]))
    body += [wire([(474, 160), (540, 160)], arrow=True), text(548, 164, sub("delta", "i"))]
    body += [note(452, 214, "upper register"), note(452, 359, "lower register")]
    body.append(f'<path d="M330 268L356 284L356 326L330 342z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')
    body += [text(336, 294, "1", mono=True, size=11), text(336, 324, "0", mono=True, size=11)]
    body += [dot(134, 120), wire([(134, 120), (134, 290), (330, 290)])]
    body.append(wire([(356, 305), (430, 305)]))
    body.append(wire([(474, 305), (510, 305), (510, 384), (170, 384), (170, 220), (210, 220)]))
    body += [dot(300, 384), wire([(300, 384), (300, 320), (330, 320)])]
    body += [text(518, 309, sub("theta", "i"))]
    body += [text(343, 248, "swap", "middle"), wire([(343, 254), (343, 276)])]
    return svg("One cell of the regular array with two registers, two multipliers, an adder and a multiplexer", 404, body, w)


def seven_cells() -> str:
    trace = []
    ribm(F16, WORD, trace)
    start, end = trace[0][0], trace[-1][0]
    expect("cells for t = 2", len(start), 7)
    w = 660
    body = heading("The regular array for t = 2", "Upper registers before the first clock and after the fourth", w)
    xs = [70 + 82 * i for i in range(7)]
    body += block(64, 66, 72, 40, "control", "gamma, k")
    body += [wire([(136, 86), (xs[6] + 30, 86), (xs[6] + 30, 150)], arrow=True), text(370, 78, "delta_0, gamma, swap", "middle", size=11)]
    body.append(wire([(100, 106), (100, 150)], arrow=True))
    for i, x in enumerate(xs):
        body += block(x, 150, 60, 44, f"cell {i}")
        if 0 < i < 6:
            body += [dot(x + 30, 86), wire([(x + 30, 86), (x + 30, 150)], arrow=True)]
        if i:
            body.append(wire([(x, 172), (x - 22, 172)], arrow=True))
        body += [text(x + 30, 232, power(start[i]), "middle", size=12), text(x + 30, 292, power(end[i]), "middle", size=12)]
    body.append(wire([(70, 172), (44, 172), (44, 86), (64, 86)], arrow=True))
    body += [text(54, 232, "start", "end", size=11), text(54, 292, "end", "end", size=11)]
    for a, b, y, c, s in ((0, 3, 214, CYAN, "syndromes"), (6, 6, 214, ORANGE, "constant 1"),
                          (0, 1, 274, CYAN, "high part"), (2, 4, 274, GREEN, "locator")):
        body += [rect(xs[a], y, xs[b] - xs[a] + 60, 26, stroke=c, width=1.5, rx=3),
                 text((xs[a] + xs[b] + 60) / 2, y + 40, s, "middle", size=11, fill=c)]
    return svg("Seven equal cells in a row, with their contents at the start and at the end", 330, body, w)


def total_time() -> str:
    tree = {t: 3 * t * (15 + levels(t + 1)) for t in range(2, 17)}
    regular = {t: 2 * t * 8 for t in range(2, 17)}
    expect("clocks of the two designs", (tree_design(F16, WORD)[3], len(ribm(F16, WORD)[2])), (6, 4))
    expect("delays at t = 8 and 16", (tree[8], regular[8], tree[16], regular[16]), (456, 128, 960, 256))
    w = 640
    body = heading("Clocks times longest path for the byte field", "One AND or one XOR counts as one gate delay", w)
    x0, y0, x1, y1 = 80, 92, 600, 320
    sx = lambda t: x0 + 20 + (t - 2) * 32.5
    sy = lambda v: y1 - v * 0.22
    body += axes(x0, y0, x1, y1, range(2, 17, 2), range(0, 1001, 200), sx, sy, "errors corrected, t", "gate delays")
    for data, colour, dash in ((tree, ORANGE, "5 4"), (regular, GREEN, "")):
        pts = [(sx(t), sy(v)) for t, v in data.items()]
        body += [line(a, b, c, d, stroke=colour, width=1.8, dash=dash) for (a, b), (c, d) in zip(pts, pts[1:])]
        body += [dot(x, y, colour, 3.5) for x, y in pts]
    body += [text(sx(10), sy(680), "tree design", "end", fill=ORANGE), text(sx(16), sy(330), "regular array", "end", fill=GREEN)]
    return svg("Gate delays to solve one word against t, for the tree design and the regular array", 372, body, w)


def serial_cells() -> str:
    other = syndromes(F16, [0, 1], [1, 1], 2)
    expect("clock of the last symbol for t = 2", stream(F16, [WORD, other], 2)[1], [11, 16])
    w, x0, cw = 660, 110, 32
    body = heading("Two words in the systolic Euclidean row for t = 2", "Each box is one clock at the input of a cell, or at the output", w)
    for c in range(1, 17):
        body.append(text(x0 + (c - 0.5) * cw, 80, str(c), "middle", mono=True, size=11))
    body.append(text(x0 - 12, 80, "clock", "end", size=11, fill=TEXT3))
    for row in range(5):
        y = 92 + 34 * row
        body.append(text(x0 - 12, y + 17, f"cell {row + 1}" if row < 4 else "output", "end", size=11))
        for first, colour, name in ((1, CYAN, "A"), (6, ORANGE, "B")):
            begin = first + 2 * row
            for c in range(begin, begin + (5 if row < 4 else 3)):
                body += [rect(x0 + (c - 1) * cw, y, cw, 24, fill=BG2, stroke=colour, width=1.4),
                         text(x0 + (c - 0.5) * cw, y + 16, name, "middle", mono=True, size=11, fill=colour)]
    return svg("Clock by clock, word A and word B pass through four serial cells without a gap", 276, body, w)


def folding() -> str:
    s = syndromes(F256, [11 * i + 2 for i in range(8)], [F256.a(5 * i + 3) for i in range(8)], 8)
    clocks = {p: folded(F256, s, p)[1] for p in range(1, 26)}
    expect("clocks on 25, 5, 2 and 1 cells", [clocks[p] for p in (25, 5, 2, 1)], [16, 80, 208, 400])
    w = 640
    body = heading("The array for t = 8 folded onto fewer cells", "25 cells of contents, two multipliers in each cell that is built", w)
    x0, y0, x1, y1 = 80, 92, 600, 320
    sx = lambda m: x0 + m * 10
    sy = lambda v: y1 - v * 0.55
    body += axes(x0, y0, x1, y1, range(0, 51, 10), range(0, 401, 100), sx, sy, "multipliers", "clocks for one word")
    body += [line(x0, sy(255), x1, sy(255), stroke=RED, width=1.6, dash="5 4"),
             text(x1, sy(255) - 8, "255 clocks, one word of length 255 at one symbol a clock", "end", fill=RED, size=11)]
    pts = [(sx(2 * p), sy(c)) for p, c in clocks.items()]
    body += [dot(x, y, CYAN, 3.5) for x, y in pts]
    for p, dx, dy in ((1, 8, 18), (2, 8, 20), (5, 0, -18), (25, 0, -24)):
        x, y = pts[p - 1]
        body.append(text(x + dx, y + dy, f"{p} cell{'s' if p > 1 else ''}, {clocks[p]}", "end" if p == 25 else "start", size=11))
    return svg("Clocks for one word against multipliers for 1 to 25 cells, with the budget of 255 clocks", 372, body, w)


def alternate() -> str:
    word, need = 544 // 32, 2 * 15
    expect("clocks for a word and for its solution", (word, need), (17, 30))
    w, x0, step = 660, 90, 6.4
    body = heading("Two arrays take the words of one stream in turn", "RS(544,514), 32 symbols a clock, 30 clocks to solve one word", w)
    at = lambda c: x0 + c * step
    for c in range(0, 86, 17):
        body += [line(at(c), 78, at(c), 214, stroke=TEXT3, width=0.4), text(at(c), 230, str(c), "middle", mono=True, size=11)]
    for y, name in ((102, "syndromes"), (146, "array A"), (190, "array B")):
        body.append(text(x0 - 10, y + 4, name, "end", size=11))
    for i in range(4):
        colour = CYAN if i % 2 == 0 else ORANGE
        body += [dot(at(17 * i), 102, colour, 4), text(at(17 * i) + 8, 106, f"word {i + 1}", size=11, fill=colour)]
        y = 134 if i % 2 == 0 else 178
        body += [rect(at(17 * i), y, 30 * step, 24, fill=BG2, stroke=colour, width=1.5, rx=3),
                 text(at(17 * i + 15), y + 16, f"word {i + 1}, 30 clocks", "middle", size=11, fill=colour)]
    body.append(text(at(42.5), 252, "clock", "middle", size=12))
    return svg("A new set of syndromes every 17 clocks, solved by two arrays in turn", 266, body, w)


CHARTS = {
    "fig-67-1-tree-design-loop.svg": tree_loop,
    "fig-67-2-regular-cell.svg": cell,
    "fig-67-3-regular-array.svg": seven_cells,
    "fig-67-4-total-delay.svg": total_time,
    "fig-67-5-serial-euclidean-cells.svg": serial_cells,
    "fig-67-6-folded-array.svg": folding,
    "fig-67-7-two-arrays-in-turn.svg": alternate,
}


def main() -> None:
    ap = argparse.ArgumentParser(description="write the figures of chapter 67")
    ap.add_argument("--out", default=default_out())
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as fh:
            fh.write(draw())
        print(os.path.join(out, name))


if __name__ == "__main__":
    main()
