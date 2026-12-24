"""Write the eight figures of chapter 66 of Error Correction Coding as SVG files.

    python3 python/ch66_charts.py
    python3 python/ch66_charts.py --out figures

Every value drawn comes from ch66_rs_encoder_and_syndrome_architectures.py: the
constants of the serial encoder, the gate counts for the fifteen first exponents, the
gates and the levels of the units for the Ethernet code, and the split of the last word
of a codeword. The program stops when one of them no longer agrees with the drawing.
The circuits use the distinctive-shape gates of ANSI/IEEE Std 91-1984, and the drawing
functions come from ch40_charts.py, which also stops the program at any text that
overlaps other text or runs past the edge. Inside the hub that holds both this
repository and the book's website, the default output folder is the site's figure
folder for the book. In a clone of this repository alone it is a folder named figures
in the working directory.
"""

import argparse
import math
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, RED, TEXT3, bus_mark, default_out, dff, dot, line, r, rect, sub, svg,
                         text, wire, xor_left, xor_right)
from ch48_charts import and_left, heading
from ch59_charts import axes
from ch66_rs_encoder_and_syndrome_architectures import (F16, WIDTHS, ZEROS, columns, distinct_cost, generator,
                                                        link_costs, names)

COSTS = link_costs()


def expect(what: str, computed, drawn) -> None:
    if computed != drawn:
        raise SystemExit(f"{what} changed: {computed}")


def block(x: float, y: float, w: float, h: float, *lines) -> list:
    top = y + h / 2 + 4 - 8 * (len(lines) - 1)
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3),
            *(text(x + w / 2, top + 16 * i, s, "middle", size=11) for i, s in enumerate(lines))]


def note(x: float, y: float, s: str, anchor: str = "middle") -> str:
    return text(x, y, s, anchor, size=11, fill=TEXT3)


def serial_encoder() -> str:
    g = generator(F16, ZEROS)
    expect("the generator", names(F16, g), "10 3 6 13 0")
    w, y, wy = 740, 190, 202
    body = heading("The encoder that takes one symbol a clock",
                   "Every wire carries one symbol of GF(16), which is four bits", w)
    body.append(line(540, 82, 40, 82))
    for k, c in enumerate(g[:4]):
        mx = (40, 142, 282, 422)[k]
        body += [line(mx, 82, mx, 112), *block(mx - 32, 112, 64, 28, r(f"alpha^{F16.log[c]}"))]
        if k:
            sx = 70 + 140 * k
            body += [dot(mx, 82), wire([(mx, 140), (mx, 194), (sx - 56, 194)]),
                     wire([(sx - 96, wy), (sx - 80, wy), (sx - 80, 210), (sx - 56, 210)]), line(sx - 15, wy, sx, wy)]
            body += xor_right(sx - 35, wy)
        else:
            body.append(wire([(mx, 140), (mx, wy), (70, wy)]))
    for k in range(4):
        x = 70 + 140 * k
        body += [*dff(x, y), text(x + 22, 260, sub("s", str(k)), "middle", size=12, weight_="600")]
    body += [wire([(534, wy), (660, wy), (660, 98), (641, 98)]), line(728, 82, 641, 82),
             dot(640, wy), line(640, wy, 640, 255), dot(690, 82), line(690, 82, 690, 255),
             line(600, 90, 580, 90), wire([(590, 60), (590, 74), (580, 74)]), *xor_left(620, 90), and_left(560, 82),
             f'<path d="M625 255H705L690 285H640z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>',
             text(665, 274, "switch", "middle", size=11), line(665, 285, 665, 314, arrow=True),
             text(665, 330, "codeword", "middle", size=11), line(610, 270, 632, 270),
             text(604, 274, "send", "end", size=11, fill=CYAN), text(590, 56, "send", "middle", size=11, fill=CYAN),
             text(728, 70, "message", "end", size=11), note(350, 74, "feedback symbol f"),
             note(30, 306, "send = 1 while the message passes: each symbol goes out and is divided.", "start"),
             note(30, 326, "send = 0 for the last four clocks: the register empties into the line.", "start")]
    return svg("An encoder with four symbol registers, a constant multiplier in front of each, three adders between them,"
               " a feedback adder and a switch that sends the message and then the register", 346, body, w)


def first_exponent() -> str:
    counts = [distinct_cost(F16, generator(F16, [F16.a(b + i) for i in range(4)])) for b in range(15)]
    expect("the counts by first exponent", counts, [16, 20, 12, 20, 13, 11, 4, 13, 19, 17, 15, 22, 16, 20, 16])
    w = 640
    body = heading("XOR gates of the encoder's multipliers for each first exponent",
                   "Length 15 over GF(16), four check symbols, equal products counted once", w)
    x0, y0, x1, y1 = 70, 90, 610, 290
    sx = lambda b: x0 + 30 + 34.5 * b
    sy = lambda v: y1 - 8 * v
    body += axes(x0, y0, x1, y1, range(15), (), sx, sy, "first exponent b", "XOR gates")
    for v in range(0, 26, 5):
        body += [line(x0 - 5, sy(v), x0, sy(v)), text(x0 - 8, sy(v) + 4, str(v), "end", mono=True, size=11)]
    for b, v in enumerate(counts):
        c = GREEN if b == 6 else CYAN
        body += [rect(sx(b) - 11, sy(v), 22, 8 * v, fill=BG2, stroke=c, width=1.4),
                 text(sx(b), sy(v) - 6, str(v), "middle", mono=True, size=11, fill=c)]
    return svg("Bars of the XOR gates for the first exponents 0 to 14, lowest at exponent 6 with 4 gates", 342, body, w)


def wide_encoder() -> str:
    cols = columns(F16, generator(F16, ZEROS), 2)
    expect("the two columns", [names(F16, c) for c in cols], ["10 3 6 13", "8 8 7 1"])
    w = 700
    body = heading("The encoder that takes two symbols a clock",
                   "A slash with a number gives the symbols that a group of wires carries", w)
    body += [line(30, 122, 129, 122), line(170, 130, 210, 130), *block(210, 96, 170, 68, r("f1 and f0 times x^5 and x^4"),
             "reduced modulo g(x)", "8 constant multipliers"),
             wire([(380, 130), (400, 130), (400, 122), (439, 122)]), line(480, 130, 520, 130), *dff(520, 118),
             line(564, 130, 670, 130, arrow=True), dot(585, 130), dot(605, 130),
             wire([(585, 130), (585, 200), (420, 200), (420, 138), (439, 138)]),
             wire([(605, 130), (605, 236), (100, 236), (100, 138), (129, 138)]),
             *xor_right(150, 130), *xor_right(460, 130),
             text(32, 112, "word", size=11), text(542, 108, "register", "middle", size=11), text(668, 118, "check symbols", "end", size=11),
             note(502, 218, "s0 and s1, moved up two places"), note(300, 254, "s3 and s2, added to the two new symbols")]
    for x, y, n in ((80, 122, 2), (190, 130, 2), (500, 130, 4), (350, 236, 2), (460, 200, 2)):
        body += bus_mark(x, y, n)
    return svg("A word of two symbols is added to the top of the register, multiplied by eight constants, added to the shifted"
               " register and stored", 272, body, w)


def value_encoder() -> str:
    w = 700
    body = heading("The encoder that works from values",
                   "Only the cells hold a loop. Registers can cut the matrix wherever the clock needs them.", w)
    body += [line(20, 100, 150, 100), dot(90, 100), text(22, 90, "word", size=11), line(90, 100, 90, 290)]
    for k in range(4):
        y = 86 + 42 * k
        body += [*block(150, y, 150, 28, r(f"cell for alpha^{k + 1}") if k else "cell for alpha"), line(300, y + 14, 370, y + 14)]
        if k:
            body += [line(90, y + 14, 150, y + 14), dot(90, y + 14)]
    body += [*block(370, 80, 130, 170, "matrix L", "16 constant", "multipliers"), line(435, 80, 435, 118, dash="4 3", stroke=ORANGE),
             line(435, 196, 435, 250, dash="4 3", stroke=ORANGE), text(435, 72, "pipeline", "middle", size=11, fill=ORANGE),
             line(500, 165, 560, 165), text(530, 155, "checks", "middle", size=11),
             line(90, 290, 200, 290), *block(200, 274, 220, 32, "delay until the checks are ready"), line(420, 290, 560, 290),
             text(490, 280, "message", "middle", size=11),
             f'<path d="M560 145L595 170V285L560 310z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>',
             text(577, 232, "sw.", "middle", size=11), line(595, 228, 680, 228, arrow=True), text(640, 218, "codeword", "middle", size=11)]
    return svg("The word enters four cells, whose values pass through a constant matrix to become check symbols, while the message"
               " waits in a delay before the switch", 324, body, w)


def two_cells() -> str:
    w = 700
    body = heading("Two cells that take two symbols a clock", "z is the zero that belongs to the cell", w)
    body += [text(30, 74, "Chain: both multiplications lie in the loop", size=12, weight_="600"),
             *dff(60, 128), line(104, 140, 150, 140), dot(125, 140), line(125, 140, 125, 190, arrow=True),
             text(125, 206, "syndrome", "middle", size=11), *block(150, 126, 64, 28, "times z"),
             wire([(214, 140), (240, 140), (240, 132), (259, 132)]), wire([(245, 190), (245, 148), (259, 148)]),
             text(245, 206, "first symbol", "middle", size=11), *xor_right(280, 140), line(300, 140, 340, 140),
             *block(340, 126, 64, 28, "times z"), wire([(404, 140), (430, 140), (430, 132), (449, 132)]),
             wire([(435, 190), (435, 148), (449, 148)]), text(435, 206, "second symbol", "middle", size=11), *xor_right(470, 140),
             wire([(490, 140), (530, 140), (530, 98), (30, 98), (30, 140), (60, 140)], stroke=RED),
             text(546, 122, "the loop", size=11, fill=RED),
             text(30, 250, "Flat: one multiplication and one addition lie in the loop", size=12, weight_="600"),
             text(30, 286, "first symbol", size=11), line(30, 294, 130, 294), *block(130, 280, 64, 28, "times z"),
             wire([(194, 294), (220, 294), (220, 302), (239, 302)]), line(30, 318, 239, 318), text(30, 334, "second symbol", size=11),
             *xor_right(260, 310), line(280, 310, 310, 310), *dff(310, 298), text(332, 288, "pipeline", "middle", size=11, fill=ORANGE),
             wire([(354, 310), (390, 310), (390, 302), (419, 302)]), *xor_right(440, 310), line(460, 310, 500, 310, stroke=RED),
             *dff(500, 298), line(544, 310, 680, 310, arrow=True), text(676, 300, "syndrome", "end", size=11), dot(570, 310),
             wire([(570, 310), (570, 384), (530, 384)], stroke=RED), *block(446, 370, 84, 28, r("times z^2")),
             wire([(446, 384), (400, 384), (400, 318), (419, 318)], stroke=RED), text(586, 366, "the loop", size=11, fill=RED)]
    return svg("Above, a cell whose loop passes two constant multipliers and two adders. Below, a cell whose loop passes one of"
               " each, behind a pipeline register", 416, body, w)


def curves(title: str, sub_: str, alt: str, sy, ticks, yname: str, series, h: int = 384) -> str:
    w = 640
    body = heading(title, sub_, w)
    x0, y0, x1, y1 = 80, 94, 476, 330
    sx = lambda i: x0 + 30 + 72 * i
    body += [line(x0, y1, x1, y1), line(x0, y0, x0, y1), text(x0 - 50, y0 - 16, yname, size=12),
             text((x0 + x1) / 2, y1 + 40, "symbols per clock", "middle", size=12)]
    for v in ticks:
        body += [line(x0, sy(v), x1, sy(v), stroke=TEXT3, width=0.4), text(x0 - 8, sy(v) + 4, f"{v:,}", "end", mono=True, size=11)]
    for i, p in enumerate(WIDTHS):
        body += [line(sx(i), y1, sx(i), y1 + 5), text(sx(i), y1 + 20, str(p), "middle", mono=True, size=11)]
    for name, key, colour, dash, dy in series:
        pts = [(sx(i), sy(COSTS[p][key])) for i, p in enumerate(WIDTHS)]
        body += [line(*a, *b, stroke=colour, width=1.8, dash=dash) for a, b in zip(pts, pts[1:])]
        body += [dot(x, y, colour, 3.5) for x, y in pts]
        body.append(text(pts[-1][0] + 12, pts[-1][1] + 4 + dy, name, size=11, fill=colour))
    return svg(alt, h, body, w)


def gates() -> str:
    expect("the gates at 32 symbols", [COSTS[32][k] for k in ("values", "direct", "flat", "chain")], [87473, 48508, 43189, 23808])
    return curves("XOR gates of four units for RS(544,514)", "Rows counted one at a time, before any sharing",
                  "Four rising curves of XOR gates from 1 to 32 symbols per clock, the encoder from values highest and the syndrome"
                  " chain lowest", lambda v: 330 - v / 90000 * 225, range(0, 90001, 15000), "XOR gates",
                  (("encoder, values", "values", ORANGE, "", 0), ("encoder, direct", "direct", CYAN, "", -6),
                   ("syndromes, flat", "flat", GREEN, "", 8), ("syndromes, chain", "chain", RED, "5 4", 0)))


def loops() -> str:
    expect("the levels at 32 symbols", [COSTS[32][k] for k in ("direct levels", "flat levels", "chain levels")], [9, 4, 96])
    return curves("Levels of XOR gates in the loop for RS(544,514)", "Each step up the scale doubles the number of levels",
                  "Three curves of loop levels from 1 to 32 symbols per clock. The chain climbs to 96, the direct encoder to 9, and"
                  " the flat cell stays at 4", lambda v: 330 - math.log2(v) * 33, (1, 2, 4, 8, 16, 32, 64, 128), "levels",
                  (("chain cell", "chain levels", RED, "5 4", 0), ("encoder, direct", "direct levels", CYAN, "", 0),
                   ("flat cell", "flat levels", GREEN, "", 0)))


def last_word() -> str:
    expect("the words of a codeword", (544 // 32, 544 % 32, 514 % 32), (17, 0, 2))
    w, x0, cw = 640, 48, 32
    body = heading("One codeword of RS(544,514) in words of 32 symbols",
                   "Sixteen words hold message symbols only, and the last one holds two of them", w)
    for k in range(17):
        c = ORANGE if k == 16 else CYAN
        body += [rect(x0 + k * cw, 74, cw, 30, fill=BG2, stroke=c, width=1.2),
                 text(x0 + (k + 0.5) * cw, 94, str(k + 1), "middle", mono=True, size=11, fill=c)]
    x1 = x0 + 17 * cw
    body += [line(x1 - cw, 104, x0, 160, stroke=TEXT3, width=0.8, dash="3 3"), line(x1, 104, x1, 160, stroke=TEXT3, width=0.8, dash="3 3")]
    for k in range(32):
        c = CYAN if k < 2 else GREEN
        body.append(rect(x0 + k * 17, 160, 17, 26, fill=BG2, stroke=c, width=1.1))
    body += [text(x0, 206, "2 message", size=11, fill=CYAN), text(x0 + 17 * 17, 206, "30 check symbols", "middle", size=11, fill=GREEN),
             text(x0, 122, "clock 1", size=11, fill=TEXT3), text(x1, 206, "word 17", "end", size=11, fill=ORANGE)]
    return svg("Seventeen boxes for the words of a codeword, the last opened to show two message symbols and thirty check symbols",
               222, body, w)


CHARTS = {
    "fig-66-1-symbol-encoder.svg": serial_encoder,
    "fig-66-2-first-exponent.svg": first_exponent,
    "fig-66-3-two-symbols-a-clock.svg": wide_encoder,
    "fig-66-4-encoder-from-values.svg": value_encoder,
    "fig-66-5-two-cells.svg": two_cells,
    "fig-66-6-loop-levels.svg": loops,
    "fig-66-7-gates.svg": gates,
    "fig-66-8-last-word.svg": last_word,
}


def main() -> None:
    ap = argparse.ArgumentParser(description="write the figures of chapter 66")
    ap.add_argument("--out", default=default_out())
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as fh:
            fh.write(draw())
        print(os.path.join(out, name))


if __name__ == "__main__":
    main()
