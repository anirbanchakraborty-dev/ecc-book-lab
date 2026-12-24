"""Write the seven figures of chapter 57 of Error Correction Coding as SVG files.

    python3 python/ch57_charts.py
    python3 python/ch57_charts.py --out figures

Every value drawn comes from the generated files in hdl/crc/, read as text by
ch57_project_parallel_crc_generator.py, or from the records in data/ch57/: the
places of the wire bits, the equations of the four-bit step, the registers of
123456789 on their way through the trimming stages, the gates and levels of the
three 64-bit modules, and the checks that catch each planted fault. The program
stops when one of them no longer agrees with the drawing. The circuits use the
distinctive-shape gates of ANSI/IEEE Std 91-1984, and the drawing functions come
from ch40_charts.py, which also stops the program at any text that overlaps other
text or runs past the edge. Inside the hub that holds both this repository and
the book's website, the default output folder is the site's figure folder for the
book. In a clone of this repository alone it is a folder named figures in the
working directory.
"""

import argparse
import json
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dff, dot, line, rect, sub, svg, text,
                         wire)
from ch57_project_parallel_crc_generator import DESIGNS, F32, LAB, Module

W = 680
MINUS = "\u2212"


def expect(what, computed, drawn):
    if computed != drawn:
        raise SystemExit(f"{what} changed: {computed}")


def caption(y, s):
    return text(W / 2, y, s, "middle", size=11, fill=TEXT3)


def block(x, y, w, h, *lines):
    """A module drawn as a rectangle, with its lines of text centred."""
    top = y + h / 2 + 4 - 8 * (len(lines) - 1)
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3),
            *(text(x + w / 2, top + 16 * i, s, "middle", size=11) for i, s in enumerate(lines))]


def module(name):
    return Module(next(d for d in DESIGNS if d[0] == name))


def quietly(work):
    """Run a function that prints its checks, without the printing."""
    import contextlib
    import io
    with contextlib.redirect_stdout(io.StringIO()):
        return work()


def record(name):
    return json.loads((LAB / "data" / "ch57" / name).read_text())


# From a line of a table to a checked module ---------------------------------------------------------------

def flow():
    body = []
    top = [(20, "One line of the", "table of CRCs"), (194, "Equations of the", "step and the trims"),
           (368, "Three checks", "on the equations"), (542, "SystemVerilog", "file")]
    for x, *lines in top:
        body += block(x, 40, 118, 56, *lines)
    for x in (138, 312, 486):
        body.append(line(x, 68, x + 54, 68, arrow=True))
    body += [line(427, 96, 427, 126), text(427, 142, "stop when one fails", "middle", size=11, fill=RED)]
    ways = [(68, "Simulation", "Verilator", "answers from Python"), (258, "Proof", "SymbiYosys", "a bit-serial register"),
            (448, "Synthesis", "Yosys and ABC", "gates and levels")]
    body += [wire([(601, 96), (601, 172), (150, 172)])]
    for x, first, second, third in ways:
        mid = x + 82
        body += [line(mid, 172, mid, 198, arrow=True), *block(x, 200, 164, 66, first, second, third)]
    for x in (340, 530):
        body.append(dot(x, 172))
    body.append(caption(296, "The upper row is one run of gen_crc.py, and the lower row reads only the file it wrote."))
    return svg("One line of a table becomes equations, passes three checks and is written as SystemVerilog, which is"
               " then simulated, proved and synthesized", 310, body, W)


# Which place holds which bit ---------------------------------------------------------------------------------

def places():
    body = []
    cw, x0 = 33, 132

    def row(y, label, values, colour):
        out = [text(x0 - 10, y + 17, label, "end", size=11)]
        for i, v in enumerate(values):
            hot = v == "0"
            out += [rect(x0 + i * cw, y, cw, 26, fill=BG2 if hot else "none", stroke=colour if hot else TEXT3,
                         width=2 if hot else 1),
                    text(x0 + (i + 0.5) * cw, y + 17, v, "middle", mono=True, size=11, fill=colour if hot else "")]
        return out

    place = list(range(15, -1, -1))
    plain = [p // 8 * 8 + 7 - p % 8 for p in place]
    expect("wire bits", (plain[2], plain[8]), (10, 0))
    body += [text(20, 24, "The word, 16 bits", weight_="600")]
    body += [text(x0 + (i + 0.5) * cw, 44, str(p), "middle", mono=True, size=11, fill=TEXT3) for i, p in enumerate(place)]
    body.append(text(x0 - 10, 44, "place in data", "end", size=11, fill=TEXT3))
    body += row(54, "low bit first", [str(p) for p in place], GREEN)
    body += row(90, "high bit first", [str(p) for p in plain], ORANGE)
    body += [wire([(x0, 130), (x0, 136), (x0 + 8 * cw - 3, 136), (x0 + 8 * cw - 3, 130)], stroke=TEXT3),
             wire([(x0 + 8 * cw + 3, 130), (x0 + 8 * cw + 3, 136), (x0 + 16 * cw, 136), (x0 + 16 * cw, 130)], stroke=TEXT3),
             text(x0 + 4 * cw, 152, "byte 1", "middle", size=11), text(x0 + 12 * cw, 152, "byte 0", "middle", size=11)]
    body += [text(20, 186, "The register, 8 bits", weight_="600")]
    place = list(range(7, -1, -1))
    body += [text(x0 + (i + 0.5) * cw, 206, str(p), "middle", mono=True, size=11, fill=TEXT3) for i, p in enumerate(place)]
    body.append(text(x0 - 10, 206, "place in s", "end", size=11, fill=TEXT3))
    body += row(216, "reflected", [str(7 - p) for p in place], GREEN)
    body += row(252, "not reflected", [str(p) for p in place], ORANGE)
    body += [text(x0 + 8 * cw + 22, 233, "power of x held in each place", size=11, fill=TEXT3),
             text(x0 + 8 * cw + 22, 269, "power of x held in each place", size=11, fill=TEXT3)]
    body.append(caption(306, "Cells of the word give the position on the wire. The marked cell is the first bit, or the power 0."))
    return svg("The first bit on the wire sits in place 0 of the word when bytes go low bit first and in place 7 when they"
               " go high bit first, and a reflected register holds its powers in reverse", 320, body, W)


# The token equations -------------------------------------------------------------------------------------------

def token():
    m = quietly(lambda: module("crc5_token_d4"))
    # inputs s0..s4 then d0..d3, and e_k = d_(3-k) + s_(4-k)
    names = ["e0", "e1", "e2", "e3", "s0"]
    masks = [(1 << 8 - k) | (1 << 4 - k) for k in range(4)] + [1]
    grid = [[int(row & mask == mask) for mask in masks] for row in m.step]
    expect("token equations", grid, [[1, 0, 0, 1, 0], [0, 0, 1, 0, 0], [1, 1, 0, 1, 0], [1, 0, 1, 0, 0], [0, 1, 0, 0, 1]])
    expect("token gates", (m.gates, m.levels), (8, 3))
    body, x0, y0, cw = [], 76, 74, 44
    body.append(text(x0 + 2.5 * cw, 28, "Which inputs each bit adds", "middle", weight_="600"))
    for j, name in enumerate(names):
        body.append(text(x0 + (j + 0.5) * cw, y0 - 10, sub(name[0], name[1]), "middle", mono=True, size=12))
    for i, row in enumerate(grid):
        body.append(text(x0 - 12, y0 + i * 34 + 21, sub("n", str(i)), "end", mono=True, size=12))
        for j, v in enumerate(row):
            pair = i in (0, 2) and j in (0, 3)
            body += [rect(x0 + j * cw, y0 + i * 34, cw, 34, fill=BG2 if v else "none", stroke=TEXT3),
                     text(x0 + (j + 0.5) * cw, y0 + i * 34 + 21, str(v), "middle", mono=True, size=12,
                          fill=ORANGE if pair else ("" if v else TEXT3), weight_="600" if pair else "")]
    x = 360
    body.append(text(x, 28, "What the generator writes", weight_="600"))
    lines = [("wire p0 = e3 ^ e0;", ORANGE), ("assign n[0] = p0;", ""), ("assign n[1] = e2;", ""),
             ("assign n[2] = e1 ^ p0;", ""), ("assign n[3] = e2 ^ e0;", ""), ("assign n[4] = s[0] ^ e1;", "")]
    source = (LAB / "hdl" / "crc" / "crc5_token_d4.sv").read_text()
    for k, (s, colour) in enumerate(lines):
        expect(s, s in source, True)
        body.append(text(x, 64 + 26 * k, s, mono=True, size=12, fill=colour))
    body.append(text(x, 64 + 26 * 6 + 8, "4 gates here, and 4 more for e0 to e3", size=11, fill=TEXT3))
    body.append(caption(276, "Rows 0 and 2 both add e0 and e3, so that pair is built once and becomes a signal of its own."))
    return svg("The matrix of the four-bit token step, with the pair e0 and e3 used by two rows, beside the six lines the"
               " generator writes for it", 290, body, W)


# The module -----------------------------------------------------------------------------------------------------

def mux(x, y):
    """A two-input multiplexer 20 wide and 56 tall, inputs at y + 14 and y + 42, output at (x + 20, y + 28)."""
    return [f'<path d="M{x} {y}L{x + 20} {y + 12}L{x + 20} {y + 44}L{x} {y + 56}z" fill="{BG2}" stroke="currentColor"'
            f' stroke-width="1.5"/>',
            text(x + 5, y + 18, "0", mono=True, size=9), text(x + 5, y + 45, "1", mono=True, size=9)]


def datapath():
    body = [text(20, 22, "The loop, one beat a clock", weight_="600")]
    body += [text(20, 72, "data", mono=True, size=11), text(20, 108, "empty, last", mono=True, size=11),
             line(54, 68, 130, 68, arrow=True), line(104, 104, 130, 104, arrow=True)]
    body += block(132, 46, 104, 78, "Clear the", "empty lanes")
    body += [line(236, 85, 300, 85, arrow=True), text(268, 77, "d", "middle", mono=True, size=11)]
    body += block(302, 46, 104, 78, "Step", "452 gates", "7 levels")
    body += [line(406, 85, 480, 85), text(424, 77, "n", "middle", mono=True, size=11), dot(446, 85)]
    body += dff(480, 73)
    body += [wire([(524, 85), (560, 85), (560, 150), (354, 150), (354, 126)], arrow=True),
             text(542, 77, "s", "middle", mono=True, size=11),
             text(568, 104, "back to INIT", size=10, fill=TEXT3), text(568, 119, "after a last beat", size=10, fill=TEXT3)]
    body += [text(20, 190, "The trims, outside the loop", weight_="600")]
    body.append(wire([(446, 85), (446, 172), (640, 172), (640, 206), (22, 206), (22, 252), (40, 252)]))
    y = 240
    xs = [40, 204, 368, 532]
    sizes = [("8 bits", "61 gates"), ("16 bits", "121 gates"), ("32 bits", "210 gates")]
    trims = quietly(lambda: module("crc32_d64")).trims
    expect("trim gates", [t[2] for t in trims], [61, 121, 210])
    for k, x in enumerate(xs):
        body += dff(x, y)
        body.append(text(x + 22, y + 66, sub("t", str(k)), "middle", mono=True, size=11))
        if k == 3:
            continue
        body += [line(x + 44, y + 12, x + 124, y + 12), dot(x + 52, y + 12),
                 wire([(x + 52, y + 12), (x + 52, y + 40), (x + 60, y + 40)])]
        body += block(x + 60, y + 24, 56, 36, *sizes[k])
        body.append(line(x + 116, y + 40, x + 124, y + 40))
        body += mux(x + 124, y - 2)
        body += [wire([(x + 144, y + 26), (x + 154, y + 26), (x + 154, y + 12), (x + 164, y + 12)]),
                 wire([(x + 134, y + 74), (x + 134, y + 50)]),
                 text(x + 134, y + 86, f"empty[{k}]", "middle", mono=True, size=10)]
    body += [line(576, y + 12, 592, y + 12),
             f'<path d="M592 {y + 2}L612 {y + 12}L592 {y + 22}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>',
             f'<circle cx="615" cy="{y + 12}" r="3" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>',
             line(618, y + 12, 640, y + 12, arrow=True), text(646, y + 16, "crc", mono=True, size=11),
             text(610, y - 6, "32 NOT gates", "middle", size=10, fill=TEXT3)]
    body.append(caption(356, "Each flip-flop symbol stands for a 32-bit register. The valid bits beside t0 to t3 are not drawn."))
    return svg("Data passes a stage that clears the empty lanes, then the step and the register in a loop, and the finished"
               " register leaves through three trimming stages", 370, body, W)


# The clocks --------------------------------------------------------------------------------------------------------

def clocks():
    m = quietly(lambda: module("crc32_d64"))
    a = [f"{v:08X}" for v in m.trace(m.beats(b"123456789"))]
    b = [f"{v:08X}" for v in m.trace(m.beats(b"12345678"))]
    expect("trace", a, ["651F2550", "F173E5D8", "A7079AD1", "0C3E319F", "340BC6D9", "CBF43926"])
    expect("trace", b, ["651F2550"] * 4 + ["9AE0DAAF"])
    x0, cw, step = 96, 80, 34
    body = [text(x0 + (k + 0.5) * cw, 22, str(k), "middle", mono=True, size=11, fill=TEXT3) for k in range(7)]
    body.append(text(x0 - 10, 22, "clock", "end", size=11, fill=TEXT3))
    body += [line(x0 + k * cw, 30, x0 + k * cw, 330, TEXT3, 0.6, "2 4") for k in range(8)]

    def label(k, name, sub_=""):
        return text(x0 - 10, 58 + k * step, sub(name, sub_) if sub_ else name, "end", mono=True, size=11)

    def level(k, highs):
        """A one-bit signal, high in the listed clocks."""
        y, pts, was = 50 + k * step, [], None
        for c in range(7):
            h = y - 6 if c in highs else y + 12
            pts += [(x0 + c * cw, h), (x0 + (c + 1) * cw, h)]
        return [wire(pts, width=1.5)]

    def bus(k, values):
        y, out = 50 + k * step, []
        for c, (s, colour) in values.items():
            out += [rect(x0 + c * cw + 3, y - 8, cw - 6, 22, fill=BG2, stroke=colour or "currentColor", width=1.4),
                    text(x0 + (c + 0.5) * cw, y + 7, s, "middle", mono=True, size=11, fill=colour)]
        return out

    body += [label(0, "data"), *bus(0, {0: ("12345678", GREEN), 1: ("9", GREEN), 2: ("12345678", CYAN)})]
    body += [label(1, "last"), *level(1, {1, 2})]
    body += [label(2, "empty"), *bus(2, {1: ("7", GREEN), 2: ("0", CYAN)})]
    body += [label(3, "s"), *bus(3, {0: ("FFFFFFFF", GREEN), 1: (a[0], GREEN), 2: ("FFFFFFFF", CYAN)})]
    for k in range(3):
        body += [label(4 + k, "t", str(k)), *bus(4 + k, {2 + k: (a[1 + k], GREEN), 3 + k: (b[k], CYAN)})]
    body += [label(7, "crc_valid"), *level(7, {5, 6})]
    body += [label(8, "crc"), *bus(8, {5: (a[-1], GREEN), 6: (b[-1], CYAN)})]
    body.append(caption(360, "The first message ends in clock 1 and its CRC stands in clock 5. The second starts in clock 2."))
    return svg("Two messages one behind the other through the 64-bit CRC-32 module, whose CRCs come out four clocks after"
               " their last beats, in clocks 5 and 6", 374, body, W)


# What each way of building the step costs --------------------------------------------------------------------------

def cost():
    def numbers():
        return [module(n) for n in ("crc32_d64_rows", "crc32_d64", "crc32_d64_ahead")]
    rows, shared, ahead = quietly(numbers)
    expect("gates", (rows.gates, shared.gates, ahead.data_gates, ahead.loop_gates), (937, 452, 420, 249))
    expect("levels", (rows.levels, shared.levels, ahead.levels), (6, 7, 5))
    best = {}
    for row in record("crc_synth.json")["runs"]:
        if row["part"] in ("step", "data", "loop"):
            key = row["design"], row["part"]
            best[key] = min(best.get(key, 10 ** 6), row["gates"])
    expect("best netlists", [best["crc32_d64_rows", "step"], best["crc32_d64", "step"],
                             best["crc32_d64_ahead", "data"] + best["crc32_d64_ahead", "loop"]], [669, 452, 669])
    body = [text(150, 26, "XOR gates of the step", weight_="600"), text(570, 26, "Levels in the loop", "middle", weight_="600")]
    x0, scale = 150, 0.34
    names = [("every sum alone", 937, 0, 669, 6), ("pairs shared", 452, 0, 452, 7), ("data sums ahead", 420, 249, 669, 5)]
    for tick in (0, 250, 500, 750, 1000):
        x = x0 + tick * scale
        body += [line(x, 44, x, 216, TEXT3, 0.6, "2 4"), text(x, 232, f"{tick:,}", "middle", mono=True, size=10, fill=TEXT3)]
    for i, (name, first, second, found, levels) in enumerate(names):
        y = 56 + 54 * i
        body += [text(x0 - 10, y + 20, name, "end", size=11),
                 rect(x0, y, first * scale, 30, fill=BG2, stroke=GREEN, width=1.6)]
        if second:
            body += [rect(x0 + first * scale, y, second * scale, 30, stroke=ORANGE, width=1.6),
                     text(x0 + first * scale / 2, y + 19, f"{first} ahead", "middle", size=11),
                     text(x0 + (first + second / 2) * scale, y + 19, f"{second} in loop", "middle", size=11)]
        else:
            body.append(text(x0 + first * scale / 2, y + 19, str(first), "middle", mono=True, size=11))
        x = x0 + found * scale
        body.append(line(x, y - 5, x, y + 35, RED, 2.2))
        for k in range(levels):
            body.append(rect(520 + 14 * k, y + 5, 11, 20, fill=BG2, stroke=CYAN, width=1.4))
        body.append(text(630, y + 20, str(levels), mono=True, size=12))
    body.append(caption(258, "The red mark is the smallest netlist Yosys and ABC made of the same text."))
    return svg("The 64-bit CRC-32 step takes 937 gates with every sum alone, 452 with pairs shared and 669 with the data"
               " sums ahead of the loop, whose levels are 6, 7 and 5", 272, body, W)


# Mistakes against checks -------------------------------------------------------------------------------------------

def mistakes():
    bench = record("crc_bench.json")
    checks = {row["fault"]: row for row in bench["self_checks"]}
    proof = record("crc_formal.json")["tasks"]
    order = [("term", "a term left out of a sum"), ("lane", "bits of a byte reversed"), ("trim", "second trim repeats the first"),
             ("mask", "empty lanes not cleared"), ("poly", "columns of another CRC"), ("typed", "polynomial mistyped")]
    heads = [("single", "1s"), ("published", "value"), ("random", "messages"), ("simulation,", "wrong of 1,782"), ("proof", "")]
    x0, widths = 214, [70, 78, 78, 110, 100]
    body, y0 = [], 60
    x = x0
    for (first, second), w in zip(heads, widths):
        body += [text(x + w / 2, 26, first, "middle", size=11, weight_="600"),
                 *([text(x + w / 2, 42, second, "middle", size=11, weight_="600")] if second else [])]
        x += w
    seen = {}
    for i, (fault, label) in enumerate(order):
        y = y0 + 34 * i
        row = checks[fault]
        cells = ["caught" if not row[k] else "missed" for k in ("units", "published", "messages")]
        if fault == "typed":
            expect("both wrong", proof["fault_poly_both"]["verdict"], "PASS")
            cells += ["not run", "missed"]
        else:
            expect(fault, proof[f"fault_{fault}"]["verdict"], "FAIL")
            cells += [f"{bench['runs'][f'fault_{fault}']['mismatches']:,}", "caught"]
        seen[fault] = cells
        body.append(text(x0 - 12, y + 21, label, "end", size=11))
        x = x0
        for s, w in zip(cells, widths):
            colour = {"missed": RED, "not run": TEXT3}.get(s, GREEN)
            body += [rect(x + 2, y + 2, w - 4, 30, fill="none" if colour != GREEN else BG2, stroke=colour, width=1.4),
                     text(x + w / 2, y + 21, s, "middle", mono=True, size=11, fill=colour)]
            x += w
    expect("missed", {k: [i for i, s in enumerate(v) if s == "missed"] for k, v in seen.items()},
           {"term": [1], "lane": [], "trim": [], "mask": [0, 1], "poly": [], "typed": [0, 4]})
    body.append(caption(288, "A mistyped polynomial is caught only where the answer comes from outside the table."))
    return svg("Six mistakes against five checks, where only the published value and the comparison with zlib catch a mistyped"
               " polynomial, and only whole messages catch lanes that are not cleared", 302, body, W)


CHARTS = {
    "fig-57-1-one-run.svg": flow,
    "fig-57-2-places.svg": places,
    "fig-57-3-token-sums.svg": token,
    "fig-57-4-module.svg": datapath,
    "fig-57-5-two-messages.svg": clocks,
    "fig-57-6-gates-and-levels.svg": cost,
    "fig-57-7-mistakes.svg": mistakes,
}


def main():
    ap = argparse.ArgumentParser(description="write the figures of chapter 57")
    ap.add_argument("--out", default=default_out())
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as fh:
            fh.write(draw())
        print(os.path.join(out, name))


if __name__ == "__main__":
    main()
