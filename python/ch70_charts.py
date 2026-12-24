"""Write the seven figures of chapter 70 of Error Correction Coding as SVG files.

    python3 python/ch70_charts.py
    python3 python/ch70_charts.py --out figures

The clocks of the timing figures are read from the trace of the simulation in
data/ch70/rs_bench.json, the table of planted faults from the same record, and
the gates from data/ch70/rs_synth.json. The program stops when one of them no
longer agrees with the drawing. The drawing functions come from ch40_charts.py,
which also stops the program at any text that overlaps other text or runs past
the edge. Inside the hub that holds both this repository and the book's website,
the default output folder is the site's figure folder for the book. In a clone of
this repository alone it is a folder named figures in the working directory.
"""

import argparse
import json
import os
from pathlib import Path

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dot, line, rect, sub, svg, text, wire, xor_right

DATA = Path(__file__).resolve().parent.parent / "data" / "ch70"
BENCH = json.loads((DATA / "rs_bench.json").read_text())
SYNTH = json.loads((DATA / "rs_synth.json").read_text())
VIOLET = "var(--violet,#6b3fa0)"
W = 640


def expect(what, found, drawn):
    if found != drawn:
        raise SystemExit(f"{what}: the record says {found}, the figure draws {drawn}")


def caption(y, s, w=W):
    return text(w / 2, y, s, "middle", size=11, fill=TEXT3)


def block(x, y, w, h, *lines):
    top = y + h / 2 + 4 - 8 * (len(lines) - 1)
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3),
            *(text(x + w / 2, top + 16 * i, s, "middle", size=11) for i, s in enumerate(lines))]


def units():
    b = []
    for x, name in ((100, ("syndromes", "2t cells")), (230, ("solver", "P cells")), (360, ("search", "and values"))):
        b += block(x, 40, 90, 50, *name)
    b += block(490, 40, 110, 50, "corrections", "two lists")
    b += block(100, 190, 90, 50, "framing", "count to n")
    b += block(230, 190, 220, 50, "memory", "three words of n symbols")
    b += xor_right(545, 215)
    b += [text(8, 60, "in_data", size=11, mono=True), wire([(62, 56), (100, 56)], arrow=True), dot(80, 56),
          wire([(80, 56), (80, 160), (260, 160), (260, 190)], arrow=True)]
    b += [text(8, 204, "in_first", size=11, mono=True), text(8, 219, "in_last", size=11, mono=True),
          text(8, 234, "in_valid", size=11, mono=True), wire([(72, 215), (100, 215)], arrow=True)]
    b += [wire([(190, 65), (230, 65)], arrow=True), wire([(320, 65), (360, 65)], arrow=True),
          wire([(450, 65), (490, 65)], arrow=True), wire([(512, 90), (512, 207), (526, 207)]),
          wire([(450, 223), (526, 223)]), wire([(565, 215), (632, 215)], arrow=True),
          text(630, 206, "out_data", "end", size=11, mono=True)]
    b += [wire([(190, 215), (230, 215)], arrow=True), text(210, 256, "addresses", "middle", size=10, fill=TEXT3)]
    b += [wire([(145, 190), (145, 112), (275, 112), (275, 90)], arrow=True), text(151, 127, "word complete", size=10, fill=TEXT3)]
    b += [wire([(405, 90), (405, 190)], arrow=True), text(411, 118, "last position", size=10, fill=TEXT3),
          text(411, 132, "and verdict", size=10, fill=TEXT3)]
    b.append(caption(284, "The memory is read when the verdict is known, so the first symbol already carries out_ok."))
    return svg("Block diagram of the Reed-Solomon decoder", 298, b, W)


def rows_of_trace():
    out = []
    for s in BENCH["trace"]:
        g = s.split()
        out.append({"busy": g[7] == "1", "at": int(g[16]) if g[15] == "1" else None,
                    "tested": g[22] == "1", "pos": int(g[23]), "zero": g[24] == "1", "out": g[27] == "1"})
    return out


def timing():
    tr = rows_of_trace()
    span = lambda key: (min(c for c, r in enumerate(tr) if key(r)), max(c for c, r in enumerate(tr) if key(r)))
    expect("solver", span(lambda r: r["busy"]), (16, 19))
    expect("sums", span(lambda r: r["at"] is not None), (21, 35))
    expect("tests", span(lambda r: r["tested"]), (22, 36))
    expect("output", span(lambda r: r["out"]), (37, 51))
    zeros = [(c, r["pos"]) for c, r in enumerate(tr) if r["tested"] and r["zero"]]
    expect("zeros", zeros, [(26, 10), (33, 3)])
    x = lambda c: 104 + 10 * c
    b = []
    for c in range(0, 52, 5):
        b += [line(x(c), 34, x(c), 214, stroke=TEXT3, width=0.5, dash="3 3"), text(x(c), 28, str(c), "middle", size=11, mono=True)]
    b.append(text(8, 28, "clock", size=11))
    data = [("symbols in", 0, 14, CYAN), ("solver", 16, 19, ORANGE), ("sums", 21, 35, VIOLET),
            ("test, value", 22, 36, VIOLET), ("symbols out", 37, 51, GREEN)]
    for i, (name, lo, hi, colour) in enumerate(data):
        y = 44 + 34 * i
        b += [text(8, y + 15, name, size=11), rect(x(lo), y, 10 * (hi - lo + 1), 20, fill=BG2, stroke=colour, width=1.5)]
    for c, p in zeros:
        b.append(rect(x(c), 146, 10, 20, fill=RED, stroke=RED))
    b += [text(x(26) + 5, 230, "position 10", "middle", size=11, fill=RED), text(x(33) + 5, 246, "position 3", "middle", size=11, fill=RED),
          line(x(26) + 5, 166, x(26) + 5, 218, stroke=RED), line(x(33) + 5, 166, x(33) + 5, 234, stroke=RED)]
    b += [text(x(0), 230, "errors enter in clocks 4 and 11", size=11, fill=TEXT3),
          line(x(4) + 5, 64, x(4) + 5, 218, stroke=TEXT3), line(x(11) + 5, 64, x(11) + 5, 218, stroke=TEXT3)]
    b.append(caption(272, "First symbol in at clock 0, first symbol out at clock 37 = 2 x 15 + 4 + 3."))
    return svg("Timing of the word with two errors in the small decoder", 286, b, W)


def folding():
    b = [text(16, 26, "The solver with P = 3 for t = 2: three groups of cells, 12 clocks", size=12, weight_="600")]
    x = lambda i: 520 - 56 * i
    for row, (y, name) in enumerate(((50, "delta"), (180, "theta"))):
        b.append(text(16, y + 21, name, size=11))
        for i in range(9):
            pad = i > 6
            b += [rect(x(i), y, 48, 32, fill="none" if pad else BG2, stroke=TEXT3 if pad else "currentColor",
                       width=1.2, dash="3 3" if pad else ""),
                  text(x(i) + 24, y + 21, "0" if pad else str(i), "middle", mono=True, fill=TEXT3 if pad else "")]
    b += block(408, 108, 160, 44, "three cells", "6 multipliers")
    for i in range(3):
        b += [wire([(x(i) + 24, 82), (x(i) + 24, 108)], arrow=True), wire([(x(i) + 24, 180), (x(i) + 24, 152)], arrow=True)]
    b += [wire([(x(3) + 24, 82), (x(3) + 24, 120), (408, 120)], arrow=True),
          text(x(3) + 18, 124, "the cell above", "end", size=11, fill=TEXT3)]
    b += [wire([(568, 130), (600, 130), (600, 38), (92, 38), (92, 50)], arrow=True),
          wire([(600, 130), (600, 226), (92, 226), (92, 212)], arrow=True), dot(600, 130),
          caption(246, "Each clock both rows move three places to the right and the results enter on the left."),
          caption(262, "The dashed places hold 0 at the start and fill the last group.")]
    return svg("The folded solver with three cells", 276, b, W)


def search():
    b = []
    b += block(20, 40, 120, 44, "locator registers", "step by powers 0, 1, 2")
    b += block(20, 130, 120, 44, "high registers", "step by powers 5, 6")
    b += [rect(190, 26, 70, 30, width=1.5, rx=3), text(225, 45, "even sum", "middle", size=11),
          rect(190, 78, 70, 30, width=1.5, rx=3), text(225, 97, "odd sum", "middle", size=11),
          rect(190, 137, 70, 30, width=1.5, rx=3), text(225, 156, "high sum", "middle", size=11)]
    b += [wire([(140, 62), (164, 62), (164, 41), (190, 41)], arrow=True), dot(164, 62),
          wire([(164, 62), (164, 93), (190, 93)], arrow=True), wire([(140, 152), (190, 152)], arrow=True)]
    b += [rect(300, 23, 44, 40, width=1.5, rx=3), text(322, 39, "COMP", "middle", size=11), text(322, 55, "P=Q", "middle", size=11, mono=True),
          wire([(260, 41), (300, 41)], arrow=True), wire([(260, 93), (280, 93), (280, 50), (300, 50)], arrow=True), dot(280, 93)]
    for y in (26, 78, 137):
        b += [rect(372, y, 22, 30, fill=BG2, width=1.5, rx=2),
              wire([(372, y + 18), (379, y + 23), (372, y + 28)])]
    b += [wire([(344, 41), (372, 41)], arrow=True), wire([(280, 93), (372, 93)], arrow=True), wire([(260, 152), (372, 152)], arrow=True)]
    b += block(424, 76, 66, 34, "field", "inverter")
    b += block(516, 108, 74, 34, "field", "multiplier")
    b += [wire([(394, 93), (424, 93)], arrow=True), wire([(490, 93), (553, 93), (553, 108)], arrow=True),
          wire([(394, 152), (500, 152), (500, 125), (516, 125)], arrow=True),
          wire([(394, 41), (590, 41)], arrow=True), text(594, 45, "found", size=11, mono=True),
          wire([(590, 125), (612, 125), (612, 156)], arrow=True), text(630, 172, "value", "end", size=11, mono=True)]
    b += [line(383, 12, 383, 24, stroke=TEXT3, dash="3 3"), line(383, 170, 383, 196, stroke=TEXT3, dash="3 3"),
          text(376, 196, "clock of the sums", "end", size=11, fill=TEXT3), text(392, 196, "clock of the test", size=11, fill=TEXT3),
          caption(220, "The shaded registers in the middle cut the path. The inverse of 0 is 0, so no case is special.")]
    return svg("The search and value unit of the small decoder", 234, b, W)


def memory():
    tr = rows_of_trace()
    first = min(c for c, r in enumerate(tr) if r["out"])
    expect("first symbol out", first, 37)
    b = [text(8, 28, "clock", size=11)]
    x = lambda c: 80 + 5 * c
    for c in range(0, 106, 15):
        b += [line(x(c), 34, x(c), 176, stroke=TEXT3, width=0.5, dash="3 3"), text(x(c), 28, str(c), "middle", size=11, mono=True)]
    for bank in range(3):
        b.append(text(8, 64 + 46 * bank, f"part {bank}", size=11))
    for w in range(5):
        y = 44 + 46 * (w % 3)
        b += [rect(x(15 * w), y, 75, 16, fill=BG2, stroke=CYAN, width=1.5), text(x(15 * w) + 37, y + 12, f"in {w}", "middle", size=10)]
        if w < 4:
            b += [rect(x(15 * w + first - 1), y + 18, 75, 16, fill=BG2, stroke=GREEN, width=1.5),
                  text(x(15 * w + first - 1) + 37, y + 30, f"out {w}", "middle", size=10)]
    b += [caption(200, "Symbol j of word 0 is read in clock 36 + j and written over in clock 45 + j by word 3."),
          caption(216, "The two runs overlap, and the read stays nine clocks ahead.")]
    return svg("Use of the three parts of the memory by words without a gap", 230, b, W)


def faults():
    runs = ["alone", "patterns", "syndromes", "framing", "small3", "short10"]
    b = []
    for i, r in enumerate(runs):
        b.append(text(300 + 60 * i, 26, r, "middle", size=11))
    for j, f in enumerate(BENCH["faults"]):
        y = 50 + 26 * j
        b += [text(8, y, f["name"], size=11), line(8, y + 9, 632, y + 9, stroke=TEXT3, width=0.5)]
        expect("runs that caught a fault", set(f["caught"]) <= set(runs), True)
        for i, r in enumerate(runs):
            if r in f["caught"]:
                b.append(dot(300 + 60 * i, y - 4, RED, 5))
            else:
                b.append(line(296 + 60 * i, y - 4, 304 + 60 * i, y - 4, stroke=TEXT3))
    end = 50 + 26 * len(BENCH["faults"])
    b.append(caption(end + 8, "A dot marks a run that reported a wrong output. The first four runs use RS(15,11) and 7 cells,"))
    b.append(caption(end + 24, "small3 runs the same patterns with 3 cells, and short10 random words of RS(10,6)."))
    return svg("Planted faults and the runs that catch them", end + 38, b, W)


def gates():
    rows = {(r["code"], r["unit"]): r for r in SYNTH["rows"]}
    want = [("syndrome", "syndromes", 386, 617), ("solver, 2 cells", "solver, 2 cells", 580, 1320),
            ("search", "search and values", 396, 1684), ("solver, 25 cells", "solver, 25 cells", 7250, 6690)]
    b, scale = [], 350 / 7250
    for i, (unit, name, formula, measured) in enumerate(want):
        r = rows["RS(255,239)", unit]
        expect(unit, (sum(r["formula"]), r["AND"] + r["XOR"]), (formula, measured))
        y = 20 + 52 * i
        b += [text(136, y + 22, name, "end", size=11),
              rect(144, y, formula * scale, 14, fill="none", stroke="currentColor", width=1.5),
              text(150 + formula * scale, y + 11, f"{formula:,} by formula", size=11),
              rect(144, y + 18, measured * scale, 14, fill=CYAN, stroke=CYAN),
              text(150 + measured * scale, y + 29, f"{measured:,} measured", size=11)]
    b.append(caption(236, "Two-input AND and XOR gates. Inverters, flip-flops and the memory are not in these bars."))
    return svg("Gates of the units for bytes, by formula and measured", 250, b, W)


CHARTS = {
    "fig-70-1-units.svg": units,
    "fig-70-2-timing.svg": timing,
    "fig-70-3-folding.svg": folding,
    "fig-70-4-search.svg": search,
    "fig-70-5-memory.svg": memory,
    "fig-70-6-faults.svg": faults,
    "fig-70-7-gates.svg": gates,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=default_out())
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as fh:
            fh.write(draw())
        print(os.path.join(out, name))


if __name__ == "__main__":
    main()
