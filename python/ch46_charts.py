"""Write the seven figures of chapter 46 of Error Correction Coding as SVG files.

    python3 python/ch46_charts.py
    python3 python/ch46_charts.py --out figures

Every value drawn comes from the measurements synth/synth_gf.py left in data/ch46/gf_synth.json, read
through ch46_lab_area_and_delay_of_gf_multipliers.py: the path from the library's source to the record,
the multiplier in GF(4) as written with its counts, the RAID-6 multipliers priced in transistors after each
flow, the depth of the multipliers as m grows from 2 to 32 against the bound, the delay of the three paths
of one depth front as the speed of an XOR gate changes, the digit-serial multipliers' transistors against
their clocks, and the XOR gates of the 14 constant multipliers of RS(528,514). A figure is corrected by
fixing that script or rerunning the synthesis and running this one again, never by editing its output.
Inside the hub that holds both this repository and the book's website, the default output folder is the
site's figure folder for the book. In a clone of this repository alone it is a folder named figures in the
working directory. The drawing helpers and the overlap check are those of ch45_charts.py.
"""

import argparse
import os

from ch45_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, box2, default_out, fmt, line, rect, sup, svg, text, wire
from ch45_project_gf_arithmetic_library import constant_rows, dec, greedy_cost, naive_cost
from ch46_lab_area_and_delay_of_gf_multipliers import RS528, bound, n_of, run, units, xor_levels



def sub(base: str, index: str) -> str:
    """A symbol with a lowered index."""
    return f'{base}<tspan dy="3" font-size="9">{index}</tspan>'


# Gates after ANSI/IEEE Std 91-1984, as in ch41_charts.py ----------------------------------------------------

def and_right(cx: float, cy: float) -> str:
    """An AND gate 40 wide and 32 tall: inputs end at cx - 20, at cy - 8 and cy + 8, output at cx + 20."""
    return (f'<path d="M{fmt(cx - 20)} {fmt(cy - 16)}H{fmt(cx + 4)}A16 16 0 0 1 {fmt(cx + 4)} {fmt(cy + 16)}'
            f'H{fmt(cx - 20)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')


def xor_right(cx: float, cy: float) -> list:
    """An XOR gate: inputs end at cx - 21, at cy - 8 and cy + 8, output leaves at cx + 20."""
    left, h = cx - 20, 16
    body = (f'<path d="M{fmt(left)} {fmt(cy - h)}Q{fmt(left + 10)} {fmt(cy)} {fmt(left)} {fmt(cy + h)}'
            f'Q{fmt(left + 29)} {fmt(cy + h)} {fmt(cx + 20)} {fmt(cy)}Q{fmt(left + 29)} {fmt(cy - h)} '
            f'{fmt(left)} {fmt(cy - h)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')
    back = (f'<path d="M{fmt(left - 5)} {fmt(cy - h)}Q{fmt(left + 5)} {fmt(cy)} {fmt(left - 5)} {fmt(cy + h)}" '
            f'fill="none" stroke="currentColor" stroke-width="1.5"/>')
    return [back, body]


def delays(a: int, x: int) -> str:
    """The label a T_A + x T_X, with the indices lowered and the base line restored after the first."""
    return (f'({a},{x}): {a} T<tspan dy="3" font-size="9">A</tspan><tspan dy="-3" dx="3">+ {x} T</tspan>'
            f'<tspan dy="3" font-size="9">X</tspan>')


def dot(x: float, y: float, colour: str = "currentColor", r: float = 2.5) -> str:
    return f'<circle cx="{fmt(x)}" cy="{fmt(y)}" r="{fmt(r)}" fill="{colour}"/>'


# The flow from source to record ------------------------------------------------------------------------------

def flow() -> str:
    body = box2(20, 20, 170, 48, "hdl/gf/", "nine of its source files")
    body += box2(250, 20, 370, 48, "synth -flatten -noabc", "Yosys: one-bit gates in the shape the source wrote",
                 mono_first=True)
    body.append(line(190, 44, 248, 44, arrow=True))
    flows = (("written", "nothing more"), ("area", "abc -g AND,XOR"), ("delay", "balance, then map"),
             ("price", "seven gate kinds"))
    for i, (name, note) in enumerate(flows):
        x = 20 + 152 * i
        body += box2(x, 112, 140, 48, name, note, size2=10)
        body.append(wire([(435, 68), (435, 90), (x + 70, 90), (x + 70, 110)], arrow=True))
        body.append(line(x + 70, 160, x + 70, 182))
    body.append(line(90, 182, 546, 182))
    body.append(line(105, 182, 105, 206, arrow=True))
    body += box2(20, 208, 170, 48, "write_json", "the netlist of each run")
    body += box2(232, 208, 220, 48, "synth_gf.py", "count, walk the levels, simulate")
    body += box2(494, 208, 126, 48, "gf_synth.json", "362 netlists")
    body += [line(190, 232, 230, 232, arrow=True), line(452, 232, 492, 232, arrow=True)]
    body.append(text(20, 282, "Each netlist is checked against a field model written in Python before it is counted.",
                     size=11, fill=TEXT3))
    return svg("How the lab turns the library's source into the record of gate counts and depths, through Yosys, "
               "one of four ABC flows and the measuring script", 296, body)


# The multiplier in GF(4) -------------------------------------------------------------------------------------

def gf4_netlist() -> str:
    w = run("gf_mul_school", "sweep2", "written")
    a = run("gf_mul_school", "sweep2", "area")
    body = []
    ands = ((50, "0", "0"), (110, "1", "1"), (170, "0", "1"), (230, "1", "0"))
    for y, i, j in ands:
        body += [line(176, y - 8, 210, y - 8), line(176, y + 8, 210, y + 8),
                 text(170, y - 4, sub("a", i), "end", mono=True, size=12),
                 text(170, y + 12, sub("b", j), "end", mono=True, size=12),
                 and_right(230, y)]
    body += xor_right(360, 80) + xor_right(360, 200) + xor_right(470, 150)
    body += [wire([(250, 50), (300, 50), (300, 72), (339, 72)]),
             wire([(250, 110), (410, 110), (410, 142), (449, 142)]),
             wire([(290, 110), (290, 88), (339, 88)]), dot(290, 110),
             wire([(250, 170), (300, 170), (300, 192), (339, 192)]),
             wire([(250, 230), (300, 230), (300, 208), (339, 208)]),
             wire([(380, 200), (420, 200), (420, 158), (449, 158)]),
             line(380, 80, 560, 80), line(490, 150, 560, 150),
             text(568, 84, sub("c", "0"), mono=True, size=12, weight_="600"),
             text(568, 154, sub("c", "1"), mono=True, size=12, weight_="600")]
    body += [text(230, 272, "AND level", "middle", size=11, fill=TEXT3),
             text(360, 272, "XOR level 1", "middle", size=11, fill=TEXT3),
             text(470, 272, "XOR level 2", "middle", size=11, fill=TEXT3)]
    body += [text(20, 304, f"As written: {n_of(w, 'AND')} AND and {n_of(w, 'XOR')} XOR, "
                           f"{w['transistors']} transistors, {units(w)} ABC units.", size=11, fill=GREEN, weight_="600"),
             text(20, 324, f"After the area flow: {n_of(a, 'AND')} AND, {n_of(a, 'XOR')} XOR and {n_of(a, 'NOT')} NOT, "
                           f"{a['transistors']} transistors, {units(a)} ABC units.", size=11, fill=ORANGE)]
    return svg("The multiplier in the field of four elements as the schoolbook source writes it, four AND gates "
               "and three XOR gates, with the counts before and after ABC's area flow", 338, body)


# The RAID-6 multipliers in transistors -----------------------------------------------------------------------

def raid6_transistors() -> str:
    designs = (("gf_mul", "matrix"), ("gf_mul_school", "schoolbook"), ("gf_mul_kara", "Karatsuba"))
    flows = (("written", TEXT3), ("area", GREEN), ("delay", CYAN), ("price", ORANGE))
    x0, scale = 130, 380 / 1400
    body = []
    for j, (f, colour) in enumerate(flows):
        x = 130 + 120 * j
        body += [rect(x, 14, 12, 12, fill=colour, stroke=colour), text(x + 18, 25, f, size=11)]
    for i, (d, label) in enumerate(designs):
        y0 = 46 + 76 * i
        body.append(text(20, y0 + 36, label, size=12, weight_="600"))
        for j, (f, colour) in enumerate(flows):
            t = run(d, "raid6", f)["transistors"]
            y = y0 + 16 * j
            body += [rect(x0, y, t * scale, 12, fill=colour, stroke=colour),
                     text(x0 + t * scale + 6, y + 10, f"{t:,}", mono=True, size=10)]
    ax = 46 + 76 * 3
    body.append(line(x0, ax, x0 + 1400 * scale, ax, width=1))
    for v in range(0, 1401, 200):
        x = x0 + v * scale
        body += [line(x, ax, x, ax + 5, width=1), text(x, ax + 18, f"{v:,}", "middle", size=10, fill=TEXT3)]
    body.append(text(x0, ax + 38, "Transistors by Yosys's estimate, RAID-6 field, p(x) = 0x11D.", size=11,
                     fill=TEXT3))
    return svg("Transistors of the three multipliers of the RAID-6 field as written and after the area, delay and "
               "price flows", ax + 50, body)


# Depth as the field grows ------------------------------------------------------------------------------------

def depth_sweep() -> str:
    ms = list(range(2, 33))
    polys = {m: int(run("gf_mul", f"sweep{m}", "written")["poly"], 16) for m in ms}
    body = []
    # Left panel: the written depths, 0 to 40 XOR levels.
    lx, ly, lw, lh = 60, 30, 230, 200

    def lp(m: int, v: float) -> tuple:
        return lx + (m - 2) * lw / 30, ly + lh - v * lh / 40

    body += [line(lx, ly + lh, lx + lw, ly + lh, width=1), line(lx, ly, lx, ly + lh, width=1)]
    for v in range(0, 41, 10):
        x, y = lp(2, v)
        body += [line(x - 4, y, x, y, width=1), text(x - 7, y + 4, str(v), "end", size=10, fill=TEXT3)]
    for m in (2, 8, 16, 24, 32):
        x, y = lp(m, 0)
        body += [line(x, y, x, y + 4, width=1), text(x, y + 16, str(m), "middle", size=10, fill=TEXT3)]
    mat = [lp(m, xor_levels(run("gf_mul", f"sweep{m}", "written"))) for m in ms]
    sch = [lp(m, xor_levels(run("gf_mul_school", f"sweep{m}", "written"))) for m in ms]
    body += [wire(mat, stroke=CYAN, width=1.5), wire(sch, stroke=ORANGE, width=1.5)]
    body += [text(lx + 8, ly + 10, "as written", size=12, weight_="600"),
             text(lx + 8, ly + 28, "schoolbook", size=11, fill=ORANGE),
             text(lx + 8, ly + 44, "matrix, m levels", size=11, fill=CYAN)]
    # Right panel: after the delay flow, 0 to 10 XOR levels.
    rx, rw = 380, 230

    def rp(m: int, v: float) -> tuple:
        return rx + (m - 2) * rw / 30, ly + lh - v * lh / 10

    body += [line(rx, ly + lh, rx + rw, ly + lh, width=1), line(rx, ly, rx, ly + lh, width=1)]
    for v in range(0, 11, 2):
        x, y = rp(2, v)
        body += [line(x - 4, y, x, y, width=1), text(x - 7, y + 4, str(v), "end", size=10, fill=TEXT3)]
    for m in (2, 8, 16, 24, 32):
        x, y = rp(m, 0)
        body += [line(x, y, x, y + 4, width=1), text(x, y + 16, str(m), "middle", size=10, fill=TEXT3)]
    steps = []
    for m in ms:
        b = bound(polys[m])
        x0_, y_ = rp(m - 0.5, b)
        x1_, _ = rp(m + 0.5, b)
        steps += [(max(x0_, rx), y_), (min(x1_, rx + rw), y_)]
    body.append(wire(steps, stroke=TEXT3, width=1.5, dash="4 3"))
    for m in ms:
        best = min(xor_levels(run(d, f"sweep{m}", "delay")) for d in ("gf_mul", "gf_mul_school"))
        x, y = rp(m, best)
        body.append(dot(x, y, GREEN if best == bound(polys[m]) else ORANGE, 3))
    body += [text(rx + 90, ly + 138, "after the delay flow", size=12, weight_="600"),
             text(rx + 90, ly + 156, "meets the bound", size=11, fill=GREEN),
             text(rx + 90, ly + 172, "one level above it", size=11, fill=ORANGE),
             text(rx + 90, ly + 188, "bound, dashed", size=11, fill=TEXT3)]
    body += [text(lx + lw / 2, ly + lh + 34, "field size m", "middle", size=11, fill=TEXT3),
             text(rx + rw / 2, ly + lh + 34, "field size m", "middle", size=11, fill=TEXT3),
             text(20, ly + lh + 58, "XOR levels on the deepest path, with one AND level, for m = 2 to 32.",
                  size=11, fill=TEXT3)]
    return svg("XOR levels of the matrix and schoolbook multipliers for every field size from 2 to 32, as written "
               "and after the delay flow, against the lower bound", ly + lh + 70, body)


# Reading a depth front ---------------------------------------------------------------------------------------

def front_delay() -> str:
    s = run("gf_mul_school", "wide32", "area")
    pairs = [tuple(p) for p in s["front"]]
    x0, y0, w, h = 80, 24, 360, 210

    def pt(r: float, d: float) -> tuple:
        return x0 + r * w / 2, y0 + h - d * h / 20

    body = [line(x0, y0 + h, x0 + w, y0 + h, width=1), line(x0, y0, x0, y0 + h, width=1)]
    for v in range(0, 21, 5):
        x, y = pt(0, v)
        body += [line(x - 4, y, x, y, width=1), text(x - 7, y + 4, str(v), "end", size=10, fill=TEXT3)]
    for r in (0, 0.5, 1, 1.5, 2):
        x, y = pt(r, 0)
        body += [line(x, y, x, y + 4, width=1), text(x, y + 16, dec(r), "middle", size=10, fill=TEXT3)]
    colours = (ORANGE, CYAN, GREEN)
    for (a, x_), colour in zip(pairs, colours):
        body.append(line(*pt(0, a), *pt(2, a + 2 * x_), stroke=colour, width=1.2))
    # the delay is the slowest path: the upper envelope of the three lines, with its corner where (1,9) meets (4,4)
    (a1, q1), _, (a3, q3) = pairs
    cross = (a3 - a1) / (q1 - q3)
    body += [line(*pt(0, a3), *pt(cross, a3 + cross * q3), stroke=GREEN, width=4),
             line(*pt(cross, a1 + cross * q1), *pt(2, a1 + 2 * q1), stroke=ORANGE, width=4)]
    x, _ = pt(cross, 0)
    body += [line(x, y0 + 8, x, y0 + h, width=1, dash="3 3", stroke=TEXT3),
             text(x, y0 + 4, f"{dec(cross)}", "middle", size=10, fill=TEXT3, mono=True),
             text(pt(0.3, 0)[0], y0 + 26, "(4,4) is slowest", "middle", size=10, fill=GREEN),
             text(pt(1.3, 0)[0], y0 + 26, "(1,9) is slowest", "middle", size=10, fill=ORANGE)]
    for (a, x_), colour, shift in zip(pairs, colours, (0, -5, 7)):
        body.append(text(460, pt(2, a + 2 * x_)[1] + 4 + shift, delays(a, x_), size=11, fill=colour,
                         weight_="600"))
    body.append(text(460, 220, "thick: the delay", size=11, fill=TEXT3))
    body += [text(x0 + w / 2, y0 + h + 34, 'ratio of XOR delay to AND delay, T<tspan dy="3" font-size="9">X'
                  '</tspan><tspan dy="-3" dx="3">/ T</tspan><tspan dy="3" font-size="9">A</tspan>', "middle",
                  size=11, fill=TEXT3),
             text(20, y0 + h + 58, sup("Delay in units of the AND delay, GF(2^32) schoolbook multiplier after the "
                                       "area flow."), size=11, fill=TEXT3)]
    return svg("Delay of the three paths of one depth front as the XOR gate grows slower than the AND gate, "
               "with the slowest path, which sets the delay, changing once", y0 + h + 70, body)


# Digit-serial multipliers ------------------------------------------------------------------------------------

def digit_serial() -> str:
    pts = [(f"D = {d}", 8 // d + 1, run("gf_mul_digit", "raid6", "price", 0, d)["transistors"]) for d in (1, 2, 4, 8)]
    par = run("gf_mul", "raid6", "price")["transistors"] + 3 * 8 * 16
    x0, y0, w, h = 80, 24, 440, 210

    def pt(c: float, t: float) -> tuple:
        return x0 + c * w / 10, y0 + h - t * h / 2500

    body = [line(x0, y0 + h, x0 + w, y0 + h, width=1), line(x0, y0, x0, y0 + h, width=1)]
    for v in range(0, 2501, 500):
        x, y = pt(0, v)
        body += [line(x - 4, y, x, y, width=1), text(x - 7, y + 4, f"{v:,}", "end", size=10, fill=TEXT3)]
    for c in range(0, 11, 1):
        x, y = pt(c, 0)
        body += [line(x, y, x, y + 4, width=1), text(x, y + 16, str(c), "middle", size=10, fill=TEXT3)]
    body.append(wire([pt(c, t) for _, c, t in pts], stroke=GREEN, width=1.5))
    for name, c, t in pts:
        x, y = pt(c, t)
        body += [dot(x, y, GREEN, 3.5), text(x + 8, y - 6, f"{name}: {t:,}", size=11, fill=GREEN)]
    x, y = pt(1, par)
    body += [dot(x, y, ORANGE, 3.5), text(x + 8, y + 18, f"parallel: {par:,}", size=11, fill=ORANGE)]
    body += [text(x0 + w / 2, y0 + h + 34, "clocks per product, back to back", "middle", size=11, fill=TEXT3),
             text(20, y0 + h + 58, "Transistors by Yosys's estimate, price flow, RAID-6 field, flip-flops included.",
                  size=11, fill=TEXT3)]
    return svg("Transistors of the digit-serial multipliers of the RAID-6 field against the clocks each takes per "
               "product, beside the parallel multiplier with registers", y0 + h + 70, body)


# The constants of RS(528,514) --------------------------------------------------------------------------------

def rs_constants() -> str:
    p = 0x409
    x0, scale = 150, 440 / 60
    marks = (("row by row", TEXT3), ("written", CYAN), ("area flow", GREEN), ("greedy", ORANGE))
    body = []
    for j, (name, colour) in enumerate(marks):
        x = 150 + 115 * j
        body += [dot(x + 6, 19, colour, 4.5), text(x + 16, 23, name, size=11)]
    for i, g in enumerate(RS528):
        y = 50 + 18 * i
        rows = constant_rows(g, p)
        vals = (naive_cost(rows), n_of(run("gf_cmul", "rs528", "written", g), "XOR"),
                n_of(run("gf_cmul", "rs528", "area", g), "XOR"), greedy_cost(rows, 10))
        body += [text(20, y + 4, sub("g", str(i)), mono=True, size=11),
                 text(118, y + 4, str(g), "end", mono=True, size=11, fill=TEXT3),
                 line(x0 + min(vals) * scale, y, x0 + max(vals) * scale, y, stroke=TEXT3, width=1)]
        for (name, colour), v in zip(marks, vals):
            body.append(dot(x0 + v * scale, y, colour, 4.5 if name != "greedy" else 3))
    ax = 50 + 18 * 14
    body.append(line(x0, ax, x0 + 60 * scale, ax, width=1))
    for v in range(0, 61, 10):
        x = x0 + v * scale
        body += [line(x, ax, x, ax + 5, width=1), text(x, ax + 18, str(v), "middle", size=10, fill=TEXT3)]
    body.append(text(20, ax + 40, sup("XOR gates of a multiplier by each generator coefficient, GF(2^10), "
                                      "p(x) = 0x409."), size=11, fill=TEXT3))
    return svg("XOR gates of the 14 constant multipliers of RS(528,514), counted row by row, as written, after the "
               "area flow and by greedy sharing", ax + 52, body)


CHARTS = {
    "fig-46-1-flow.svg": flow,
    "fig-46-2-gf4-netlist.svg": gf4_netlist,
    "fig-46-3-raid6-transistors.svg": raid6_transistors,
    "fig-46-4-depth-sweep.svg": depth_sweep,
    "fig-46-5-front-delay.svg": front_delay,
    "fig-46-6-digit-serial.svg": digit_serial,
    "fig-46-7-rs-constants.svg": rs_constants,
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default=default_out(), help="folder to write the SVG files into")
    parser.add_argument("--only", nargs="*", help="write only the named figures")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    for name_, make in CHARTS.items():
        if args.only and name_ not in args.only:
            continue
        path = os.path.join(args.out, name_)
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write(make())
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
