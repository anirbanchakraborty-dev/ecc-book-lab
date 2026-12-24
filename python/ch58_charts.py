"""Write the seven figures of chapter 58 of Error Correction Coding as SVG files.

    python3 python/ch58_charts.py
    python3 python/ch58_charts.py --out figures

The gates and levels come from data/ch58/sweep.json, the counted frames from
data/ch58/coverage.json, and the curves from the functions of
ch58_lab_crc_throughput_and_coverage.py. The drawing functions come from
ch40_charts.py, which also stops the program at any text that overlaps other
text or runs past the edge. Inside the hub that holds both this repository and
the book's website, the default output folder is the site's figure folder for the
book. In a clone of this repository alone it is a folder named figures in the
working directory.
"""

import argparse
import json
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, line, rect, svg, text, wire
from ch58_lab_crc_throughput_and_coverage import (CRCS, DATA, WIDTHS, beats, ceil_log2, dual_weights, largest, missed,
                                                  weight, wilson)

SWEEP = json.loads((DATA / "sweep.json").read_text(encoding="utf-8"))["runs"]
RUNS = json.loads((DATA / "coverage.json").read_text(encoding="utf-8"))["runs"]


def count(crc, form, w, part="step"):
    (row,) = [r for r in SWEEP if (r["crc"], r["form"], r["bits"]) == (crc, form, w)]
    c = row["parts"][part]["generator"]
    return c["gates"], c["levels"]


def two(k):
    """Two to the power k as text."""
    return f'2<tspan dy="-5" font-size="9">{k}</tspan>'


def mark(x, y, shape, colour):
    """A data point. The shape tells the series apart without the colour."""
    s = f'stroke="{colour}" stroke-width="1.5"'
    if shape == "disc":
        return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{colour}"/>'
    if shape == "ring":
        return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="var(--bg-2,#f3eee3)" {s}/>'
    if shape == "square":
        return f'<rect x="{x - 3.6:.1f}" y="{y - 3.6:.1f}" width="7.2" height="7.2" fill="{colour}"/>'
    if shape == "open":
        return f'<rect x="{x - 3.6:.1f}" y="{y - 3.6:.1f}" width="7.2" height="7.2" fill="var(--bg-2,#f3eee3)" {s}/>'
    points = f"{x:.1f},{y - 5:.1f} {x + 4.6:.1f},{y + 3.6:.1f} {x - 4.6:.1f},{y + 3.6:.1f}"
    return f'<polygon points="{points}" fill="{colour}"/>'


def path(points, colour, dash="", width=1.5):
    d = "M" + "L".join(f"{x:.1f} {y:.1f}" for x, y in points)
    dashed = f' stroke-dasharray="{dash}"' if dash else ""
    return f'<path d="{d}" fill="none" stroke="{colour}" stroke-width="{width}"{dashed}/>'


class Axes:
    """A plot area with linear positions. The caller passes logarithms where it wants them."""

    def __init__(self, x0, x1, y0, y1, left=64, right=620, top=24, bottom=290):
        self.lim = (x0, x1, y0, y1)
        self.box = (left, right, top, bottom)

    def x(self, v):
        x0, x1, _, _ = self.lim
        left, right, _, _ = self.box
        return left + (v - x0) / (x1 - x0) * (right - left)

    def y(self, v):
        _, _, y0, y1 = self.lim
        _, _, top, bottom = self.box
        return bottom - (v - y0) / (y1 - y0) * (bottom - top)

    def frame(self, xs, ys, xname, yname):
        left, right, top, bottom = self.box
        out = []
        for v, label in ys:
            if v != self.lim[2]:
                out.append(line(left, self.y(v), right, self.y(v), TEXT3, 0.4, "3 3"))
            out.append(text(left - 7, self.y(v) + 4, label, "end"))
        for v, label in xs:
            out += [line(self.x(v), bottom, self.x(v), bottom + 4), text(self.x(v), bottom + 19, label, "middle")]
        out += [line(left, bottom, right, bottom), line(left, top, left, bottom),
                text((left + right) / 2, bottom + 39, xname, "middle"), text(left - 50, top - 10, yname)]
        return out


def key(x, y, shape, colour, label, dash=""):
    out = [line(x, y - 4, x + 26, y - 4, colour, 1.5, dash)]
    if shape:
        out.append(mark(x + 13, y - 4, shape, colour))
    return out + [text(x + 33, y, label)]


def flow():
    def box(x, y, top, *lines):
        return [rect(x, y, 134, 66, BG2, rx=3), text(x + 67, y + 20, top, "middle", weight_="600")] + [
            text(x + 67, y + 38 + 16 * i, s, "middle", size=11) for i, s in enumerate(lines)]

    body = [text(12, 22, "First half: what a wider word costs", weight_="600")]
    tops = [("Generate", "gen_crc.py", "61 modules"), ("Synthesize", "Yosys and ABC", "270 netlists"),
            ("Check", "each netlist against", "the division"), ("Count", "gates, levels,", "flip-flops")]
    for i, s in enumerate(tops):
        body += box(12 + 160 * i, 34, *s)
        if i:
            body.append(line(160 * i - 14, 67, 160 * i + 11, 67, arrow=True))
    body.append(text(12, 142, "Second half: what gets through", weight_="600"))
    lows = [("Send", "message bits and", "their remainder"), ("Damage", "each bit flips with", "probability p"),
            ("Divide again", "accept when the", "checks agree"), ("Compare", "the count with", "exact weights")]
    for i, s in enumerate(lows):
        body += box(12 + 160 * i, 154, *s)
        if i:
            body.append(line(160 * i - 14, 187, 160 * i + 11, 187, arrow=True))
    return svg("The two halves of the lab, each a row of four steps", 234, body)


def gates():
    ax = Axes(3, 9, 4, 13.2)
    lg = math.log2
    body = ax.frame([(lg(w), str(w)) for w in WIDTHS], [(k, f"{2 ** k:,}") for k in range(4, 14)],
                    "message bits taken each clock", "two-input gates in the step")
    for crc, form, shape, colour, dash in (("crc32", "rows", "open", RED, "3 3"), ("crc32", "shared", "square", GREEN, ""),
                                           ("crc16_t10dif", "shared", "triangle", CYAN, ""),
                                           ("crc8_smbus", "shared", "disc", ORANGE, "")):
        pts = [(ax.x(lg(w)), ax.y(lg(count(crc, form, w)[0]))) for w in WIDTHS]
        body += [path(pts, colour, dash)] + [mark(x, y, shape, colour) for x, y in pts]
    body += [rect(78, 32, 232, 82, "var(--bg-2,#f3eee3)", TEXT3, 0.8, 3)]
    body += key(86, 51, "open", RED, "CRC-32, rows alone", "3 3") + key(86, 69, "square", GREEN, "CRC-32, pairs shared")
    body += key(86, 87, "triangle", CYAN, "CRC-16, pairs shared") + key(86, 105, "disc", ORANGE, "CRC-8, pairs shared")
    return svg("Gates of the step against bits a clock, both axes doubling", 338, body)


def levels():
    ax = Axes(3, 9, 0, 11)
    lg = math.log2
    body = ax.frame([(lg(w), str(w)) for w in WIDTHS], [(k, str(k)) for k in range(0, 12, 2)],
                    "message bits taken each clock", "levels of gates, CRC-32")
    floor = [(ax.x(lg(w)), ax.y(ceil_log2(largest(*CRCS["crc32"], w)))) for w in WIDTHS]
    for form, part, shape, colour in (("shared", "step", "square", GREEN), ("rows", "step", "open", RED),
                                      ("ahead", "loop", "triangle", CYAN)):
        ws = WIDTHS[2:] if form == "ahead" else WIDTHS
        pts = [(ax.x(lg(w)), ax.y(count("crc32", form, w, part)[1])) for w in ws]
        if form == "rows" and any(abs(a[1] - b[1]) > 0.01 for a, b in zip(pts, floor)):
            raise SystemExit("the rows no longer sit on the lower bound")
        body += [path(pts, colour, "3 3" if form == "rows" else "")] + [mark(x, y, shape, colour) for x, y in pts]
    body += [rect(78, 200, 330, 64, "var(--bg-2,#f3eee3)", TEXT3, 0.8, 3)]
    body += key(86, 219, "square", GREEN, "loop, pairs shared")
    body += key(86, 237, "open", RED, "loop, rows alone, equal to the lower bound", "3 3")
    body += key(86, 255, "triangle", CYAN, "loop, data sums registered ahead")
    return svg("Levels of gates in the loop of CRC-32 against bits a clock", 338, body)


def delivered():
    ax = Axes(0, 512, 0, 560)
    body = ax.frame([(v, str(v)) for v in range(0, 513, 64)], [(v, str(v)) for v in (0, 64, 128, 256, 384, 512)],
                    "bytes in the message", "message bits a clock")
    for w, colour, dash in ((512, GREEN, ""), (256, ORANGE, "6 3"), (64, CYAN, "")):
        for k in range(8 * 512 // w):                       # one straight piece for each number of clocks
            first, last = k * w // 8 + 1, (k + 1) * w // 8
            pts = [(ax.x(b), ax.y(8 * b / beats(b, w))) for b in (first, last)]
            body.append(path(pts, colour, dash))
            if k + 1 < 8 * 512 // w:
                body.append(line(pts[1][0], pts[1][1], pts[1][0], ax.y(8 * (last + 1) / (k + 2)), colour, 0.6, "2 2"))
    x, y = ax.x(65), ax.y(260)
    body += [mark(x, y, "disc", "currentColor"), text(158, 246, "65 bytes at 512 bits: 260 a clock"),
             wire([(155, 238), (x + 3, y + 5)], width=0.8)]
    for w, colour, dash, lx in ((512, GREEN, "", 330), (256, ORANGE, "6 3", 430), (64, CYAN, "", 530)):
        body += key(lx, 16, "", colour, f"W = {w}", dash)
    return svg("Message bits delivered each clock against the length of the message", 338, body)


def shares():
    ax = Axes(1.4, 12.6, 0, 2.3)
    body = ax.frame([(i, str(i)) for i in range(2, 13)], [(0, "0"), (0.5, "0.5"), (1, "1"), (1.5, "1.5"), (2, "2")],
                    "number of wrong bits in the 72-bit frame", "share undetected, in units of 1/256")
    body.append(line(64, ax.y(1), 620, ax.y(1), "currentColor", 1.2))
    for poly, shape, colour, shift in ((0x07, "square", GREEN, -7), (0x1D, "ring", ORANGE, 7)):
        dual = dual_weights(8, poly, 72)
        for i in range(2, 13):
            v = 256 * weight(dual, 8, 72, i) / math.comb(72, i)
            x = ax.x(i) + shift
            if v:
                body.append(line(x, ax.y(0), x, ax.y(v), colour, 1.5))
            body.append(mark(x, ax.y(v), shape, colour))
    body += key(330, 16, "square", GREEN, "0x07") + key(430, 16, "ring", ORANGE, "0x1D")
    return svg("Share of error patterns that two CRCs with eight check bits miss, by weight", 338, body)


def rates():
    ax = Axes(-10.4, -0.6, -29.5, -6, bottom=330)
    lg = math.log2
    body = ax.frame([(k, two(k)) for k in range(-10, 0)], [(k, two(k)) for k in range(-28, -5, 4)],
                    "probability p that a bit is wrong", "probability of an undetected error")
    for code, poly, n, shape, colour, dash in (("crc8_07_long", 0x07, 136, "triangle", CYAN, ""),
                                               ("crc8_1d", 0x1D, 72, "ring", ORANGE, "6 3"),
                                               ("crc8_07", 0x07, 72, "square", GREEN, "")):
        dual = dual_weights(8, poly, n)
        ks = [-10.4 + 0.1 * i for i in range(95)]
        body.append(path([(ax.x(k), ax.y(lg(missed(dual, 8, n, 2 ** k)))) for k in ks], colour, dash))
        for run in RUNS:
            if run["code"] == code:
                low, high = wilson(run["undetected"], run["frames"])
                x = ax.x(-run["m"])
                body += [line(x, ax.y(lg(low)), x, ax.y(lg(high)), colour, 1.5),
                         mark(x, ax.y(lg(run["undetected"] / run["frames"])), shape, colour)]
    body += [line(64, ax.y(-8), 620, ax.y(-8), "currentColor", 0.8, "3 3"),
             text(70, ax.y(-8) - 5, "the rule of thumb, 1/256")]
    body += [rect(352, 222, 258, 64, "var(--bg-2,#f3eee3)", TEXT3, 0.8, 3)]
    body += key(360, 241, "triangle", CYAN, "0x07 on 128 message bits")
    body += key(360, 259, "ring", ORANGE, "0x1D on 64 message bits", "6 3")
    body += key(360, 277, "square", GREEN, "0x07 on 64 message bits")
    return svg("Undetected errors, counted and computed, against the error rate of the channel", 378, body)


def clean():
    ax = Axes(8, 36, -35, -4)
    lg = math.log2
    body = ax.frame([(k, two(k)) for k in range(8, 37, 4)], [(k, two(k)) for k in (-32, -24, -16, -8)],
                    "frames sent, none of them undetected", "upper limit on the rate, 95%")
    limit = lambda k: lg(-math.expm1(math.log(0.05) / 2 ** k))
    body.append(path([(ax.x(k), ax.y(limit(k))) for k in range(8, 37)], GREEN))
    for code, m, shape, label in (("usb5", 10, "disc", "0x05, 67,108,864 frames"),
                                  ("crc32", 7, "square", "CRC-32, 16,777,216 frames")):
        (run,) = [r for r in RUNS if (r["code"], r["m"]) == (code, m)]
        if run["undetected"]:
            raise SystemExit(f"{code} is no longer a run without events")
        k = lg(run["frames"])
        x, y = ax.x(k), ax.y(limit(k))
        body += [mark(x, y, shape, ORANGE), text(x + 10, y - 6, label)]
    need = lg(-math.log(0.05)) + 32
    x, y = ax.x(need), ax.y(-32)
    body += [wire([(x, 290), (x, y)], width=0.8), mark(x, y, "ring", RED),
             text(x - 10, 282, "12.9 billion clean frames for a limit of 1/4,294,967,296", "end")]
    return svg("The limit that a run without events puts on the undetected-error rate", 338, body)


CHARTS = {
    "fig-58-1-lab-flow.svg": flow,
    "fig-58-2-gates-by-width.svg": gates,
    "fig-58-3-levels-by-width.svg": levels,
    "fig-58-4-delivered-bits.svg": delivered,
    "fig-58-5-share-by-weight.svg": shares,
    "fig-58-6-undetected-rate.svg": rates,
    "fig-58-7-no-events.svg": clean,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=default_out(), help="output folder")
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as fh:
            fh.write(draw())
        print(os.path.join(out, name))


if __name__ == "__main__":
    main()
