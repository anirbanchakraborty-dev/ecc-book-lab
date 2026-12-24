"""Write the eight figures of chapter 74 of Error Correction Coding as SVG files.

    python3 python/ch74_charts.py
    python3 python/ch74_charts.py --out figures

The lines, the shifts and the failed checks that are drawn are computed here. The
counts of corrected patterns behind the word error curves are the ones that
ch74_majority_logic_and_finite_geometry_codes.py finds by trying every pattern.
Gates take the distinctive shapes of IEEE Std 91-1984 from ch40_charts.py, and the
majority element is a rectangle with the qualifying symbol > n/2. Inside the hub
that holds both this repository and the book's website, the default output folder
is the site's figure folder for the book. In a clone of this repository alone it
is a folder named figures in the working directory.
"""

import argparse
import math
import os

from ch40_charts import (BG2, GREEN, ORANGE, RED, TEXT3, bus_mark, default_out, dot, line, r, rect, sub, svg,
                         text, wire, xor_right)
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path

W = 640


def ring(x, y, radius, stroke="currentColor", width=1.5, fill="none"):
    return (f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{radius}" fill="{fill}" stroke="{stroke}" '
            f'stroke-width="{width}"/>')


def majority(x, y, w, h):
    """Majority element of IEEE Std 91: a rectangle whose qualifying symbol is > n/2."""
    return [rect(x, y, w, h, BG2, width=1.5), text(x + w / 2, y + 16, "&gt; n/2", "middle", size=11)]


def powers_of_alpha():
    """The powers of alpha in GF(16), where alpha^4 = alpha + 1, as four-bit integers."""
    out, v = [], 1
    for _ in range(15):
        out.append(v)
        v = v << 1 ^ (0b10011 if v & 8 else 0)
    return out


# ------------------------------------------------------------------------------------
def one_bit():
    out = heading("Three checks vote on position 0 of the (7,3) code",
                  "a filled square is an error, a disc is a right position", W)
    pairs = ((90, 2, 3), (210, 4, 6), (330, 1, 5))
    panels = ((108, {0}, "error at 0", "three of three: invert, right"),
              (320, {0, 2}, "errors at 0 and 2", "two of three: invert, right"),
              (532, {1, 2}, "errors at 1 and 2", "two of three: invert, wrong"))
    for cx, errors, name, verdict in panels:
        cy = 176
        out.append(text(cx, 74, name, "middle", weight_="600"))
        spots = {0: (cx, cy)}
        for angle, a, b in pairs:
            for p, turn in ((a, 24), (b, -24)):
                t = math.radians(angle + turn)
                spots[p] = (cx + 64 * math.cos(t), cy - 64 * math.sin(t))
                out.append(text(cx + 82 * math.cos(t), cy - 82 * math.sin(t) + 4, str(p), "middle", mono=True))
            fails = len({0, a, b} & errors) % 2
            colour, dash = (RED, "") if fails else (TEXT3, "4 3")
            out.append(path([(cx, cy), spots[a], spots[b], (cx, cy)], colour, dash, 2 if fails else 1.2))
            t = math.radians(angle)
            out.append(text(cx + 80 * math.cos(t), cy - 82 * math.sin(t) + 4, "fails" if fails else "holds",
                            "middle", fill=colour, size=11))
        for p, (x, y) in spots.items():
            if p in errors:
                out.append(rect(x - 6, y - 6, 12, 12, RED, RED))
            else:
                out.append(dot(x, y, r_=5))
        out.append(text(cx, cy + 24, "0", "middle", mono=True))
        out.append(text(cx, 268, verdict, "middle", size=11))
    return svg("Three checks vote on position 0 of the (7,3) code", 286, out, W)


# ------------------------------------------------------------------------------------
def five_lines():
    power = powers_of_alpha()
    scale = [0, 1, power[5], power[10]]
    log = {v: i for i, v in enumerate(power)}

    def times(a, b):
        return 0 if 0 in (a, b) else power[(log[a] + log[b]) % 15]

    grid = {(i, j): scale[i] ^ times(scale[j], 2) for i in range(4) for j in range(4)}
    out = heading("The sixteen points of EG(2,4) and the five lines through one of them",
                  "a number i marks the point given by the i-th power of a, and a stands for alpha", W)
    x0, y0, step = 236, 234, 54
    names = ["0", "1", r("a^5"), r("a^10")]
    for i in range(4):
        out.append(text(x0 + step * i, y0 + 30, names[i], "middle", fill=TEXT3))
        out.append(text(x0 - 40, y0 - step * i + 4, names[i], "middle", fill=TEXT3))
    out.append(text(x0 + 1.5 * step, y0 + 50, "u", "middle", weight_="600"))
    out.append(text(x0 - 70, y0 - 1.5 * step + 4, "v", "middle", weight_="600"))
    out.append(text(x0 + 3 * step + 40, y0 - 1.5 * step + 4, "point u + v a", weight_="600"))
    for (i, j), v in grid.items():
        x, y = x0 + step * i, y0 - step * j
        if v == 0:
            out += [mark(x, y, "open", TEXT3), text(x + 9, y - 7, "origin", size=11)]
        else:
            out += [dot(x, y, r_=4), text(x + 9, y - 7, str(log[v]), mono=True)]
    lines = set()
    for b in range(1, 16):
        lines.add(frozenset(1 ^ times(t, b) for t in scale))
    ordered = sorted(lines, key=lambda s: (0 not in s, sorted(log[v] for v in s if v)))
    for n, members in enumerate(ordered):
        left, base, s = 30 + 124 * n, 408, 28
        at = {v: (left + s * i, base - s * j) for (i, j), v in grid.items()}
        inside = sorted((at[v] for v in members), key=lambda p: (-p[1], p[0]))
        through = 0 in members
        out.append(path(inside, TEXT3 if through else GREEN, "4 3" if through else "", 2))
        for v, (x, y) in at.items():
            if v == 0:
                out.append(mark(x, y, "open", TEXT3))
            elif v in members:
                out.append(dot(x, y, TEXT3 if through else GREEN, 5))
            else:
                out.append(dot(x, y, r_=2))
        label = ",".join(str(e) for e in sorted(log[v] for v in members if v))
        out.append(text(left + 42, base + 28, label, "middle", mono=True, size=11))
        out.append(text(left + 42, base + 46, "not a check" if through else "check", "middle", size=11,
                        fill=TEXT3 if through else GREEN))
    return svg("The sixteen points of EG(2,4) and the five lines through the point 1", 470, out, W)


# ------------------------------------------------------------------------------------
def fano():
    out = heading("The seven points and seven lines of PG(2,2)", "six lines are drawn straight and one as a circle", W)
    ax, ay, side = 60, 316, 270
    height = side * math.sqrt(3) / 2
    spots = {0: (ax, ay), 1: (ax + side, ay), 2: (ax + side / 2, ay - height)}
    mid = lambda p, q: ((spots[p][0] + spots[q][0]) / 2, (spots[p][1] + spots[q][1]) / 2)
    spots[5], spots[3], spots[6] = mid(0, 1), mid(0, 2), mid(1, 2)
    centre = spots[4] = (ax + side / 2, ay - height / 3)
    for a, b in ((0, 1), (0, 2), (1, 2), (0, 6), (1, 3), (2, 5)):
        out.append(line(*spots[a], *spots[b], width=1.5))
    out.append(ring(*centre, round(height / 3, 1)))
    offsets = {0: (-14, 16), 1: (14, 16), 2: (0, -12), 5: (0, 20), 3: (-16, -4), 6: (16, -4), 4: (13, -12)}
    for p, (x, y) in spots.items():
        dx, dy = offsets[p]
        out += [dot(x, y, GREEN, 6), text(x + dx, y + dy, str(p), "middle", mono=True, weight_="600")]
    out += [text(400, 88, "shift s", weight_="600"), text(500, 88, "s, s+2, s+3", weight_="600")]
    for s in range(7):
        members = ",".join(str((s + d) % 7) for d in (0, 2, 3))
        out += [text(420, 116 + 30 * s, str(s), mono=True), text(500, 116 + 30 * s, members, mono=True)]
        if s == 3:
            out.append(text(560, 116 + 30 * s, "circle", fill=TEXT3, size=11))
    return svg("The seven points and seven lines of the Fano plane", 350, out, W)


# ------------------------------------------------------------------------------------
def two_circles():
    out = heading("Two shifts of a perfect difference set share one position",
                  "solid with discs: the set itself, dashed with squares: the set shifted by 1", W)
    for cx, n, base in ((170, 7, (0, 2, 3)), (470, 21, (0, 1, 4, 14, 16))):
        cy, big = 212, 104
        at = [(cx + big * math.sin(2 * math.pi * i / n), cy - big * math.cos(2 * math.pi * i / n)) for i in range(n)]
        out.append(ring(cx, cy, big, TEXT3, 0.8))
        moved = [(b + 1) % n for b in base]
        for members, colour, dash in ((base, GREEN, ""), (moved, ORANGE, "5 4")):
            members = sorted(members)
            out.append(path([at[p] for p in members + members[:1]], colour, dash, 2))
        for i, (x, y) in enumerate(at):
            if i in base and i in moved:
                out += [rect(x - 7, y - 7, 14, 14, ORANGE, ORANGE), dot(x, y, BG2, 5), dot(x, y, GREEN, 3.5)]
            elif i in base:
                out.append(dot(x, y, GREEN, 5.5))
            elif i in moved:
                out.append(rect(x - 5, y - 5, 10, 10, ORANGE, ORANGE))
            else:
                out.append(dot(x, y, r_=2.5))
            t = 2 * math.pi * i / n
            out.append(text(cx + (big + 18) * math.sin(t), cy - (big + 18) * math.cos(t) + 4, str(i), "middle",
                            mono=True, size=11))
        out.append(text(cx, 366, f"{{{','.join(map(str, base))}}} modulo {n}", "middle", weight_="600"))
    return svg("Two shifts of a perfect difference set on a circle", 384, out, W)


# ------------------------------------------------------------------------------------
def tree(x, y, names):
    """Three XOR gates that add four inputs. The output leaves at (x + 126, y)."""
    out = []
    for k, dy in ((0, -20), (1, 20)):
        for name, d in zip(names[2 * k:2 * k + 2], (-8, 8)):
            out += [text(x - 24, y + dy + d + 4, sub("z", name), "end"), line(x - 20, y + dy + d, x + 9, y + dy + d)]
        out += xor_right(x + 30, y + dy)
        out.append(wire([(x + 50, y + dy), (x + 64, y + dy), (x + 64, y + (-8 if k == 0 else 8)),
                         (x + 85, y + (-8 if k == 0 else 8))]))
    out += xor_right(x + 106, y)
    return out


def one_position():
    out = heading("The decoder of position 0 of the (15,7) code", "twelve XOR gates, one majority element and the correction", W)
    checks = (("0", "1", "3", "7"), ("0", "2", "6", "14"), ("0", "4", "12", "13"), ("0", "8", "9", "11"))
    mx, mw, top, bottom = 420, 56, 98, 384
    centre = (top + bottom) / 2
    for i, names in enumerate(checks):
        y = 106 + 90 * i
        out += tree(100, y, names)
        out += [line(226, y, mx, y), text(330, y - 8, sub("A", str(i + 1)), "middle")]
    out += majority(mx, 74, mw, 336)
    out += xor_right(560, centre + 8)
    out += [line(mx + mw, centre, 539, centre), text(505, centre - 8, "vote", "middle"),
            wire([(500, centre + 60), (520, centre + 60), (520, centre + 16), (539, centre + 16)]),
            text(496, centre + 64, sub("z", "0"), "end"),
            line(580, centre + 8, 618, centre + 8, arrow=True), text(604, centre - 4, "bit 0", "middle", size=11)]
    return svg("The decoder of position 0 of the (15,7) code", 424, out, W)


# ------------------------------------------------------------------------------------
def serial():
    out = heading("The serial decoder of the (15,7) code", "a slash marked 4 is a bundle of four wires", W)
    left, cell, top = 42, 28, 84
    right = left + 15 * cell
    out += [rect(left, top, 15 * cell, 62, BG2, width=1.5), text(left + 7.5 * cell, top + 14, "SRG15", "middle", size=11)]
    for i in range(15):
        x = left + cell * i
        out += [rect(x, top + 20, cell, 24), text(x + cell / 2, top + 36, str(14 - i), "middle", mono=True, size=11)]
    # clock input with its wedge
    out += [wire([(left, top + 48), (left + 9, top + 53), (left, top + 58)]), line(18, top + 53, left, top + 53),
            text(14, top + 74, "clock", size=11)]
    checks = ((0, 1, 3, 7), (0, 2, 6, 14), (0, 4, 12, 13), (0, 8, 9, 11))
    level = [188 + 46 * i for i in range(4)]
    centre_of = lambda p: left + cell * (14 - p) + cell / 2
    for p in range(15):
        used = [y for y, c in zip(level, checks) if p in c]
        if used:
            out.append(line(centre_of(p), top + 44, centre_of(p), used[-1], TEXT3, 1))
    mx, mw = 552, 44
    for i, (y, c) in enumerate(zip(level, checks)):
        out.append(line(centre_of(max(c)), y, 487, y))
        out += [dot(centre_of(p), y, GREEN, 4) for p in c]
        out += bus_mark(474, y, 4) + xor_right(508, y)
        out.append(line(528, y, mx, y))
    out += majority(mx, level[0] - 34, mw, 206)
    cy = top + 40
    out.append(line(right, cy - 8, 545, cy - 8))
    out.append(text(490, cy - 14, "bit 0", "middle", size=11))
    out += xor_right(566, cy)
    out.append(wire([(mx + mw, 257), (614, 257), (614, 146), (536, 146), (536, cy + 8), (545, cy + 8)]))
    out.append(wire([(586, cy), (624, cy), (624, 62), (22, 62), (22, cy - 8), (left, cy - 8)], arrow=True))
    out.append(text(320, 78, "corrected bit", "middle", size=11))
    return svg("The serial decoder of the (15,7) code", 382, out, W)


# ------------------------------------------------------------------------------------
def two_votes():
    out = heading("Two steps on position 0 of the (7,4) Hamming code",
                  "each XOR adds the four positions named at its left", W)
    y = {"A": 96, "B": 186, "C": 276}
    names = {"A": "0,1,3,6", "B": "0,1,2,4", "C": "0,2,5,6"}
    for k in "ABC":
        out += [text(30, y[k] + 4, names[k], mono=True), line(96, y[k], 157, y[k])]
        out += bus_mark(118, y[k], 4) + xor_right(178, y[k])
        out.append(text(216, y[k] - 8, f"check {k}", size=11))
    out += majority(330, 88, 50, 72) + majority(330, 212, 50, 72)
    out += [wire([(198, 96), (300, 96), (300, 112), (330, 112)]), wire([(198, 276), (300, 276), (300, 268), (330, 268)]),
            line(198, 186, 290, 186), wire([(290, 186), (290, 142), (330, 142)]),
            wire([(290, 186), (290, 232), (330, 232)]), dot(290, 186)]
    out += majority(500, 146, 50, 80)
    out += [wire([(380, 124), (470, 124), (470, 176), (500, 176)]), wire([(380, 248), (470, 248), (470, 206), (500, 206)]),
            text(388, 112, "e0 + e1", size=11), text(388, 268, "e0 + e2", size=11),
            line(550, 186, 612, 186, arrow=True), text(580, 176, "e0", "middle", size=11)]
    out += [text(355, 316, "first vote", "middle", fill=TEXT3), text(525, 316, "second vote", "middle", fill=TEXT3)]
    return svg("Two steps of voting on position 0 of the (7,4) Hamming code", 334, out, W)


# ------------------------------------------------------------------------------------
def curves():
    out = heading("Word errors of three decoders of the (15,7) code", "binary symmetric channel, from the counted patterns", W)
    ax = Axes(-2, -1, -4, 0, top=64, bottom=330)
    ticks = [0.01, 0.02, 0.03, 0.05, 0.1]
    rows = [(v, r(f"10^{v}")) if v else (0, "1") for v in range(-4, 1)]
    out += ax.frame([(math.log10(p), str(p)) for p in ticks], rows, "crossover probability p", "word error rate")
    series = (("parallel vote", (1, 15, 105), RED, "", "disc"), ("serial vote", (1, 15, 105, 68, 38, 2), ORANGE, "6 3", "square"),
              ("complete decoder", (1, 15, 105, 135), GREEN, "3 3", "ring"))
    for n, (name, good, colour, dash, shape) in enumerate(series):
        def error(p):
            return 1 - sum(a * p ** w * (1 - p) ** (15 - w) for w, a in enumerate(good))
        points = [(x, math.log10(error(10 ** x))) for x in [-2 + i / 40 for i in range(41)]]
        out.append(path([(ax.x(x), ax.y(y)) for x, y in points], colour, dash, 1.6))
        out += [mark(ax.x(math.log10(p)), ax.y(math.log10(error(p))), shape, colour) for p in ticks]
        out += key(400, 250 + 20 * n, shape, colour, name, dash)
    return svg("Word error rate of three decoders of the (15,7) code", 384, out, W)


CHARTS = {
    "fig-74-1-votes-on-one-bit.svg": one_bit,
    "fig-74-2-difference-set-shifts.svg": two_circles,
    "fig-74-3-lines-of-eg-2-4.svg": five_lines,
    "fig-74-4-fano-plane.svg": fano,
    "fig-74-5-two-steps.svg": two_votes,
    "fig-74-6-word-errors.svg": curves,
    "fig-74-7-decoder-of-one-position.svg": one_position,
    "fig-74-8-serial-decoder.svg": serial,
}


def main():
    parser = argparse.ArgumentParser(description="Write the figures of chapter 74 as SVG files.")
    parser.add_argument("--out", default=default_out(), help="folder that receives the files")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        body = draw()
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(body)
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
