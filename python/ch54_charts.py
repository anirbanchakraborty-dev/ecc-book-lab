"""Write the eight figures of chapter 54 of Error Correction Coding as SVG files.

    python3 python/ch54_charts.py
    python3 python/ch54_charts.py --out figures

Every value drawn comes from ch54_burst_errors_and_fire_codes.py: the bursts on
their circle, the clocks of the error-trapping search, the bounds on the check
bits, and the counts of what a decoder does with a burst longer than its design.
The circuits use the distinctive-shape gates of ANSI/IEEE Std 91-1984, and every
stage is a D flip-flop with a clock wedge. The drawing functions come from
ch40_charts.py and ch48_charts.py, and the first of them also stops the program
at any text that overlaps other text or runs past the edge. Inside the hub that
holds both this repository and the book's website, the default output folder is
the site's figure folder for the book. In a clone of this repository alone it is
a folder named figures in the working directory.
"""

import argparse
import math
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dot, fmt, line, nor_right, r, rect, sub, svg,
                         text, wire, xor_right)
from ch48_charts import heading, stages, strip
from ch54_burst_errors_and_fire_codes import G7, G35, bits, mod, outcomes, rotate, trap, two_registers

W = 680


def expect(what: str, computed, drawn) -> None:
    if computed != drawn:
        raise SystemExit(f"{what} changed: computed {computed}, the figure draws {drawn}")


def caption(y: float, s: str) -> str:
    return text(W / 2, y, s, "middle", size=11, fill=TEXT3)


def block(x: float, y: float, w: float, h: float, *lines) -> list:
    """A module drawn as a rectangle, its first line of text in bold."""
    top = y + h / 2 + 4 - 9 * (len(lines) - 1)
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3),
            *(text(x + w / 2, top + 19 * i, s, "middle", size=11 if i else 12, weight_="" if i else "600",
                   fill=TEXT3 if i else "") for i, s in enumerate(lines))]


# The burst and the bounds --------------------------------------------------------------------------

def burst_shapes() -> str:
    inside, around = 0b101 << 6, rotate(0b11, 14, 15)
    expect("the end-around burst", around, (1 << 14) | 1)
    body = heading("Two bursts on fifteen positions", "The leftmost symbol of the word is position 14")
    for x0, cx, e, colour, name, length in ((24, 174, inside, GREEN, "positions 8 and 6 wrong", "length 3 either way"),
                                            (356, 506, around, ORANGE, "positions 14 and 0 wrong",
                                             "length 15 on the line, 2 on the circle")):
        body.append(text(cx, 72, name, "middle", size=12, weight_="600"))
        for i in range(15):
            p = 14 - i
            hot = e >> p & 1
            body += [rect(x0 + 20 * i, 98, 20, 22, fill=BG2 if hot else "none", stroke=colour if hot else TEXT3,
                          width=1.4 if hot else 0.8),
                     text(x0 + 20 * i + 10, 92, str(p), "middle", mono=True, size=9, fill=TEXT3),
                     text(x0 + 20 * i + 10, 113, str(hot), "middle", mono=True, size=11, fill=colour if hot else "")]
        cy, rad = 224, 72
        body.append(f'<circle cx="{fmt(cx)}" cy="{cy}" r="{rad}" fill="none" stroke="{TEXT3}" stroke-width="1"/>')
        for p in range(15):
            a = -math.pi / 2 - 2 * math.pi * p / 15
            x, y, hot = cx + rad * math.cos(a), cy + rad * math.sin(a), e >> p & 1
            body += [f'<circle cx="{fmt(x)}" cy="{fmt(y)}" r="11" fill="{BG2}" stroke="{colour if hot else TEXT3}"'
                     f' stroke-width="{1.8 if hot else 0.8}"/>',
                     text(x, y + 4, str(p), "middle", mono=True, size=10, fill=colour if hot else TEXT3,
                          weight_="600" if hot else "")]
        body.append(text(cx, 330, length, "middle", size=11, fill=colour))
    return svg("Two error patterns on fifteen positions, each drawn as a line and as a circle. The first covers positions 8"
               " to 6, and the second sets positions 14 and 0, which are neighbours on the circle", 346, body, W)


def reiger_split() -> str:
    v, w = 0b101100, 0b011010
    both = v ^ w
    expect("the sum in the window", bits(both, 6), "110110")
    x0, cw = 200, 30
    body = heading("Six positions in a row, for a code that corrects bursts up to b = 3",
                   "Suppose that two words, both 0 outside the window, had the same syndrome")
    rows = (("first word v", v, CYAN), ("second word w", w, CYAN), ("v + w, a codeword", both, ORANGE),
            ("left three positions", both & 0b111000, GREEN), ("right three positions", both & 0b000111, GREEN))
    for row, (name, value, colour) in enumerate(rows):
        y = 78 + 36 * row + (10 if row > 1 else 0) + (10 if row > 2 else 0)
        cells = [value << 4 >> (13 - i) & 1 for i in range(14)]
        body += strip(x0, y, cw, name, cells, [i for i in range(14) if cells[i]], colour)
    body += [rect(x0 + 4 * cw, 68, 6 * cw, 206, stroke=TEXT3, width=1.2, dash="5 4"),
             line(x0 + 7 * cw, 68, x0 + 7 * cw, 274, stroke=TEXT3, width=1.2, dash="2 4"),
             caption(298, "The two halves are bursts of length at most 3 whose sum is a codeword."),
             caption(316, "They have the same syndrome, so no decoder can correct both.")]
    return svg("Two words confined to a window of six positions, their sum, and the left and right halves of the sum, each a"
               " burst of length at most three", 330, body, W)


def bounds_chart() -> str:
    need = [max(6, (4 * n).bit_length()) for n in range(6, 71)]
    expect("the bound at n = 15, 16, 31, 32, 35, 63, 64", [need[n - 6] for n in (15, 16, 31, 32, 35, 63, 64)],
           [6, 7, 7, 8, 8, 8, 9])
    x0, y0, dx, dy = 90, 290, 8, 40

    def px(n):
        return x0 + (n - 6) * dx

    def py(v):
        return y0 - (v - 4) * dy

    body = heading("Check bits that a cyclic code needs to correct bursts up to b = 3",
                   "The Reiger bound is flat, and the count of bursts rises with the length")
    body += [line(x0, y0, px(70), y0), line(x0, y0, x0, py(9) - 10)]
    for v in range(4, 10):
        body += [line(x0 - 5, py(v), x0, py(v)), text(x0 - 10, py(v) + 4, str(v), "end", mono=True, size=11)]
        if v > 4:
            body.append(line(x0, py(v), px(70), py(v), stroke=TEXT3, width=0.3))
    for n in range(10, 71, 10):
        body += [line(px(n), y0, px(n), y0 + 5), text(px(n), y0 + 19, str(n), "middle", mono=True, size=11)]
    count = [(4 * n).bit_length() for n in range(6, 71)]
    pts = []
    for n, v in zip(range(6, 71), count):
        pts += [(px(n - 0.5) if n > 6 else px(6), py(v)), (px(n + 0.5) if n < 70 else px(70), py(v))]
    body += [line(px(6), py(6), px(70), py(6), stroke=CYAN, width=1.8, dash="6 4"),
             wire(pts, stroke=ORANGE, width=1.8),
             text(px(70), py(6) + 18, "Reiger bound, r = 2b = 6", "end", size=11, fill=CYAN),
             text(px(70), py(9) - 10, "count of bursts", "end", size=11, fill=ORANGE)]
    for n, v, name in ((15, 6, "(15,9)"), (35, 8, "(35,27)")):
        body += [f'<circle cx="{fmt(px(n))}" cy="{fmt(py(v))}" r="6" fill="{BG2}" stroke="{GREEN}" stroke-width="2.2"/>',
                 text(px(n), py(v) + (22 if n == 15 else -13), name, "middle", size=12, fill=GREEN, weight_="600")]
    body += [text((x0 + px(70)) / 2, y0 + 40, "code length n", "middle", size=11, fill=TEXT3),
             text(x0, py(9) - 18, "check bits r", "middle", size=11, fill=TEXT3)]
    return svg("A chart of two lower limits on check bits against code length for bursts up to three, with the codes (15,9)"
               " and (35,27) lying on the larger limit", 344, body, W)


# Error trapping ------------------------------------------------------------------------------------

def trapping_circuit() -> str:
    expect("the taps of the generator", bits(G7, 5), "11101")
    y, wy, ry = 130, 142, 86
    body = heading(r("The syndrome register for g(x) = x^4 + x^3 + x^2 + 1, with its trap"),
                   "The register divides the received word, then turns with a zero input until the trap fires")
    body += [text(24, wy - 2, "received", size=11), line(24, wy + 8, 119, wy + 8),
             wire([(579, wy), (622, wy), (622, ry), (100, ry), (100, wy - 8), (119, wy - 8)]),
             line(160, wy, 180, wy), line(224, wy, 260, wy),
             wire([(304, wy), (322, wy), (322, wy + 8), (339, wy + 8)]), dot(330, ry),
             wire([(330, ry), (330, wy - 8), (339, wy - 8)]), line(380, wy, 400, wy),
             wire([(444, wy), (462, wy), (462, wy + 8), (479, wy + 8)]), dot(470, ry),
             wire([(470, ry), (470, wy - 8), (479, wy - 8)]), line(520, wy, 535, wy)]
    body += xor_right(140, wy) + xor_right(360, wy) + xor_right(500, wy)
    body += stages([180, 260, 400, 535], y, "s")
    body += [dot(454, wy), wire([(454, wy), (454, 248), (561, 248)]), dot(602, wy),
             wire([(602, wy), (602, 206), (540, 206), (540, 232), (561, 232)]),
             line(606, 240, 640, 240, arrow=True), text(646, 230, "trap", "end", size=12, fill=GREEN, weight_="600"),
             wire([(180, 194), (180, 202), (304, 202), (304, 194)], stroke=GREEN),
             text(242, 220, "holds the burst", "middle", size=11, fill=GREEN),
             text(242, 236, "when the trap is 1", "middle", size=11, fill=GREEN)]
    body += nor_right(580, 240)
    return svg("A four-stage syndrome register with feedback into stages 0, 2 and 3, and a NOR gate on stages 2 and 3 that"
               " reports when both are 0", 276, body, W)


def trapping_clocks() -> str:
    err, n = 0b0011000, 7
    seen, s = [], mod(err, G7)
    clocks, held = trap(s, n, G7, 2)
    for _ in range(clocks + 1):
        seen.append(bits(s, 4))
        s = mod(s << 1, G7)
    expect("the search", seen, ["0101", "1010", "1001", "1111", "0011"])
    x0, cw = 130, 46
    body = heading("The search for a burst at positions 4 and 3, one row for each clock",
                   "The word turns one place to the left each clock and the register follows it")
    body += [text(x0 - 12, 78, "position", "end", size=11, fill=TEXT3), text(540, 78, "register", "middle", size=11, fill=TEXT3),
             text(630, 78, "trap", "middle", size=11, fill=TEXT3)]
    body += [text(x0 + (6 - p + 0.5) * cw, 78, str(p), "middle", mono=True, size=10, fill=TEXT3) for p in range(n)]
    for row, state in enumerate(seen):
        y, e, fired = 90 + 34 * row, rotate(err, row, n), state.startswith("00")
        body.append(text(x0 - 12, y + 17, f"clock {row}", "end", size=11))
        for p in range(n):
            hot = e >> p & 1
            body.append(rect(x0 + (6 - p) * cw, y, cw, 25, fill=BG2 if p < 2 else "none", stroke=TEXT3, width=0.8))
            if hot:
                body.append(text(x0 + (6 - p + 0.5) * cw, y + 17, "1", "middle", mono=True, size=12, fill=ORANGE,
                                 weight_="600"))
        body += [text(540, y + 17, state, "middle", mono=True, size=13, fill=GREEN if fired else "",
                      weight_="600" if fired else ""),
                 text(630, y + 17, str(int(fired)), "middle", mono=True, size=13, fill=GREEN if fired else TEXT3)]
    y = 90 + 34 * len(seen)
    body += [wire([(x0 + 5 * cw, y - 4), (x0 + 5 * cw, y + 3), (x0 + 7 * cw, y + 3), (x0 + 7 * cw, y - 4)], stroke=GREEN),
             text(x0 + 6 * cw, y + 19, "the b = 2 lowest", "middle", size=11, fill=GREEN),
             caption(y + 44, "At clock 4 stages 3 and 2 hold 0, and stages 1 and 0 hold the burst 11.")]
    return svg("Seven positions drawn at five clocks with a burst moving from positions 4 and 3 to positions 1 and 0, beside"
               " the register states 0101, 1010, 1001, 1111 and 0011", y + 58, body, W)


# Fire codes ----------------------------------------------------------------------------------------

def fire_proof() -> str:
    c, b = 5, 3
    body = heading("Two bursts of length up to 3 on the five places left by the factor " + r("x^5 + 1"),
                   "Both bursts have a 1 in their first place, and the marked 1 has no partner in the other burst")
    for k, t in enumerate(range(1, c)):
        x0, y0 = 110 + 330 * (k % 2), 74 + 122 * (k // 2)
        first, second = set(range(b)), {(t + i) % c for i in range(b)}
        lonely = 0 if 0 not in second else t
        if lonely in first and lonely in second:
            raise SystemExit("the two bursts can agree")
        body.append(text(x0 + 100, y0, f"second burst starts at place {t}", "middle", size=12, weight_="600"))
        for i in range(c):
            body.append(text(x0 + 40 * (c - 1 - i) + 20, y0 + 20, str(i), "middle", mono=True, size=10, fill=TEXT3))
        for row, (name, cover, start, colour) in enumerate((("first", first, 0, CYAN), ("second", second, t, GREEN))):
            y = y0 + 28 + 30 * row
            body.append(text(x0 - 10, y + 16, name, "end", size=11, fill=TEXT3))
            for i in range(c):
                x, own = x0 + 40 * (c - 1 - i), i == start
                hue = RED if own and i == lonely else colour
                body.append(rect(x, y, 40, 23, fill=BG2 if i in cover else "none", stroke=TEXT3, width=0.8))
                if i in cover:
                    body.append(text(x + 20, y + 16, "1" if own else "?", "middle", mono=True, size=12, fill=hue,
                                     weight_="600" if own else ""))
    body.append(caption(324, "An empty box is 0, and a question mark may be 0 or 1."))
    return svg("Four panels, one for each shift of the second burst from 1 to 4, on a circle of five places. In each panel a"
               " first 1 of one burst falls on a place that the other burst does not reach", 338, body, W)


def fire_decoder() -> str:
    expect("the burst at place 17", two_registers(0b101 << 17, 5, 0b1011, 3), (3, 4, "101", 17))
    body = heading("A Fire decoder with one register for each factor",
                   "The values in green belong to the burst 101 at place 17 of the (35,27) code")
    body += block(100, 80, 150, 60, "ring of c stages", r("divides by x^c + 1"))
    body += block(100, 210, 150, 60, "m-stage register", "divides by p(x)")
    body += block(310, 80, 130, 60, "trap", "upper stages 0?")
    body += [rect(310, 210, 130, 60, fill=BG2, width=1.5, rx=3), text(375, 244, "COMP", "middle", weight_="600"),
             text(375, 224, "Q", "middle", size=11), text(315, 244, "P", size=11), text(436, 244, "P=Q", "end", size=11),
             text(375, 262, "same pattern?", "middle", size=11, fill=TEXT3)]
    body += block(500, 130, 140, 90, "place j", "j = -t mod c", "j = -u mod e")
    body += [text(20, 166, "received", size=11), line(20, 175, 60, 175), dot(60, 175),
             wire([(60, 175), (60, 110), (100, 110)], arrow=True), wire([(60, 175), (60, 240), (100, 240)], arrow=True),
             line(250, 110, 310, 110, arrow=True), line(250, 240, 310, 240, arrow=True),
             line(375, 140, 375, 210, arrow=True), text(384, 172, "the b low bits", size=11), text(384, 188, "101", mono=True, size=11, fill=GREEN),
             wire([(440, 110), (470, 110), (470, 155), (500, 155)], arrow=True),
             wire([(440, 240), (470, 240), (470, 195), (500, 195)], arrow=True),
             text(478, 104, "clocks t", size=11), text(534, 104, "t = 3", size=11, fill=GREEN),
             text(478, 254, "clocks u", size=11), text(534, 254, "u = 4", size=11, fill=GREEN),
             line(570, 220, 570, 280, arrow=True),
             text(580, 278, "j = 17", size=11, fill=GREEN),
             caption(308, "A 0 in only one register, no match, or no j that fits both, means a burst that is only detected.")]
    return svg("Block diagram of a Fire decoder: the received word enters a ring of c stages and a register of m stages, a"
               " trap and a comparison count the clocks of each, and the two counts give the place of the burst", 322,
               body, W)


def longer_bursts() -> str:
    body = heading("What the (35,27) Fire decoder does with a burst longer than it can correct",
                   "Every burst of each length was tried at all 35 places")
    x0s, full = (90, 420), 230
    for x0, b, lengths in ((x0s[0], 3, range(4, 10)), (x0s[1], 2, range(3, 9))):
        body.append(text(x0 + full / 2, 74, f"set to correct up to b = {b}", "middle", size=12, weight_="600"))
        for row, length in enumerate(lengths):
            right, wrong, flagged, missed = map(int, outcomes(35, G35, b, length).split())
            total, y, x = wrong + flagged + missed, 88 + 30 * row, x0
            expect("a longer burst put right", right, 0)
            body.append(text(x0 - 10, y + 15, f"length {length}", "end", size=11))
            for part, colour in ((wrong, ORANGE), (flagged, GREEN), (missed, RED)):
                wide = full * part / total
                if part:
                    body.append(rect(x, y, wide, 20, fill=colour, stroke="none", width=0))
                x += wide
    for x, colour, name in ((90, GREEN, "flagged as uncorrectable"), (300, ORANGE, "corrected to a wrong word"),
                            (520, RED, "missed, syndrome 0")):
        body += [rect(x, 282, 12, 12, fill=colour, stroke="none", width=0), text(x + 18, 292, name, size=11)]
    return svg("Stacked bars for burst lengths above the design of the (35,27) Fire code, once decoded for bursts up to three"
               " and once for bursts up to two, showing the shares flagged, corrected wrongly and missed", 310, body, W)


CHARTS = {
    "fig-54-1-burst-on-a-circle.svg": burst_shapes,
    "fig-54-2-reiger-split.svg": reiger_split,
    "fig-54-3-check-bits-needed.svg": bounds_chart,
    "fig-54-4-burst-trap.svg": trapping_circuit,
    "fig-54-5-trap-clocks.svg": trapping_clocks,
    "fig-54-6-fire-shifts.svg": fire_proof,
    "fig-54-7-fire-decoder.svg": fire_decoder,
    "fig-54-8-longer-bursts.svg": longer_bursts,
}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=default_out(), help="folder to write the SVG files to")
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as f:
            f.write(draw())
        print(f"wrote {os.path.join(out, name)}")


if __name__ == "__main__":
    main()
