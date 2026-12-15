"""Write the eight figures of chapter 40 of Error Correction Coding as SVG files.

    python3 python/ch40_charts.py
    python3 python/ch40_charts.py --out figures

Every value drawn comes from ch40_shift_registers_and_polynomial_circuits.py:
the states of the Fibonacci register for C(x) = 1 + x^3 + x^4, the outputs of
the Galois register for x^4 + x + 1, the cycles of three registers of degree 4,
the run counts of the PRBS9 pattern, the autocorrelation of the m-sequence of
length 31, and the sums of the two Chien-search registers. The circuits are
drawn with the distinctive-shape gates of ANSI/IEEE Std 91-1984 and every stage
is a D flip-flop with a clock wedge. A figure is corrected by fixing that script
and running this one again, never by editing its output. Inside the hub that
holds both this repository and the book's website, the default output folder is
the site's figure folder for the book. In a clone of this repository alone it is
a folder named figures in the working directory. The SVG follows the book's
figure style sheet: real text in IBM Plex, colors from the page's tokens with
paper fallbacks, and no element that the site's figure check would refuse. Each
figure is also checked here for text that would overlap other text or run past
the edge.
"""

import argparse
import math
import os
import re

from ch40_shift_registers_and_polynomial_circuits import (chart_autocorrelation, chart_chien, chart_cycles,
                                                         chart_fibonacci_states, chart_prbs9_runs, galois_run,
                                                         opening_sequence, word)

W = 640
GREEN = "var(--green,#00614a)"
CYAN = "var(--cyan,#005f7a)"
ORANGE = "var(--orange,#8a4b00)"
RED = "var(--red,#a1211f)"
TEXT3 = "var(--text-3,#5a5448)"
BG2 = "var(--bg-2,#f3eee3)"
MONO = "IBM Plex Mono, monospace"
ARROW = ('<defs><marker id="ah" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="5" markerHeight="5"'
         ' orient="auto"><path d="M0 0L10 5L0 10z" fill="currentColor"/></marker></defs>')

_TEXT_BOXES: list = []


def fmt(v: float) -> str:
    return f"{v:.1f}".rstrip("0").rstrip(".")


def text(x: float, y: float, s: str, anchor: str = "start", fill: str = "", mono: bool = False,
         size: int = 12, weight_: str = "") -> str:
    plain = re.sub(r"<[^>]+>", "", s)
    w = 0.6 * size * len(plain)
    x0 = {"start": x, "middle": x - w / 2, "end": x - w}[anchor]
    top = y - 0.8 * size - (5 if 'dy="-5"' in s else 0)
    bottom = y + 0.25 * size + (3 if 'dy="3"' in s else 0)
    _TEXT_BOXES.append((x0, top, x0 + w, bottom, plain))
    attrs = [f'x="{fmt(x)}"', f'y="{fmt(y)}"']
    if anchor != "start":
        attrs.append(f'text-anchor="{anchor}"')
    if fill:
        attrs.append(f'fill="{fill}"')
    if mono:
        attrs.append(f'font-family="{MONO}"')
    attrs.append(f'font-size="{size}"')
    if weight_:
        attrs.append(f'font-weight="{weight_}"')
    return f'<text {" ".join(attrs)}>{s}</text>'


def line(x1: float, y1: float, x2: float, y2: float, stroke: str = "currentColor", width: float = 1.2,
         dash: str = "", arrow: bool = False) -> str:
    d = f' stroke-dasharray="{dash}"' if dash else ""
    a = ' marker-end="url(#ah)"' if arrow else ""
    return (f'<line x1="{fmt(x1)}" y1="{fmt(y1)}" x2="{fmt(x2)}" y2="{fmt(y2)}" stroke="{stroke}"'
            f' stroke-width="{width}"{d}{a}/>')


def wire(points: list, arrow: bool = False, stroke: str = "currentColor", width: float = 1.2) -> str:
    pts = " ".join(f"{fmt(x)},{fmt(y)}" for x, y in points)
    a = ' marker-end="url(#ah)"' if arrow else ""
    return f'<polyline points="{pts}" fill="none" stroke="{stroke}" stroke-width="{width}"{a}/>'


def rect(x: float, y: float, w: float, h: float, fill: str = "none", stroke: str = "currentColor",
         width: float = 1, rx: float = 0, dash: str = "") -> str:
    r_ = f' rx="{fmt(rx)}"' if rx else ""
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<rect x="{fmt(x)}" y="{fmt(y)}" width="{fmt(w)}" height="{fmt(h)}"{r_} fill="{fill}"'
            f' stroke="{stroke}" stroke-width="{width}"{d}/>')


def dot(x: float, y: float, fill: str = "currentColor", r_: float = 2.5) -> str:
    return f'<circle cx="{fmt(x)}" cy="{fmt(y)}" r="{fmt(r_)}" fill="{fill}"/>'


def svg(title: str, h: int, body: list, w: int = W) -> str:
    """Wrap the body, after checking that no two pieces of text overlap and none leaves the figure."""
    boxes = list(_TEXT_BOXES)
    _TEXT_BOXES.clear()
    for i, (a0, b0, a1, b1, s) in enumerate(boxes):
        if a0 < 2 or a1 > w - 2 or b0 < 0 or b1 > h:
            raise SystemExit(f"text runs past the edge of the figure: {s!r}")
        for c0, d0, c1, d1, t in boxes[i + 1:]:
            if a0 < c1 and c0 < a1 and b0 < d1 and d0 < b1:
                raise SystemExit(f"text overlaps: {s!r} and {t!r}")
    head = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">'
    return "\n".join([head, f"<title>{title}</title>", ARROW, *body, "</svg>", ""])


def rich(pieces: list) -> str:
    """Text pieces, each either plain or raised as an exponent, as tspans."""
    merged = []
    for s, up in pieces:
        if merged and merged[-1][1] == up:
            merged[-1] = (merged[-1][0] + s, up)
        else:
            merged.append((s, up))
    out, raised = [], False
    for s, up in merged:
        if up and not raised:
            out.append(f'<tspan dy="-5" font-size="9">{s}</tspan>')
            raised = True
        elif not up and raised:
            lead = len(s) - len(s.lstrip(" "))
            out.append(f'<tspan dy="5" dx="{fmt(1 + 3.5 * lead)}">{s.lstrip(" ")}</tspan>')
            raised = False
        else:
            out.append(s)
    return "".join(out)


def sup(s: str) -> list:
    """Pieces for a string in which ^ raises the run of characters after it, up to a space, comma, bracket or colon."""
    out, i = [], 0
    for m in re.finditer(r"\^([^\s,):]+)", s):
        out.append((s[i:m.start()], False))
        out.append((m.group(1), True))
        i = m.end()
    out.append((s[i:], False))
    return [p for p in out if p[0]]


def r(s: str) -> str:
    return rich(sup(s))


def sub(base: str, index: str, after: str = "") -> str:
    """A symbol with a lowered index, and optional text after it on the base line."""
    low = f'{base}<tspan dy="3" font-size="9">{index}</tspan>'
    return low + (f'<tspan dy="-3" dx="2">{after}</tspan>' if after else "")


# Gates and flip-flops, after ANSI/IEEE Std 91-1984 -------------------------------------------------

def dff(x: float, y: float) -> list:
    """A D flip-flop 44 wide and 50 tall: D enters at (x, y + 12), Q leaves at (x + 44, y + 12), and the
    clock wedge sits on the left edge at y + 38."""
    return [rect(x, y, 44, 50, fill=BG2, width=1.5, rx=3),
            wire([(x, y + 32), (x + 9, y + 38), (x, y + 44)]),
            f'<text x="{fmt(x + 6)}" y="{fmt(y + 16)}" font-family="{MONO}" font-size="11">D</text>',
            f'<text x="{fmt(x + 38)}" y="{fmt(y + 16)}" text-anchor="end" font-family="{MONO}" font-size="11">Q</text>']


def xor_right(cx: float, cy: float) -> list:
    """XOR 40 wide and 32 tall pointing right: inputs end at cx - 21, the output leaves at cx + 20."""
    left, h = cx - 20, 16
    body = (f'<path d="M{fmt(left)} {fmt(cy - h)}Q{fmt(left + 10)} {fmt(cy)} {fmt(left)} {fmt(cy + h)}'
            f'Q{fmt(left + 29)} {fmt(cy + h)} {fmt(cx + 20)} {fmt(cy)}Q{fmt(left + 29)} {fmt(cy - h)} '
            f'{fmt(left)} {fmt(cy - h)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')
    back = (f'<path d="M{fmt(left - 5)} {fmt(cy - h)}Q{fmt(left + 5)} {fmt(cy)} {fmt(left - 5)} {fmt(cy + h)}" '
            f'fill="none" stroke="currentColor" stroke-width="1.5"/>')
    return [back, body]


def xor_left(cx: float, cy: float) -> list:
    """XOR pointing left: inputs end at cx + 21, the output leaves at cx - 20."""
    right, h = cx + 20, 16
    body = (f'<path d="M{fmt(right)} {fmt(cy - h)}Q{fmt(right - 10)} {fmt(cy)} {fmt(right)} {fmt(cy + h)}'
            f'Q{fmt(right - 29)} {fmt(cy + h)} {fmt(cx - 20)} {fmt(cy)}Q{fmt(right - 29)} {fmt(cy - h)} '
            f'{fmt(right)} {fmt(cy - h)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')
    back = (f'<path d="M{fmt(right + 5)} {fmt(cy - h)}Q{fmt(right - 5)} {fmt(cy)} {fmt(right + 5)} {fmt(cy + h)}" '
            f'fill="none" stroke="currentColor" stroke-width="1.5"/>')
    return [back, body]


def nor_right(cx: float, cy: float) -> list:
    """NOR 40 wide and 32 tall pointing right, inputs ending at cx - 19, output bubble ending at cx + 26."""
    left, h = cx - 20, 16
    body = (f'<path d="M{fmt(left)} {fmt(cy - h)}Q{fmt(left + 10)} {fmt(cy)} {fmt(left)} {fmt(cy + h)}'
            f'Q{fmt(left + 29)} {fmt(cy + h)} {fmt(cx + 20)} {fmt(cy)}Q{fmt(left + 29)} {fmt(cy - h)} '
            f'{fmt(left)} {fmt(cy - h)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')
    bubble = (f'<circle cx="{fmt(cx + 23)}" cy="{fmt(cy)}" r="3" fill="{BG2}" stroke="currentColor"'
              f' stroke-width="1.5"/>')
    return [body, bubble]


def bus_mark(x: float, y: float, n: int) -> list:
    """A slash across a horizontal wire with the number of bits it carries."""
    return [line(x - 4, y + 5, x + 4, y - 5, width=1),
            text(x + 2, y - 8, str(n), "start", mono=True, size=9, fill=TEXT3)]


# The Fibonacci register ---------------------------------------------------------------------------

def fibonacci_register() -> str:
    states = chart_fibonacci_states()
    out = opening_sequence(16)
    if states[0] != "0001" or states[15] != "0001" or len(set(states[:15])) != 15:
        raise SystemExit("the Fibonacci register data changed")
    y, wy = 120, 132
    xs = [150, 260, 370, 480]
    body = [text(W / 2, 24, r("A Fibonacci register for C(x) = 1 + x^3 + x^4"), "middle", size=13, weight_="600"),
            text(W / 2, 44, "Stages 3 and 4 are tapped, and their sum enters stage 1 at the next clock edge",
                 "middle", fill=TEXT3, size=12)]
    # feedback: taps on the wire into stage 4 and on the output, summed by one XOR
    body += [wire([(310, 76), (120, 76), (120, wy), (150, wy)]),
             wire([(440, wy), (440, 84), (351, 84)]), wire([(548, wy), (548, 68), (351, 68)]),
             dot(440, wy), dot(548, wy)]
    body += xor_left(330, 76)
    body.append(text(215, 68, "feedback", "middle", fill=TEXT3, size=11))
    for a, b in ((194, 260), (304, 370), (414, 480)):
        body.append(line(a, wy, b, wy))
    body.append(line(524, wy, 604, wy, arrow=True))
    body.append(text(584, 152, "output", "middle", fill=TEXT3, size=11))
    for k, x in enumerate(xs):
        body += dff(x, y)
        body.append(text(x + 22, 112, f"stage {k + 1}", "middle", size=11, weight_="600"))
    body.append(text(W / 2, 196, "Every flip-flop takes the same clock, drawn as the wedge on its left edge.",
                     "middle", fill=TEXT3, size=11))
    # the sixteen states, stage 1 first, with the output bit under each
    for row in range(2):
        yb = 232 + row * 76
        body += [text(86, yb, "t", "end", fill=TEXT3, size=10),
                 text(86, yb + 23, "stages 1 to 4", "end", fill=TEXT3, size=10),
                 text(86, yb + 46, "output", "end", fill=TEXT3, size=10)]
        for col in range(8):
            t = row * 8 + col
            x = 96 + col * 62
            back = t == 15
            body += [text(x + 27, yb, str(t), "middle", mono=True, fill=TEXT3, size=10),
                     rect(x, yb + 6, 54, 22, fill=BG2 if back else "none", stroke=GREEN if back else TEXT3,
                          width=1.4 if back else 0.8),
                     text(x + 27, yb + 22, states[t], "middle", mono=True, size=11),
                     text(x + 27, yb + 46, str(out[t]), "middle", mono=True, size=11, fill=GREEN)]
    body.append(text(W / 2, 400, "The state at t = 15 is the state at t = 0, so the output repeats every 15 bits.",
                     "middle", fill=TEXT3, size=12))
    return svg("A four-stage Fibonacci shift register whose stages 3 and 4 feed one XOR back into stage 1, with its"
               " sixteen states from 0001 back to 0001 and the output bit of each", 414, body)


# The Galois register --------------------------------------------------------------------------------

def galois_register() -> str:
    states, u = galois_run(0b10011, 1, 15)
    s = opening_sequence(16)
    if [u[t] for t in range(15)] != s[1:16]:
        raise SystemExit("the Galois output no longer matches the Fibonacci output one place on")
    y, wy = 120, 132
    body = [text(W / 2, 24, r("A Galois register for p(x) = x^4 + x + 1"), "middle", size=13, weight_="600"),
            text(W / 2, 44, "The top bit returns to stage 0 and, through one XOR, to stage 1, at every clock",
                 "middle", fill=TEXT3, size=12)]
    body += [wire([(554, wy), (580, wy), (580, 80), (110, 80), (110, wy), (150, wy)]),
             dot(215, 80), wire([(215, 80), (215, 124), (229, 124)]),
             wire([(194, wy), (205, wy), (205, 140), (229, 140)]),
             line(270, wy, 290, wy), line(334, wy, 400, wy), line(444, wy, 510, wy),
             dot(580, 104), wire([(580, 104), (612, 104)], arrow=True)]
    body += xor_right(250, wy)
    body.append(text(586, 96, "output", fill=TEXT3, size=11))
    for k, x in enumerate([150, 290, 400, 510]):
        body += dff(x, y)
        body.append(text(x + 22, 112, sub("b", str(k)), "middle", size=12, weight_="600"))
    body.append(text(W / 2, 196, 'Stage b<tspan dy="3" font-size="9">k</tspan><tspan dy="-3" dx="2">holds the'
                     ' coefficient of x</tspan><tspan dy="-5" font-size="9">k</tspan><tspan dy="5" dx="2">, and one'
                     ' clock multiplies the state by x modulo p(x).</tspan>', "middle", fill=TEXT3, size=11))
    # the two output streams, the Galois one drawn one column to the left
    x0, cw = 126, 28
    body += [text(116, 250, sub("Fibonacci s", "t"), "end", size=11),
             text(116, 300, sub("Galois u", "t"), "end", size=11)]
    for t in range(16):
        x = x0 + t * cw
        body += [text(x + cw / 2, 232, str(t), "middle", mono=True, fill=TEXT3, size=9),
                 rect(x, 236, cw, 22, stroke=TEXT3, width=0.8),
                 text(x + cw / 2, 252, str(s[t]), "middle", mono=True, size=11)]
    for t in range(15):
        x = x0 + (t + 1) * cw
        body += [rect(x, 286, cw, 22, fill=BG2, stroke=CYAN, width=1),
                 text(x + cw / 2, 302, str(u[t]), "middle", mono=True, size=11),
                 text(x + cw / 2, 322, str(t), "middle", mono=True, fill=TEXT3, size=9),
                 line(x + cw / 2, 262, x + cw / 2, 282, stroke=TEXT3, width=0.6, dash="3 3")]
    body += [text(x0 - 10, 232, "t", "end", fill=TEXT3, size=9), text(x0 - 10, 322, "t", "end", fill=TEXT3, size=9)]
    body.append(text(W / 2, 352, "Each u bit sits under the s bit one step later: the same sequence, one clock"
                     " apart.", "middle", fill=TEXT3, size=11))
    return svg("A four-stage Galois shift register for x^4 + x + 1 with one XOR between the first two stages, and"
               " its output stream aligned under the Fibonacci output shifted by one place", 366, body)


# Cycle structure -----------------------------------------------------------------------------------

def ring(cx: float, cy: float, rad: float, labels: list, colour: str) -> list:
    body = [f'<circle cx="{fmt(cx)}" cy="{fmt(cy)}" r="{fmt(rad)}" fill="none" stroke="{colour}"'
            f' stroke-width="1"/>']
    n = len(labels)
    a0, a1 = -math.pi / 2 + 0.5 * 2 * math.pi / n - 0.22, -math.pi / 2 + 0.5 * 2 * math.pi / n + 0.22
    ro = rad + 11
    body.append(f'<path d="M{fmt(cx + ro * math.cos(a0))} {fmt(cy + ro * math.sin(a0))}A{fmt(ro)} {fmt(ro)} 0 0 1 '
                f'{fmt(cx + ro * math.cos(a1))} {fmt(cy + ro * math.sin(a1))}" fill="none" stroke="{colour}"'
                f' stroke-width="1.2" marker-end="url(#ah)"/>')
    for i, lab in enumerate(labels):
        a = -math.pi / 2 + 2 * math.pi * i / n
        x, yy = cx + rad * math.cos(a), cy + rad * math.sin(a)
        body += [rect(x - 14, yy - 7, 28, 14, fill=BG2, stroke="none", width=0),
                 text(x, yy + 3.5, lab, "middle", mono=True, size=9)]
    return body


def cycle_structure() -> str:
    cyc = chart_cycles()
    one, five, mixed = cyc["x^4 + x + 1"], cyc["x^4 + x^3 + x^2 + x + 1"], cyc["x^4 + x^2 + 1"]
    if [len(c) for c in one] != [15] or [len(c) for c in five] != [5, 5, 5] or sorted(map(len, mixed)) != [3, 6, 6]:
        raise SystemExit("the cycle data changed")
    body = [text(W / 2, 24, "Where the fifteen nonzero states of a four-stage register go", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, "Each ring is one cycle of the next-state map, run in the direction of its arrow",
                 "middle", fill=TEXT3, size=12)]
    heads = [(110, "x^4 + x + 1", "primitive: one cycle of 15"),
             (320, "x^4 + x^3 + x^2 + x + 1", "irreducible: three cycles of 5"),
             (532, "x^4 + x^2 + 1", "reducible: cycles of 6, 6 and 3")]
    for cx, poly, note in heads:
        body += [text(cx, 74, r(poly), "middle", size=12, weight_="600"), text(cx, 92, note, "middle",
                                                                               fill=TEXT3, size=11)]
    body += ring(110, 212, 80, one[0], GREEN)
    for c, (cx, cy) in zip(five, [(268, 170), (372, 170), (320, 268)]):
        body += ring(cx, cy, 34, c, CYAN)
    sixes = [c for c in mixed if len(c) == 6]
    three = next(c for c in mixed if len(c) == 3)
    body += ring(488, 160, 40, sixes[0], ORANGE) + ring(488, 268, 40, sixes[1], ORANGE)
    body += ring(590, 214, 22, three, ORANGE)
    body.append(text(W / 2, 334, "The zero state is a cycle of its own and is left out.", "middle", fill=TEXT3,
                     size=12))
    return svg("Three panels of rings: x^4 + x + 1 sends all fifteen nonzero states round one ring, x^4 + x^3 + x^2"
               " + x + 1 splits them into three rings of five, and x^4 + x^2 + 1 into rings of six, six and three",
               348, body)


# Multiplying and dividing by g(x) ---------------------------------------------------------------------

def multiply_divide() -> str:
    body = [text(W / 2, 24, r("Multiplying and dividing by g(x) = 1 + x + x^3"), "middle", size=13, weight_="600"),
            text(W / 2, 44, "Both circuits take the highest coefficient first, and all flip-flops share one clock",
                 "middle", fill=TEXT3, size=12)]
    # the multiplier: a delay line with taps for x^3, x and 1, summed by two XORs
    wy = 162
    body.append(text(20, 74, "Multiplier: a delay line with a tap for each nonzero coefficient", size=12,
                     weight_="600"))
    body += [line(30, wy, 140, wy), line(184, wy, 250, wy), line(294, wy, 360, wy), line(404, wy, 440, wy),
             dot(110, wy), dot(327, wy),
             wire([(110, wy), (110, 92), (359, 92)]), wire([(327, wy), (327, 108), (359, 108)]),
             wire([(400, 100), (479, 100)]), wire([(440, wy), (440, 116), (479, 116)]),
             wire([(520, 108), (606, 108)], arrow=True)]
    body += xor_right(380, 100) + xor_right(500, 108)
    for x in (140, 250, 360):
        body += dff(x, 150)
    body += [text(30, 182, "u in", fill=TEXT3, size=11), text(606, 128, "u(x) g(x) out", "end", fill=TEXT3, size=11),
             text(116, 128, r("x^3"), size=11, fill=GREEN), text(333, 136, "x", size=11, fill=GREEN),
             text(446, 142, "1", size=11, fill=GREEN), text(217, 145, r("no x^2 tap"), "middle", size=10,
                                                              fill=TEXT3)]
    # the divider: the same coefficients as feedback taps between the stages
    wy = 312
    body.append(text(20, 246, "Divider: the same coefficients as feedback taps between the stages", size=12,
                     weight_="600"))
    body += [line(30, 320, 79, 320), line(120, wy, 150, wy),
             wire([(194, wy), (202, wy), (202, 320), (219, 320)]), dot(212, 270),
             wire([(212, 270), (212, 304), (219, 304)]), line(260, wy, 290, wy), line(334, wy, 400, wy),
             wire([(480, wy), (480, 270), (70, 270), (70, 304), (79, 304)]), dot(480, wy),
             wire([(444, wy), (606, wy)], arrow=True)]
    body += xor_right(100, wy) + xor_right(240, wy)
    for k, x in enumerate((150, 290, 400)):
        body += dff(x, 300)
        body.append(text(x + 22, 294, sub("r", str(k)), "middle", size=12, weight_="600"))
    body += [text(30, 340, "v in", fill=TEXT3, size=11), text(606, 332, "quotient out", "end", fill=TEXT3, size=11),
             text(80, 264, "1", "middle", size=11, fill=GREEN), text(222, 264, "x", "middle", size=11, fill=GREEN),
             text(367, 304, r("no x^2 tap"), "middle", size=10, fill=TEXT3)]
    body.append(text(W / 2, 388, "When the last bit of v is in, the remainder sits in the three stages.", "middle",
                     fill=TEXT3, size=12))
    return svg("Two circuits for g(x) = 1 + x + x^3: a multiplier made of three flip-flops in a delay line whose"
               " taps for x^3, x and 1 are summed by two XORs, and a divider whose three flip-flops take the"
               " output of the last stage back through XORs before stages 0 and 1", 402, body)


# Run lengths of PRBS9 --------------------------------------------------------------------------------

def run_lengths() -> str:
    zeros, ones = chart_prbs9_runs()
    if zeros != [64, 32, 16, 8, 4, 2, 1, 1, 0] or ones != [64, 32, 16, 8, 4, 2, 1, 0, 1]:
        raise SystemExit("the PRBS9 run data changed")
    base, top = 300, 108
    scale = (base - top) / 64
    body = [text(W / 2, 24, "Runs in one period of PRBS9, by length", "middle", size=13, weight_="600"),
            text(W / 2, 44, "The 511 bits of PRBS9, tapped at stages 5 and 9, fall into 256 runs", "middle",
                 fill=TEXT3, size=12)]
    for v in (0, 16, 32, 48, 64):
        y = base - v * scale
        body += [line(80, y, 600, y, stroke=TEXT3, width=0.5, dash="3 3" if v else ""),
                 text(72, y + 4, str(v), "end", mono=True, fill=TEXT3, size=10)]
    for k in range(9):
        gx = 96 + k * 56
        for j, (vals, colour) in enumerate(((zeros, CYAN), (ones, GREEN))):
            x = gx + j * 22
            h = vals[k] * scale
            if vals[k]:
                body.append(rect(x, base - h, 18, h, fill=colour, stroke=colour, width=0.8))
            body.append(text(x + 9, base - h - 5, str(vals[k]), "middle", mono=True, size=10, fill=colour))
        body.append(text(gx + 20, base + 18, str(k + 1), "middle", mono=True, size=11))
    body += [text(W / 2, base + 40, "run length", "middle", fill=TEXT3, size=11),
             rect(420, 76, 12, 12, fill=CYAN, stroke=CYAN, width=0.8), text(438, 86, "runs of zeros", size=11),
             rect(526, 76, 12, 12, fill=GREEN, stroke=GREEN, width=0.8), text(544, 86, "runs of ones", size=11),
             text(W / 2, 362, "Half the runs have length 1, a quarter length 2, and so on, down to single runs of 8"
                  " and 9.", "middle", fill=TEXT3, size=11)]
    return svg("Paired bars of the number of runs of zeros and of ones of each length in one period of PRBS9: 64,"
               " 32, 16, 8, 4, 2 and 1 of each for lengths 1 to 7, one run of 8 zeros and one run of 9 ones", 376,
               body)


# Autocorrelation of the m-sequence of length 31 ----------------------------------------------------

def autocorrelation() -> str:
    corr = chart_autocorrelation()
    if corr[0] != 31 or corr[31] != 31 or set(corr[1:31]) != {-1}:
        raise SystemExit("the autocorrelation data changed")
    zero, scale = 260, 5.6
    body = [text(W / 2, 24, "Autocorrelation of the m-sequence of length 31", "middle", size=13, weight_="600"),
            text(W / 2, 44, r("Agreements minus disagreements between s and s shifted by tau, for C(x) = 1 + x^3 +"
                              " x^5"), "middle", fill=TEXT3, size=12)]
    for v in (0, 10, 20, 31):
        y = zero - v * scale
        body.append(text(70, y + 4, str(v), "end", mono=True, fill=TEXT3, size=10))
        if v:
            body.append(line(78, y, 600, y, stroke=TEXT3, width=0.5, dash="3 3"))
    body.append(line(78, zero, 600, zero, stroke=TEXT3, width=0.8))
    for tau, a in enumerate(corr):
        x = 92 + tau * 16
        y = zero - a * scale
        colour = GREEN if a == 31 else RED
        body += [line(x, zero, x, y, stroke=colour, width=1.4), dot(x, y, fill=colour, r_=3)]
        if tau % 5 == 0 and tau < 30 or tau == 31:
            body.append(text(x, zero + 24, str(tau), "middle", mono=True, size=10))
    body += [text(W / 2, zero + 44, "shift tau", "middle", fill=TEXT3, size=11),
             text(104, 110, "31 at tau = 0", fill=GREEN, size=11),
             text(580, 110, "31 at tau = 31", "end", fill=GREEN, size=11),
             text(W / 2, 236, "-1 at every other shift", "middle", fill=RED, size=11),
             text(W / 2, 334, "Every shift short of a whole period gives 15 agreements and 16 disagreements.",
                  "middle", fill=TEXT3, size=12)]
    return svg("A stem plot of the autocorrelation of the length-31 m-sequence: 31 at shifts 0 and 31 and -1 at"
               " every shift from 1 to 30", 348, body)


# The scrambler pair -----------------------------------------------------------------------------------

def scrambler_pair() -> str:
    body = [text(W / 2, 24, r("A self-synchronizing scrambler and descrambler for S(x) = 1 + x^2 + x^3"), "middle",
                 size=13, weight_="600"),
            text(W / 2, 44, "The scrambler divides by S(x) and the descrambler multiplies by it", "middle",
                 fill=TEXT3, size=12)]
    # scrambler: y_t = d_t + y_(t-2) + y_(t-3)
    body.append(text(20, 74, "Scrambler: the line bits are fed back", size=12, weight_="600"))
    body += [line(30, 114, 79, 114), wire([(120, 122), (612, 122)], arrow=True), dot(150, 122),
             wire([(150, 122), (150, 180), (180, 180)]), line(224, 180, 290, 180), line(334, 180, 400, 180),
             line(444, 180, 470, 180), dot(370, 180),
             wire([(370, 180), (370, 236), (351, 236)]), wire([(470, 180), (470, 252), (351, 252)]),
             wire([(310, 244), (60, 244), (60, 130), (79, 130)])]
    body += xor_right(100, 122) + xor_left(330, 244)
    for k, x in enumerate((180, 290, 400)):
        body += dff(x, 168)
    body += [text(30, 106, "data d", fill=TEXT3, size=11), text(612, 114, "to the line", "end", fill=TEXT3, size=11),
             text(376, 216, r("x^2"), size=11, fill=GREEN), text(476, 216, r("x^3"), size=11, fill=GREEN)]
    # descrambler: d_t = y_t + y_(t-2) + y_(t-3)
    body.append(text(20, 292, "Descrambler: the same taps, fed forward", size=12, weight_="600"))
    body += [line(30, 322, 519, 322), dot(110, 322), wire([(110, 322), (110, 380), (140, 380)]),
             line(184, 380, 250, 380), line(294, 380, 360, 380), line(404, 380, 430, 380), dot(330, 380),
             wire([(330, 380), (330, 346), (449, 346)]), wire([(430, 380), (430, 362), (449, 362)]),
             wire([(490, 354), (505, 354), (505, 338), (519, 338)]),
             wire([(560, 330), (620, 330)], arrow=True)]
    body += xor_right(470, 354) + xor_right(540, 330)
    for x in (140, 250, 360):
        body += dff(x, 368)
    body += [text(30, 314, "from the line", fill=TEXT3, size=11),
             text(622, 316, "data d", "end", fill=TEXT3, size=11),
             text(336, 398, r("x^2"), size=11, fill=GREEN), text(436, 398, r("x^3"), size=11, fill=GREEN)]
    body.append(text(W / 2, 446, "One wrong line bit spoils three data bits, at 0, 2 and 3 clocks after it, and"
                     " then is gone.", "middle", fill=TEXT3, size=11))
    return svg("A scrambler that adds the line bits from two and three clocks earlier to each data bit, and a"
               " descrambler with the same three flip-flops and taps that adds them to each received bit", 460, body)


# The Chien search as a register bank --------------------------------------------------------------

def chien_bank() -> str:
    sums = chart_chien()
    zeros = {i for i, v in enumerate(sums) if v == 0}
    if zeros != {3, 10}:
        raise SystemExit("the Chien register data changed")
    body = [text(W / 2, 24, "The Chien search as two registers over GF(16)", "middle", size=13, weight_="600"),
            text(W / 2, 44, r("Each clock multiplies R1 by alpha^14 and R2 by alpha^13, so the sum at clock i is"
                              " Lambda(alpha^-i)"), "middle", fill=TEXT3, size=11)]
    for name, y, mult, start in (("R1", 100, "14", "12"), ("R2", 224, "13", "13")):
        wy = y + 12
        my = y - 34
        body += dff(150, y)
        body += [rect(120, my - 12, 104, 24, fill="none", stroke=CYAN, width=1.2, rx=3),
                 text(172, my + 4, r(f"times alpha^{mult}"), "middle", size=11),
                 wire([(194, wy), (240, wy), (240, my), (226, my)], arrow=True),
                 wire([(120, my), (100, my), (100, wy), (150, wy)]),
                 dot(240, wy),
                 text(172, y + 66, r(f"{name} starts at alpha^{start}"), "middle", size=11)]
    body += [wire([(240, 112), (285, 112), (285, 164), (309, 164)]),
             wire([(240, 236), (295, 236), (295, 184), (309, 184)]),
             line(268, 174, 309, 174), text(262, 178, "1", "end", mono=True, size=11),
             line(350, 174, 389, 174), line(430, 174, 470, 174, arrow=True)]
    body += bus_mark(262, 112, 4) + bus_mark(262, 236, 4) + bus_mark(368, 174, 4)
    body += xor_right(330, 174) + nor_right(404, 174)
    body += [text(476, 178, "1 when the sum is 0", size=11), text(404, 208, "zero test", "middle", fill=TEXT3,
                                                                     size=10)]
    body.append(text(20, 326, "1 + R1 + R2 at each clock i, as four bits", size=12, weight_="600"))
    x0, cw = 35, 38
    for i, v in enumerate(sums):
        x = x0 + i * cw
        hit = i in zeros
        body += [text(x + cw / 2, 348, str(i), "middle", mono=True, fill=TEXT3, size=10),
                 rect(x, 354, cw, 26, fill=BG2 if hit else "none", stroke=GREEN if hit else TEXT3,
                      width=1.4 if hit else 0.8),
                 text(x + cw / 2, 371, word(v, 4), "middle", mono=True, size=10, weight_="600" if hit else "")]
    body.append(text(W / 2, 408, "The sum is zero at clocks 3 and 10, the two error positions.", "middle",
                     fill=TEXT3, size=12))
    return svg("Two four-bit registers, each multiplied by a constant of GF(16) on every clock, whose sum with 1"
               " feeds a zero test, and the fifteen sums with zeros at clocks 3 and 10", 422, body)


CHARTS = {
    "fig-40-1-fibonacci-register.svg": fibonacci_register,
    "fig-40-2-galois-register.svg": galois_register,
    "fig-40-3-cycle-structure.svg": cycle_structure,
    "fig-40-4-multiply-divide.svg": multiply_divide,
    "fig-40-5-prbs9-run-lengths.svg": run_lengths,
    "fig-40-6-autocorrelation.svg": autocorrelation,
    "fig-40-7-scrambler-pair.svg": scrambler_pair,
    "fig-40-8-chien-register-bank.svg": chien_bank,
}


def default_out() -> str:
    here = os.path.dirname(os.path.abspath(__file__))
    site = os.path.join(here, "..", "..", "..", "Website-Building-Projects", "dranirbanchakraborty.com",
                        "public", "figures", "error-correction-coding")
    return os.path.normpath(site) if os.path.isdir(site) else "figures"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default=default_out(), help="folder to write the SVG files into")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    for name, make in CHARTS.items():
        path = os.path.join(args.out, name)
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write(make())
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
