"""Write the seven figures of chapter 44 of Error Correction Coding as SVG files.

    python3 python/ch44_charts.py
    python3 python/ch44_charts.py --out figures

Every value drawn comes from ch44_case_study_finite_fields_in_silicon.py, or for the tower-field lane of
the S-box figure from ch42_bases_composite_fields_and_inversion.py: the P and Q registers of RAID-6 on the
stripe 52 41 49 44, the wiring of multiplication by 0x02 in the RAID field, the RS(528,514) encoder with
the generator coefficients and check symbols of the Clause 91 example, the count of constant multipliers
against the symbols handled per clock, the AES S-box on 0x53 by both routes, one MixColumns output byte
on the first column of FIPS 197 Appendix B, and the S-box gate counts. The circuits are drawn with the
distinctive-shape gates of ANSI/IEEE Std 91-1984, a mod-2 adder is drawn as an XOR gate, and a register
or a constant multiplier as a box. A figure is corrected by fixing that script and running this one
again, never by editing its output. Inside the hub that holds both this repository and the book's
website, the default output folder is the site's figure folder for the book. In a clone of this
repository alone it is a folder named figures in the working directory. The SVG follows the book's
figure style sheet: real text in IBM Plex, colors from the page's tokens with paper fallbacks, and no
element that the site's figure check would refuse. Each figure is also checked here for text that would
overlap other text or run past the edge.
"""

import argparse
import math
import os
import re

from ch44_case_study_finite_fields_in_silicon import (LANGHAMMER_G, LANGHAMMER_PARITY, MIX_IN, MIX_OUT, P_AES,
                                                      P_FEC, P_RAID, affine, constant_xor, encode, generator,
                                                      inverse, mulmod, pq, q_horner, sbox, times2_raid_bits,
                                                      xtime)
from ch42_bases_composite_fields_and_inversion import apply, tower_inverse, tower_tables


W = 640
GREEN = "var(--green,#00614a)"
CYAN = "var(--cyan,#005f7a)"
ORANGE = "var(--orange,#8a4b00)"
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


def wire(points: list, arrow: bool = False, stroke: str = "currentColor", width: float = 1.2,
         dash: str = "") -> str:
    pts = " ".join(f"{fmt(x)},{fmt(y)}" for x, y in points)
    a = ' marker-end="url(#ah)"' if arrow else ""
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return f'<polyline points="{pts}" fill="none" stroke="{stroke}" stroke-width="{width}"{d}{a}/>'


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


def sup(s: str) -> str:
    """Text in which ^ raises the run of digits after it, for powers such as x^8."""
    out, cur = [], 0
    for part in re.split(r"(\^\d+)", s):
        if not part:
            continue
        if part.startswith("^"):
            out.append(f'<tspan dy="-5" font-size="9">{part[1:]}</tspan>')
            cur = -5
        elif cur:
            lead = len(part) - len(part.lstrip(" "))
            dx = f' dx="{fmt(1 + 3.5 * lead)}"' if lead else ""
            out.append(f'<tspan dy="5"{dx}>{part.lstrip(" ")}</tspan>')
            cur = 0
        else:
            out.append(part)
    return "".join(out)


def hx(v: int, n: int = 2) -> str:
    return f"{v:0{n}X}"


# Gates and blocks, after ANSI/IEEE Std 91-1984 ------------------------------------------------------------

def xor_right(cx: float, cy: float) -> list:
    """XOR 40 wide and 32 tall pointing right: inputs end at cx - 21, the output leaves at cx + 20."""
    left, h = cx - 20, 16
    body = (f'<path d="M{fmt(left)} {fmt(cy - h)}Q{fmt(left + 10)} {fmt(cy)} {fmt(left)} {fmt(cy + h)}'
            f'Q{fmt(left + 29)} {fmt(cy + h)} {fmt(cx + 20)} {fmt(cy)}Q{fmt(left + 29)} {fmt(cy - h)} '
            f'{fmt(left)} {fmt(cy - h)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')
    back = (f'<path d="M{fmt(left - 5)} {fmt(cy - h)}Q{fmt(left + 5)} {fmt(cy)} {fmt(left - 5)} {fmt(cy + h)}" '
            f'fill="none" stroke="currentColor" stroke-width="1.5"/>')
    return [back, body]


def cell(x: float, y: float, w: float, h: float, label: str, colour: str = "", size: int = 12) -> list:
    """A box of a table or register with its contents written inside, in green when it is the subject."""
    stroke, width_ = (GREEN, 1.5) if colour == GREEN else ("currentColor", 1)
    return [rect(x, y, w, h, fill=BG2, stroke=stroke, width=width_, rx=3),
            text(x + w / 2, y + h / 2 + size * 0.35, label, "middle", fill=colour, mono=True, size=size,
                 weight_="600" if colour == GREEN else "")]


def block(x: float, y: float, w: float, h: float, label: str, size: int = 12) -> list:
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3),
            text(x + w / 2, y + h / 2 + size * 0.35, label, "middle", size=size)]


def register(x: float, y: float, w: float, h: float, label: str, size: int = 14) -> list:
    """A clocked register: a box with the dynamic-input wedge on its bottom edge and a clock line below."""
    cx = x + w / 2
    wedge = (f'<path d="M{fmt(cx - 7)} {fmt(y + h)}L{fmt(cx)} {fmt(y + h - 7)}L{fmt(cx + 7)} {fmt(y + h)}" '
             f'fill="none" stroke="currentColor" stroke-width="1.2"/>')
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3), wedge,
            text(cx, y + h / 2 + size * 0.1, label, "middle", size=size, weight_="600"),
            line(cx, y + h, cx, y + h + 12), text(cx, y + h + 24, "clk", "middle", size=10, fill=TEXT3)]


# RAID-6: P and Q by Horner's rule ------------------------------------------------------------------------

def raid6_registers() -> str:
    data = [0x52, 0x41, 0x49, 0x44]
    steps, p, q = [], 0, 0
    for d in reversed(data):
        p ^= d
        q = mulmod(q, 2, P_RAID) ^ d
        steps.append((d, p, q))
    if (steps != [(0x44, 0x44, 0x44), (0x49, 0x0D, 0xC1), (0x41, 0x4C, 0xDE), (0x52, 0x1E, 0xF3)]
            or pq(data) != (0x1E, 0xF3) or q_horner(data) != 0xF3):
        raise SystemExit("the RAID-6 register data changed")
    body = [text(24, 72, "bytes in, D3 first", size=11, fill=TEXT3),
            line(24, 84, 179, 84), dot(110, 84),
            wire([(110, 84), (110, 224), (179, 224)]),
            # Q loop: Q <- 02 Q + D
            *xor_right(200, 92), line(220, 92, 258, 92, arrow=True),
            *register(260, 72, 80, 40, "Q"),
            wire([(340, 92), (372, 92), (372, 166), (332, 166)], arrow=True, stroke=GREEN, width=1.5),
            *block(250, 152, 80, 28, "× 0x02"),
            wire([(250, 166), (150, 166), (150, 100), (179, 100)], stroke=GREEN, width=1.5),
            # P loop: P <- P + D
            *xor_right(200, 232), line(220, 232, 258, 232, arrow=True),
            *register(260, 212, 80, 40, "P"),
            wire([(340, 232), (372, 232), (372, 300), (150, 300), (150, 240), (179, 240)]),
            text(527, 40, "registers after each byte", "middle", size=11, fill=TEXT3),
            text(465, 60, "byte in", "middle", size=11, fill=TEXT3),
            text(540, 60, "P", "middle", size=11, fill=TEXT3),
            text(600, 60, "Q", "middle", size=11, fill=TEXT3)]
    for r, (d, pv, qv) in enumerate(steps):
        y = 70 + 36 * r
        last = r == len(steps) - 1
        body += [*cell(430, y, 70, 28, f"D{3 - r} = {hx(d)}"),
                 *cell(515, y, 50, 28, hx(pv), GREEN if last else ""),
                 *cell(575, y, 50, 28, hx(qv), GREEN if last else "")]
    body += [text(430, 240, "P = 0x1E and Q = 0xF3 after D0,", size=11, fill=GREEN, weight_="600"),
             text(430, 256, "the values of Anvin's equations", size=11, fill=GREEN, weight_="600"),
             text(430, 272, "(1) and (2) for this stripe.", size=11, fill=GREEN, weight_="600")]
    return svg("The RAID-6 P and Q registers loading the stripe 52 41 49 44 one byte per clock, Q by "
               "Horner's rule", 314, body)


# Multiplication by 0x02 in the RAID field -----------------------------------------------------------------

def times2_wiring() -> str:
    if any(times2_raid_bits(v) != mulmod(v, 2, P_RAID) for v in range(256)) or constant_xor(2, P_RAID) != 3:
        raise SystemExit("the times-0x02 data changed")

    def y(b: int) -> float:
        return 50 + 36 * (7 - b)

    sources = {7: "x6", 6: "x5", 5: "x4", 4: "x3 + x7", 3: "x2 + x7", 2: "x1 + x7", 1: "x0", 0: "x7"}
    body = [text(90, 26, "x", "middle", size=12, fill=TEXT3),
            text(520, 26, "0x02 times x", "middle", size=12, fill=TEXT3)]
    for b in range(8):
        body += cell(70, y(b) - 12, 40, 24, f"x{b}")
        body += cell(500, y(b) - 12, 40, 24, f"y{b}", GREEN if b in (4, 3, 2) else "")
        body.append(text(548, y(b) + 4, f"= {sources[b]}", size=12,
                         fill=GREEN if b in (4, 3, 2) else "", weight_="600" if b in (4, 3, 2) else ""))
    for i in range(7):
        j, xs = i + 1, 260 - 12 * i         # x_i turns at xs, right of where x_(i+1) turns
        if j in (4, 3, 2):
            body.append(wire([(110, y(i)), (xs, y(i)), (xs, y(j) - 8), (399, y(j) - 8)]))
            body += xor_right(420, y(j))
            body.append(line(440, y(j), 498, y(j), arrow=True))
        else:
            body.append(wire([(110, y(i)), (xs, y(i)), (xs, y(j)), (498, y(j))], arrow=True))
    body += [wire([(70, y(7)), (44, y(7)), (44, 330), (330, 330), (330, y(4) + 8), (399, y(4) + 8)],
                  stroke=GREEN, width=1.5),
             line(330, y(3) + 8, 399, y(3) + 8, stroke=GREEN, width=1.5),
             line(330, y(2) + 8, 399, y(2) + 8, stroke=GREEN, width=1.5),
             line(330, y(0), 498, y(0), stroke=GREEN, width=1.5, arrow=True),
             dot(330, y(3) + 8, GREEN), dot(330, y(2) + 8, GREEN), dot(330, y(0), GREEN),
             text(20, 356, sup("x^8 = x^4 + x^3 + x^2 + 1 sends x7 back into bits 4, 3, 2 and 0: three XOR gates."),
                  size=11, fill=GREEN, weight_="600"),
             text(20, 374, "A dot joins two wires, and wires that cross without a dot are not connected.",
                  size=10, fill=TEXT3)]
    return svg("Multiplication by 0x02 in the RAID-6 field 0x11D as wiring and three XOR gates", 384, body)


# The RS(528,514) encoder ----------------------------------------------------------------------------------

def rs_encoder() -> str:
    g = generator(14)
    msg = list(range(1023, 509, -1))
    parity = encode(msg, g)
    xors = [constant_xor(c, P_FEC) for c in g[:14]]
    if (g != LANGHAMMER_G or parity != LANGHAMMER_PARITY or sum(xors) != 456
            or [xors[k] for k in (0, 1, 2, 12, 13)] != [35, 7, 48, 13, 60]):
        raise SystemExit("the RS encoder data changed")
    reg = list(reversed(parity))            # reg[k] is r_k after the last message symbol
    shown = [(0, 40), (1, 140), (2, 240), (12, 380), (13, 480)]
    body = [text(330, 40, "feedback: message symbol + r13", "middle", size=11, fill=TEXT3),
            wire([(626, 166), (650, 166), (650, 50), (38, 50), (38, 60)], arrow=True, stroke=GREEN, width=1.5)]
    for k, X in shown:
        body += [rect(X - 34, 62, 64, 40, fill=BG2, width=1.5, rx=3),
                 text(X - 2, 79, f"g{k} = {g[k]}", "middle", mono=True, size=11),
                 text(X - 2, 95, f"{xors[k]} XOR", "middle", size=10, fill=TEXT3)]
        if k:
            body += [dot(X - 2, 50, GREEN), line(X - 2, 50, X - 2, 60, arrow=True, stroke=GREEN, width=1.5),
                     wire([(X - 2, 102), (X - 2, 158), (X + 5, 158)]),
                     *xor_right(X + 26, 166), line(X + 46, 166, X + 52, 166, arrow=True)]
        else:
            body.append(wire([(X - 2, 102), (X - 2, 166), (X + 52, 166)], arrow=True))
        body += [rect(X + 54, 152, 36, 30, fill=BG2, width=1.5, rx=3),
                 wire([(X + 67, 182), (X + 72, 175), (X + 77, 182)]),
                 text(X + 72, 169,f"r{k}", "middle", mono=True, size=11),
                 text(X + 72, 204, str(reg[k]), "middle", mono=True, size=11, fill=GREEN, weight_="600")]
        if k == 2:
            body += [line(330, 174, 385, 174, dash="3 3"), text(355, 140, "...", "middle", fill=TEXT3)]
        elif k == 13:
            body.append(line(570, 158, 585, 158))
        else:
            nxt = X + 100
            body.append(line(X + 90, 174, nxt + 5, 174))
    body += [*xor_right(606, 166),
             wire([(578, 246), (578, 174), (585, 174)]),
             text(578, 260, "message symbols in", "middle", size=11, fill=TEXT3),
             text(16, 236, "r0 ... r13 after 1023 down to 510:", size=11, fill=GREEN, weight_="600"),
             text(16, 252, "the 14 check symbols, r13 first", size=11, fill=GREEN, weight_="600"),
             text(16, 280, "XOR gates in the constant multipliers g0 to g13: 456 in all, from 5 for g10 to 60 "
                           "for g13.", size=11, fill=TEXT3)]
    return svg("The RS(528,514) systematic encoder over GF(1024), a register of 14 symbols with one constant "
               "multiplier per generator coefficient", 292, body, w=680)


# Constant multipliers against symbols per clock --------------------------------------------------------------

def multipliers_per_clock() -> str:
    ps = [1, 2, 4, 8, 16, 32, 64]
    small, large = [14 * p for p in ps], [30 * p for p in ps]
    if small[4] != 224 or large[4] != 480 or large[6] != 1920 or 2 * 30 * 32 != 1920:
        raise SystemExit("the multiplier-count data changed")

    def px(p: int) -> float:
        return 90 + 80 * math.log2(p)

    def py(v: float) -> float:
        return 260 - v * 210 / 2000

    body = [text(24, 26, "constant multipliers in the syndrome computer", size=11, fill=TEXT3),
            line(110, 68, 134, 68, stroke=GREEN, width=1.8),
            text(142, 72, "30 syndromes, RS(544,514): 30 p multipliers", size=11, fill=GREEN, weight_="600"),
            line(110, 86, 134, 86, stroke=CYAN, width=1.8),
            text(142, 90, "14 syndromes, RS(528,514): 14 p multipliers", size=11, fill=CYAN, weight_="600"),
            text(110, 124, "ring at 16: 100GBASE-R, 224 multipliers", size=11),
            text(110, 142, "ring at 64: 400GBASE-R, two codewords of 32, 1,920", size=11)]
    for v in range(0, 2001, 500):
        body += [line(90, py(v), 590, py(v), stroke=TEXT3, width=0.6, dash="2 4"),
                 text(80, py(v) + 4, f"{v:,}", "end", mono=True, size=11, fill=TEXT3)]
    body += [line(90, 260, 590, 260), line(90, 260, 90, 44)]
    for p in ps:
        body += [line(px(p), 260, px(p), 265), text(px(p), 280, str(p), "middle", mono=True, size=11)]
    body.append(text(340, 304, "symbols handled per clock, p", "middle", size=11, fill=TEXT3))
    for vals, colour, name_ in ((large, GREEN, "30 p, RS(544,514)"), (small, CYAN, "14 p, RS(528,514)")):
        body.append(wire([(px(p), py(v)) for p, v in zip(ps, vals)], stroke=colour, width=1.8))
        body += [dot(px(p), py(v), colour, 3) for p, v in zip(ps, vals)]
    for p, v in ((16, 224), (64, 1920)):
        body.append(f'<circle cx="{fmt(px(p))}" cy="{fmt(py(v))}" r="6" fill="none" stroke="currentColor"'
                    ' stroke-width="1.2"/>')
    body += [text(px(16), py(224) + 16, "224", "middle", mono=True, size=11),
             text(px(64) - 10, py(1920) + 4, "1,920", "end", mono=True, size=11)]
    return svg("Constant multipliers in a parallel syndrome computer against the symbols handled per clock, "
               "for 14 and 30 syndromes", 314, body)


# The AES S-box by two routes -------------------------------------------------------------------------------

def sbox_routes() -> str:
    t = tower_tables()
    x = apply(t["phi"], 0x53)
    y_ = tower_inverse(x)
    if ((inverse(0x53, P_AES), affine(0xCA), sbox(0x53), x, y_, apply(t["phi_inv"], y_), apply(t["merged"], y_))
            != (0xCA, 0xED, 0xED, 0x27, 0xB9, 0xCA, 0x8E) or 0x8E ^ 0x63 != 0xED):
        raise SystemExit("the S-box data changed")
    body = [text(16, 30, sup("direct: invert in GF(2^8), then the affine map"), size=11, fill=TEXT3),
            *cell(16, 56, 56, 28, "0x53"), line(72, 70, 118, 70, arrow=True),
            *block(120, 50, 210, 40, sup("inverse in GF(2^8)")), line(330, 70, 378, 70, arrow=True),
            *cell(380, 56, 56, 28, "0xCA"), line(436, 70, 482, 70, arrow=True),
            *block(484, 50, 120, 40, "affine, + 0x63"), line(604, 70, 634, 70, arrow=True),
            *cell(636, 56, 56, 28, "0xED", GREEN),
            text(225, 108, "378 XOR + 256 AND", "middle", size=11, fill=TEXT3),
            text(544, 108, "16 XOR", "middle", size=11, fill=TEXT3),
            text(96, 146, sup("tower: map into GF((2^4)^2), invert there, map back merged with the affine"),
                 size=11, fill=TEXT3),
            wire([(44, 84), (44, 180), (94, 180)], arrow=True),
            *block(96, 160, 90, 40, "map in"), line(186, 180, 204, 180, arrow=True),
            *cell(206, 166, 56, 28, "0x27"), line(262, 180, 280, 180, arrow=True),
            *block(282, 160, 130, 40, "tower inverse"), line(412, 180, 430, 180, arrow=True),
            *cell(432, 166, 56, 28, "0xB9"), line(488, 180, 506, 180, arrow=True),
            *block(508, 160, 108, 40, "map out, affine", size=11), line(616, 180, 634, 180, arrow=True),
            *cell(636, 166, 56, 28, "0xED", GREEN),
            text(141, 218, "13 XOR", "middle", size=11, fill=TEXT3),
            text(347, 218, "91 XOR + 80 AND", "middle", size=11, fill=TEXT3),
            text(562, 218, "15 XOR", "middle", size=11, fill=TEXT3),
            text(16, 250, "S-box totals: 394 XOR + 256 AND direct, 119 XOR + 80 AND through the "
                          "tower.", size=11, fill=GREEN, weight_="600")]
    return svg("The AES S-box value of 0x53 computed directly in GF(256) and through the tower field of "
               "Bases, Composite Fields and Inversion", 262, body, w=720)


# One MixColumns output byte -----------------------------------------------------------------------------

def mixcolumns_byte() -> str:
    a = MIX_IN[0]
    xt0, xt1 = xtime(a[0]), xtime(a[1])
    s1 = xt0 ^ xt1
    s2 = s1 ^ a[1]
    s3 = s2 ^ a[2]
    s4 = s3 ^ a[3]
    if (xt0, xt1, s1, s2, s3, s4, MIX_OUT[0][0]) != (0xB3, 0x65, 0xD6, 0x69, 0x34, 0x04, 0x04):
        raise SystemExit("the MixColumns data changed")
    ys = [50, 110, 190, 240]
    body = []
    for i, (v, yy) in enumerate(zip(a, ys)):
        body += [text(40, yy + 4, f"a{i}", "end", size=12, fill=TEXT3), *cell(48, yy - 14, 56, 28, hx(v))]
    body += [line(104, 50, 138, 50, arrow=True), *block(140, 34, 70, 32, "xtime"),
             line(104, 110, 138, 110, arrow=True), *block(140, 94, 70, 32, "xtime"),
             dot(120, 110), wire([(120, 110), (120, 150), (326, 150), (326, 118), (339, 118)]),
             wire([(210, 50), (240, 50), (240, 72), (259, 72)]), text(225, 44, hx(xt0), "middle", mono=True, size=11),
             wire([(210, 110), (240, 110), (240, 88), (259, 88)]),
             text(225, 124, hx(xt1), "middle", mono=True, size=11),
             text(200, 144, hx(a[1]), "middle", mono=True, size=11),
             *xor_right(280, 80), wire([(300, 80), (320, 80), (320, 102), (339, 102)]),
             text(310, 74, hx(s1), "middle", mono=True, size=11),
             *xor_right(360, 110), wire([(380, 110), (400, 110), (400, 132), (419, 132)]),
             text(390, 104, hx(s2), "middle", mono=True, size=11),
             wire([(104, 190), (406, 190), (406, 148), (419, 148)]),
             text(250, 184, hx(a[2]), "middle", mono=True, size=11),
             *xor_right(440, 140), wire([(460, 140), (480, 140), (480, 162), (499, 162)]),
             text(470, 134, hx(s3), "middle", mono=True, size=11),
             wire([(104, 240), (486, 240), (486, 178), (499, 178)]),
             text(250, 234, hx(a[3]), "middle", mono=True, size=11),
             *xor_right(520, 170), line(540, 170, 566, 170, arrow=True),
             text(598, 150, "b0", "middle", size=12, fill=TEXT3),
             *cell(568, 156, 56, 28, hx(s4), GREEN),
             text(20, 276, "b0 = 02 a0 + 03 a1 + a2 + a3, and 03 a1 = 02 a1 + a1.", size=11, fill=GREEN,
                  weight_="600"),
             text(20, 294, "Per output byte: two xtimes of 3 XOR gates each and four byte additions of 8 each.",
                  size=11, fill=TEXT3)]
    return svg("The first output byte of MixColumns on the column D4 BF 5D 30 of FIPS 197 Appendix B, from "
               "two xtime circuits and four byte-wide XORs", 304, body)


# S-box gate counts ------------------------------------------------------------------------------------------

def sbox_gate_bars() -> str:
    merged = 94 * 7 / 4 + 34 + 6 + 2 * 3 / 4 + 16 * 7 / 4
    enc = 80 * 7 / 4 + 34 + 6
    if (merged, enc, 394 + 256, 119 + 80) != (234, 180, 650, 199):
        raise SystemExit("the gate-count data changed")
    body = [text(20, 26, "S-box circuits in NAND-gate equivalents, as Canright's report gives them",
                 size=11, fill=TEXT3)]
    rows_a = [("Satoh et al. 2001, merged", 294, ""), ("Canright 2005, merged", 234, GREEN),
              ("Canright 2005, S-box alone", 180, "")]
    for i, (name_, v, colour) in enumerate(rows_a):
        yy = 40 + 30 * i
        fill = colour or TEXT3
        body += [text(200, yy + 15, name_, "end", size=11, fill=colour, weight_="600" if colour else ""),
                 rect(210, yy, v * 1.3, 20, fill=fill, stroke=fill),
                 text(216 + v * 1.3, yy + 15, f"{v:g}", mono=True, size=11, fill=colour,
                      weight_="600" if colour else "")]
    body.append(text(20, 158, "S-box gates in Bases, Composite Fields and Inversion, two-input XOR and AND",
                     size=11, fill=TEXT3))
    rows_b = [("direct, byte inverter", 394, 256), ("tower field", 119, 80)]
    scale = 0.45
    for i, (name_, xo, an) in enumerate(rows_b):
        yy = 172 + 30 * i
        colour = GREEN if i else ""
        body += [text(200, yy + 15, name_, "end", size=11, fill=colour, weight_="600" if colour else ""),
                 rect(210, yy, xo * scale, 20, fill=CYAN, stroke=CYAN),
                 rect(210 + xo * scale, yy, an * scale, 20, fill=ORANGE, stroke=ORANGE),
                 text(216 + (xo + an) * scale, yy + 15, f"{xo} + {an} = {xo + an}", mono=True, size=11,
                      fill=colour, weight_="600" if colour else "")]
    body += [rect(210, 248, 14, 12, fill=CYAN, stroke=CYAN), text(230, 258, "XOR", size=11),
             rect(280, 248, 14, 12, fill=ORANGE, stroke=ORANGE), text(300, 258, "AND", size=11),
             text(20, 284, "The two panels count in different units and are not compared with each other.",
                  size=10, fill=TEXT3)]
    return svg("S-box gate counts: Satoh's and Canright's merged S-boxes in NAND equivalents, and the "
               "direct and tower-field S-boxes of Bases, Composite Fields and Inversion in two-input gates", 294, body)


CHARTS = {
    "fig-44-1-raid6-registers.svg": raid6_registers,
    "fig-44-2-times2-wiring.svg": times2_wiring,
    "fig-44-3-rs-encoder.svg": rs_encoder,
    "fig-44-4-multipliers-per-clock.svg": multipliers_per_clock,
    "fig-44-5-sbox-routes.svg": sbox_routes,
    "fig-44-6-mixcolumns-byte.svg": mixcolumns_byte,
    "fig-44-7-sbox-gate-bars.svg": sbox_gate_bars,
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
    for name_, make in CHARTS.items():
        path = os.path.join(args.out, name_)
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write(make())
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
