"""Write the nine figures of chapter 41 of Error Correction Coding as SVG files.

    python3 python/ch41_charts.py
    python3 python/ch41_charts.py --out figures

Every value drawn comes from ch41_gf_multiplier_architectures.py: the opening
product alpha^13 times alpha^7 in GF(16) and its reduction modulo x^4 + x + 1,
the entries of the Mastrovito matrix, the register traces of the two bit-serial
multipliers, the rows of the constant multiplier for alpha^13 and of the
squarer, the gate counts, clock counts and delays of the GF(256) designs, and
the totals of the Karatsuba-Ofman splits. The circuits are drawn with the
distinctive-shape gates of ANSI/IEEE Std 91-1984, a mod-2 adder is drawn as an
XOR gate, and every stage is a D flip-flop with a clock wedge. A figure is
corrected by fixing that script and running this one again, never by editing
its output. Inside the hub that holds both this repository and the book's
website, the default output folder is the site's figure folder for the book. In
a clone of this repository alone it is a folder named figures in the working
directory. The SVG follows the book's figure style sheet: real text in IBM
Plex, colors from the page's tokens with paper fallbacks, and no element that
the site's figure check would refuse. Each figure is also checked here for text
that would overlap other text or run past the edge.
"""

import argparse
import os
import re

from ch41_gf_multiplier_architectures import (P4, chart_karatsuba, chart_traces, clmul, constant_rows, form,
                                              gf256_designs, mulmod, polymod, power, square_rows, word)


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



def and_right(cx: float, cy: float) -> str:
    """AND 40 wide and 32 tall pointing right: inputs end at cx - 20 at cy - 8 and cy + 8, the output
    leaves at cx + 20."""
    return (f'<path d="M{fmt(cx - 20)} {fmt(cy - 16)}H{fmt(cx + 4)}A16 16 0 0 1 {fmt(cx + 4)} {fmt(cy + 16)}'
            f'H{fmt(cx - 20)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')


def and_up(cx: float, cy: float) -> str:
    """AND 32 wide and 32 tall pointing up: inputs end at (cx - 8, cy + 20) and (cx + 8, cy + 20), the
    output leaves at (cx, cy - 12)."""
    return (f'<path d="M{fmt(cx - 16)} {fmt(cy + 20)}V{fmt(cy + 4)}A16 16 0 0 1 {fmt(cx + 16)} {fmt(cy + 4)}'
            f'V{fmt(cy + 20)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')


def and_down(cx: float, cy: float) -> str:
    """AND 32 wide and 32 tall pointing down: inputs end at (cx - 8, cy - 20) and (cx + 8, cy - 20), the
    output leaves at (cx, cy + 12)."""
    return (f'<path d="M{fmt(cx + 16)} {fmt(cy - 20)}V{fmt(cy - 4)}A16 16 0 0 1 {fmt(cx - 16)} {fmt(cy - 4)}'
            f'V{fmt(cy - 20)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')


def fancy(s: str) -> str:
    """Text in which a letter followed by digits, or by _ and a run, takes them as a lowered index, T_A and
    T_X are gate delays written TA and TX, and ^ raises the run of characters after it."""
    pat = re.compile(r"\^([^\s,):+]+)|(?<![A-Za-z0-9])([a-zA-Z])_([A-Za-z0-9]+)"
                     r"|(?<![A-Za-z0-9])([a-zA-Z])(\d+)(?![A-Za-z0-9])|(?<![A-Za-z])T([AX])(?![A-Za-z])")
    toks, i = [], 0
    for m in pat.finditer(s):
        if m.start() > i:
            toks.append((s[i:m.start()], 0))
        if m.group(1):
            toks.append((m.group(1), -5))
        elif m.group(2):
            toks += [(m.group(2), 0), (m.group(3), 3)]
        elif m.group(4):
            toks += [(m.group(4), 0), (m.group(5), 3)]
        else:
            toks += [("T", 0), (m.group(6), 3)]
        i = m.end()
    if i < len(s):
        toks.append((s[i:], 0))
    merged = []
    for t, off in toks:
        if merged and merged[-1][1] == off:
            merged[-1] = (merged[-1][0] + t, off)
        else:
            merged.append((t, off))
    out, cur = [], 0
    for t, off in merged:
        if off == cur:
            out.append(t)
            continue
        if off == 0:
            lead = len(t) - len(t.lstrip(" "))
            dx = f' dx="{fmt(1 + 3.5 * lead)}"' if lead else ""
            out.append(f'<tspan dy="{off - cur}"{dx}>{t.lstrip(" ")}</tspan>')
        else:
            out.append(f'<tspan dy="{off - cur}" font-size="9">{t}</tspan>')
        cur = off
    return "".join(out)


def delay_text(d: str) -> str:
    return fancy(d.replace("+", " + ").replace(",", ", "))


def taps(x: float, y: float) -> str:
    return dot(x, y, r_=2.2)


# The opening product --------------------------------------------------------------------------------------

def partial_products() -> str:
    a, b = power(13, P4), power(7, P4)
    d, c = clmul(a, b), mulmod(a, b, P4)
    folds = [polymod(1 << k, P4) for k in (4, 5, 6)]
    if (a, b, d, c, folds) != (0b1101, 0b1011, 0b1111111, 0b0110, [0b0011, 0b0110, 0b1100]) or c != power(5, P4):
        raise SystemExit("the opening product data changed")
    xs = {k: 324 - 34 * k for k in range(7)}
    body = [text(30, 30, "Partial products", weight_="600"),
            text(400, 30, fancy("Reduction modulo x^4 + x + 1"), weight_="600")]
    for k in range(7):
        body.append(text(xs[k], 58, fancy(f"x^{k}"), "middle", size=11, fill=TEXT3))
    for j in range(4):
        y, bj = 84 + 24 * j, b >> j & 1
        body.append(text(30, y, fancy(f"b{j} = {bj}"), fill="" if bj else TEXT3))
        for i in range(4):
            bit = (a >> i & 1) if bj else 0
            body.append(text(xs[i + j], y, str(bit), "middle", mono=True, size=13, fill="" if bj else TEXT3))
    body.append(line(100, 166, 344, 166, width=1))
    body.append(text(30, 188, "sum d", fill=GREEN))
    for k in range(7):
        body.append(text(xs[k], 188, str(d >> k & 1), "middle", mono=True, size=13, fill=GREEN, weight_="600"))
    body += [text(30, 216, "Each column is a sum mod 2.", size=11, fill=TEXT3),
             text(30, 236, fancy("Column x^3 holds three ones."), size=11, fill=TEXT3)]
    rows = [(fancy("low part, d3 d2 d1 d0"), d & 0b1111), (fancy("x^4 mod p"), folds[0]),
            (fancy("x^5 mod p"), folds[1]), (fancy("x^6 mod p"), folds[2])]
    for n, (label, v) in enumerate(rows):
        y = 84 + 24 * n
        body += [text(400, y, label), text(600, y, word(v, 4), "end", mono=True, size=13)]
    body += [line(400, 166, 604, 166, width=1),
             text(400, 188, "sum, the product c", fill=GREEN),
             text(600, 188, word(c, 4), "end", mono=True, size=13, fill=GREEN, weight_="600"),
             text(400, 216, fancy("0110 is alpha^5"), size=11, fill=TEXT3)]
    return svg("The partial products of alpha^13 times alpha^7 in GF(16) and their reduction modulo "
               "x^4 + x + 1", 246, body)


# The Mastrovito matrix ------------------------------------------------------------------------------------

def mastrovito_entry(i: int, j: int, p: int, m: int) -> int:
    """Entry (i, j) of M(a) as a mask over a0 .. a(m-1): bit i of x^j a mod p."""
    return sum((polymod(1 << (j + t), p) >> i & 1) << t for t in range(m))


def mastrovito_slice() -> str:
    row = [form(mastrovito_entry(1, j, P4, 4), "a") for j in range(4)]
    if row != ["a1", "a0+a3", "a2+a3", "a1+a2"]:
        raise SystemExit("the Mastrovito row data changed")
    body = [text(30, 26, fancy("c1 = a1 b0 + (a0 + a3) b1 + (a2 + a3) b2 + (a1 + a2) b3"))]
    ands = [70, 130, 190, 250]
    for j, cy in enumerate(ands):
        body.append(and_right(300, cy))
        body += [line(232, cy + 8, 280, cy + 8), text(228, cy + 12, fancy(f"b{j}"), "end")]
        if j == 0:
            body += [line(232, cy - 8, 280, cy - 8), text(228, cy - 4, fancy(row[0]), "end")]
            continue
        yx = cy - 8
        top, bottom = row[j].split("+")
        body += xor_right(180, yx)
        body += [line(120, yx - 8, 159, yx - 8), line(120, yx + 8, 159, yx + 8),
                 text(116, yx - 4, fancy(top), "end"), text(116, yx + 12, fancy(bottom), "end"),
                 line(200, yx, 280, yx)]
    for cy in (100, 220):
        body += xor_right(410, cy)
    body += [wire([(320, 70), (350, 70), (350, 92), (389, 92)]),
             wire([(320, 130), (350, 130), (350, 108), (389, 108)]),
             wire([(320, 190), (350, 190), (350, 212), (389, 212)]),
             wire([(320, 250), (350, 250), (350, 228), (389, 228)])]
    body += xor_right(510, 160)
    body += [wire([(430, 100), (460, 100), (460, 152), (489, 152)]),
             wire([(430, 220), (460, 220), (460, 168), (489, 168)]),
             line(530, 160, 590, 160), text(596, 164, fancy("c1"))]
    body.append(text(20, 296, "latest arrival", size=10, fill=TEXT3))
    for x, d in ((180, "TX"), (300, "TA+TX"), (410, "TA+2TX"), (510, "TA+3TX")):
        body.append(text(x, 296, delay_text(d), "middle", size=10, fill=TEXT3))
    return svg("Output c1 of the Mastrovito multiplier for x^4 + x + 1, built from entry XOR gates, four "
               "AND gates and an XOR tree", 310, body)


# Bit-serial multipliers -----------------------------------------------------------------------------------

def msb_first() -> str:
    msb, _ = chart_traces()
    if msb != ["1101", "1001", "1100", "0110"]:
        raise SystemExit("the MSB-first trace changed")
    ffx = [116, 290, 420, 550]
    body = [text(20, 30, fancy("Each clock, c becomes x c mod p plus b_i a"), size=11, fill=TEXT3)]
    for k, x in enumerate(ffx):
        xc, ac = x - 32, x - 64
        body += dff(x, 112)
        body.append(text(x + 22, 104, fancy(f"c{k}"), "middle"))
        body += xor_right(xc, 124)
        body.append(line(xc + 20, 124, x, 124))
        body.append(and_up(ac, 190))
        body.append(wire([(ac, 178), (ac, 132), (xc - 21, 132)]))
        body += [line(ac - 8, 210, ac - 8, 240), text(ac - 8, 254, fancy(f"a{k}"), "middle"),
                 line(ac + 8, 210, ac + 8, 272), taps(ac + 8, 272)]
    body += [wire([(594, 124), (612, 124), (612, 60), (30, 60), (30, 116), (63, 116)]), taps(172, 60),
             wire([(172, 60), (172, 108), (179, 108)])]
    body += xor_right(200, 116)
    body += [line(160, 124, 179, 124), line(220, 116, 237, 116),
             wire([(334, 124), (344, 124), (344, 116), (367, 116)]),
             wire([(464, 124), (474, 124), (474, 116), (497, 116)])]
    body += [line(20, 272, 600, 272),
             text(20, 292, fancy("b_i: b3 first, then b2, b1, b0"), size=11),
             text(20, 316, fancy("Longest path: AND then XOR, or two XOR through c0 + c3, so max(TA + TX, 2TX)"),
                  size=11, fill=TEXT3)]
    return svg("The MSB-first bit-serial multiplier for x^4 + x + 1", 328, body)


def lsb_first() -> str:
    _, lsb = chart_traces()
    if lsb != [("1101", "1001"), ("0100", "0001"), ("0100", "0010"), ("0110", "0100")]:
        raise SystemExit("the LSB-first trace changed")
    s = [25 + 145 * k for k in range(4)]
    body = [text(20, 18, "A starts at a and is multiplied by x each clock. c starts at 0.", size=11,
                 fill=TEXT3)]
    for k, sk in enumerate(s):
        body += dff(sk + 4, 60)
        body.append(text(sk + 26, 52, fancy(f"A{k}"), "middle"))
        tap = sk + 58
        body += [taps(tap, 72), line(tap, 72, tap, 150)]
        body.append(and_down(sk + 66, 170))
        body += [line(sk + 74, 130, sk + 74, 150), taps(sk + 74, 130)]
        body += dff(sk + 10, 230)
        body.append(text(sk + 32, 222, fancy(f"c{k}"), "middle"))
        body += xor_right(sk + 100, 242)
        body += [wire([(sk + 66, 182), (sk + 66, 234), (sk + 79, 234)]),
                 wire([(sk + 54, 242), (sk + 60, 242), (sk + 60, 250), (sk + 79, 250)]),
                 wire([(sk + 120, 242), (sk + 130, 242), (sk + 130, 300), (sk + 2, 300), (sk + 2, 242),
                       (sk + 10, 242)])]
    body += xor_right(140, 72)
    body += [wire([(73, 72), (100, 72), (100, 80), (119, 80)]), line(160, 72, 174, 72),
             wire([(508, 72), (600, 72), (600, 30), (15, 30), (15, 72), (29, 72)]),
             taps(110, 30), wire([(110, 30), (110, 64), (119, 64)]),
             line(218, 72, 319, 72), line(363, 72, 464, 72)]
    body += [text(14, 134, fancy("b_i"), size=12), line(32, 130, 560, 130),
             text(20, 328, fancy("Each clock, c becomes c + b_i A. Longest path: AND then XOR, TA + TX"),
                  size=11, fill=TEXT3)]
    return svg("The LSB-first bit-serial multiplier for x^4 + x + 1", 340, body)


# Karatsuba-Ofman -----------------------------------------------------------------------------------------

def karatsuba_two_bit() -> str:
    for a in range(4):
        for b in range(4):
            p0, p2 = (a & 1) & (b & 1), (a >> 1) & (b >> 1)
            p1 = ((a & 1) ^ (a >> 1)) & ((b & 1) ^ (b >> 1))
            if p0 | (p1 ^ p0 ^ p2) << 1 | p2 << 2 != clmul(a, b):
                raise SystemExit("the two-bit Karatsuba-Ofman identity failed")
    body = [text(20, 26, fancy("c(x) = p0 + (p1 + p0 + p2) x + p2 x^2"))]
    for name, y in (("a0", 72), ("b0", 88), ("a1", 272), ("b1", 288)):
        body += [line(60, y, 280, y), text(54, y + 4, fancy(name), "end")]
    for cy in (80, 180, 280):
        body.append(and_right(300, cy))
    body += xor_right(180, 150)
    body += xor_right(180, 210)
    body += [taps(100, 88), wire([(100, 88), (100, 202), (159, 202)]),
             taps(120, 72), wire([(120, 72), (120, 142), (159, 142)]),
             taps(140, 272), wire([(140, 272), (140, 158), (159, 158)]),
             taps(150, 288), wire([(150, 288), (150, 218), (159, 218)]),
             wire([(200, 150), (240, 150), (240, 172), (280, 172)]),
             wire([(200, 210), (250, 210), (250, 188), (280, 188)]),
             text(204, 144, fancy("a0 + a1"), size=10, fill=TEXT3),
             text(204, 226, fancy("b0 + b1"), size=10, fill=TEXT3)]
    for n, cy in enumerate((80, 180, 280)):
        body.append(text(326, cy - 6, fancy(f"p{n}"), size=11))
    body += xor_right(410, 150)
    body += xor_right(510, 172)
    body += [line(320, 80, 580, 80), taps(360, 80), wire([(360, 80), (360, 142), (389, 142)]),
             line(320, 280, 580, 280), taps(370, 280), wire([(370, 280), (370, 158), (389, 158)]),
             line(320, 180, 489, 180), wire([(430, 150), (460, 150), (460, 164), (489, 164)]),
             text(434, 144, fancy("p0 + p2"), size=10, fill=TEXT3),
             line(530, 172, 580, 172)]
    for name, y in (("c0", 80), ("c1", 172), ("c2", 280)):
        body.append(text(586, y + 4, fancy(name)))
    body.append(text(20, 322, "latest arrival", size=10, fill=TEXT3))
    for x, d in ((180, "TX"), (300, "TA+TX"), (410, "TA+TX"), (510, "TA+2TX")):
        body.append(text(x, 322, delay_text(d), "middle", size=10, fill=TEXT3))
    return svg("The two-bit Karatsuba-Ofman multiplier: three AND gates and four XOR gates", 336, body)


# Systolic arrays ------------------------------------------------------------------------------------------

def pipelined_array() -> str:
    m = 4
    c_ff, a_ff, b_ff = m * m, m * (m - 1), m * (m - 1) // 2
    if c_ff + a_ff + b_ff != 34:
        raise SystemExit("the flip-flop count of the pipelined array changed")
    body = [text(10, 62, "a", size=11), line(8, 70, 30, 70),
            text(10, 142, "b", size=11), line(8, 150, 30, 150)]
    for k in range(m):
        mx = 30 + 144 * k
        body += [rect(mx, 46, 64, 234, fill="none", stroke=CYAN, width=1.2, rx=3),
                 text(mx + 32, 150, "row", "middle", size=11),
                 text(mx + 32, 168, fancy(f"b{m - 1 - k}"), "middle", size=11)]
        signals = [(70, m), (150, m - 1 - k), (230, m)] if k < m - 1 else [(230, m)]
        for y, n in signals:
            body.append(line(mx + 64, y, mx + 82, y))
            body += bus_mark(mx + 73, y, n)
            body += dff(mx + 82, y - 12)
            if k < m - 1:
                body.append(line(mx + 126, y, mx + 144, y))
    body += [line(588, 230, 616, 230), text(622, 234, "c")]
    body += [text(20, 306, f"Flip-flops: {c_ff} for c, {a_ff} for a, {b_ff} for the unused bits of b, "
                           f"{c_ff + a_ff + b_ff} in all", size=11, fill=TEXT3),
             text(20, 324, fancy("Each stage is one row step. Its longest path is max(TA + TX, 2TX)."), size=11,
                  fill=TEXT3)]
    return svg("The pipelined systolic multiplier for m = 4: four row steps with registers between them",
               336, body)


# Constant multipliers and squarers ------------------------------------------------------------------------

def rails(x0: float, body: list) -> list:
    xs = [x0 + 18 * k for k in range(4)]
    for k, x in enumerate(xs):
        body += [line(x, 56, x, 216), text(x, 48, fancy(f"b{k}"), "middle")]
    return xs


def squarer_and_constant() -> str:
    if constant_rows(power(13, P4), P4) != [0b0111, 0b1000, 0b0001, 0b0011]:
        raise SystemExit("the rows of the alpha^13 multiplier changed")
    if square_rows(P4) != [0b0101, 0b0100, 0b1010, 0b1000]:
        raise SystemExit("the rows of the squarer changed")
    body = [text(20, 26, fancy("Multiply by alpha^13: 2 XOR"), weight_="600"),
            text(350, 26, "Square: 2 XOR", weight_="600")]
    rx = rails(40, body)
    body += xor_right(240, 80)
    body += xor_right(150, 200)
    body += [taps(rx[2], 72), line(rx[2], 72, 219, 72),
             taps(rx[3], 120), line(rx[3], 120, 280, 120),
             taps(rx[0], 160), line(rx[0], 160, 280, 160),
             taps(rx[0], 192), line(rx[0], 192, 129, 192),
             taps(rx[1], 208), line(rx[1], 208, 129, 208),
             line(170, 200, 280, 200), taps(196, 200), wire([(196, 200), (196, 88), (219, 88)]),
             line(260, 80, 280, 80)]
    for n, y in enumerate((80, 120, 160, 200)):
        body.append(text(286, y + 4, fancy(f"c{n}")))
    body.append(text(20, 244, fancy("t = b0 + b1 feeds both c0 and c3"), size=11, fill=TEXT3))
    sx = rails(360, body)
    body += xor_right(560, 80)
    body += xor_right(560, 160)
    body += [taps(sx[0], 72), line(sx[0], 72, 539, 72),
             taps(sx[2], 88), line(sx[2], 88, 539, 88),
             taps(sx[2], 120), line(sx[2], 120, 600, 120),
             taps(sx[1], 152), line(sx[1], 152, 539, 152),
             taps(sx[3], 168), line(sx[3], 168, 539, 168),
             taps(sx[3], 200), line(sx[3], 200, 600, 200),
             line(580, 80, 600, 80), line(580, 160, 600, 160)]
    for n, y in enumerate((80, 120, 160, 200)):
        body.append(text(606, y + 4, fancy(f"c{n}")))
    body.append(text(350, 244, fancy("x^4 = x + 1 and x^6 = x^3 + x^2"), size=11, fill=TEXT3))
    return svg("The constant multiplier for alpha^13 and the squarer for x^4 + x + 1, two XOR gates each",
               262, body)


# The GF(256) comparison -----------------------------------------------------------------------------------

GF256 = [("schoolbook and reduction", 64, 77, 1, "TA+6TX"), ("Mastrovito", 64, 77, 1, "TA+6TX"),
         ("Karatsuba over 4-bit blocks", 48, 80, 1, "TA+7TX"), ("digit-serial, D = 4", 32, 53, 2, "TA+5TX"),
         ("digit-serial, D = 2", 16, 25, 4, "TA+3TX"), ("bit-serial, MSB first", 8, 11, 8, "max(TA+TX,2TX)"),
         ("bit-serial, LSB first", 8, 11, 8, "TA+TX")]


def gf256_comparison() -> str:
    rows = gf256_designs()
    if rows != GF256:
        raise SystemExit("the GF(256) comparison data changed")
    x0, sc = 204, 1.6
    body = [text(196, 36, "design", "end", size=11, weight_="600"),
            text(478, 36, "clocks", "middle", size=11, weight_="600"),
            text(632, 36, "delay", "end", size=11, weight_="600")]
    for g in (0, 40, 80, 120, 160):
        x = x0 + g * sc
        body += [line(x, 48, x, 254, stroke=TEXT3, width=0.5, dash="3 3" if g else ""),
                 text(x, 268, str(g), "middle", mono=True, size=10, fill=TEXT3)]
    body.append(text(476, 268, "gates", size=10, fill=TEXT3))
    for i, (name, n_and, n_xor, cycles, delay) in enumerate(rows):
        y = 62 + 30 * i
        body += [text(196, y + 4, name, "end", size=11),
                 rect(x0, y - 7, n_and * sc, 14, fill=CYAN, stroke=CYAN, width=0.8),
                 rect(x0 + n_and * sc, y - 7, n_xor * sc, 14, fill=ORANGE, stroke=ORANGE, width=0.8),
                 text(x0 + (n_and + n_xor) * sc + 5, y + 4, str(n_and + n_xor), mono=True, size=10),
                 text(478, y + 4, str(cycles), "middle", mono=True, size=11),
                 text(632, y + 4, delay_text(delay), "end", size=11)]
    body += [rect(204, 278, 12, 12, fill=CYAN, stroke=CYAN, width=0.8), text(222, 288, "AND gates", size=11),
             rect(310, 278, 12, 12, fill=ORANGE, stroke=ORANGE, width=0.8), text(328, 288, "XOR gates", size=11)]
    return svg("AND and XOR gates, clocks per product and delay of seven GF(256) multipliers for 0x11d",
               300, body)


KARATSUBA = [(2, 5, 7, 5, 2), (4, 25, 32, 25, 4), (8, 113, 121, 100, 4), (16, 481, 416, 353, 4),
             (32, 1985, 1357, 1168, 4), (64, 8065, 4292, 3725, 4)]


def karatsuba_crossover() -> str:
    rows = chart_karatsuba()
    if rows != KARATSUBA:
        raise SystemExit("the Karatsuba-Ofman totals changed")
    y0, sc = 250, 120
    body = [rect(70, 12, 12, 12, fill=CYAN, stroke=CYAN, width=0.8),
            text(88, 22, "Karatsuba-Ofman with the shared pair, split down to single bits", size=11),
            rect(70, 30, 12, 12, fill=ORANGE, stroke=ORANGE, width=0.8),
            text(88, 40, "best split, stopping at a schoolbook block", size=11),
            text(70, 60, "gates divided by the schoolbook count", size=10, fill=TEXT3)]
    for v in (0, 0.5, 1.0, 1.5):
        y = y0 - v * sc
        # A full gridline at 0.5 would run through the label of the 3725 bar, so 0.5 and 1.5 get ticks.
        body += [line(70, y, 610 if v in (0, 1.0) else 76, y, stroke=TEXT3, width=1 if v == 1.0 else 0.5),
                 text(64, y + 4, f"{v:.1f}", "end", mono=True, size=10, fill=TEXT3)]
    body.append(text(610, y0 - sc - 6, "schoolbook = 1.0", "end", size=10, fill=TEXT3))
    for i, (m, sb, full, best, block) in enumerate(rows):
        c = 115 + 90 * i
        for val, x, colour in ((full, c - 30, CYAN), (best, c + 4, ORANGE)):
            h = val / sb * sc
            body += [rect(x, y0 - h, 26, h, fill=colour, stroke=colour, width=0.8),
                     text(x + 13, y0 - h - 4, str(val), "middle", mono=True, size=9)]
        body += [text(c, 268, str(m), "middle", mono=True, size=11),
                 text(c, 284, str(sb), "middle", mono=True, size=10, fill=TEXT3),
                 text(c, 300, str(block), "middle", mono=True, size=10, fill=TEXT3)]
    body += [text(64, 268, "m", "end", size=11), text(64, 284, "schoolbook", "end", size=10, fill=TEXT3),
             text(64, 300, "best block", "end", size=10, fill=TEXT3)]
    return svg("Total gates of Karatsuba-Ofman splitting against the schoolbook product, m = 2 to 64", 312,
               body)


CHARTS = {
    "fig-41-1-partial-products.svg": partial_products,
    "fig-41-2-mastrovito-slice.svg": mastrovito_slice,
    "fig-41-3-msb-first-multiplier.svg": msb_first,
    "fig-41-4-lsb-first-multiplier.svg": lsb_first,
    "fig-41-5-karatsuba-two-bit.svg": karatsuba_two_bit,
    "fig-41-6-pipelined-array.svg": pipelined_array,
    "fig-41-7-squarer-and-constant.svg": squarer_and_constant,
    "fig-41-8-gf256-comparison.svg": gf256_comparison,
    "fig-41-9-karatsuba-crossover.svg": karatsuba_crossover,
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
