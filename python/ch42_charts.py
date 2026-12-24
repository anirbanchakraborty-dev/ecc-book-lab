"""Write the eight figures of chapter 42 of Error Correction Coding as SVG files.

    python3 python/ch42_charts.py
    python3 python/ch42_charts.py --out figures

Every value drawn comes from ch42_bases_composite_fields_and_inversion.py: the coordinates of alpha^13
in the polynomial, normal and dual bases of GF(16), the rotation that squares an element in normal
coordinates, the multiplication form of the Massey-Omura multiplier and its four clocks, the trace
sequence and the clocks of Berlekamp's dual-basis multiplier, the Itoh-Tsujii chain for 0x53 in the
AES field, the multiplication counts of Fermat and Itoh-Tsujii inversion, the clock counts of the
binary extended Euclidean algorithm over the AES field, and the gate counts of the tower inverter. The
circuits are drawn with the distinctive-shape gates of ANSI/IEEE Std 91-1984, a mod-2 adder is drawn
as an XOR gate, and a register cell is a box whose contents move on each clock. A figure is corrected
by fixing that script and running this one again, never by editing its output. Inside the hub that
holds both this repository and the book's website, the default output folder is the site's figure
folder for the book. In a clone of this repository alone it is a folder named figures in the working
directory. The SVG follows the book's figure style sheet: real text in IBM Plex, colors from the
page's tokens with paper fallbacks, and no element that the site's figure check would refuse. Each
figure is also checked here for text that would overlap other text or run past the edge.
"""

import argparse
import os
import re

from ch42_bases_composite_fields_and_inversion import (LAMBDA, MUL16, NORMAL_BASIS, P4, P8_AES, POLY_BASIS, berlekamp,
                                                         binary_euclid, chart_cost_rows, combo, coords, dual_basis,
                                                         dual_coords, euclid_histogram, f_form, itoh_tsujii,
                                                         massey_omura, mulmod, name, normal_matrix, power, rotate,
                                                         tower_norm, word)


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


def fancy(s: str) -> str:
    """Text in which a letter followed by digits, by _ and a run, or by _ and a braced group, takes them as a
    lowered index, and ^ raises the run of characters after it."""
    base = r"(alpha|beta|gamma|lambda|Delta|phi|[a-zA-Z])"
    pat = re.compile(r"\^([^\s,):+.]+)|(?<![A-Za-z0-9])" + base + r"_\{([^}]+)\}"
                     r"|(?<![A-Za-z0-9])" + base + r"_([A-Za-z0-9]+)"
                     r"|(?<![A-Za-z0-9])" + base + r"(\d+)(?![A-Za-z0-9])")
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
            toks += [(m.group(6), 0), (m.group(7), 3)]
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


def greek(s: str) -> str:
    """The Greek letters stay spelled out, alpha, beta, gamma, lambda, Delta and phi, as in the book's other
    figures, because the latin Plex faces the app feed embeds hold no Greek glyphs and the site's figure
    check refuses a character they lack."""
    return s


def g(s: str) -> str:
    return fancy(greek(s))


# Gates, after ANSI/IEEE Std 91-1984 ---------------------------------------------------------------------

def xor_right(cx: float, cy: float) -> list:
    """XOR 40 wide and 32 tall pointing right: inputs end at cx - 21, the output leaves at cx + 20."""
    left, h = cx - 20, 16
    body = (f'<path d="M{fmt(left)} {fmt(cy - h)}Q{fmt(left + 10)} {fmt(cy)} {fmt(left)} {fmt(cy + h)}'
            f'Q{fmt(left + 29)} {fmt(cy + h)} {fmt(cx + 20)} {fmt(cy)}Q{fmt(left + 29)} {fmt(cy - h)} '
            f'{fmt(left)} {fmt(cy - h)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')
    back = (f'<path d="M{fmt(left - 5)} {fmt(cy - h)}Q{fmt(left + 5)} {fmt(cy)} {fmt(left - 5)} {fmt(cy + h)}" '
            f'fill="none" stroke="currentColor" stroke-width="1.5"/>')
    return [back, body]


def and_down(cx: float, cy: float) -> str:
    """AND 32 wide and 32 tall pointing down: inputs end at (cx - 8, cy - 20) and (cx + 8, cy - 20), the
    output leaves at (cx, cy + 12)."""
    return (f'<path d="M{fmt(cx + 16)} {fmt(cy - 20)}V{fmt(cy - 4)}A16 16 0 0 1 {fmt(cx - 16)} {fmt(cy - 4)}'
            f'V{fmt(cy - 20)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')


def cell(x: float, y: float, label: str, w: float = 56, h: float = 34, colour: str = "") -> list:
    """A register cell with its contents written inside."""
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3),
            text(x + w / 2, y + h / 2 + 4, fancy(label), "middle", mono=True, size=12, fill=colour)]


def block(x: float, y: float, w: float, h: float, label: str, size: int = 13) -> list:
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3),
            text(x + w / 2, y + h / 2 + size * 0.35, g(label), "middle", size=size)]


# Three bases --------------------------------------------------------------------------------------------

def three_bases() -> str:
    a = power(13, P4)
    dual = dual_basis(POLY_BASIS, P4)
    rows = [("polynomial basis", POLY_BASIS, [a >> i & 1 for i in range(4)]),
            ("normal basis", NORMAL_BASIS, coords(a, NORMAL_BASIS)),
            ("dual basis", dual, dual_coords(a, P4))]
    if ([r[2] for r in rows] != [[1, 0, 1, 1], [1, 0, 1, 1], [1, 1, 0, 0]]
            or [combo(r[2], r[1]) for r in rows] != [a] * 3 or word(a, 4) != "1101"):
        raise SystemExit("the three-bases data changed")
    xs = [236, 316, 396, 476]
    body = [text(30, 26, g("alpha^13 = 1101 written in three bases"), weight_="600"),
            text(586, 26, "sum", "middle", size=11, fill=TEXT3)]
    for n, (label, basis, bits) in enumerate(rows):
        y0 = 62 + 84 * n
        body += [text(30, y0 + 10, label, weight_="600"),
                 text(30, y0 + 30, "coordinates " + "(" + ", ".join(str(b) for b in bits) + ")", size=11,
                      fill=TEXT3)]
        for i, (e, bit) in enumerate(zip(basis, bits)):
            colour = GREEN if bit else TEXT3
            body += [text(xs[i], y0, g(name(e, P4)), "middle", size=12, fill=colour),
                     text(xs[i], y0 + 22, word(e, 4), "middle", mono=True, size=13, fill=colour,
                          weight_="600" if bit else ""),
                     text(xs[i], y0 + 42, f"× {bit}", "middle", mono=True, size=11, fill=colour)]
            if i < 3:
                body.append(text((xs[i] + xs[i + 1]) / 2, y0 + 22, "+", "middle", size=13, fill=TEXT3))
        body += [text(536, y0 + 22, "=", "middle", size=13),
                 text(586, y0 + 22, word(combo(bits, basis), 4), "middle", mono=True, size=13, fill=GREEN,
                      weight_="600")]
        if n < 2:
            body.append(line(30, y0 + 58, 610, y0 + 58, stroke=TEXT3, width=0.5))
    body.append(text(30, 296, "Green basis elements carry coefficient 1, and their words add to 1101 in every row.",
                     size=11, fill=TEXT3))
    return svg("The element alpha^13 of GF(16) as a sum of polynomial, normal and dual basis elements", 308, body)


# Squaring in a normal basis -----------------------------------------------------------------------------

def normal_squaring() -> str:
    a = power(13, P4)
    before = coords(a, NORMAL_BASIS)
    after = coords(mulmod(a, a, P4), NORMAL_BASIS)
    if (before, after) != ([1, 0, 1, 1], [1, 1, 0, 1]) or after != rotate(before, -1):
        raise SystemExit("the squaring data changed")
    xs = [200, 290, 380, 470]
    top, bot, w = 46, 186, 56
    body = [text(30, 62, g("alpha^13"), weight_="600"),
            text(30, 80, "normal coordinates", size=11, fill=TEXT3),
            text(30, 202, g("alpha^11 = (alpha^13)^2"), weight_="600"),
            text(30, 220, "one place along", size=11, fill=TEXT3)]
    for i in range(4):
        body += cell(xs[i], top, f"a{i} = {before[i]}")
        body += cell(xs[i], bot, f"a{i} = {after[i]}", colour=GREEN)
    for i in range(3):
        x1, x2 = xs[i] + w / 2 + 10, xs[i + 1] + w / 2 - 10
        body.append(wire([(x1, top + 34), (x1, 133), (x2, 133), (x2, bot - 1)], arrow=True))
    body.append(wire([(xs[3] + w, top + 17), (556, top + 17), (556, 246), (172, 246), (172, bot + 17),
                      (xs[0] - 1, bot + 17)], arrow=True))
    body.append(text(30, 282, "Squaring moves each coordinate one cell to the right, and the last wraps to the "
                     "first.", size=11, fill=TEXT3))
    body.append(text(30, 300, "The circuit is four wires and no gates.", size=11, fill=TEXT3))
    return svg("Squaring alpha^13 in the normal basis of GF(16) is a cyclic shift of its four coordinates", 312, body)


# The Massey-Omura multiplier --------------------------------------------------------------------------

def massey_omura_figure() -> str:
    m0 = normal_matrix(NORMAL_BASIS, P4)
    a = coords(power(13, P4), NORMAL_BASIS)
    b = coords(power(7, P4), NORMAL_BASIS)
    c = massey_omura(a, b, m0)
    if (["".join(str(v) for v in row) for row in m0] != ["0010", "0011", "1100", "0101"]
            or c != [0, 1, 0, 1] or combo(c, NORMAL_BASIS) != power(5, P4)
            or [f_form(rotate(a, k), rotate(b, k), m0) for k in range(4)] != c):
        raise SystemExit("the Massey-Omura data changed")
    xs = [60, 130, 200, 270]
    ya, yb, w = 40, 228, 56
    body = []
    for name_, y, bits, wrap_y in (("a", ya, a, 22), ("b", yb, b, 282)):
        for i in range(4):
            body += cell(xs[i], y, f"{name_}{i} = {bits[i]}")
            edge, tip = (y, y + 7) if name_ == "a" else (y + 34, y + 27)    # the clock wedge, away from the output
            xc = xs[i] + w / 2
            body.append(wire([(xc - 5, edge), (xc, tip), (xc + 5, edge)]))
        for i in range(3):
            body.append(line(xs[i + 1], y + 17, xs[i] + w + 1, y + 17, arrow=True))
        body.append(wire([(xs[0], y + 17), (44, y + 17), (44, wrap_y), (346, wrap_y), (346, y + 17),
                          (xs[3] + w + 1, y + 17)], arrow=True))
    for i in range(4):
        body.append(line(xs[i] + w / 2, ya + 34, xs[i] + w / 2, 109, arrow=True))
        body.append(line(xs[i] + w / 2, yb, xs[i] + w / 2, 193, arrow=True))
    body += [rect(40, 110, 520, 82, fill=BG2, width=1.5, rx=3),
             text(300, 140, fancy("f(a, b) = a0 b2 + a1 (b2 + b3) + a2 (b0 + b1) + a3 (b1 + b3)"), "middle", size=12),
             text(300, 162, "the same f on the rotated registers gives each output bit in turn", "middle", size=11,
                  fill=TEXT3),
             text(300, 180, "4 AND and 6 XOR gates", "middle", size=11, fill=TEXT3),
             line(560, 151, 598, 151, arrow=True),
             text(604, 155, fancy("c_k"), size=12)]
    body += [text(372, 50, g("register A holds alpha^13"), size=11),
             text(372, 66, "and rotates one place a clock", size=11, fill=TEXT3),
             text(372, 238, g("register B holds alpha^7"), size=11),
             text(372, 254, "and rotates with it", size=11, fill=TEXT3),
             text(30, 306, g("Four clocks give (c0, c1, c2, c3) = (0, 1, 0, 1), the normal coordinates of alpha^5."),
                  size=11, fill=TEXT3)]
    return svg("The bit-serial Massey-Omura multiplier for the normal basis of GF(16) from alpha^3", 318, body)


# Berlekamp's dual-basis multiplier ----------------------------------------------------------------------

def berlekamp_figure() -> str:
    seq, c = berlekamp(power(13, P4), power(7, P4), P4)
    dual = dual_basis(POLY_BASIS, P4)
    if (seq, c) != ([1, 1, 0, 0, 0, 1, 0], [0, 1, 1, 0]) or combo(c, dual) != power(5, P4):
        raise SystemExit("the Berlekamp data changed")
    xs = [120, 220, 320, 420]
    w, y = 56, 60
    xc = [x + w / 2 for x in xs]
    body = []
    for i in range(4):
        body += cell(xs[i], y, f"t{i} = {seq[i]}")
        body.append(wire([(xc[i] + 7, y + 34), (xc[i] + 12, y + 27), (xc[i] + 17, y + 34)]))
    for i in range(3):
        body.append(line(xs[i + 1], y + 17, xs[i] + w + 1, y + 17, arrow=True))
    body += xor_right(520, 30)
    body += [wire([(xc[0], y), (xc[0], 22), (499, 22)]), wire([(xc[1], y), (xc[1], 38), (499, 38)]),
             wire([(540, 30), (600, 30), (600, y + 17), (xs[3] + w + 1, y + 17)], arrow=True),
             text(570, 18, fancy("t_k + t_{k+1}"), "middle", size=11, fill=TEXT3)]
    for i in range(4):
        body += [and_down(xc[i], 150),
                 line(xc[i] - 8, y + 34, xc[i] - 8, 130),
                 line(xc[i] + 8, 114, xc[i] + 8, 130),
                 text(xc[i] + 12, 118, fancy(f"b{i}"), size=11)]
    body += xor_right(298, 200)
    body += [wire([(xc[1], 162), (xc[1], 192), (277, 192)]), wire([(xc[0], 162), (xc[0], 208), (277, 208)])]
    body += xor_right(398, 230)
    body += [wire([(318, 200), (340, 200), (340, 238), (377, 238)]), wire([(xc[2], 162), (xc[2], 222), (377, 222)])]
    body += xor_right(498, 260)
    body += [wire([(418, 230), (440, 230), (440, 268), (477, 268)]), wire([(xc[3], 162), (xc[3], 252), (477, 252)]),
             line(518, 260, 576, 260, arrow=True), text(582, 264, fancy("c_k"), size=12)]
    body += [text(30, 82, "trace", size=11, fill=TEXT3), text(30, 98, "register", size=11, fill=TEXT3),
             text(30, 296, g("Each clock the register shifts left and the XOR supplies t_{k+4} = t_k + t_{k+1}."),
                  size=11, fill=TEXT3),
             text(30, 320, g("For alpha^13 times alpha^7, b = (1, 1, 0, 1) and the clocks give c = (0, 1, 1, 0)."),
                  size=11, fill=TEXT3)]
    return svg("Berlekamp's bit-serial dual-basis multiplier for GF(16) with x^4 + x + 1", 330, body)


# The Itoh-Tsujii chain ----------------------------------------------------------------------------------

def itoh_tsujii_chain() -> str:
    gamma, inv = itoh_tsujii(0x53, P8_AES)
    vals = [gamma[k] for k in (1, 2, 3, 6, 7)] + [inv]
    if vals != [0x53, 0xC3, 0x9E, 0x42, 0x8C, 0xCA] or mulmod(0x53, inv, P8_AES) != 1:
        raise SystemExit("the Itoh-Tsujii data changed")
    names = ["gamma_1", "gamma_2", "gamma_3", "gamma_6", "gamma_7", "a^-1"]
    exps = ["1", "11", "111", "111111", "1111111", "11111110"]
    steps = ["square once, multiply by gamma_1", "square once, multiply by gamma_1",
             "square 3 times, multiply by gamma_3", "square once, multiply by gamma_1", "square once"]
    body = [text(150, 30, "value for a = 0x53", "middle", size=11, weight_="600"),
            text(262, 30, "step", size=11, weight_="600"),
            text(600, 30, "exponent of a in binary", "end", size=11, weight_="600")]
    for i, (n, v, e) in enumerate(zip(names, vals, exps)):
        y = 44 + 62 * i
        colour = GREEN if i == 5 else ""
        body += [rect(70, y, 160, 34, fill=BG2, width=1.5, rx=3),
                 text(150, y + 22, g(f"{n} = 0x{v:02X}"), "middle", size=13, fill=colour),
                 text(600, y + 22, e, "end", mono=True, size=13, fill=colour)]
        if i < 5:
            body += [line(150, y + 34, 150, y + 61, arrow=True),
                     text(262, y + 52, g(steps[i]), size=11)]
    body += [text(30, 432, "Seven squarings and four multiplications in all.", size=11, fill=TEXT3),
             text(30, 450, "Fermat's product uses the same seven squarings and six multiplications.", size=11,
                  fill=TEXT3)]
    return svg("The Itoh-Tsujii addition chain that inverts 0x53 in the AES field GF(2^8)", 462, body)


# Multiplications per inversion ------------------------------------------------------------------------

def inversion_cost() -> str:
    rows = chart_cost_rows()
    if rows != [(4, 2, 2), (8, 6, 4), (16, 14, 6), (32, 30, 8), (64, 62, 10), (128, 126, 12)]:
        raise SystemExit("the inversion cost data changed")
    y0, sc = 262, 1.6
    body = [rect(70, 12, 12, 12, fill=ORANGE, stroke=ORANGE, width=0.8),
            text(88, 22, "Fermat, m - 2 multiplications", size=11),
            rect(300, 12, 12, 12, fill=CYAN, stroke=CYAN, width=0.8),
            text(318, 22, "Itoh-Tsujii", size=11),
            text(70, 46, "multiplications per inversion", size=10, fill=TEXT3)]
    for v in (0, 40, 80, 120):
        yy = y0 - v * sc
        body += [line(70, yy, 610, yy, stroke=TEXT3, width=1 if v == 0 else 0.5, dash="" if v == 0 else "3 3"),
                 text(64, yy + 4, str(v), "end", mono=True, size=10, fill=TEXT3)]
    for i, (m, fe, it) in enumerate(rows):
        c = 120 + 92 * i
        for val, x, colour in ((fe, c - 30, ORANGE), (it, c + 4, CYAN)):
            h = val * sc
            body += [rect(x, y0 - h, 26, h, fill=colour, stroke=colour, width=0.8),
                     text(x + 13, y0 - h - 4, str(val), "middle", mono=True, size=10)]
        body.append(text(c, 280, str(m), "middle", mono=True, size=11))
    body.append(text(64, 280, "m", "end", size=11))
    body.append(text(70, 304, "Both use m - 1 squarings, which in a normal basis are free rotations.", size=11,
                     fill=TEXT3))
    return svg("Multiplications needed to invert an element of GF(2^m) by Fermat's theorem and by Itoh-Tsujii",
               316, body)


# Clocks of the binary extended Euclidean algorithm -------------------------------------------------------

def euclid_clocks() -> str:
    hist = euclid_histogram(P8_AES)
    counts = [hist.get(k, 0) for k in range(15)]
    if counts != [1, 1, 2, 2, 4, 9, 12, 15, 24, 33, 42, 41, 35, 23, 11] or sum(counts) != 255:
        raise SystemExit("the Euclid clock data changed")
    total = sum(k * n for k, n in enumerate(counts))
    if total != 2482 or binary_euclid(power(7, P4), P4)[1] != 6:
        raise SystemExit("the Euclid totals changed")
    y0, sc, x0, step = 252, 4.5, 64, 37
    body = [text(64, 24, "elements of the AES field that need each number of clocks", size=11, fill=TEXT3)]
    for v in (0, 10, 20, 30, 40):
        yy = y0 - v * sc
        body += [line(x0 - 4, yy, 620, yy, stroke=TEXT3, width=1 if v == 0 else 0.5, dash="" if v == 0 else "3 3"),
                 text(x0 - 10, yy + 4, str(v), "end", mono=True, size=10, fill=TEXT3)]
    for k, n in enumerate(counts):
        cx = x0 + 18 + step * k
        h = n * sc
        colour = ORANGE if k == 14 else CYAN
        body += [rect(cx - 13, y0 - h, 26, h, fill=colour, stroke=colour, width=0.8),
                 text(cx, y0 - h - 4, str(n), "middle", mono=True, size=10),
                 text(cx, 268, str(k), "middle", mono=True, size=10)]
    mean_x = x0 + 18 + step * total / 255
    body += [line(mean_x, 290, mean_x, 276, arrow=True),
             text(mean_x, 304, "mean 9.73", "middle", size=11),
             text(x0 - 10, 268, "clocks", "end", size=10, fill=TEXT3),
             text(30, 326, "The most any element needs is 14 clocks, which is the bound 2m - 2.", size=11,
                  fill=TEXT3)]
    return svg("Clock counts of the binary extended Euclidean inverter over all 255 nonzero elements of GF(2^8)",
               338, body)


# The tower inverter ---------------------------------------------------------------------------------------

def tower_inverter() -> str:
    x = 0x27
    ah, al = x >> 4, x & 15
    if (tower_norm(x) != mulmod(LAMBDA, mulmod(ah, ah, P4), P4) ^ mulmod(ah ^ al, al, P4)
            or MUL16 != (16, 15)):
        raise SystemExit("the tower inverter data changed")
    body = [text(12, 154, "a", size=12), line(20, 150, 35, 150, arrow=True)]
    body += block(36, 80, 44, 140, "phi", size=15)
    body.append(text(58, 236, "13 XOR", "middle", size=10, fill=TEXT3))
    body += [line(80, 90, 181, 90, arrow=True), text(110, 84, g("a_h"), size=11),
             line(80, 210, 181, 210, arrow=True), text(110, 226, g("a_l"), size=11),
             dot(100, 90), wire([(100, 90), (100, 142), (123, 142)]),
             dot(100, 210), wire([(100, 210), (100, 158), (123, 158)])]
    body += xor_right(144, 150)
    body += [text(144, 124, g("a_h + a_l"), "middle", size=10, fill=TEXT3),
             line(164, 150, 181, 150, arrow=True)]
    body += block(182, 76, 56, 28, "lambda x^2", size=10)
    body.append(text(210, 66, "2 XOR", "middle", size=10, fill=TEXT3))
    body += block(182, 136, 56, 88, "×", size=16)
    body.append(text(210, 240, "16 AND, 15 XOR", "middle", size=10, fill=TEXT3))
    body += xor_right(290, 150)
    body += [wire([(238, 90), (252, 90), (252, 142), (269, 142)]),
             wire([(238, 180), (252, 180), (252, 158), (269, 158)]),
             line(310, 150, 341, 150, arrow=True), text(313, 144, g("Delta"), size=10)]
    body += block(342, 130, 68, 40, "invert")
    body.append(text(376, 122, "32 AND, 36 XOR", "middle", size=10, fill=TEXT3))
    body += [line(410, 150, 425, 150), dot(425, 150),
             wire([(425, 150), (425, 88), (449, 88)], arrow=True),
             wire([(425, 150), (425, 172), (449, 172)], arrow=True),
             text(430, 145, g("Delta^-1"), size=10)]
    body += block(450, 50, 48, 50, "×", size=16)
    body += block(450, 150, 48, 50, "×", size=16)
    body += [line(428, 62, 449, 62, arrow=True), text(424, 66, g("a_h"), "end", size=11),
             line(428, 188, 449, 188, arrow=True), text(424, 192, g("a_h + a_l"), "end", size=10),
             text(474, 216, "16 AND, 15 XOR each", "middle", size=10, fill=TEXT3)]
    body += [wire([(498, 75), (512, 75), (512, 110), (523, 110)], arrow=True),
             wire([(498, 175), (512, 175), (512, 140), (523, 140)], arrow=True)]
    body += [rect(524, 96, 56, 58, fill=BG2, width=1.5, rx=3),
             text(552, 121, g("A phi^-1"), "middle", size=12),
             text(552, 141, "+ 0x63", "middle", size=11),
             text(552, 170, "15 XOR", "middle", size=10, fill=TEXT3),
             line(580, 125, 598, 125, arrow=True), text(602, 129, "S(a)", size=12)]
    body += [text(30, 270, "Every line inside carries four bits. Inverter: 80 AND and 91 XOR gates.", size=11,
                  fill=TEXT3),
             text(30, 288, "With both matrices: 80 AND and 119 XOR, against 256 AND and 394 XOR for the direct "
                  "design.", size=11, fill=TEXT3)]
    return svg("The AES S-box through the tower GF((2^4)^2): the map phi, the GF(16) inverter, and the merged "
               "output matrix", 300, body)


CHARTS = {
    "fig-42-1-three-bases.svg": three_bases,
    "fig-42-2-normal-squaring.svg": normal_squaring,
    "fig-42-3-massey-omura.svg": massey_omura_figure,
    "fig-42-4-berlekamp-dual.svg": berlekamp_figure,
    "fig-42-5-itoh-tsujii-chain.svg": itoh_tsujii_chain,
    "fig-42-6-inversion-cost.svg": inversion_cost,
    "fig-42-7-euclid-clocks.svg": euclid_clocks,
    "fig-42-8-tower-inverter.svg": tower_inverter,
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
