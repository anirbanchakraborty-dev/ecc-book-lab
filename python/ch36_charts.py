"""Write the six figures of chapter 36 of Error Correction Coding as SVG files.

    python3 python/ch36_charts.py
    python3 python/ch36_charts.py --out figures

Every value drawn comes from ch36_primitive_elements_and_field_structure.py:
the powers of 2 modulo 13 and their orders, the number of elements of each
order in GF(256), the orbits of squaring on GF(16) with the product of each
orbit, the share of primitive elements in GF(2^m) for m = 2 to 16, the
subfields of GF(4096) with their exponent steps, and the isomorphism between
the two fields of eight elements built from x^3 + x + 1 and x^3 + x^2 + 1. A
figure is corrected by fixing that script and running this one again, never by
editing its output. Inside the hub that holds both this repository and the
book's website, the default output folder is the site's figure folder for the
book. In a clone of this repository alone it is a folder named figures in the
working directory. The SVG follows the book's figure style sheet: real text in
IBM Plex, colors from the page's tokens with paper fallbacks, and no element
that the site's figure check would refuse.
"""

import argparse
import math
import os
from math import gcd

from ch36_primitive_elements_and_field_structure import (GF8_A, GF8_B, GF13_POWERS, GF16, GF16_ORBITS, GF256_DIVISORS,
                                                         GF4096, MERSENNE_M, SHARE_RANGE, as_bits, bits, deg2,
                                                         gf8_isomorphism_rows, gf256_order_counts, mulmod,
                                                         orbit_product, order_mod, phi, power_list, share_hundredths,
                                                         share_text)

W = 640
GREEN = "var(--green,#00614a)"
CYAN = "var(--cyan,#005f7a)"
TEXT3 = "var(--text-3,#5a5448)"
BG2 = "var(--bg-2,#f3eee3)"
MONO = "IBM Plex Mono, monospace"
ARROW = ('<defs><marker id="ah" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="5" markerHeight="5"'
         ' orient="auto"><path d="M0 0L10 5L0 10z" fill="currentColor"/></marker></defs>')


def fmt(v: float) -> str:
    return f"{v:.1f}".rstrip("0").rstrip(".")


def text(x: float, y: float, s: str, anchor: str = "start", fill: str = "", mono: bool = False,
         size: int = 0, weight_: str = "") -> str:
    attrs = [f'x="{fmt(x)}"', f'y="{fmt(y)}"']
    if anchor != "start":
        attrs.append(f'text-anchor="{anchor}"')
    if fill:
        attrs.append(f'fill="{fill}"')
    if mono:
        attrs.append(f'font-family="{MONO}"')
    if size:
        attrs.append(f'font-size="{size}"')
    if weight_:
        attrs.append(f'font-weight="{weight_}"')
    return f'<text {" ".join(attrs)}>{s}</text>'


def line(x1: float, y1: float, x2: float, y2: float, stroke: str = "currentColor", width: float = 1,
         dash: str = "", arrow: bool = False) -> str:
    d = f' stroke-dasharray="{dash}"' if dash else ""
    a = ' marker-end="url(#ah)"' if arrow else ""
    return (f'<line x1="{fmt(x1)}" y1="{fmt(y1)}" x2="{fmt(x2)}" y2="{fmt(y2)}" stroke="{stroke}"'
            f' stroke-width="{width}"{d}{a}/>')


def polyline(points: list, stroke: str = "currentColor", width: float = 1.2, arrow: bool = True) -> str:
    pts = " ".join(f"{fmt(x)},{fmt(y)}" for x, y in points)
    a = ' marker-end="url(#ah)"' if arrow else ""
    return f'<polyline points="{pts}" fill="none" stroke="{stroke}" stroke-width="{width}"{a}/>'


def rect(x: float, y: float, w: float, h: float, fill: str = "none", stroke: str = "currentColor",
         width: float = 1, rx: float = 0) -> str:
    r = f' rx="{fmt(rx)}"' if rx else ""
    return (f'<rect x="{fmt(x)}" y="{fmt(y)}" width="{fmt(w)}" height="{fmt(h)}"{r} fill="{fill}"'
            f' stroke="{stroke}" stroke-width="{width}"/>')


def svg(title: str, h: int, body: list, w: int = W) -> str:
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


def power_pieces(name: str, k) -> list:
    return [(name, False), (str(k), True)]


def xpoly_pieces(word: int) -> list:
    """The polynomial in x that a binary word stands for, highest degree first."""
    out = []
    for i in range(deg2(word), -1, -1):
        if word >> i & 1:
            if out:
                out.append((" + ", False))
            if i >= 2:
                out += [("x", False), (str(i), True)]
            else:
                out.append(("x" if i == 1 else "1", False))
    return out or [("0", False)]


def outside(px: float, py: float, box: tuple, margin: float) -> bool:
    x, y, w, h = box
    return px < x - margin or px > x + w + margin or py < y - margin or py > y + h + margin


def arc_arrow(cx: float, cy: float, r: float, a0: float, a1: float, box0: tuple, box1: tuple,
              stroke: str = "currentColor") -> str:
    """A clockwise arc of the circle from box0 to box1, clipped to leave both boxes clear."""
    if a1 < a0:
        a1 += 360
    t0 = a0
    while not outside(cx + r * math.cos(math.radians(t0)), cy + r * math.sin(math.radians(t0)), box0, 3):
        t0 += 0.1
    t1 = a1
    while not outside(cx + r * math.cos(math.radians(t1)), cy + r * math.sin(math.radians(t1)), box1, 4):
        t1 -= 0.1
    if t1 - t0 < 4:
        raise SystemExit(f"arc from {a0} to {a1} is too short to carry an arrow")
    x0, y0 = cx + r * math.cos(math.radians(t0)), cy + r * math.sin(math.radians(t0))
    x1, y1 = cx + r * math.cos(math.radians(t1)), cy + r * math.sin(math.radians(t1))
    large = 1 if t1 - t0 > 180 else 0
    return (f'<path d="M{fmt(x0)} {fmt(y0)}A{fmt(r)} {fmt(r)} 0 {large} 1 {fmt(x1)} {fmt(y1)}" fill="none"'
            f' stroke="{stroke}" stroke-width="1.2" marker-end="url(#ah)"/>')


def ring(cx: float, cy: float, r: float, n: int, bw: float, bh: float, start: float = -90) -> tuple:
    """Box positions for n nodes spaced evenly clockwise from start, and the arrows between them."""
    angles = [start + 360 * k / n for k in range(n)]
    boxes = [(cx + r * math.cos(math.radians(a)) - bw / 2, cy + r * math.sin(math.radians(a)) - bh / 2, bw, bh)
             for a in angles]
    arrows = [arc_arrow(cx, cy, r, angles[k], angles[(k + 1) % n], boxes[k], boxes[(k + 1) % n])
              for k in range(n)]
    return boxes, arrows


# The powers of 2 modulo 13 ------------------------------------------------------

def gf13_ring() -> str:
    pw = GF13_POWERS
    if sorted(pw) != list(range(1, 13)):
        raise SystemExit("2 is no longer a primitive element of GF(13)")
    cx, cy, r, bw, bh = 320, 300, 205, 78, 56
    boxes, arrows = ring(cx, cy, r, 12, bw, bh)
    body = [text(W / 2, 24, "The twelve nonzero elements of GF(13) as powers of 2", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, "Each box holds 2 to a power, its value modulo 13 and the order of that value.",
                 "middle", fill=TEXT3, size=12)]
    body += arrows
    for k, (v, (x, y, w, h)) in enumerate(zip(pw, boxes)):
        n = order_mod(v, 13)
        if n != 12 // gcd(k, 12):
            raise SystemExit("an order disagrees with 12 / gcd(k, 12)")
        prim = n == 12
        mx = x + w / 2
        body += [rect(x, y, w, h, fill=BG2, stroke=GREEN if prim else "currentColor", width=2 if prim else 1.2,
                      rx=4),
                 text(mx, y + 17, rich(power_pieces("2", k)), "middle", fill=TEXT3, size=11),
                 text(mx, y + 34, str(v), "middle", mono=True, size=14, weight_="600"),
                 text(mx, y + 49, f"order {n}", "middle", fill=GREEN if prim else TEXT3, size=10,
                      weight_="600" if prim else "")]
    body += [text(cx, cy - 30, "each arrow multiplies", "middle", fill=TEXT3, size=12),
             text(cx, cy - 12, "by 2 modulo 13", "middle", fill=TEXT3, size=12),
             text(cx, cy + 18, "order 12, the primitive", "middle", fill=GREEN, size=12, weight_="600"),
             text(cx, cy + 36, "elements, at k = 1, 5, 7, 11", "middle", fill=GREEN, size=12, weight_="600")]
    return svg("The twelve nonzero elements of GF(13) arranged in a cycle of multiplication by 2, each with its"
               " exponent, value and order, the four of order 12 outlined", 572, body)


# Elements of each order in GF(256) ------------------------------------------------

def bar_frame(body: list, x0: float, x1: float, y_base: float, y_top: float, ticks: list, unit: str) -> None:
    """Horizontal gridlines with labels at the given values, scaled so the last tick is at y_top."""
    top = ticks[-1]
    for t in ticks:
        y = y_base - (y_base - y_top) * t / top
        body.append(line(x0, y, x1, y, stroke=TEXT3, width=0.5 if t else 1, dash="3 3" if t else ""))
        body.append(text(x0 - 6, y + 4, f"{t}{unit}", "end", fill=TEXT3, mono=True, size=10))


def gf256_orders() -> str:
    divs = GF256_DIVISORS
    counts = gf256_order_counts()
    if counts != [phi(d) for d in divs] or sum(counts) != 255:
        raise SystemExit("the counts by order changed")
    x0, x1, y_base, y_top = 90, 620, 330, 90
    body = [text(W / 2, 24, "How many nonzero elements of GF(256) have each order", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, rich([("Modulo x", False), ("8", True), (" + x", False), ("4", True), (" + x", False),
                                  ("3", True), (" + x", False), ("2", True), (" + 1, for each divisor d of 255.",
                                                                              False)]),
                 "middle", fill=TEXT3, size=12),
            text(W / 2, 62, "The count for d is phi(d), and the eight counts add to 255.", "middle", fill=TEXT3,
                 size=12)]
    bar_frame(body, x0, x1, y_base, y_top, [0, 32, 64, 96, 128], "")
    slot = (x1 - x0) / len(divs)
    bw = 40
    for i, (d, c) in enumerate(zip(divs, counts)):
        mx = x0 + slot * (i + 0.5)
        h = (y_base - y_top) * c / 128
        prim = d == 255
        body += [rect(mx - bw / 2, y_base - h, bw, h, fill=GREEN if prim else BG2,
                      stroke=GREEN if prim else "currentColor", width=1.2),
                 text(mx, y_base - h - 6, str(c), "middle", mono=True, size=12, weight_="600"),
                 text(mx, y_base + 18, str(d), "middle", mono=True, size=12, weight_="600" if prim else "")]
    body += [text(x0 + slot * 7.5, y_base + 34, "primitive", "middle", fill=GREEN, size=11, weight_="600"),
             text((x0 + x1) / 2, y_base + 56, "order d", "middle", fill=TEXT3, size=12),
             text(40, (y_base + y_top) / 2, "elements", "middle", fill=TEXT3, size=12)]
    return svg("Bar chart of the number of nonzero elements of GF(256) of each order d dividing 255, rising from 1"
               " element of order 1 to 128 primitive elements of order 255", 400, body)


# The orbits of squaring on GF(16) -------------------------------------------------

def gf16_orbits() -> str:
    pw = power_list(2, GF16)
    prods = [as_bits(orbit_product(o, GF16, pw)) for o in GF16_ORBITS]
    for o in GF16_ORBITS:
        if sorted(o) != sorted({(2 * k) % 15 for k in o}):
            raise SystemExit("an orbit is not closed under doubling")
    body = [text(W / 2, 24, "Squaring moves the elements of GF(16) around closed loops", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, rich([("Modulo x", False), ("4", True), (" + x + 1. Squaring sends alpha", False),
                                  ("k", True), (" to alpha", False), ("2k", True),
                                  (", the exponent doubled modulo 15.", False)]),
                 "middle", fill=TEXT3, size=12)]
    bw, bh = 64, 36

    def boxed(x: float, y: float, k, word: int, green: bool) -> list:
        return [rect(x, y, bw, bh, fill=BG2, stroke=GREEN if green else "currentColor", width=2 if green else 1.2,
                     rx=3),
                text(x + bw / 2, y + 15, rich(power_pieces("alpha", k)) if k != "" else "zero", "middle", size=12),
                text(x + bw / 2, y + 30, bits(word, 4), "middle", mono=True, size=11)]

    def caption(cx: float, y: float, order: int, prod: str, green: bool) -> list:
        return [text(cx, y, f"order {order}", "middle", fill=GREEN if green else TEXT3, size=12,
                     weight_="600" if green else ""),
                text(cx, y + 17, rich([("product ", False)] + xpoly_pieces(int(prod, 2))), "middle", size=12)]

    # Top row: the three orbits of four.
    for (cx, idx) in [(112, 1), (320, 4), (528, 2)]:
        orbit = GF16_ORBITS[idx]
        green = 15 // gcd(orbit[0], 15) == 15
        boxes, arrows = ring(cx, 160, 62, len(orbit), bw, bh)
        body += arrows
        for k, (x, y, _, _) in zip(orbit, boxes):
            body += boxed(x, y, k, pw[k], green)
        body += caption(cx, 266, 15 // gcd(orbit[0], 15), prods[idx], green)
    # Bottom row: the orbit of two, then the two fixed elements.
    cx = 180
    orbit = GF16_ORBITS[3]
    boxes, arrows = ring(cx, 370, 58, 2, bw, bh, start=180)
    body += arrows
    for k, (x, y, _, _) in zip(orbit, boxes):
        body += boxed(x, y, k, pw[k], False)
    body += caption(cx, 452, 15 // gcd(orbit[0], 15), prods[3], False)
    fx = 400
    body += boxed(fx, 352, "", 0, False)
    body += boxed(fx + 96, 352, 0, pw[0], False)
    body.append(text(fx + 80, 412, "squaring fixes both", "middle", fill=TEXT3, size=12))
    body += [text(fx + 32, 452, "zero has", "middle", fill=TEXT3, size=12),
             text(fx + 32, 469, "no order", "middle", fill=TEXT3, size=12)]
    body += caption(fx + 128, 452, 1, prods[0], False)
    body.append(text(W / 2, 506, "Over each orbit, the product of (x - a) has coefficients 0 and 1 only.", "middle",
                     fill=TEXT3, size=12))
    return svg("The sixteen elements of GF(16) under squaring: the fifteen nonzero ones fall into orbits of sizes"
               " 4, 4, 4, 2 and 1 and zero is fixed, each orbit labelled with its order and the product of x minus"
               " its members", 524, body)


# The share of primitive elements ---------------------------------------------------

def primitive_share() -> str:
    ms = SHARE_RANGE
    shares = [share_hundredths(m) for m in ms]
    x0, x1, y_base, y_top = 90, 620, 330, 90
    body = [text(W / 2, 24, rich([("The share of nonzero elements of GF(2", False), ("m", True),
                                  (") that are primitive", False)]), "middle", size=13, weight_="600"),
            text(W / 2, 44, rich([("phi(2", False), ("m", True), (" - 1) / (2", False), ("m", True),
                                  (" - 1) as a percentage. When 2", False), ("m", True),
                                  (" - 1 is prime, every element", False)]),
                 "middle", fill=TEXT3, size=12),
            text(W / 2, 62, "except 0 and 1 is primitive, the largest share a field of that size can have.",
                 "middle", fill=TEXT3, size=12)]
    bar_frame(body, x0, x1, y_base, y_top, [0, 25, 50, 75, 100], "%")
    slot = (x1 - x0) / len(ms)
    bw = 24
    for i, (m, h100) in enumerate(zip(ms, shares)):
        mx = x0 + slot * (i + 0.5)
        h = (y_base - y_top) * h100 / 10000
        prime = m in MERSENNE_M
        body += [rect(mx - bw / 2, y_base - h, bw, h, fill=GREEN if prime else BG2,
                      stroke=GREEN if prime else "currentColor", width=1.2),
                 text(mx, y_base - h - 6, share_text(h100), "middle", mono=True, size=9),
                 text(mx, y_base + 18, str(m), "middle", mono=True, size=12, weight_="600" if prime else "")]
        if prime:
            body.append(text(mx, y_base + 32, "prime", "middle", fill=GREEN, size=9, weight_="600"))
    body += [text((x0 + x1) / 2, y_base + 54, "degree m", "middle", fill=TEXT3, size=12),
             text(40, (y_base + y_top) / 2, "share", "middle", fill=TEXT3, size=12)]
    return svg("Bar chart of the percentage of nonzero elements of GF(2^m) that are primitive for m from 2 to 16,"
               " with the bars for m = 2, 3, 5, 7 and 13, where 2^m - 1 is prime, labeled prime", 400, body)


# The subfields of GF(4096) ---------------------------------------------------------

def gf4096_lattice() -> str:
    m = deg2(GF4096)
    degrees = [d for d in range(1, m + 1) if m % d == 0]
    if degrees != [1, 2, 3, 4, 6, 12]:
        raise SystemExit("the subfield degrees changed")
    step = {d: ((1 << m) - 1) // ((1 << d) - 1) for d in degrees}
    pos = {12: (320, 84), 4: (200, 194), 6: (440, 194), 2: (200, 304), 3: (440, 304), 1: (320, 414)}
    bw, bh = 128, 54
    body = [text(W / 2, 24, "The subfields of GF(4096)", "middle", size=13, weight_="600"),
            text(W / 2, 44, "One subfield per divisor of 12. Arrows join each to the next larger ones holding it.",
                 "middle", fill=TEXT3, size=12)]
    top = {d: pos[d][1] for d in degrees}

    def anchor(d: int, dx: float, side: str) -> tuple:
        x, y = pos[d]
        return (x + dx, y - bh / 2 if side == "top" else y + bh / 2)

    paths = [
        [anchor(1, 0, "top"), (320, 372), (200, 372), anchor(2, 0, "bottom")],
        [anchor(1, 0, "top"), (320, 372), (440, 372), anchor(3, 0, "bottom")],
        [anchor(2, 0, "top"), anchor(4, 0, "bottom")],
        [anchor(3, 0, "top"), anchor(6, 0, "bottom")],
        [anchor(2, 40, "top"), (240, 250), (410, 250), anchor(6, -30, "bottom")],
        [anchor(4, 0, "top"), (200, 140), (290, 140), anchor(12, -30, "bottom")],
        [anchor(6, 0, "top"), (440, 140), (350, 140), anchor(12, 30, "bottom")],
    ]
    for p in paths:
        body.append(polyline(p))
    for d in degrees:
        x, y = pos[d]
        green = d == m
        body += [rect(x - bw / 2, y - bh / 2, bw, bh, fill=BG2, stroke=GREEN if green else "currentColor",
                      width=2 if green else 1.2, rx=4),
                 text(x, y - 9, f"GF({1 << d})", "middle", mono=True, size=13, weight_="600"),
                 text(x, y + 7, f"degree {d}", "middle", fill=TEXT3, size=11),
                 text(x, y + 22, rich([("alpha", False), (f"{step[d]}k" if step[d] > 1 else "k", True)]), "middle",
                      fill=TEXT3, size=11)]
    nonzero_small = ((1 << 4) - 1) + ((1 << 6) - 1) - ((1 << 2) - 1)
    body += [text(W / 2, 470, rich([("A box lists its nonzero elements as the powers alpha", False), ("sk", True),
                                    (" of a primitive alpha, with s = 4095 / (2", False), ("d", True),
                                    (" - 1).", False)]), "middle", fill=TEXT3, size=12),
             text(W / 2, 490, f"In all, {nonzero_small + 1} elements lie in a proper subfield, and the other"
                  f" {(1 << m) - 1 - nonzero_small} lie in none.", "middle", fill=TEXT3, size=12)]
    if top[12] - bh / 2 < 54:
        raise SystemExit("the top box runs into the subtitle")
    return svg("The six subfields of GF(4096), of degrees 1, 2, 3, 4, 6 and 12, joined by arrows from each subfield"
               " to each larger subfield that contains it directly", 506, body)


# Two fields of eight elements ---------------------------------------------------

def gf8_isomorphism() -> str:
    rows = gf8_isomorphism_rows()
    a_pw, b_pw = power_list(2, GF8_A), power_list(2, GF8_B)
    # The map must respect sums: alpha^3 = alpha + 1 in A, so beta^9 must be beta^3 + 1 in B.
    if b_pw[9 % 7] != b_pw[3] ^ 1 or a_pw[3] != a_pw[1] ^ 1:
        raise SystemExit("the image of the rule of A is not the rule it should be in B")
    if any(mulmod(b_pw[3 * k % 7], b_pw[3 * j % 7], GF8_B) != b_pw[3 * (k + j) % 7]
           for k in range(7) for j in range(7)):
        raise SystemExit("the map does not respect products")
    lx, rx, y0, rh = 190, 450, 118, 40
    body = [text(W / 2, 24, "Two fields of eight elements matched by alpha to beta cubed", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, rich([("Sending alpha", False), ("k", True), (" to beta", False), ("3k", True),
                                  (" keeps every sum and every product.", False)]),
                 "middle", fill=TEXT3, size=12),
            text(lx, 82, rich([("A, modulo x", False), ("3", True), (" + x + 1", False)]), "middle", size=12,
                 weight_="600"),
            text(rx, 82, rich([("B, modulo x", False), ("3", True), (" + x", False), ("2", True), (" + 1", False)]),
                 "middle", size=12, weight_="600")]
    bw, bh = 124, 30
    for i, (k, aw, j, bword) in enumerate(rows):
        y = y0 + i * rh
        green = k == 1
        stroke = GREEN if green else "currentColor"
        body += [rect(lx - bw / 2, y - bh / 2, bw, bh, fill=BG2, stroke=stroke, width=2 if green else 1.2, rx=3),
                 text(lx - 26, y + 5, rich(power_pieces("alpha", k)), "middle", size=12),
                 text(lx + 30, y + 5, bits(aw, 3), "middle", mono=True, size=12, weight_="600"),
                 rect(rx - bw / 2, y - bh / 2, bw, bh, fill=BG2, stroke=stroke, width=2 if green else 1.2, rx=3),
                 text(rx - 26, y + 5, rich(power_pieces("beta", j)), "middle", size=12),
                 text(rx + 30, y + 5, bits(bword, 3), "middle", mono=True, size=12, weight_="600"),
                 line(lx + bw / 2 + 4, y, rx - bw / 2 - 6, y, stroke=stroke, width=2 if green else 1.2, arrow=True)]
    yb = y0 + 7 * rh
    body += [text(W / 2, yb + 4, rich([("The outlined row is the choice: alpha goes to beta", False), ("3", True),
                                       (" = 101, a root of x", False), ("3", True), (" + x + 1 in B.", False)]),
                  "middle", fill=GREEN, size=12, weight_="600"),
             text(W / 2, yb + 26, rich([("Check a sum: alpha", False), ("3", True), (" = alpha + 1 in A, and its"
                                                                                   " image beta", False), ("2", True),
                                        (" = 100 = 101 + 001.", False)]), "middle", fill=TEXT3, size=12)]
    return svg("The seven nonzero elements of the field built from x^3 + x + 1 matched with those of the field built"
               " from x^3 + x^2 + 1 by sending alpha to the k to beta to the 3k", yb + 44, body)


CHARTS = {
    "fig-36-1-gf13-power-ring.svg": gf13_ring,
    "fig-36-2-gf256-order-counts.svg": gf256_orders,
    "fig-36-3-gf16-frobenius-cycles.svg": gf16_orbits,
    "fig-36-4-primitive-share.svg": primitive_share,
    "fig-36-5-gf4096-subfield-lattice.svg": gf4096_lattice,
    "fig-36-6-gf8-isomorphism.svg": gf8_isomorphism,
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
