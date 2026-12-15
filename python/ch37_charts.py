"""Write the seven figures of chapter 37 of Error Correction Coding as SVG files.

    python3 python/ch37_charts.py
    python3 python/ch37_charts.py --out figures

Every value drawn comes from ch37_minimal_polynomials_and_cyclotomic_cosets.py:
the products over the conjugates of alpha^3 in GF(16), the cyclotomic cosets
modulo 15 as rotations of 4-bit words, the number of cosets modulo 2^m - 1 for
m = 2 to 10, the factors of x^15 + 1 one coset at a time, the trace of every
element of GF(16), the cosets that the length-15 BCH code with t = 3 must take
as zeros, and the dimension of the binary BCH codes of lengths 31 and 63. A
figure is corrected by fixing that script and running this one again, never by
editing its output. Inside the hub that holds both this repository and the
book's website, the default output folder is the site's figure folder for the
book. In a clone of this repository alone it is a folder named figures in the
working directory. The SVG follows the book's figure style sheet: real text in
IBM Plex, colors from the page's tokens with paper fallbacks, and no element
that the site's figure check would refuse. Each figure is also checked here for
text that would overlap other text or run past the edge.
"""

import argparse
import os
import re
from math import gcd

from ch37_minimal_polynomials_and_cyclotomic_cosets import (BCH_T_RANGE, GF16, bch_generator, bits, chart_bch_dims,
                                                            chart_coset_counts, clmul, coset, cosets, deg2,
                                                            ext_from_roots, factors_of_xn, log_table, pbits, powmod,
                                                            rotate_left, trace)

W = 640
GREEN = "var(--green,#00614a)"
CYAN = "var(--cyan,#005f7a)"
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
    _TEXT_BOXES.append((x0, top, x0 + w, y + 0.25 * size, plain))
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


def line(x1: float, y1: float, x2: float, y2: float, stroke: str = "currentColor", width: float = 1,
         dash: str = "", arrow: bool = False) -> str:
    d = f' stroke-dasharray="{dash}"' if dash else ""
    a = ' marker-end="url(#ah)"' if arrow else ""
    return (f'<line x1="{fmt(x1)}" y1="{fmt(y1)}" x2="{fmt(x2)}" y2="{fmt(y2)}" stroke="{stroke}"'
            f' stroke-width="{width}"{d}{a}/>')


def polyline(points: list, stroke: str = "currentColor", width: float = 1.2, arrow: bool = True,
             dash: str = "") -> str:
    pts = " ".join(f"{fmt(x)},{fmt(y)}" for x, y in points)
    d = f' stroke-dasharray="{dash}"' if dash else ""
    a = ' marker-end="url(#ah)"' if arrow else ""
    return f'<polyline points="{pts}" fill="none" stroke="{stroke}" stroke-width="{width}"{d}{a}/>'


def rect(x: float, y: float, w: float, h: float, fill: str = "none", stroke: str = "currentColor",
         width: float = 1, rx: float = 0, dash: str = "") -> str:
    r = f' rx="{fmt(rx)}"' if rx else ""
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<rect x="{fmt(x)}" y="{fmt(y)}" width="{fmt(w)}" height="{fmt(h)}"{r} fill="{fill}"'
            f' stroke="{stroke}" stroke-width="{width}"{d}/>')


def circle(cx: float, cy: float, r: float, fill: str, stroke: str) -> str:
    return f'<circle cx="{fmt(cx)}" cy="{fmt(cy)}" r="{fmt(r)}" fill="{fill}" stroke="{stroke}" stroke-width="1.2"/>'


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
    """Pieces for a string in which ^ raises the run of characters after it, up to a space, comma, bracket or full stop."""
    out, i = [], 0
    for m in re.finditer(r"\^([^\s,).]+)", s):
        out.append((s[i:m.start()], False))
        out.append((m.group(1), True))
        i = m.end()
    out.append((s[i:], False))
    return [p for p in out if p[0]]


def r(s: str) -> str:
    return rich(sup(s))


def xpoly(word: int) -> str:
    """The polynomial in x that a binary word stands for, highest degree first, with ^ for powers."""
    terms = []
    for i in range(deg2(word), -1, -1):
        if word >> i & 1:
            terms.append(f"x^{i}" if i >= 2 else ("x" if i == 1 else "1"))
    return " + ".join(terms)


def ext_poly(P: list, log: dict) -> str:
    """A polynomial with coefficients in GF(16), written with alpha and ^ for powers."""
    terms = []
    for k in range(len(P) - 1, -1, -1):
        c = P[k]
        if c == 0:
            continue
        coef = "" if c == 1 else f"alpha^{log[c]}"
        mono = "" if k == 0 else ("x" if k == 1 else f"x^{k}")
        if k == 0 and c == 1:
            coef = "1"
        terms.append(coef + (" " if coef and mono else "") + mono)
    return " + ".join(terms)


# The conjugates of alpha^3 multiplied out ------------------------------------------

def orbit_tree() -> str:
    a = lambda k: powmod(2, k, GF16)
    log = log_table(GF16)
    leaves = [3, 12, 6, 9]
    quads = [ext_from_roots([a(i), a(j)], GF16) for i, j in [(3, 12), (6, 9)]]
    whole = ext_from_roots([a(k) for k in leaves], GF16)
    if [ext_poly(q, log) for q in quads] != ["x^2 + alpha^10 x + 1", "x^2 + alpha^5 x + 1"] or whole != [1] * 5:
        raise SystemExit("the products over the conjugates of alpha^3 changed")
    body = [text(W / 2, 24, r("Multiplying out the conjugates of alpha^3 in GF(16)"), "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, r("Modulo x^4 + x + 1. Squaring takes alpha^3 to alpha^6, alpha^12, alpha^9 and back."),
                 "middle", fill=TEXT3, size=12),
            text(W / 2, 62, "Each pair below is a root and its fourth power.", "middle", fill=TEXT3, size=12)]
    xs, bw, bh, ty = [100, 240, 400, 540], 110, 40, 84
    for cx, k in zip(xs, leaves):
        body += [rect(cx - bw / 2, ty, bw, bh, fill=BG2, width=1.2, rx=3),
                 text(cx, ty + 17, r(f"alpha^{k}"), "middle", size=12),
                 text(cx, ty + 33, bits(a(k), 4), "middle", mono=True, size=11)]
    mids = [170, 470]
    for j, mx in enumerate(mids):
        left, right = xs[2 * j], xs[2 * j + 1]
        body += [line(left, ty + bh, left, 150), line(right, ty + bh, right, 150), line(left, 150, right, 150),
                 line(mx, 150, mx, 177, arrow=True)]
    my, mw, mh = 180, 200, 48
    for mx, q in zip(mids, quads):
        body += [rect(mx - mw / 2, my, mw, mh, fill=BG2, width=1.2, rx=3),
                 text(mx, my + 21, r(ext_poly(q, log)), "middle", size=12),
                 text(mx, my + 39, "coefficients in GF(4)", "middle", fill=TEXT3, size=11)]
    body += [line(mids[0], my + mh, mids[0], 252), line(mids[1], my + mh, mids[1], 252),
             line(mids[0], 252, mids[1], 252), line(W / 2, 252, W / 2, 277, arrow=True)]
    ry, rw = 280, 240
    body += [rect(W / 2 - rw / 2, ry, rw, 48, fill=BG2, stroke=GREEN, width=2, rx=3),
             text(W / 2, ry + 21, r(ext_poly(whole, log)), "middle", size=12, weight_="600"),
             text(W / 2, ry + 39, "coefficients in GF(2)", "middle", fill=GREEN, size=11, weight_="600"),
             text(W / 2, 356, r("Sums: alpha^3 + alpha^12 = alpha^10 and alpha^6 + alpha^9 = alpha^5."), "middle",
                  fill=TEXT3, size=12),
             text(W / 2, 374, r("Products: each pair multiplies to alpha^15 = 1."), "middle", fill=TEXT3, size=12)]
    return svg("A tree that multiplies the four conjugates alpha^3, alpha^12, alpha^6 and alpha^9 of GF(16) in two"
               " pairs, giving x^2 + alpha^10 x + 1 and x^2 + alpha^5 x + 1 with coefficients in GF(4), whose"
               " product x^4 + x^3 + x^2 + x + 1 has coefficients 0 and 1 only", 392, body)


# The cosets modulo 15 as rotations ---------------------------------------------------

def coset_rotations() -> str:
    cs = cosets(15)
    if [len(c) for c in cs] != [1, 4, 4, 2, 4]:
        raise SystemExit("the cosets modulo 15 changed")
    for c in cs:
        for s in c:
            if rotate_left(s, 4) != 2 * s % 15:
                raise SystemExit("doubling modulo 15 is not a rotation")
    body = [text(W / 2, 24, "The cyclotomic cosets of 2 modulo 15 as rotations of 4-bit words", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, "Each box holds an exponent of alpha in GF(16), as a 4-bit word and in decimal.",
                 "middle", fill=TEXT3, size=12)]
    bw, bh, x0, pitch = 64, 36, 150, 112
    for i, c in enumerate(cs):
        y0 = 70 + i * 70
        body.append(text(24, y0 + 22, f"coset of {c[0]}", size=12))
        body.append(text(616, y0 + 22, f"size {len(c)}", "end", fill=TEXT3, size=12))
        centers = []
        for j, s in enumerate(c):
            x = x0 + j * pitch
            centers.append(x + bw / 2)
            body += [rect(x, y0, bw, bh, fill=BG2, width=1.2, rx=3),
                     text(x + bw / 2, y0 + 16, bits(s, 4), "middle", mono=True, size=12),
                     text(x + bw / 2, y0 + 31, str(s), "middle", mono=True, fill=TEXT3, size=11)]
            if j + 1 < len(c):
                body.append(line(x + bw + 2, y0 + bh / 2, x + pitch - 5, y0 + bh / 2, arrow=True))
        if len(c) > 1:
            body.append(polyline([(centers[-1], y0 + bh), (centers[-1], y0 + bh + 12), (centers[0], y0 + bh + 12),
                                  (centers[0], y0 + bh + 4)]))
        else:
            body.append(text(x0 + bw + 20, y0 + 22, "rotating 0000 gives 0000 again", fill=TEXT3, size=11))
    body += [text(W / 2, 430, "Doubling an exponent modulo 15 moves its four bits one place to the left,", "middle",
                  fill=TEXT3, size=12),
             text(W / 2, 448, "with the top bit wrapping round, so each coset is one cycle of rotations.", "middle",
                  fill=TEXT3, size=12)]
    return svg("The fifteen exponents of alpha in GF(16) written as 4-bit words and grouped into the five cosets"
               " modulo 15, of sizes 1, 4, 4, 2 and 4, each a cycle of left rotations", 466, body)


# How many cosets there are -------------------------------------------------------------

def coset_counts() -> str:
    data = chart_coset_counts()
    if [d[1] for d in data] != [2, 3, 5, 7, 13, 19, 35, 59, 107]:
        raise SystemExit("the coset counts changed")
    x0, x1, y_base, y_top = 90, 620, 330, 90
    body = [text(W / 2, 24, r("How many cyclotomic cosets 2 has modulo 2^m - 1"), "middle", size=13, weight_="600"),
            text(W / 2, 44, r("Each coset gives one irreducible factor of x^n + 1 over GF(2), where n = 2^m - 1."),
                 "middle", fill=TEXT3, size=12)]
    ticks = [0, 30, 60, 90, 120]
    for t in ticks:
        y = y_base - (y_base - y_top) * t / 120
        body.append(line(x0, y, x1, y, stroke=TEXT3, width=0.5 if t else 1, dash="3 3" if t else ""))
        body.append(text(x0 - 6, y + 4, str(t), "end", fill=TEXT3, mono=True, size=10))
    slot = (x1 - x0) / len(data)
    bw = 34
    for i, (m, total, full) in enumerate(data):
        mx = x0 + slot * (i + 0.5)
        hf = (y_base - y_top) * full / 120
        hs = (y_base - y_top) * (total - full) / 120
        body.append(rect(mx - bw / 2, y_base - hf, bw, hf, fill=GREEN, stroke=GREEN, width=1.2))
        body.append(rect(mx - bw / 2, y_base - hf - hs, bw, hs, fill=BG2, stroke="currentColor", width=1.2))
        body.append(text(mx, y_base - hf - hs - 6, str(total), "middle", mono=True, size=12, weight_="600"))
        body.append(text(mx, y_base + 18, str(m), "middle", mono=True, size=12))
    body += [rect(110, 66, 12, 12, fill=GREEN, stroke=GREEN, width=1.2),
             text(128, 76, "cosets of the full size m", size=11),
             rect(300, 66, 12, 12, fill=BG2, width=1.2),
             text(318, 76, "smaller cosets, including the coset of 0", size=11),
             text((x0 + x1) / 2, y_base + 40, "m", "middle", fill=TEXT3, size=12),
             text(40, (y_base + y_top) / 2, "cosets", "middle", fill=TEXT3, size=12)]
    return svg("Stacked bar chart of the number of cyclotomic cosets of 2 modulo 2^m - 1 for m from 2 to 10, rising"
               " from 2 to 107, split into cosets of full size m and smaller cosets, of which there are"
               " 1, 1, 2, 1, 4, 1, 5, 3 and 8", 384, body)


# x^15 + 1 one coset at a time -----------------------------------------------------------

def x15_factors() -> str:
    cs = cosets(15)
    fs = factors_of_xn(15, GF16)
    if [pbits(f) for f in fs] != ["11", "10011", "11111", "111", "11001"]:
        raise SystemExit("the factors of x^15 + 1 changed")
    body = [text(W / 2, 24, r("Factoring x^15 + 1 over GF(2) one cyclotomic coset at a time"), "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, r("Modulo x^4 + x + 1. The roots in each coset multiply out to one minimal polynomial."),
                 "middle", fill=TEXT3, size=12),
            text(24, 78, "conjugates", fill=TEXT3, size=11),
            text(390, 78, "minimal polynomial", fill=TEXT3, size=11),
            text(616, 78, "bits", "end", fill=TEXT3, size=11)]
    for i, (c, f) in enumerate(zip(cs, fs)):
        y = 88 + i * 54
        order = 15 // gcd(c[0], 15)
        prim = order == 15
        members = ", ".join(f"alpha^{s}" for s in c)
        body += [rect(24, y, 300, 42, fill=BG2, stroke=GREEN if prim else "currentColor", width=2 if prim else 1.2,
                      rx=3),
                 text(34, y + 15, f"coset of {c[0]}, order {order}", fill=GREEN if prim else TEXT3, size=11,
                      weight_="600" if prim else ""),
                 text(34, y + 34, r(members), size=12),
                 line(330, y + 21, 380, y + 21, arrow=True),
                 text(390, y + 26, r(xpoly(f)), size=12),
                 text(616, y + 26, pbits(f), "end", mono=True, size=12)]
    eq = "x^15 + 1 = " + "".join(f"({xpoly(f)})" for f in fs)
    body += [text(W / 2, 376, r(eq), "middle", size=12, weight_="600"),
             text(W / 2, 398, "The degrees 1, 4, 4, 2 and 4 add to 15, one root for each nonzero element.", "middle",
                  fill=TEXT3, size=12)]
    return svg("The five cyclotomic cosets modulo 15 of the exponents of alpha in GF(16), each mapped to its minimal"
               " polynomial x + 1, x^4 + x + 1, x^4 + x^3 + x^2 + x + 1, x^2 + x + 1 and x^4 + x^3 + 1, whose"
               " product is x^15 + 1", 416, body)


# The trace on GF(16) ---------------------------------------------------------------------

def trace_map() -> str:
    a = lambda k: powmod(2, k, GF16)
    groups = [("zero", [None])] + [("{" + ", ".join(str(s) for s in c) + "}", c) for c in cosets(15)]
    if sum(trace(v, GF16) for v in range(16)) != 8:
        raise SystemExit("the trace no longer takes the value 1 eight times")
    body = [text(W / 2, 24, "The trace of every element of GF(16), grouped by cyclotomic coset", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, r("Modulo x^4 + x + 1, Tr(a) = a + a^2 + a^4 + a^8. Columns hold zero and alpha^k."),
                 "middle", fill=TEXT3, size=12)]
    cw, gap, x = 32, 6, 84
    rows = [("k", 100), ("word", 124), ("Tr", 148)]
    for name, y in rows:
        body.append(text(24, y + 17, name, fill=TEXT3, size=12))
    for label, members in groups:
        width = cw * len(members)
        body += [line(x + 2, 88, x + width - 2, 88, stroke=TEXT3),
                 line(x + 2, 88, x + 2, 94, stroke=TEXT3), line(x + width - 2, 88, x + width - 2, 94, stroke=TEXT3),
                 text(x + width / 2, 80, label, "middle", fill=TEXT3, size=10)]
        for s in members:
            v = 0 if s is None else a(s)
            t = trace(v, GF16)
            body += [rect(x, 100, cw, 24, width=1),
                     text(x + cw / 2, 117, "-" if s is None else str(s), "middle", mono=True, size=11),
                     rect(x, 124, cw, 24, width=1),
                     text(x + cw / 2, 140, bits(v, 4), "middle", mono=True, size=10),
                     rect(x, 148, cw, 24, fill=BG2 if t else "none", stroke=GREEN if t else "currentColor",
                          width=2 if t else 1),
                     text(x + cw / 2, 165, str(t), "middle", mono=True, size=12, fill=GREEN if t else "",
                          weight_="600" if t else "")]
            x += cw
        x += gap
    if x - gap > 630:
        raise SystemExit("the trace strip is too wide")
    body += [text(W / 2, 204, "The trace is constant on each coset, because squaring permutes the terms of the sum.",
                  "middle", fill=TEXT3, size=12),
             text(W / 2, 222, "Eight elements have trace 0 and eight have trace 1.", "middle", fill=TEXT3, size=12),
             text(W / 2, 240, "Here the trace of the word c3 c2 c1 c0 is its leading bit c3.", "middle", fill=TEXT3,
                  size=12)]
    return svg("A strip of the sixteen elements of GF(16), zero and alpha^0 to alpha^14 grouped by cyclotomic coset,"
               " with each element's 4-bit word and trace; the cosets of 3 and 7 have trace 1 and the rest trace 0",
               258, body)


# The zeros of the length-15 BCH code with t = 3 ---------------------------------------------

def bch_zeros() -> str:
    n, t = 15, 3
    g = bch_generator(n, t, GF16)
    if pbits(g) != "10100110111":
        raise SystemExit("the BCH generator changed")
    targets = {1: 150, 3: 320, 5: 490}
    reps = {i: min(coset(i, n)) for i in range(1, 2 * t + 1)}
    body = [text(W / 2, 24, "The generator of the binary BCH code of length 15 with t = 3", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, r("It must vanish at alpha^1 to alpha^6. Each exponent lies in a cyclotomic coset mod 15."),
                 "middle", fill=TEXT3, size=12)]
    ex = [95, 185, 275, 365, 455, 545]
    ends = {1: (110, 140), 2: (150, 150), 3: (290, 140), 4: (190, 160), 5: (470, 140), 6: (350, 170)}
    seen = set()
    for i, cx in zip(range(1, 2 * t + 1), ex):
        new = reps[i] not in seen
        seen.add(reps[i])
        dash = "" if new else "3 3"
        body += [rect(cx - 25, 70, 50, 36, fill=BG2 if new else "none", stroke="currentColor" if new else TEXT3,
                      width=1.2, rx=3, dash=dash),
                 text(cx, 93, r(f"alpha^{i}"), "middle", size=11, fill="" if new else TEXT3)]
        tx, hy = ends[i]
        body.append(polyline([(cx, 106), (cx, hy), (tx, hy), (tx, 194)], stroke="currentColor" if new else TEXT3,
                             dash=dash))
    boxes = {1: "M1", 3: "M3", 5: "M5"}
    mins = {}
    by_rep = {min(cc): f for f, cc in zip(factors_of_xn(n, GF16), cosets(n))}
    for rep, cx in targets.items():
        c = coset(rep, n)
        mins[rep] = by_rep[rep]
        body += [rect(cx - 75, 198, 150, 48, fill=BG2, width=1.2, rx=3),
                 text(cx, 217, "coset {" + ", ".join(str(s) for s in c) + "}", "middle", size=12),
                 text(cx, 237, f"{boxes[rep]} = {pbits(mins[rep])}", "middle", mono=True, size=12),
                 line(cx, 246, cx, 289, arrow=True)]
    prod = 1
    for f in mins.values():
        prod = clmul(prod, f)
    if prod != g:
        raise SystemExit("the product of the three minimal polynomials is not the generator")
    body += [rect(75, 292, 490, 54, fill=BG2, stroke=GREEN, width=2, rx=3),
             text(W / 2, 313, f"g(x) = M1 M3 M5 = {pbits(g)}", "middle", mono=True, size=12, weight_="600"),
             text(W / 2, 334, r(f"{xpoly(g)}, degree {deg2(g)}, so k = 15 - {deg2(g)} = {n - deg2(g)}"), "middle",
                  size=12),
             rect(140, 366, 30, 14, fill=BG2, width=1.2, rx=2),
             text(178, 377, "an exponent that adds a new coset", size=11),
             rect(400, 366, 30, 14, stroke=TEXT3, width=1.2, rx=2, dash="3 3"),
             text(438, 377, "already a root", fill=TEXT3, size=11)]
    return svg("The exponents 1 to 6 sent to their cyclotomic cosets modulo 15: 1, 2 and 4 to the coset of 1, 3 and 6"
               " to the coset of 3, and 5 to the coset of 5, so the generator of the length-15 BCH code with t = 3 is"
               " M1 M3 M5 = x^10 + x^8 + x^5 + x^4 + x^2 + x + 1 and k = 5", 396, body)


# The dimension of binary BCH codes -----------------------------------------------------------

def bch_dimensions() -> str:
    dims = chart_bch_dims()
    if dims[63][:3] != [57, 51, 45] or dims[31][7] != 1:
        raise SystemExit("the BCH dimensions changed")
    x0, x1, y_base, y_top = 90, 600, 330, 90
    ts = list(BCH_T_RANGE)
    body = [text(W / 2, 24, "Dimension k of the binary BCH codes of lengths 31 and 63", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, "k is n minus the number of exponents in the cosets of 1 to 2t.", "middle", fill=TEXT3,
                 size=12),
            text(W / 2, 62, "A flat step is a t whose new exponents fall in cosets already taken.", "middle",
                 fill=TEXT3, size=12)]
    for tick in [0, 16, 32, 48, 64]:
        y = y_base - (y_base - y_top) * tick / 64
        body.append(line(x0, y, x1, y, stroke=TEXT3, width=0.5 if tick else 1, dash="3 3" if tick else ""))
        body.append(text(x0 - 6, y + 4, str(tick), "end", fill=TEXT3, mono=True, size=10))
    sx = lambda t: x0 + (x1 - x0) * (t - 0.5) / len(ts)
    sy = lambda k: y_base - (y_base - y_top) * k / 64
    for t in ts:
        body.append(text(sx(t), y_base + 18, str(t), "middle", mono=True, size=11))
    for n, color in [(63, GREEN), (31, CYAN)]:
        pts = []
        for t, k in zip(ts, dims[n]):
            if pts:
                pts.append((sx(t), pts[-1][1]))
            pts.append((sx(t), sy(k)))
        body.append(polyline(pts, stroke=color, width=1.5, arrow=False))
        body += [circle(sx(t), sy(k), 3, color, color) for t, k in zip(ts, dims[n])]
    body += [line(470, 96, 494, 96, stroke=GREEN, width=1.5), circle(482, 96, 3, GREEN, GREEN),
             text(502, 100, "n = 63", size=12),
             line(470, 116, 494, 116, stroke=CYAN, width=1.5), circle(482, 116, 3, CYAN, CYAN),
             text(502, 120, "n = 31", size=12),
             text((x0 + x1) / 2, y_base + 40, "designed number of errors t", "middle", fill=TEXT3, size=12),
             text(40, (y_base + y_top) / 2, "k", "middle", fill=TEXT3, size=12)]
    return svg("Step chart of the dimension k of the binary BCH codes of lengths 31 and 63 against t from 1 to 15,"
               " falling from 26 and 57 to 1 and 7, with flat steps where 2t adds no new coset", 380, body)


CHARTS = {
    "fig-37-1-orbit-product-tree.svg": orbit_tree,
    "fig-37-2-cosets-as-rotations.svg": coset_rotations,
    "fig-37-3-coset-counts.svg": coset_counts,
    "fig-37-4-x15-factorization.svg": x15_factors,
    "fig-37-5-gf16-trace-map.svg": trace_map,
    "fig-37-6-bch-zeros-lcm.svg": bch_zeros,
    "fig-37-7-bch-dimensions.svg": bch_dimensions,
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
