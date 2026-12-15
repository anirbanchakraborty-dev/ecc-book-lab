"""Write the seven figures of chapter 38 of Error Correction Coding as SVG files.

    python3 python/ch38_charts.py
    python3 python/ch38_charts.py --out figures

Every value drawn comes from ch38_irreducible_polynomials_and_root_finding.py:
the sixteen elements of GF(16) sorted by the factor of x^16 - x they are roots
of, the fraction n N(n) / 2^n of irreducible polynomials with its lower bound,
the repeated squares of x modulo the AES polynomial, the prime-divisor test on
two polynomials of degree 8, the fibers of a linearized polynomial on GF(16),
the registers of a Chien search, and the XOR network that solves y^2 + y = k
in GF(16). A figure is corrected by fixing that script and running this one
again, never by editing its output. Inside the hub that holds both this
repository and the book's website, the default output folder is the site's
figure folder for the book. In a clone of this repository alone it is a folder
named figures in the working directory. The SVG follows the book's figure style
sheet: real text in IBM Plex, colors from the page's tokens with paper
fallbacks, and no element that the site's figure check would refuse. Each
figure is also checked here for text that would overlap other text or run past
the edge.
"""

import argparse
import os
import re

from ch38_irreducible_polynomials_and_root_finding import (AES, GF16, LOG16, RS8, bits, chart_chien, chart_fraction,
                                                           chart_linearized, chart_primitivity, chart_quadratic,
                                                           chart_rabin_powers, chart_x16_factors, deg2,
                                                           solve_quadratic16, trace)

W = 640
GREEN = "var(--green,#00614a)"
CYAN = "var(--cyan,#005f7a)"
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
    r_ = f' rx="{fmt(rx)}"' if rx else ""
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<rect x="{fmt(x)}" y="{fmt(y)}" width="{fmt(w)}" height="{fmt(h)}"{r_} fill="{fill}"'
            f' stroke="{stroke}" stroke-width="{width}"{d}/>')


def circle(cx: float, cy: float, rad: float, fill: str, stroke: str) -> str:
    return (f'<circle cx="{fmt(cx)}" cy="{fmt(cy)}" r="{fmt(rad)}" fill="{fill}" stroke="{stroke}"'
            f' stroke-width="1.2"/>')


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


def ename(v: int) -> str:
    """An element of GF(16) as alpha to a power, with 1 and 0 written plainly."""
    if v == 0:
        return "0"
    return {0: "1", 1: "alpha"}.get(LOG16[v], f"alpha^{LOG16[v]}")


def xor_gate(cx: float, cy: float) -> list:
    """An ANSI distinctive-shape XOR gate 40 wide and 32 tall, output at cx + 20, inputs at cy - 8 and cy + 8."""
    left, h = cx - 20, 16
    body = (f'<path d="M{fmt(left)} {fmt(cy - h)}Q{fmt(left + 10)} {fmt(cy)} {fmt(left)} {fmt(cy + h)}'
            f'Q{fmt(left + 29)} {fmt(cy + h)} {fmt(cx + 20)} {fmt(cy)}Q{fmt(left + 29)} {fmt(cy - h)} '
            f'{fmt(left)} {fmt(cy - h)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')
    back = (f'<path d="M{fmt(left - 5)} {fmt(cy - h)}Q{fmt(left + 5)} {fmt(cy)} {fmt(left - 5)} {fmt(cy + h)}" '
            f'fill="none" stroke="currentColor" stroke-width="1.5"/>')
    return [body, back]


# The factors of x^16 - x ---------------------------------------------------------------

def x16_factors() -> str:
    data = chart_x16_factors()
    if [f for f, _ in data] != [0b10, 0b11, 0b111, 0b10011, 0b11001, 0b11111]:
        raise SystemExit("the factors of x^16 - x changed")
    notes = ["degree 1, the zero element", "degree 1, order 1", "degree 2, roots of order 3",
             "degree 4, roots of order 15", "degree 4, roots of order 15", "degree 4, roots of order 5"]
    body = [text(W / 2, 24, r("x^16 - x over GF(2): six factors and sixteen roots"), "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, r("Built from x^4 + x + 1. Each box is a root, as a power of alpha and a 4-bit word."),
                 "middle", fill=TEXT3, size=12)]
    bw, bh, x0, pitch = 80, 38, 240, 96
    for i, ((f, roots), note) in enumerate(zip(data, notes)):
        y0 = 66 + i * 52
        body.append(text(24, y0 + 17, r(xpoly(f)), size=12))
        body.append(text(24, y0 + 33, note, fill=TEXT3, size=11))
        fill = BG2 if deg2(f) == 4 and i < 5 else "none"
        for j, v in enumerate(roots):
            x = x0 + j * pitch
            body += [rect(x, y0, bw, bh, fill=fill, width=1.2, rx=3),
                     text(x + bw / 2, y0 + 16, r(ename(v)), "middle", size=12),
                     text(x + bw / 2, y0 + 31, bits(v, 4), "middle", mono=True, fill=TEXT3, size=11)]
    body += [text(W / 2, 392, "The degrees 1, 1, 2, 4, 4 and 4 add to 16, and every irreducible polynomial",
                  "middle", fill=TEXT3, size=12),
             text(W / 2, 410, "of degree 1, 2 or 4 appears once. The shaded rows are the two primitive quartics.",
                  "middle", fill=TEXT3, size=12)]
    return svg("The sixteen elements of GF(16) sorted into six rows by the irreducible factor of x^16 - x that"
               " they are roots of: x, x + 1, x^2 + x + 1 and three quartics, of degrees adding to 16", 426, body)


# The fraction of irreducible polynomials -------------------------------------------------

def irreducible_fraction() -> str:
    data = chart_fraction()
    if f"{data[9][1]:.3f}" != "0.967" or f"{data[15][1]:.4f}" != "0.9961":
        raise SystemExit("the irreducible fractions changed")
    x0, x1, y_base, y_top = 80, 610, 320, 90
    body = [text(W / 2, 24, "About one monic polynomial of degree n in n is irreducible", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, "n times the fraction of degree-n binary polynomials that are irreducible,", "middle",
                 fill=TEXT3, size=12),
            text(W / 2, 62, "against the lower bound that proves one exists in every degree.", "middle", fill=TEXT3,
                 size=12)]
    sx = lambda n: x0 + (x1 - x0) * (n - 0.5) / 16
    sy = lambda v: y_base - (y_base - y_top) * v
    for t in [0, 0.25, 0.5, 0.75, 1.0]:
        body.append(line(x0, sy(t), x1, sy(t), stroke=TEXT3, width=0.5 if t else 1, dash="3 3" if t else ""))
        body.append(text(x0 - 6, sy(t) + 4, f"{t:.2f}", "end", fill=TEXT3, mono=True, size=10))
    for n, _, _ in data:
        body.append(text(sx(n), y_base + 18, str(n), "middle", mono=True, size=11))
    bound = []
    for n, _, lb in data:
        if bound:
            bound.append((sx(n) - (sx(n) - sx(n - 1)) / 2, bound[-1][1]))
            bound.append((sx(n) - (sx(n) - sx(n - 1)) / 2, sy(lb)))
        bound.append((sx(n), sy(lb)))
    body.append(polyline(bound, stroke=CYAN, width=1.5, arrow=False, dash="3 3"))
    body.append(polyline([(sx(n), sy(v)) for n, v, _ in data], stroke=GREEN, width=1.5, arrow=False))
    body += [circle(sx(n), sy(v), 3, GREEN, GREEN) for n, v, _ in data]
    for n, label in [(1, "1"), (2, "0.5"), (10, "0.967"), (16, "0.996")]:
        v = data[n - 1][1]
        body.append(text(sx(n), sy(v) + 18 if n == 2 else sy(v) - (18 if n == 10 else 8), label, "middle", mono=True,
                         size=11))
    body += [line(330, 222, 354, 222, stroke=GREEN, width=1.5), circle(342, 222, 3, GREEN, GREEN),
             text(362, 226, r("n N(n) / 2^n, exact"), size=12),
             line(330, 244, 354, 244, stroke=CYAN, width=1.5, dash="3 3"),
             text(362, 248, "lower bound from the proof", size=12),
             text((x0 + x1) / 2, y_base + 40, "degree n", "middle", fill=TEXT3, size=12)]
    return svg("Dot chart of n times the fraction of monic binary polynomials of degree n that are irreducible, for n"
               " from 1 to 16, rising from 0.5 at n = 2 to 0.996 at n = 16, above a dashed lower bound", 376, body)


# Rabin's test by repeated squaring ---------------------------------------------------------

def rabin_powers() -> str:
    rows = chart_rabin_powers()
    if [bits(v, 8) for v in rows][3] != "00011011" or rows[8] != 2:
        raise SystemExit("the squares of x modulo the AES polynomial changed")
    body = [text(W / 2, 24, r("Squaring x eight times modulo f = x^8 + x^4 + x^3 + x + 1"), "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, "Each row is the square of the row above, reduced modulo f. A filled cell is a 1.",
                 "middle", fill=TEXT3, size=12)]
    cw, cx0, y00, pitch = 24, 110, 84, 26
    for j in range(8):
        body.append(text(cx0 + j * cw + cw / 2, y00 - 10, str(7 - j), "middle", mono=True, fill=TEXT3, size=10))
    body.append(text(cx0 + 8 * cw + 10, y00 - 10, "power of x", fill=TEXT3, size=10))
    for i, v in enumerate(rows):
        y0 = y00 + i * pitch
        body.append(text(24, y0 + 15, r(f"x^{2 ** i}") if i else "x", size=12))
        for j in range(8):
            bit = v >> (7 - j) & 1
            body.append(rect(cx0 + j * cw, y0, cw - 2, 20, fill=BG2 if bit else "none",
                             stroke="currentColor" if bit else TEXT3, width=1.2 if bit else 0.6))
            body.append(text(cx0 + j * cw + (cw - 2) / 2, y0 + 15, str(bit), "middle", mono=True,
                             fill="" if bit else TEXT3, size=11, weight_="600" if bit else ""))
        note = r(xpoly(v))
        if i == 8:
            body.append(rect(cx0 - 4, y0 - 3, 8 * cw + 4, 26, stroke=GREEN, width=1.5, rx=3))
            body.append(text(330, y0 + 15, r("x again, so f divides x^256 - x"), fill=GREEN, size=12))
        elif i == 4:
            body.append(rect(cx0 - 4, y0 - 3, 8 * cw + 4, 26, stroke=CYAN, width=1.5, rx=3))
            body.append(text(330, y0 + 15, note, fill=CYAN, size=12))
        else:
            body.append(text(330, y0 + 15, note, size=12))
    body += [text(W / 2, 336, r("Row x^16 gives x^16 + x = x^6 + x^4 + x^3 + x^2, and Euclid finds its gcd with f"
                                " is 1."), "middle", fill=TEXT3, size=12),
             text(W / 2, 354, "Both conditions of Rabin's test hold, so f is irreducible.", "middle", fill=TEXT3,
                  size=12)]
    return svg("Nine rows of 8-bit cells holding x to the powers 1, 2, 4, up to 256 modulo x^8 + x^4 + x^3 + x + 1,"
               " with the row for x^16 marked and the last row equal to x", 370, body)


# The prime-divisor test on two polynomials of degree 8 ----------------------------------------

def primitivity_test() -> str:
    data = chart_primitivity()
    if [v for _, v in data[AES]][1] != 1 or any(v == 1 for _, v in data[RS8]):
        raise SystemExit("the primitivity test values changed")
    body = [text(W / 2, 24, "The prime-divisor test on two irreducible polynomials of degree 8", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, "255 is 3 times 5 times 17, so x is raised to 255/3 = 85, 255/5 = 51 and 255/17 = 15.",
                 "middle", fill=TEXT3, size=12)]
    panels = [(20, AES, r("x^8 + x^4 + x^3 + x + 1"), "100011011", "x has order 51: not primitive", RED),
              (330, RS8, r("x^8 + x^4 + x^3 + x^2 + 1"), "100011101", "x has order 255: primitive", GREEN)]
    for px, f, name, word, verdict, color in panels:
        body += [rect(px, 64, 290, 196, stroke=TEXT3, width=1, rx=4),
                 text(px + 145, 88, name, "middle", size=12, weight_="600"),
                 text(px + 145, 106, word, "middle", mono=True, fill=TEXT3, size=11)]
        for k, (e, v) in enumerate(data[f]):
            y = 140 + k * 30
            hit = v == 1
            body += [text(px + 20, y, r(f"x^{e}"), size=12),
                     rect(px + 76, y - 15, 110, 22, fill=BG2 if hit else "none", stroke=RED if hit else TEXT3,
                          width=1.5 if hit else 0.8, rx=3),
                     text(px + 131, y, bits(v, 8), "middle", mono=True, size=12),
                     text(px + 200, y, "= 1" if hit else "not 1", fill=RED if hit else TEXT3, size=12)]
        body.append(text(px + 145, 240, verdict, "middle", fill=color, size=12, weight_="600"))
    body.append(text(W / 2, 286, "A single power equal to 1 is enough to show that x has a smaller order.",
                     "middle", fill=TEXT3, size=12))
    return svg("Two panels testing x to the powers 85, 51 and 15 modulo two degree-8 polynomials: for"
               " x^8 + x^4 + x^3 + x + 1 the power 51 gives 1, and for x^8 + x^4 + x^3 + x^2 + 1 none does", 304,
               body)


# The fibers of a linearized polynomial --------------------------------------------------------

def linearized_kernel() -> str:
    fib = chart_linearized()
    if [ename(v) for v, _ in fib] != ["0", "alpha^3", "alpha^10", "alpha^12"]:
        raise SystemExit("the fibers of L changed")
    body = [text(W / 2, 24, r("The fibers of L(y) = y^4 + alpha^10 y^2 + alpha^5 y on GF(16)"), "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, "Each column holds the four elements that L sends to the value at its head.", "middle",
                 fill=TEXT3, size=12)]
    pitch, bw, bh = 150, 96, 34
    for c, (v, elems) in enumerate(fib):
        cx = 95 + c * pitch
        color = GREEN if c == 0 else (CYAN if v and LOG16[v] == 10 else "")
        if color:
            body.append(rect(cx - bw / 2 - 10, 66, bw + 20, 4 * 42 + 40, stroke=color, width=1.5, rx=4))
        body.append(text(cx, 86, r(f"L(y) = {ename(v)}"), "middle", fill=color, size=12, weight_="600"))
        for k, y in enumerate(elems):
            y0 = 100 + k * 42
            body += [rect(cx - bw / 2, y0, bw, bh, fill=BG2 if c == 0 else "none", width=1.2, rx=3),
                     text(cx, y0 + 15, r(ename(y)), "middle", size=12),
                     text(cx, y0 + 29, bits(y, 4), "middle", mono=True, fill=TEXT3, size=11)]
    body += [text(95, 290, "the kernel, a subspace", "middle", fill=GREEN, size=11),
             text(395, 290, r("the solutions of L(y) = alpha^10"), "middle", fill=CYAN, size=11)]
    body += [text(W / 2, 318, r("Each column is the kernel shifted by one element: alpha^2 + kernel gives the third."), "middle", fill=TEXT3, size=12),
             text(W / 2, 336, "A value outside the four heads, such as alpha itself, has no solution at all.",
                  "middle", fill=TEXT3, size=12)]
    return svg("The sixteen elements of GF(16) in four columns of four, one column for each value that the"
               " linearized polynomial L takes: 0, alpha^3, alpha^10 and alpha^12, with the kernel first", 352, body)


# The Chien search ------------------------------------------------------------------------------

def chien_search() -> str:
    rows = chart_chien()
    if [i for i, _, _, s in rows if s == 0] != [3, 10]:
        raise SystemExit("the Chien search changed")
    body = [text(W / 2, 24, r("A Chien search for Lambda(x) = 1 + alpha^12 x + alpha^13 x^2"), "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, r("Each clock multiplies R1 by alpha^14 and R2 by alpha^13."), "middle", fill=TEXT3,
                 size=12)]
    cols = [(60, "i"), (170, "register R1"), (310, "register R2"), (450, "1 + R1 + R2"), (560, "verdict")]
    for x, head in cols:
        body.append(text(x, 74, head, "middle", fill=TEXT3, size=11, weight_="600"))
    body.append(line(24, 81, 616, 81, stroke=TEXT3, width=0.8))
    for k, (i, r1, r2, s) in enumerate(rows):
        y = 98 + k * 19
        if s == 0:
            body.append(rect(24, y - 14, 592, 19, fill=BG2, stroke=GREEN, width=1.2, rx=2))
        body += [text(60, y, str(i), "middle", mono=True, size=11),
                 text(150, y, bits(r1, 4), "middle", mono=True, size=11),
                 text(200, y, r(ename(r1)), "middle", fill=TEXT3, size=11),
                 text(290, y, bits(r2, 4), "middle", mono=True, size=11),
                 text(340, y, r(ename(r2)), "middle", fill=TEXT3, size=11),
                 text(450, y, bits(s, 4), "middle", mono=True, size=11, weight_="600" if s == 0 else "")]
        if s == 0:
            body.append(text(560, y, f"error at {i}", "middle", fill=GREEN, size=11, weight_="600"))
    body.append(text(W / 2, 98 + 15 * 19 + 14, r("The sum is Lambda(alpha^-i), zero exactly at the error positions 3 and 10."), "middle", fill=TEXT3,
                     size=12))
    return svg("A table of the two registers and their sum as a Chien search steps through positions 0 to 14, with"
               " the sum 1 + R1 + R2 equal to zero at positions 3 and 10", 98 + 15 * 19 + 30, body)


# The quadratic solver ---------------------------------------------------------------------------

def quadratic_solver() -> str:
    cols = chart_quadratic()
    if [bits(c, 4) for c in cols] != ["0110", "1010", "1000", "0000"]:
        raise SystemExit("the solver columns changed")
    body = [text(W / 2, 24, r("Solving y^2 + y = k in GF(16) with two XOR gates"), "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, "The bit k3 is the trace of k. When it is 1 there is no root, and otherwise the network",
                 "middle", fill=TEXT3, size=12),
            text(W / 2, 62, "gives the root whose last bit is 0. The other root is that word plus 1.", "middle",
                 fill=TEXT3, size=12)]
    ky = {3: 100, 2: 150, 1: 200, 0: 290}
    for b, y in ky.items():
        body.append(text(40, y + 4, f"k{b}", "end", mono=True, size=12))
    g1, g2 = (300, 175), (300, 265)
    body += xor_gate(*g1) + xor_gate(*g2)
    body += [line(48, 100, 470, 100, arrow=True),
             polyline([(48, 150), (240, 150), (240, 167), (283, 167)], arrow=False),
             polyline([(48, 200), (230, 200), (230, 183), (283, 183)], arrow=False),
             polyline([(200, 200), (200, 257), (283, 257)], arrow=False),
             polyline([(48, 290), (250, 290), (250, 273), (283, 273)], arrow=False),
             polyline([(180, 290), (180, 220), (470, 220)]),
             line(320, 175, 470, 175, arrow=True), line(320, 265, 470, 265, arrow=True),
             line(452, 310, 470, 310, arrow=True),
             circle(200, 200, 2.5, "currentColor", "currentColor"),
             circle(180, 290, 2.5, "currentColor", "currentColor"),
             text(446, 314, "0", "end", mono=True, size=12),
             text(480, 104, "flag: no root", fill=RED, size=12),
             text(480, 179, "y3 = k1 + k2", mono=True, size=12),
             text(480, 224, "y2 = k0", mono=True, size=12),
             text(480, 269, "y1 = k0 + k1", mono=True, size=12),
             text(480, 314, "y0 = 0", mono=True, size=12)]
    ks = [k for k in range(16) if trace(k, GF16) == 0]
    body += [text(24, 362, "k", mono=True, size=12), text(24, 382, "y", mono=True, size=12),
             text(24, 402, "y + 1", mono=True, size=12)]
    for j, k in enumerate(ks):
        x = 110 + j * 66
        y = solve_quadratic16(k)
        body += [text(x, 362, bits(k, 4), "middle", mono=True, size=12),
                 text(x, 382, bits(y, 4), "middle", mono=True, fill=GREEN, size=12),
                 text(x, 402, bits(y ^ 1, 4), "middle", mono=True, fill=TEXT3, size=12)]
    body.append(line(24, 342, 616, 342, stroke=TEXT3, width=0.6))
    return svg("A network of two XOR gates taking the bits k3 to k0 of k to the bits y3 to y0 of a root of"
               " y^2 + y = k, with k3 as the no-root flag, and a table of the eight inputs with trace 0", 418, body)


CHARTS = {
    "fig-38-1-x16-factors.svg": x16_factors,
    "fig-38-2-irreducible-fraction.svg": irreducible_fraction,
    "fig-38-3-rabin-powers.svg": rabin_powers,
    "fig-38-4-primitivity-test.svg": primitivity_test,
    "fig-38-5-linearized-kernel.svg": linearized_kernel,
    "fig-38-6-chien-search.svg": chien_search,
    "fig-38-7-quadratic-solver.svg": quadratic_solver,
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
