"""Write the seven figures of chapter 47 of Error Correction Coding as SVG files.

    python3 python/ch47_charts.py
    python3 python/ch47_charts.py --out figures

Every value drawn comes from ch47_cyclic_codes_and_generator_polynomials.py:
the rotations of the 16 words of the (7,4) code, the wraparound of one shift,
the eight cyclic codes of length 7, the two shifted matrices, the long division
that encodes the message 1101, the check columns before and after two
coordinates change places, and the distances of the cyclic codes of length 15.
A figure is corrected by fixing that script and running this one again, never by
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

from ch47_cyclic_codes_and_generator_polynomials import (G7, bits, chart_fifteen, chart_orbits, chart_seven,
                                                         check_poly, degree, linear_codes_rows, multiples, poly,
                                                         reciprocal, rem, rotate, shifts, weight)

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
         width: float = 1, rx: float = 0, dash: str = "", opacity: float = 0) -> str:
    r_ = f' rx="{fmt(rx)}"' if rx else ""
    d = f' stroke-dasharray="{dash}"' if dash else ""
    o = f' fill-opacity="{opacity}"' if opacity and fill != "none" else ""
    return (f'<rect x="{fmt(x)}" y="{fmt(y)}" width="{fmt(w)}" height="{fmt(h)}"{r_} fill="{fill}"{o}'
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


def cell(x: float, y: float, w: float, h: float, value: str, color: str = "", fill: str = "none") -> list:
    """A box with a value in it, outlined and lettered in the accent when one is given."""
    return [rect(x, y, w, h, fill=fill, stroke=color or TEXT3, width=1.4 if color else 1),
            text(x + w / 2, y + h / 2 + 4.5, value, "middle", fill=color, mono=True, size=13,
                 weight_="600" if color else "")]


# The rotations of the sixteen words ------------------------------------------------------------------

def orbits() -> str:
    rows = chart_orbits()
    w, h = 700, 330
    body = [text(w / 2, 24, "The 16 words of the (7,4) code, in the rows that rotation runs through", "middle",
                 size=13, weight_="600"),
            text(w / 2, 44, "Each arrow moves a word one place to the left, and its leftmost bit returns on the right",
                 "middle", fill=TEXT3)]
    colors = [TEXT3, GREEN, CYAN, ORANGE]
    x0, step, bw, bh = 132, 80, 62, 26
    for i, (row, color) in enumerate(zip(rows, colors)):
        y = 70 + 64 * i
        ws = {weight(c) for c in row}
        if len(ws) != 1:
            raise SystemExit("a rotation changed a weight")
        n = len(row)
        body.append(text(14, y + 11, f"weight {ws.pop()}", fill=color, weight_="600"))
        body.append(text(14, y + 27, f"{n} word" + ("s" if n > 1 else ""), fill=TEXT3))
        for j, c in enumerate(row):
            x = x0 + step * j
            body.append(rect(x, y, bw, bh, fill=BG2, stroke=color, width=1.2, rx=3))
            body.append(text(x + bw / 2, y + 17.5, bits(c, 7), "middle", mono=True))
            if j + 1 < n:
                body.append(line(x + bw + 1, y + bh / 2, x + step - 3, y + bh / 2, arrow=True))
        last = x0 + step * (n - 1)
        if n == 1:
            body.append(wire([(x0 + bw, y + 8), (x0 + bw + 14, y + 8), (x0 + bw + 14, y + 19), (x0 + bw + 3, y + 19)],
                             arrow=True))
        else:
            body.append(wire([(last + bw / 2, y + bh), (last + bw / 2, y + bh + 13), (x0 + bw / 2, y + bh + 13),
                              (x0 + bw / 2, y + bh + 3)], arrow=True))
    return svg("The sixteen words of the cyclic (7,4) code grouped by rotation", h, body, w)


# One shift as one multiplication ---------------------------------------------------------------------

def shift_as_product() -> str:
    c = 0b1000101
    up, back = c << 1, rem(c << 1, 0b10000001)
    if back != rotate(c, 7) or poly(up) != "10001010":
        raise SystemExit("the shift data changed")
    x0, cw, ch = 206, 50, 32
    body = [text(W / 2, 24, "Multiplying by x moves every bit up one degree, and the top bit wraps around", "middle",
                 size=13, weight_="600")]
    for i in range(8):
        body.append(text(x0 + cw * i + cw / 2, 54, r(f"x^{7 - i}"), "middle", fill=TEXT3))
    y1, y2, y3 = 66, 134, 218
    for i in range(7):
        body += cell(x0 + cw * (i + 1), y1, cw, ch, bits(c, 7)[i], GREEN if i == 0 else "")
    for i in range(8):
        body += cell(x0 + cw * i, y2, cw, ch, bits(up, 8)[i], ORANGE if i == 0 else "")
    for i in range(7):
        body += cell(x0 + cw * (i + 1), y3, cw, ch, bits(back, 7)[i], ORANGE if i == 6 else "")
    body += [text(14, y1 + 14, "c(x)", weight_="600"), text(14, y1 + 30, "the word 1000101", fill=TEXT3),
             text(14, y2 + 14, "x c(x)", weight_="600"), text(14, y2 + 30, "degree 7 appears", fill=TEXT3),
             text(14, y3 + 14, r("x c(x) mod x^7 + 1"), weight_="600"),
             text(14, y3 + 30, "the word 0001011", fill=TEXT3),
             wire([(x0 + cw / 2, y2 + ch), (x0 + cw / 2, y2 + ch + 26), (x0 + cw * 7.5, y2 + ch + 26),
                   (x0 + cw * 7.5, y3 - 3)], arrow=True, stroke=ORANGE, width=1.4),
             text(x0 + cw * 4, y2 + ch + 18, r("x^7 is replaced by 1"), "middle", fill=ORANGE)]
    return svg("One cyclic shift written as a multiplication by x", 270, body)


# The eight cyclic codes of length 7 ------------------------------------------------------------------

def divisor_lattice() -> str:
    data = {g: (k, d) for g, k, d in chart_seven()}
    place = {0b1: (320, 78), 0b11: (120, 168), 0b1011: (320, 168), 0b1101: (520, 168),
             0b11101: (120, 268), 0b10111: (320, 268), 0b1111111: (520, 268), 0b10000001: (320, 358)}
    if set(place) != set(data):
        raise SystemExit("the divisors of x^7 + 1 changed")
    bw, bh = 142, 44
    body = [text(W / 2, 24, "The eight cyclic codes of length 7", "middle", size=13, weight_="600"),
            text(W / 2, 44, "A line joins a code to a larger one above it that contains it", "middle", fill=TEXT3)]
    for a, (xa, ya) in place.items():
        for b, (xb, yb) in place.items():
            if yb > ya and yb - ya < 110 and rem(b, a) == 0:
                if not set(multiples(b, 7) if degree(b) < 7 else [0]) <= set(multiples(a, 7)):
                    raise SystemExit("a containment failed")
                body.append(line(xa, ya + bh / 2, xb, yb - bh / 2, stroke=TEXT3))
    for g, (x, y) in place.items():
        k, d = data[g]
        color = GREEN if (k, d) == (4, 3) else ""
        body.append(rect(x - bw / 2, y - bh / 2, bw, bh, fill=BG2, stroke=color or "currentColor",
                         width=1.5 if color else 1, rx=3))
        body.append(text(x, y - 4, poly(g), "middle", mono=True, size=13, weight_="600", fill=color))
        body.append(text(x, y + 14, f"k = {k}, d = {d}" if k else "only the zero word", "middle", fill=TEXT3))
    return svg("The divisors of x^7 + 1 and the cyclic codes they generate", 396, body)


# The two matrices --------------------------------------------------------------------------------------

def matrix_bands() -> str:
    g, h = shifts(G7, 7), shifts(reciprocal(check_poly(G7, 7)), 7)
    if any(weight(a & b) % 2 for a in g for b in h):
        raise SystemExit("the matrices are not orthogonal")
    cw = 30
    body = []

    def grid(x0: float, rows: list, span_: int, color: str, title: str, names: list) -> None:
        body.append(text(x0 + 3.5 * cw, 26, title, "middle", size=13, weight_="600"))
        for i in range(7):
            body.append(text(x0 + cw * i + cw / 2, 50, r(f"x^{6 - i}"), "middle", fill=TEXT3, size=11))
        for j, row in enumerate(rows):
            y = 58 + cw * j
            for i, v in enumerate(bits(row, 7)):
                inside = j <= i < j + span_
                body.append(rect(x0 + cw * i, y, cw, cw, stroke=TEXT3, width=0.8,
                                 fill=color if inside else "none", opacity=0.16))
                body.append(text(x0 + cw * i + cw / 2, y + 19.5, v, "middle", mono=True, size=13,
                                 fill="" if inside else TEXT3, weight_="600" if inside else ""))
            body.append(text(x0 - 10, y + 19.5, r(names[j]), "end"))

    grid(92, g, 4, GREEN, "G, from g = 1011", ["x^3 g(x)", "x^2 g(x)", "x g(x)", "g(x)"])
    grid(416, h, 5, CYAN, "H, from h = 10111 reversed", ["x^2 h*(x)", "x h*(x)", "h*(x)"])
    body.append(text(W / 2, 200, "Every row of G meets every row of H in an even number of ones", "middle", fill=TEXT3))
    return svg("The generator matrix and the check matrix as shifted copies of two polynomials", 214, body)


# The division that encodes --------------------------------------------------------------------------------

def long_division() -> str:
    g, m = G7, 0b1101
    a = m << 3
    x0, cw, y0, rh = 250, 34, 104, 25
    body = [text(W / 2, 24, "Encoding the message 1101 with one division", "middle", size=13, weight_="600")]
    for i in range(7):
        body.append(text(x0 + cw * i + cw / 2, 50, r(f"x^{6 - i}"), "middle", fill=TEXT3, size=11))
    quotient = []

    def row(y: float, value: int, lo: int, hi: int, color: str = "") -> None:
        for i in range(lo, hi + 1):
            body.append(text(x0 + cw * i + cw / 2, y, bits(value, 7)[i], "middle", mono=True, size=14, fill=color))

    row(y0, a, 0, 6)
    body.append(text(x0 - 14, y0, r("x^3 m(x)"), "end"))
    y = y0
    for i in range(4):
        if degree(a) != 6 - i:
            raise SystemExit("a quotient bit is not 1")
        quotient.append(i)
        sub_ = g << (3 - i)
        y += rh
        row(y, sub_, i, i + 3, GREEN)
        body.append(text(x0 - 14, y, r(["x^3 g(x)", "x^2 g(x)", "x g(x)", "g(x)"][i]), "end", fill=GREEN))
        a ^= sub_
        body.append(line(x0 + cw * i + 4, y + 7, x0 + cw * (i + 4) - 4, y + 7, width=1))
        y += rh
        row(y, a, i + 1 if i < 3 else 4, 6, ORANGE if i == 3 else "")
    if a != 1:
        raise SystemExit("the remainder changed")
    for i in quotient:
        body.append(text(x0 + cw * (i + 3) + cw / 2, y0 - rh - 4, "1", "middle", mono=True, size=14, weight_="600"))
    body += [text(x0 - 14, y0 - rh - 4, "quotient", "end"),
             line(x0, y0 - rh + 6, x0 + 7 * cw, y0 - rh + 6, width=1.2),
             text(x0 - 14, y, "remainder", "end", fill=ORANGE)]
    y += 44
    word = bits((m << 3) | a, 7)
    for i, v in enumerate(word):
        body += cell(x0 + cw * i, y - 18, cw, 28, v, ORANGE if i > 3 else "", )
    body += [text(x0 - 14, y, "codeword", "end", weight_="600"),
             text(x0 + 2 * cw, y + 28, "message", "middle", fill=TEXT3),
             text(x0 + 5.5 * cw, y + 28, "check bits", "middle", fill=ORANGE)]
    return svg("The long division of 1101000 by 1011 and the codeword it produces", int(y + 44), body)


# Two coordinates change places ------------------------------------------------------------------------------

def coordinate_swap() -> str:
    before = [v & 7 for v in linear_codes_rows()] + [4, 2, 1]
    after = before[:2] + [before[3], before[2]] + before[4:]
    if after != [rem(1 << i, 0b1101) for i in range(6, -1, -1)]:
        raise SystemExit("the swapped columns are not the powers of x")
    x0, cw, ch = 170, 56, 28
    body = [text(W / 2, 24, "Exchanging two coordinates turns the code of Linear Codes into a cyclic one", "middle",
                 size=13, weight_="600")]
    y1, y2 = 62, 218

    def grid(y: float, cols: list) -> None:
        for i, c in enumerate(cols):
            color = ORANGE if i in (2, 3) else ""
            for j, v in enumerate(bits(c, 3)):
                body.append(rect(x0 + cw * i, y + ch * j, cw, ch, stroke=TEXT3, width=0.8,
                                 fill=ORANGE if color else "none", opacity=0.16))
                body.append(text(x0 + cw * i + cw / 2, y + ch * j + 19, v, "middle", mono=True, size=13))

    for i in range(7):
        body.append(text(x0 + cw * i + cw / 2, 52, r(f"x^{6 - i}"), "middle", fill=TEXT3))
        body.append(text(x0 + cw * i + cw / 2, y2 + 3 * ch + 18, r(f"x^{6 - i} mod p"), "middle", fill=TEXT3, size=10))
    grid(y1, before)
    grid(y2, after)
    a, b = x0 + 2.5 * cw, x0 + 3.5 * cw
    top, end = y1 + 3 * ch, y2 - 3
    body += [wire([(a - 8, top), (a - 8, top + 44), (b - 8, top + 44), (b - 8, end)], arrow=True, stroke=ORANGE, width=1.4),
             wire([(b + 8, top), (b + 8, top + 24), (a + 8, top + 24), (a + 8, end)], arrow=True, stroke=ORANGE, width=1.4),
             text(14, y1 + 40, "H of Linear Codes", weight_="600"), text(14, y1 + 56, "not cyclic", fill=TEXT3),
             text(14, y2 + 40, "after the exchange", weight_="600"),
             text(14, y2 + 56, "cyclic, p = 1101", fill=TEXT3)]
    return svg("The check matrix before and after two coordinates change places", 336, body)


# Dimension against distance ---------------------------------------------------------------------------------

def dimension_distance() -> str:
    pts: dict = {}
    for k, d in chart_fifteen():
        pts[(k, d)] = pts.get((k, d), 0) + 1
    if sum(pts.values()) != 31:
        raise SystemExit("the number of codes changed")
    left, right, top, bottom = 70, 616, 60, 330

    def px(k: float) -> float:
        return left + (right - left) * (k - 0.3) / 15.2

    def py(d: float) -> float:
        return bottom - (bottom - top) * d / 16

    body = [text(W / 2, 24, "The 31 cyclic codes of length 15 with a nonzero word", "middle", size=13, weight_="600"),
            text(W / 2, 44, "A number beside a point counts the codes that share it", "middle", fill=TEXT3)]
    for d in range(0, 17, 2):
        body.append(line(left, py(d), right, py(d), stroke=TEXT3, width=0.5 if d else 1.2, dash="3 3" if d else ""))
        body.append(text(left - 8, py(d) + 4, str(d), "end", mono=True, fill=TEXT3))
    body.append(line(left, top, left, bottom, stroke=TEXT3))
    for k in range(1, 16):
        body.append(text(px(k), bottom + 18, str(k), "middle", mono=True, fill=TEXT3))
    best = {k: max(d for q, d in pts if q == k) for k in range(1, 16)}
    for (k, d), n in sorted(pts.items()):
        color = GREEN if (k, d) == (11, 3) else ("currentColor" if best[k] == d else TEXT3)
        body.append(dot(px(k), py(d), color, 4.5 if best[k] == d else 3))
        if n > 1:
            body.append(text(px(k) + 8, py(d) - 5, str(n), mono=True, size=10, fill=TEXT3))
    body += [text(px(11), py(7) + 4, "two Hamming codes", "middle", fill=GREEN),
             line(px(11), py(7) + 9, px(11), py(3) - 9, stroke=GREEN, arrow=False),
             text((left + right) / 2, bottom + 40, "dimension k", "middle"),
             f'<text x="18" y="{fmt((top + bottom) / 2)}" text-anchor="middle" font-size="12" '
             f'transform="rotate(-90 18 {fmt((top + bottom) / 2)})">minimum distance d</text>']
    return svg("Dimension and minimum distance of the cyclic codes of length 15", 382, body)


CHARTS = {
    "fig-47-1-rotation-orbits.svg": orbits,
    "fig-47-2-shift-as-multiplication.svg": shift_as_product,
    "fig-47-3-cyclic-codes-of-length-7.svg": divisor_lattice,
    "fig-47-4-generator-and-check-matrices.svg": matrix_bands,
    "fig-47-5-encoding-by-division.svg": long_division,
    "fig-47-6-coordinate-exchange.svg": coordinate_swap,
    "fig-47-7-dimension-and-distance.svg": dimension_distance,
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
