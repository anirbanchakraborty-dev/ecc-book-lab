"""Write the four computed figures of chapter 35 of Error Correction Coding as SVG files.

    python3 python/ch35_charts.py
    python3 python/ch35_charts.py --out figures

Every value drawn comes from the functions in ch35_constructing_galois_fields.py:
the powers of alpha in GF(8) with their words and polynomials, the addition and
multiplication tables of GF(4), the cycles that multiplication by alpha makes
on the nonzero words of GF(16) under the primitive modulus x^4 + x + 1 and the
non-primitive modulus x^4 + x^3 + x^2 + x + 1, and the powers of beta in GF(9).
A figure is corrected by fixing those functions and running this script again,
never by editing its output. Inside the hub that holds both this repository and
the book's website, the default output folder is the site's figure folder for
the book. In a clone of this repository alone it is a folder named figures in
the working directory. The SVG follows the book's figure style sheet: real text
in IBM Plex, colors from the page's tokens with paper fallbacks, and no element
that the site's figure check would refuse.
"""

import argparse
import math
import os

from ch35_constructing_galois_fields import (GF4, GF8, GF16, GF16_FLAT, bits, gf9_powers, mulmod, power_list,
                                             times_alpha, word9)

W = 640
GREEN = "var(--green,#00614a)"
RED = "var(--red,#a1211f)"
CYAN = "var(--cyan,#005f7a)"
ORANGE = "var(--orange,#8a4b00)"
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
         dash: str = "") -> str:
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<line x1="{fmt(x1)}" y1="{fmt(y1)}" x2="{fmt(x2)}" y2="{fmt(y2)}" stroke="{stroke}"'
            f' stroke-width="{width}"{d}/>')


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
    out, raised = [], False
    for s, up in pieces:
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


def power_pieces(name: str, k: int) -> list:
    return [(name, False), (str(k), True)]


def poly2_pieces(word: int, m: int, name: str = "alpha") -> list:
    """The polynomial in alpha that a binary word stands for, highest degree first."""
    terms = []
    for i in range(m - 1, -1, -1):
        if word >> i & 1:
            if i >= 2:
                terms.append([(name, False), (str(i), True)])
            else:
                terms.append([(name if i == 1 else "1", False)])
    out = []
    for n, t in enumerate(terms):
        if n:
            out.append((" + ", False))
        out += t
    return out or [("0", False)]


def poly3_text(u: int, name: str = "beta") -> str:
    """c1 beta + c0 for the GF(9) element c0 + 3 c1."""
    c0, c1 = u % 3, u // 3
    parts = []
    if c1:
        parts.append(name if c1 == 1 else f"2 {name}")
    if c0 or not parts:
        parts.append(str(c0))
    return " + ".join(parts)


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
    return (f'<path d="M{fmt(x0)} {fmt(y0)}A{fmt(r)} {fmt(r)} 0 0 1 {fmt(x1)} {fmt(y1)}" fill="none"'
            f' stroke="{stroke}" stroke-width="1.2" marker-end="url(#ah)"/>')


def ring(cx: float, cy: float, r: float, labels: list, bw: float, bh: float, start: float = -90) -> tuple:
    """Box positions for len(labels) nodes spaced evenly clockwise from the top, and the arrows between them."""
    n = len(labels)
    angles = [start + 360 * k / n for k in range(n)]
    boxes = [(cx + r * math.cos(math.radians(a)) - bw / 2, cy + r * math.sin(math.radians(a)) - bh / 2, bw, bh)
             for a in angles]
    arrows = [arc_arrow(cx, cy, r, angles[k], angles[(k + 1) % n], boxes[k], boxes[(k + 1) % n])
              for k in range(n)]
    return boxes, arrows, angles


# GF(8) as the powers of alpha --------------------------------------------------

def gf8_cycle() -> str:
    pw = power_list(2, GF8)
    cx, cy, r, bw, bh = 320, 285, 180, 124, 60
    boxes, arrows, _ = ring(cx, cy, r, pw, bw, bh)
    body = [text(W / 2, 24, "The seven nonzero elements of GF(8) as powers of alpha", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, rich([("Modulo x", False), ("3", True), (" + x + 1: each box holds a power of alpha,"
                                                                     " its word and its polynomial.", False)]),
                 "middle", fill=TEXT3, size=12)]
    body += arrows
    for k, (v, (x, y, w, h)) in enumerate(zip(pw, boxes)):
        mx = x + w / 2
        body += [rect(x, y, w, h, fill=BG2, width=1.5, rx=4),
                 text(mx, y + 20, rich(power_pieces("alpha", k)), "middle", size=13, weight_="600"),
                 text(mx, y + 37, bits(v, 3), "middle", mono=True, size=13),
                 text(mx, y + 53, rich(poly2_pieces(v, 3)), "middle", fill=TEXT3, size=11)]
    body += [text(cx, cy - 4, "each arrow", "middle", fill=TEXT3, size=12),
             text(cx, cy + 14, "multiplies by alpha", "middle", fill=TEXT3, size=12)]
    return svg("The seven nonzero elements of GF(8) built from x^3 + x + 1, arranged in a cycle of multiplication"
               " by alpha, each with its power, 3-bit word and polynomial", 496, body)


# The tables of GF(4) -----------------------------------------------------------

def gf4_tables() -> str:
    elems = [0, 1, 2, 3]
    body = [text(W / 2, 24, "Addition and multiplication in GF(4)", "middle", size=13, weight_="600"),
            text(W / 2, 44, rich([("Modulo x", False), ("2", True), (" + x + 1, with alpha the class of x. The"
                                                                     " marked entries are zeros and ones.", False)]),
                 "middle", fill=TEXT3, size=12)]
    cw, rh = 52, 28
    for idx, (name, op, mark, colour) in enumerate([
            ("addition: XOR of the words", lambda a, b: a ^ b, 0, CYAN),
            ("multiplication modulo the quadratic", lambda a, b: mulmod(a, b, GF4), 1, GREEN)]):
        x0, y0 = 50 + idx * 300, 84
        body.append(text(x0 + 2.5 * cw, y0 - 10, name, "middle", size=12, weight_="600"))
        body.append(rect(x0 + cw, y0, 4 * cw, rh, fill=BG2, stroke="none"))
        body.append(rect(x0, y0 + rh, cw, 4 * rh, fill=BG2, stroke="none"))
        body.append(text(x0 + cw / 2, y0 + 18, "+" if idx == 0 else "times", "middle", fill=TEXT3, size=11))
        for j, b in enumerate(elems):
            body.append(text(x0 + cw * (j + 1.5), y0 + 19, bits(b, 2), "middle", mono=True, size=13,
                             weight_="600"))
        for i, a in enumerate(elems):
            yy = y0 + rh * (i + 1)
            body.append(text(x0 + cw / 2, yy + 19, bits(a, 2), "middle", mono=True, size=13, weight_="600"))
            for j, b in enumerate(elems):
                v = op(a, b)
                hit = v == mark and (idx == 0 or (a and b))
                body.append(text(x0 + cw * (j + 1.5), yy + 19, bits(v, 2), "middle",
                                 fill=colour if hit else "", mono=True, size=13, weight_="600" if hit else ""))
        for k in range(6):
            body.append(line(x0, y0 + k * rh, x0 + 5 * cw, y0 + k * rh, width=1 if k in (0, 1, 5) else 0.5))
        for k in range(6):
            body.append(line(x0 + k * cw, y0, x0 + k * cw, y0 + 5 * rh, width=1 if k in (0, 1, 5) else 0.5))
    ky = 84 + 5 * rh + 30
    body.append(text(W / 2, ky, rich([("00 = 0,  01 = 1,  10 = alpha,  11 = alpha + 1 = alpha", False), ("2", True)]),
                     "middle", size=12))
    body += [text(50, ky + 30, "00", fill=CYAN, mono=True, size=13, weight_="600"),
             text(78, ky + 30, "down the diagonal of the sum table: every word is its own negative", size=12),
             text(50, ky + 52, "01", fill=GREEN, mono=True, size=13, weight_="600"),
             text(78, ky + 52, "once in each nonzero row of the product table: every nonzero word has an inverse",
                  size=12)]
    return svg("The addition and multiplication tables of GF(4) built from x^2 + x + 1, with the zero sums and"
               " the unit products marked", ky + 70, body)


# GF(16) under two moduli -------------------------------------------------------

def mul_alpha_cycles(p: int) -> list:
    """The cycles that multiplication by alpha makes on the nonzero words, each from its smallest word."""
    seen, cycles = set(), []
    for start in range(1, 1 << 4):
        if start in seen:
            continue
        cyc, v = [], start
        while v not in cyc:
            cyc.append(v)
            v = times_alpha(v, p)
        seen.update(cyc)
        cycles.append(cyc)
    return cycles


def gf16_two_moduli() -> str:
    big = mul_alpha_cycles(GF16)
    small = mul_alpha_cycles(GF16_FLAT)
    if [len(c) for c in big] != [15] or [len(c) for c in small] != [5, 5, 5]:
        raise SystemExit("the cycle lengths changed")
    body = [text(340, 24, "Multiplication by alpha on the 15 nonzero words of GF(16)", "middle", size=13,
                 weight_="600"),
            text(340, 44, "Under a primitive modulus one cycle reaches every word. Under the other it splits"
                 " into three.", "middle", fill=TEXT3, size=12)]
    bw, bh = 34, 18
    # Left: one cycle of 15, the powers of alpha in order.
    cx, cy, r = 180, 276, 134
    body += [text(cx, 78, rich([("modulo x", False), ("4", True), (" + x + 1", False)]), "middle", size=12,
                  weight_="600"),
             text(cx, 95, "alpha has order 15", "middle", fill=TEXT3, size=12)]
    boxes, arrows, angles = ring(cx, cy, r, big[0], bw, bh)
    body += arrows
    for k, (v, (x, y, w, h), a) in enumerate(zip(big[0], boxes, angles)):
        body += [rect(x, y, w, h, fill=BG2, width=1.2, rx=3),
                 text(x + w / 2, y + 13, bits(v, 4), "middle", mono=True, size=11)]
        lx = cx + (r + 28) * math.cos(math.radians(a))
        ly = cy + (r + 28) * math.sin(math.radians(a)) + 4
        body.append(text(lx, ly, str(k), "middle", fill=TEXT3, mono=True, size=10))
    # Right: three cycles of 5.
    body += [text(522, 78, rich([("modulo x", False), ("4", True), (" + x", False), ("3", True), (" + x", False),
                                 ("2", True), (" + x + 1", False)]), "middle", size=12, weight_="600"),
             text(522, 95, "alpha has order 5", "middle", fill=TEXT3, size=12)]
    centers = [(445, 190), (600, 190), (522, 345)]
    for (scx, scy), cyc in zip(centers, small):
        boxes, arrows, _ = ring(scx, scy, 54, cyc, bw, bh)
        body += arrows
        for v, (x, y, w, h) in zip(cyc, boxes):
            body += [rect(x, y, w, h, fill=BG2, width=1.2, rx=3),
                     text(x + w / 2, y + 13, bits(v, 4), "middle", mono=True, size=11)]
        body.append(text(scx, scy + 5, f"from {bits(cyc[0], 4)}", "middle", fill=TEXT3, size=10))
    body.append(text(180, 468, rich([("the small number beside a word is k in alpha", False), ("k", True)]),
                     "middle", fill=TEXT3, size=11))
    return svg("The nonzero words of GF(16) under multiplication by alpha: one cycle of 15 modulo x^4 + x + 1"
               " and three cycles of 5 modulo x^4 + x^3 + x^2 + x + 1", 484, body, w=680)


# GF(9) as the powers of beta ---------------------------------------------------

def gf9_cycle() -> str:
    pw = gf9_powers()
    if pw[4] != 2:
        raise SystemExit("beta^4 is no longer 2, so opposite boxes are no longer negatives")
    cx, cy, r, bw, bh = 320, 295, 200, 124, 60
    boxes, arrows, _ = ring(cx, cy, r, pw, bw, bh)
    body = [text(W / 2, 24, "The eight nonzero elements of GF(9) as powers of beta", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, rich([("Modulo x", False), ("2", True), (" + x + 2 over GF(3), with beta the class of x.", False)]),
                 "middle", fill=TEXT3, size=12)]
    body += arrows
    body += [text(cx, cy - 24, "each arrow multiplies by beta", "middle", fill=TEXT3, size=12),
             text(cx, cy, rich([("beta", False), ("4", True), (" = 2 = -1, so opposite", False)]), "middle",
                  fill=TEXT3, size=12),
             text(cx, cy + 20, "boxes are negatives", "middle", fill=TEXT3, size=12),
             text(cx, cy + 40, "of each other", "middle", fill=TEXT3, size=12)]
    for k, (v, (x, y, w, h)) in enumerate(zip(pw, boxes)):
        mx = x + w / 2
        body += [rect(x, y, w, h, fill=BG2, width=1.5, rx=4),
                 text(mx, y + 20, rich(power_pieces("beta", k)), "middle", size=13, weight_="600"),
                 text(mx, y + 37, word9(v), "middle", mono=True, size=13),
                 text(mx, y + 53, poly3_text(v), "middle", fill=TEXT3, size=11)]
    return svg("The eight nonzero elements of GF(9) built from x^2 + x + 2 over GF(3), arranged in a cycle of"
               " multiplication by beta, in which opposite elements are negatives of each other", 548, body)


CHARTS = {
    "fig-35-1-gf8-power-cycle.svg": gf8_cycle,
    "fig-35-2-gf4-tables.svg": gf4_tables,
    "fig-35-3-gf16-two-moduli.svg": gf16_two_moduli,
    "fig-35-4-gf9-power-cycle.svg": gf9_cycle,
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
