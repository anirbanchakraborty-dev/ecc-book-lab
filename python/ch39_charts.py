"""Write the seven figures of chapter 39 of Error Correction Coding as SVG files.

    python3 python/ch39_charts.py
    python3 python/ch39_charts.py --out figures

Every value drawn comes from ch39_finite_field_fourier_transform.py: the
transform matrix of length 4 over GF(5), the forward and inverse transforms of
the error locator from the Chien search, the convolution theorem on two words
over GF(5), the cyclotomic cosets of 2 modulo 15, the spectrum of the
generator polynomial of the binary BCH code of length 15, the recursive
extension of four syndromes to a whole spectrum, and the multiplication counts
of the Good-Thomas transform. A figure is corrected by fixing that script and
running this one again, never by editing its output. Inside the hub that holds
both this repository and the book's website, the default output folder is the
site's figure folder for the book. In a clone of this repository alone it is a
folder named figures in the working directory. The SVG follows the book's
figure style sheet: real text in IBM Plex, colors from the page's tokens with
paper fallbacks, and no element that the site's figure check would refuse. Each
figure is also checked here for text that would overlap other text or run past
the edge.
"""

import argparse
import os
import re

from ch39_finite_field_fourier_transform import (G_BCH, LOG16, bits, chart_bch_spectrum, chart_convolution,
                                                 chart_costs, chart_cosets, chart_extension, chart_gf5,
                                                 chart_locator, poly_word)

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


def strip(x0: float, y: float, values: list, mark: set, first: int = 0, cw: float = 38,
          mark_stroke: str = GREEN) -> list:
    """A row of 4-bit cells with their positions above, the marked cells shaded."""
    body = []
    for k, v in enumerate(values):
        x = x0 + k * cw
        hit = k + first in mark
        body += [text(x + cw / 2, y - 6, str(k + first), "middle", mono=True, fill=TEXT3, size=10),
                 rect(x, y, cw, 26, fill=BG2 if hit else "none", stroke=mark_stroke if hit else TEXT3,
                      width=1.4 if hit else 0.8),
                 text(x + cw / 2, y + 17, bits(v, 4), "middle", mono=True, size=10,
                      weight_="600" if hit else "")]
    return body


# The transform matrix of length 4 over GF(5) --------------------------------------------------------

def gf5_transform_matrix() -> str:
    M, v, V = chart_gf5()
    if M[1] != [1, 2, 4, 3] or v != [1, 3, 0, 2] or V != [1, 3, 1, 4]:
        raise SystemExit("the GF(5) transform data changed")
    body = [text(W / 2, 24, "The transform of length 4 over GF(5) with omega = 2", "middle", size=13, weight_="600"),
            text(W / 2, 44, r("Row j of the matrix holds 2^ij mod 5, and the spectrum is the matrix times the word."),
                 "middle", fill=TEXT3, size=12)]
    x0, y0, cw, ch = 150, 92, 46, 34
    body.append(text(x0 + 2 * cw, 72, "position i", "middle", fill=TEXT3, size=11))
    for i in range(4):
        body.append(text(x0 + i * cw + cw / 2, 86, str(i), "middle", mono=True, fill=TEXT3, size=10))
    body.append(text(x0 - 46, y0 - 6, "row j", "middle", fill=TEXT3, size=11))
    for j in range(4):
        y = y0 + j * ch
        hit = j == 1
        if hit:
            body.append(rect(x0, y, 4 * cw, ch, fill=BG2, stroke=CYAN, width=1.6))
        body.append(text(x0 - 46, y + 22, str(j), "middle", mono=True, fill=TEXT3, size=11))
        for i in range(4):
            body += [rect(x0 + i * cw, y, cw, ch, stroke=TEXT3, width=0.6),
                     text(x0 + i * cw + cw / 2, y + 22, str(M[j][i]), "middle", mono=True, size=13,
                          weight_="600" if hit else "")]
    vx, Vx = 400, 510
    body += [text(368, y0 + 2 * ch + 5, "×", "middle", size=16),
             text(462, y0 + 2 * ch + 5, "=", "middle", size=16),
             text(vx + 20, 72, "word v", "middle", fill=TEXT3, size=11),
             text(Vx + 20, 72, "spectrum V", "middle", fill=TEXT3, size=11)]
    for k in range(4):
        y = y0 + k * ch
        hit = k == 1
        body += [rect(vx, y, 40, ch, stroke=TEXT3, width=0.6),
                 text(vx + 20, y + 22, str(v[k]), "middle", mono=True, size=13),
                 rect(Vx, y, 40, ch, fill=BG2 if hit else "none", stroke=CYAN if hit else TEXT3,
                      width=1.6 if hit else 0.6),
                 text(Vx + 20, y + 22, str(V[k]), "middle", mono=True, size=13, weight_="600" if hit else "")]
    terms = " + ".join(f"{v[i]}·{M[1][i]}" for i in range(4))
    total = sum(v[i] * M[1][i] for i in range(4))
    body += [text(W / 2, y0 + 4 * ch + 34, f"V1 = {terms} = {total}, which is {total % 5} modulo 5", "middle",
                  mono=True, size=12),
             text(W / 2, y0 + 4 * ch + 58, "Every entry is a power of 2, an element of order 4 in GF(5).", "middle",
                  fill=TEXT3, size=12)]
    return svg("The four by four matrix of powers of 2 modulo 5, multiplied by the word (1, 3, 0, 2) to give the"
               " spectrum (1, 3, 1, 4), with row 1 and the entry V1 = 3 picked out", y0 + 4 * ch + 76, body)


# The locator, transformed both ways ---------------------------------------------------------------------

def locator_batch_evaluation() -> str:
    fwd, inv = chart_locator()
    zf = [j for j in range(15) if fwd[j] == 0]
    zi = [i for i in range(15) if inv[i] == 0]
    if zf != [5, 12] or zi != [3, 10]:
        raise SystemExit("the locator transform data changed")
    x0 = 35
    body = [text(W / 2, 24, "A transform evaluates the locator at every power of alpha at once", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, r("Lambda(x) = 1 + alpha^12 x + alpha^13 x^2 from the Chien search, as 4-bit words"),
                 "middle", fill=TEXT3, size=12),
            text(x0, 78, r("Forward transform: entry j is Lambda(alpha^j)"), size=12, weight_="600")]
    body += strip(x0, 102, fwd, set(zf))
    for j in zf:
        body.append(text(x0 + j * 38 + 19, 146, r(f"root alpha^{j}"), "middle", fill=GREEN, size=11))
    body.append(text(x0, 184, r("Inverse transform: entry i is Lambda(alpha^-i)"), size=12, weight_="600"))
    body += strip(x0, 208, inv, set(zi))
    for i in zi:
        body.append(text(x0 + i * 38 + 19, 252, f"error at {i}", "middle", fill=GREEN, size=11))
    body.append(text(W / 2, 286, r("Zeros at 5 and 12 above, at 3 and 10 below, because alpha^-3 = alpha^12."),
                     "middle", fill=TEXT3, size=12))
    return svg("Two strips of fifteen 4-bit words: the forward transform of the locator, zero at positions 5 and 12,"
               " and its inverse transform, zero at positions 3 and 10, which are the error positions", 302, body)


# The convolution theorem on two words over GF(5) ---------------------------------------------------------

def convolution_theorem() -> str:
    f, g, c, F, G, C = chart_convolution()
    if c != [1, 0, 1, 0] or F != [3, 0, 4, 2] or G != [4, 3, 3, 0] or C != [2, 0, 2, 0]:
        raise SystemExit("the convolution data changed")

    def word(name: str, v: list) -> str:
        cells = []
        for x in v:
            cells.append(f'<tspan fill="{GREEN}" font-weight="600">0</tspan>' if x == 0 and name in "FGC" else str(x))
        return f"{name} = (" + ", ".join(cells) + ")"

    body = [text(W / 2, 24, "Convolution of words is multiplication of spectra", "middle", size=13, weight_="600"),
            text(W / 2, 44, "Two routes from f and g over GF(5), with n = 4 and omega = 2, reach the same C.", "middle",
                 fill=TEXT3, size=12)]
    lx, rx_, bw = 40, 390, 210
    ty, by_, bh = 70, 196, 64
    body += [rect(lx, ty, bw, bh, fill=BG2, rx=4), rect(rx_, ty, bw, bh, rx=4),
             rect(lx, by_, bw, bh, rx=4), rect(rx_, by_, bw, bh, fill=BG2, stroke=GREEN, width=1.4, rx=4),
             text(lx + bw / 2, ty + 27, word("f", f), "middle", mono=True, size=12),
             text(lx + bw / 2, ty + 49, word("g", g), "middle", mono=True, size=12),
             text(rx_ + bw / 2, ty + 38, word("c", c), "middle", mono=True, size=12),
             text(lx + bw / 2, by_ + 27, word("F", F), "middle", mono=True, size=12),
             text(lx + bw / 2, by_ + 49, word("G", G), "middle", mono=True, size=12),
             text(rx_ + bw / 2, by_ + 38, word("C", C), "middle", mono=True, size=12),
             line(lx + bw, ty + bh / 2, rx_ - 2, ty + bh / 2, width=1.4, arrow=True),
             text((lx + bw + rx_) / 2, ty + bh / 2 - 8, "cyclic convolution", "middle", size=11),
             text((lx + bw + rx_) / 2, ty + bh / 2 + 18, "16 products", "middle", fill=TEXT3, size=10),
             line(lx + bw, by_ + bh / 2, rx_ - 2, by_ + bh / 2, width=1.4, arrow=True),
             text((lx + bw + rx_) / 2, by_ + bh / 2 - 8, "multiply entries", "middle", size=11),
             text((lx + bw + rx_) / 2, by_ + bh / 2 + 18, "4 products", "middle", fill=TEXT3, size=10),
             line(lx + bw / 2, ty + bh, lx + bw / 2, by_ - 2, width=1.4, arrow=True),
             text(lx + bw / 2 + 8, (ty + bh + by_) / 2 + 4, "transform each", size=11),
             line(rx_ + bw / 2, ty + bh, rx_ + bw / 2, by_ - 2, width=1.4, arrow=True),
             text(rx_ + bw / 2 + 8, (ty + bh + by_) / 2 + 4, "transform", size=11),
             text(W / 2, 292, "F is zero at j = 1 and G at j = 3, so their product C is zero at both.",
                  "middle", fill=TEXT3, size=12)]
    return svg("A square of four boxes: f and g convolve cyclically to c, f and g transform to F and G, F and G"
               " multiply entry by entry to C, and c transforms to the same C = (2, 0, 2, 0)", 308, body)


# The cyclotomic cosets as conjugacy constraints ------------------------------------------------------------

def conjugacy_classes() -> str:
    cs = chart_cosets()
    if [len(c) for c in cs] != [1, 4, 4, 2, 4]:
        raise SystemExit("the coset data changed")
    field = {1: "GF(2)", 2: "GF(4)", 4: "GF(16)"}
    body = [text(W / 2, 24, "The spectrum of a binary word of length 15 is tied together in five classes",
                 "middle", size=13, weight_="600"),
            text(W / 2, 44, "Inside a class the component at 2j is the square of the component at j.",
                 "middle", fill=TEXT3, size=12),
            text(150, 78, "frequencies j, doubling modulo 15", "start", fill=TEXT3, size=11, weight_="600"),
            text(500, 78, "lies in", "middle", fill=TEXT3, size=11, weight_="600"),
            text(590, 78, "free bits", "middle", fill=TEXT3, size=11, weight_="600"),
            line(24, 86, 616, 86, stroke=TEXT3, width=0.8)]
    for k, c in enumerate(cs):
        y = 112 + k * 40
        lead = c[0] == 1
        body.append(text(70, y + 4, f"class of {c[0]}", "middle", size=12, weight_="600"))
        for m, j in enumerate(c):
            x = 150 + m * 66
            body += [rect(x, y - 13, 36, 26, fill=BG2 if lead else "none", stroke=CYAN if lead else "currentColor",
                          width=1.4 if lead else 1, rx=3),
                     text(x + 18, y + 5, str(j), "middle", mono=True, size=13)]
            if m + 1 < len(c):
                body.append(line(x + 36, y, x + 64, y, width=1.2, arrow=True))
        if len(c) > 1:
            xe = 150 + (len(c) - 1) * 66 + 36
            body.append(polyline([(xe, y + 6), (xe + 12, y + 6), (xe + 12, y + 18), (144, y + 18), (144, y + 6),
                                  (148, y + 6)], stroke=TEXT3, width=0.9))
        body += [text(500, y + 4, field[len(c)], "middle", mono=True, size=12),
                 text(590, y + 4, str(len(c)), "middle", mono=True, size=12, weight_="600")]
    body += [line(24, 316, 616, 316, stroke=TEXT3, width=0.8),
             text(500, 336, "total", "middle", fill=TEXT3, size=12),
             text(590, 336, "15", "middle", mono=True, size=12, weight_="600"),
             text(W / 2, 366, "One component per class fixes the rest of its class.", "middle", fill=TEXT3, size=12)]
    return svg("The fifteen frequencies modulo 15 in five classes under doubling, {0}, {1, 2, 4, 8}, {3, 6, 12, 9},"
               " {5, 10} and {7, 14, 13, 11}, with the field each component lies in and 1 + 4 + 4 + 2 + 4 = 15"
               " free bits", 382, body)


# The spectrum of the BCH generator polynomial -------------------------------------------------------------

def bch_codeword_spectrum() -> str:
    Gs = chart_bch_spectrum()
    zeros = [j for j in range(15) if Gs[j] == 0]
    g = poly_word(G_BCH, 15)
    if zeros != [1, 2, 3, 4, 6, 8, 9, 12] or [i for i in range(15) if g[i]] != [0, 4, 6, 7, 8]:
        raise SystemExit("the BCH spectrum data changed")
    x0, cw = 35, 38
    body = [text(W / 2, 24, "A codeword of the binary BCH code of length 15 in time and in frequency", "middle",
                 size=13, weight_="600"),
            text(W / 2, 44, r("The generator g(x) = x^8 + x^7 + x^6 + x^4 + 1 is itself a codeword."), "middle",
                 fill=TEXT3, size=12),
            text(x0, 78, "Time: the 15 bits of g, position i", size=12, weight_="600")]
    for i in range(15):
        x = x0 + i * cw
        body += [text(x + cw / 2, 96, str(i), "middle", mono=True, fill=TEXT3, size=10),
                 rect(x, 102, cw, 26, fill=BG2 if g[i] else "none", stroke="currentColor" if g[i] else TEXT3,
                      width=1.2 if g[i] else 0.8),
                 text(x + cw / 2, 119, str(g[i]), "middle", mono=True, size=11, weight_="600" if g[i] else "")]
    body.append(text(x0, 166, r("Frequency: g(alpha^j) as 4-bit words, position j"), size=12, weight_="600"))
    body += strip(x0, 190, Gs, set(zeros))
    body += [polyline([(x0 + cw + 2, 226), (x0 + cw + 2, 232), (x0 + 5 * cw - 2, 232), (x0 + 5 * cw - 2, 226)],
                      stroke=CYAN, width=1.4, arrow=False),
             text(x0 + 3 * cw, 250, "four zeros in a row: d at least 5", "middle", fill=CYAN, size=11, weight_="600"),
             text(x0 + 9 * cw + cw / 2, 250, "zeros at 6, 8, 9, 12 follow by squaring", "middle", fill=GREEN, size=11),
             text(W / 2, 284, "The spectrum is zero on the classes of 1 and 3. The other 7 free bits carry the message.",
                  "middle", fill=TEXT3, size=12)]
    return svg("The fifteen bits of the generator polynomial of the binary BCH code of length 15, ones at 0, 4, 6,"
               " 7 and 8, above its spectrum, zero at 1, 2, 3, 4, 6, 8, 9 and 12, with the run 1 to 4 bracketed",
               300, body)


# Recursive extension of four syndromes ----------------------------------------------------------------------

def recursive_extension() -> str:
    rows = chart_extension()
    E = [v for _, v, _ in rows]
    if [ename(x) for x in E[:5]] != ["alpha^12", "alpha^9", "alpha^7", "alpha^3", "alpha^10"] or E[14] != 0:
        raise SystemExit("the recursive extension data changed")
    x0, cw, y = 35, 38, 122
    body = [text(W / 2, 24, "Four syndromes and a locator of degree 2 give the whole spectrum", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, r("Errors at positions 3 and 10, locator Lambda(x) = 1 + alpha^12 x + alpha^13 x^2"),
                 "middle", fill=TEXT3, size=12)]
    for k, (j, v, known) in enumerate(rows):
        x = x0 + k * cw
        body += [text(x + cw / 2, y - 6, str(j), "middle", mono=True, fill=TEXT3, size=10),
                 rect(x, y, cw, 26, fill=BG2 if known else "none", stroke=CYAN if known else GREEN,
                      width=1.4 if known else 1),
                 text(x + cw / 2, y + 17, bits(v, 4), "middle", mono=True, size=10, weight_="600" if known else "")]
    c3, c4, c5 = (x0 + 2 * cw + cw / 2, x0 + 3 * cw + cw / 2, x0 + 4 * cw + cw / 2)
    body += [polyline([(c3, y - 18), (c3, y - 34), (c5 + 4, y - 34), (c5 + 4, y - 18)], width=1.2),
             text(c3 - 4, y - 40, r("times alpha^13"), "start", size=11),
             polyline([(c4, y + 26), (c4, y + 40), (c5, y + 40), (c5, y + 28)], width=1.2),
             text(c5 + 8, y + 44, r("times alpha^12"), "start", size=11),
             polyline([(x0 + 2, y + 56), (x0 + 2, y + 62), (x0 + 4 * cw - 2, y + 62), (x0 + 4 * cw - 2, y + 56)],
                      stroke=CYAN, width=1.4, arrow=False),
             text(x0 + 2 * cw, y + 80, "measured syndromes", "middle", fill=CYAN, size=11, weight_="600"),
             polyline([(x0 + 4 * cw + 2, y + 56), (x0 + 4 * cw + 2, y + 62), (x0 + 15 * cw - 2, y + 62),
                       (x0 + 15 * cw - 2, y + 56)], stroke=GREEN, width=1.4, arrow=False),
             text(x0 + 9.5 * cw, y + 80, "extended by the recursion", "middle", fill=GREEN, size=11, weight_="600"),
             text(W / 2, y + 116, r("E5 = alpha^12 E4 + alpha^13 E3 = alpha^15 + alpha^20 = 1 + alpha^5 = alpha^10"),
                  "middle", mono=True, size=11),
             text(W / 2, y + 140, "The inverse transform of the 15 components is the error word, with ones at 3 and 10.",
                  "middle", fill=TEXT3, size=12)]
    return svg("Fifteen spectrum components E1 to E15 as 4-bit words: the first four measured as syndromes, the"
               " other eleven computed one at a time from the two before by the locator's recursion", y + 156, body)


# Good-Thomas multiplication counts --------------------------------------------------------------------------

def good_thomas_savings() -> str:
    rows = chart_costs()
    if [(n, d, g) for n, _, d, g, _ in rows] != [(15, 225, 120), (63, 3969, 1008), (255, 65025, 6375),
                                                 (1023, 1046529, 46035)]:
        raise SystemExit("the Good-Thomas cost data changed")
    bx, bw = 200, 380
    body = [text(W / 2, 24, "Good-Thomas multiplications as a share of the direct transform", "middle", size=13,
                 weight_="600"),
            text(W / 2, 44, "A length n with coprime factors n1, ..., nk costs n(n1 + ... + nk) products against n²",
                 "middle", fill=TEXT3, size=12)]
    for t in range(5):
        x = bx + bw * t / 4
        body += [line(x, 70, x, 76, stroke=TEXT3, width=0.8),
                 text(x, 64, f"{25 * t}%", "middle", mono=True, fill=TEXT3, size=10)]
        body += [line(x, 84 + k * 58 + 4, x, 84 + k * 58 + 22, stroke=TEXT3, width=0.5, dash="2 2")
                 for k in range(len(rows))]
    for k, (n, factors, direct, gt, ratio) in enumerate(rows):
        y = 84 + k * 58
        body += [text(bx - 12, y + 16, f"n = {n}", "end", mono=True, size=12, weight_="600"),
                 text(bx - 12, y + 32, " × ".join(map(str, factors)), "end", mono=True, fill=TEXT3, size=11),
                 rect(bx, y + 4, bw, 18, stroke=TEXT3, width=0.8),
                 rect(bx, y + 4, bw * ratio, 18, fill=CYAN, stroke=CYAN, width=0.8),
                 text(bx, y + 40, f"{gt:,} of {direct:,} products, {100 * ratio:.1f}%", mono=True, size=11)]
    body.append(text(W / 2, 336, "Each output costs the sum of the factors in place of n products.",
                     "middle", fill=TEXT3, size=12))
    return svg("Four horizontal bars showing Good-Thomas multiplication counts as a percentage of n squared: 53.3%"
               " for n = 15, 25.4% for 63, 9.8% for 255 and 4.4% for 1023", 352, body)


CHARTS = {
    "fig-39-1-gf5-transform-matrix.svg": gf5_transform_matrix,
    "fig-39-2-locator-batch-evaluation.svg": locator_batch_evaluation,
    "fig-39-3-convolution-theorem.svg": convolution_theorem,
    "fig-39-4-conjugacy-classes.svg": conjugacy_classes,
    "fig-39-5-bch-codeword-spectrum.svg": bch_codeword_spectrum,
    "fig-39-6-recursive-extension.svg": recursive_extension,
    "fig-39-8-good-thomas-savings.svg": good_thomas_savings,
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
