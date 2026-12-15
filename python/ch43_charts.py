"""Write the seven figures of chapter 43 of Error Correction Coding as SVG files.

    python3 python/ch43_charts.py
    python3 python/ch43_charts.py --out figures

Every value drawn comes from ch43_gf_arithmetic_in_software_and_isas.py: the log and doubled antilog
tables of the RAID field, the split tables for 0x53, the two byte shuffles over a buffer of sixteen
bytes, the partial products of 0x53 by 0xCA summed with and without carries, the quadword selection of
PCLMULQDQ on the test vectors of Intel's white paper, the fold ladders for four field polynomials, and
the AES affine matrix applied by GF2P8AFFINEINVQB. The circuits are drawn with the distinctive-shape
gates of ANSI/IEEE Std 91-1984, a mod-2 adder is drawn as an XOR gate, a multiplexer as a trapezoid, and
a table or register as a row of boxes. A figure is corrected by fixing that script and running this one
again, never by editing its output. Inside the hub that holds both this repository and the book's
website, the default output folder is the site's figure folder for the book. In a clone of this
repository alone it is a folder named figures in the working directory. The SVG follows the book's
figure style sheet: real text in IBM Plex, colors from the page's tokens with paper fallbacks, and no
element that the site's figure check would refuse. Each figure is also checked here for text that would
overlap other text or run past the edge.
"""

import argparse
import os
import re

from ch43_gf_arithmetic_in_software_and_isas import (BUFFER, P_AES, P_RAID, XMM1, XMM2, affine, clmul,
                                                     columns_of, fold_count, inverse, log_tables, mulmod,
                                                     pclmulqdq, pshufb, qword_from_columns, split_tables)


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
    """Text in which ^ raises the run of digits after it, for powers such as g^254."""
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


def mux_down(cx: float, top: float) -> str:
    """A two-input multiplexer 100 wide at the top, 60 wide at the bottom and 30 tall, pointing down."""
    return (f'<path d="M{fmt(cx - 50)} {fmt(top)}H{fmt(cx + 50)}L{fmt(cx + 30)} {fmt(top + 30)}'
            f'H{fmt(cx - 30)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')


def cell(x: float, y: float, w: float, h: float, label: str, colour: str = "", size: int = 12) -> list:
    """A box of a table or register with its contents written inside, in green when it is the subject."""
    stroke, width_ = (GREEN, 1.5) if colour == GREEN else ("currentColor", 1)
    return [rect(x, y, w, h, fill=BG2, stroke=stroke, width=width_, rx=3),
            text(x + w / 2, y + h / 2 + size * 0.35, label, "middle", fill=colour, mono=True, size=size,
                 weight_="600" if colour == GREEN else "")]


def block(x: float, y: float, w: float, h: float, label: str, size: int = 12) -> list:
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3),
            text(x + w / 2, y + h / 2 + size * 0.35, label, "middle", size=size)]


# The doubled antilog table -------------------------------------------------------------------------------

def doubled_antilog() -> str:
    exp_, log_ = log_tables(P_RAID, 0x02)
    doubled = exp_ + exp_
    a, b = 0x53, 0xCA
    s = log_[a] + log_[b]
    if (log_[a], log_[b], s, len(doubled), doubled[s], doubled[s - 255], mulmod(a, b, P_RAID)) != \
            (206, 73, 279, 510, 0x8F, 0x8F, 0x8F):
        raise SystemExit("the doubled-antilog data changed")
    body = [*cell(32, 28, 60, 30, "0x53"), *cell(32, 88, 60, 30, "0xCA"),
            line(92, 43, 128, 43, arrow=True), line(92, 103, 128, 103, arrow=True),
            *block(130, 24, 90, 98, "LOG table"),
            line(220, 43, 298, 43, arrow=True), line(220, 103, 298, 103, arrow=True),
            text(259, 37, str(log_[a]), "middle", mono=True), text(259, 97, str(log_[b]), "middle", mono=True),
            *block(300, 24, 60, 98, "+", size=16),
            wire([(360, 73), (488, 73), (488, 198)], arrow=True, stroke=GREEN, width=1.5),
            text(424, 67, str(s), "middle", fill=GREEN, mono=True, weight_="600"),
            text(496, 140, "no reduction mod 255", size=11, fill=TEXT3)]
    slots = [0, 1, None, 24, None, 254, 255, 256, None, 279, None, 509]
    for k, idx in enumerate(slots):
        x = 32 + 48 * k
        if idx is None:
            body += [rect(x + 1, 200, 46, 32, rx=3, stroke=TEXT3, dash="3 3"),
                     text(x + 24, 220, "...", "middle", fill=TEXT3)]
            continue
        colour = GREEN if idx in (s - 255, s) else ""
        body += [*cell(x + 1, 200, 46, 32, hx(doubled[idx]), colour),
                 text(x + 24, 246, str(idx), "middle", fill=TEXT3, mono=True, size=10)]
    body += [wire([(34, 254), (34, 260), (318, 260), (318, 254)], stroke=TEXT3, width=1),
             wire([(322, 254), (322, 260), (606, 260), (606, 254)], stroke=TEXT3, width=1),
             text(176, 278, sup("first half: g^0 to g^254"), "middle", size=11, fill=TEXT3),
             text(464, 278, "second half: a copy of the first", "middle", size=11, fill=TEXT3)]
    return svg("Multiplying 0x53 by 0xCA through the LOG table and the doubled antilog table", 290, body)


# Split tables ------------------------------------------------------------------------------------------------

def split_tables_figure() -> str:
    lo, hi = split_tables(0x53, P_RAID)
    v = 0xCA
    if (lo[v & 15], hi[v >> 4], lo[v & 15] ^ hi[v >> 4], mulmod(0x53, v, P_RAID)) != (0x04, 0x8B, 0x8F, 0x8F):
        raise SystemExit("the split-table data changed")
    body = [text(14, 20, "split tables for 0x53 in the RAID field", weight_="600"),
            text(344, 26, "0xCA", "middle", mono=True),
            *cell(318, 32, 26, 26, "C"), *cell(344, 32, 26, 26, "A"),
            text(312, 49, "high nibble", "end", size=11, fill=TEXT3),
            text(376, 49, "low nibble", size=11, fill=TEXT3),
            line(357, 58, 357, 89, arrow=True),
            wire([(331, 58), (331, 72), (64, 72), (64, 222), (409, 222), (409, 199)], arrow=True),
            text(20, 108, "Lo", weight_="600"), text(20, 188, "Hi", weight_="600")]
    for k in range(16):
        x = 84 + 26 * k
        body += [*cell(x + 1, 90, 24, 28, hx(lo[k]), GREEN if k == (v & 15) else "", size=11),
                 *cell(x + 1, 170, 24, 28, hx(hi[k]), GREEN if k == (v >> 4) else "", size=11),
                 text(x + 13, 131, f"{k:X}", "middle", fill=TEXT3, mono=True, size=10),
                 text(x + 13, 163, f"{k:X}", "middle", fill=TEXT3, mono=True, size=10)]
    body += [wire([(501, 104), (536, 104), (536, 136), (559, 136)], stroke=GREEN, width=1.5),
             wire([(501, 184), (544, 184), (544, 152), (559, 152)], stroke=GREEN, width=1.5),
             text(518, 99, hx(lo[v & 15]), "middle", fill=GREEN, mono=True, weight_="600"),
             text(518, 179, hx(hi[v >> 4]), "middle", fill=GREEN, mono=True, weight_="600"),
             *xor_right(580, 144),
             line(600, 144, 628, 144, arrow=True, stroke=GREEN, width=1.5),
             text(612, 137, hx(lo[v & 15] ^ hi[v >> 4]), "middle", fill=GREEN, mono=True, size=13, weight_="600")]
    return svg("The split tables for 0x53, with the nibbles of 0xCA selecting 0x04 and 0x8B", 236, body)


# Byte shuffles over a buffer -------------------------------------------------------------------------------

def shuffle_lanes() -> str:
    lo, hi = split_tables(0x53, P_RAID)
    low = [b & 0x0F for b in BUFFER]
    high = [b >> 4 for b in BUFFER]
    a, b = pshufb(lo, low), pshufb(hi, high)
    prod = [p ^ q for p, q in zip(a, b)]
    if prod != [mulmod(0x53, x, P_RAID) for x in BUFFER] or BUFFER[1] != 0xCA or prod[1] != 0x8F:
        raise SystemExit("the shuffle data changed")
    rows = [("buffer byte", [hx(x) for x in BUFFER]), ("low nibble", [f"{x:X}" for x in low]),
            ("high nibble", [f"{x:X}" for x in high]), ("Lo lookup", [hx(x) for x in a]),
            ("Hi lookup", [hx(x) for x in b]), ("XOR, times 0x53", [hx(x) for x in prod])]
    body = [text(10, 32, "lane", size=11, fill=TEXT3),
            rect(164, 37, 30, 203, stroke=GREEN, width=1.5, rx=3)]
    for j in range(16):
        body.append(text(136 + 30 * j + 13, 32, str(j), "middle", fill=TEXT3, mono=True, size=9))
    for r, (label, vals) in enumerate(rows):
        y = 40 + 34 * r
        body.append(text(10, y + 17, label, size=11, weight_="600" if r == 5 else ""))
        for j, s in enumerate(vals):
            body += cell(136 + 30 * j, y, 26, 26, s, GREEN if j == 1 else "", size=11)
    return svg("Two byte shuffles multiplying a buffer of sixteen bytes by 0x53, lane by lane", 250, body)


# Carry-less and integer sums of the partial products ---------------------------------------------------------

def carryless_partials() -> str:
    a, b = 0x53, 0xCA
    shifts = [k for k in range(8) if (b >> k) & 1]
    parts = [a << k for k in shifts]
    x, s = clmul(a, b), a * b
    first = next(i for i in range(16) if (x >> i) & 1 != (s >> i) & 1)
    col7 = sum((p >> 7) & 1 for p in parts)
    if (shifts, x, s, first, col7) != ([1, 3, 6, 7], 0x3F7E, 0x417E, 9, 4):
        raise SystemExit("the partial-product data changed")
    left, right = 96, 376

    def cx(x0: int, bit: int) -> int:
        return x0 + 16 * (14 - bit) + 8

    body = [text(216, 26, "XOR of each column", "middle", weight_="600"),
            text(496, 26, "integer sum with carries", "middle", weight_="600"),
            text(14, 50, "0x53 shifted", size=11, fill=TEXT3),
            rect(cx(right, 7) - 8, 58, 16, 80, stroke=ORANGE, dash="3 3", rx=3),
            rect(cx(left, 9) - 8, 149, 16, 19, stroke=ORANGE, dash="3 3", rx=3),
            rect(cx(right, 9) - 8, 149, 16, 19, stroke=ORANGE, dash="3 3", rx=3)]
    for x0 in (left, right):
        for bit in range(15):
            body.append(text(cx(x0, bit), 50, str(bit), "middle", fill=TEXT3, mono=True, size=9))
        body.append(line(x0, 142, x0 + 240, 142))
    for r, (k, p) in enumerate(zip(shifts, parts)):
        y = 72 + 20 * r
        body.append(text(14, y, f"shift {k}", size=11))
        for x0 in (left, right):
            for bit in range(k + 7):
                one = (p >> bit) & 1
                body.append(text(cx(x0, bit), y, str(one), "middle", fill="" if one else TEXT3, mono=True))
    for bit in range(15):
        body += [text(cx(left, bit), 163, str((x >> bit) & 1), "middle", fill=GREEN, mono=True, weight_="600"),
                 text(cx(right, bit), 163, str((s >> bit) & 1), "middle", fill=ORANGE, mono=True, weight_="600")]
    body += [text(216, 186, f"= 0x{x:04X}", "middle", fill=GREEN, mono=True, weight_="600"),
             text(496, 186, f"= 0x{s:04X} = {s}", "middle", fill=ORANGE, mono=True, weight_="600"),
             text(320, 210, "Column 7 holds four ones, and their sum, 4, carries into bit 9.", "middle", size=11,
                  fill=TEXT3),
             text(320, 226, f"Bits 0 to {first - 1} agree, and bit {first} is the first that differs.", "middle",
                  size=11, fill=TEXT3)]
    return svg("The four partial products of 0x53 by 0xCA, combined by XOR and by integer addition", 238, body)


# PCLMULQDQ selecting quadwords --------------------------------------------------------------------------------

def pclmulqdq_select() -> str:
    m = (1 << 64) - 1
    imm8 = 0x10
    q1 = [(XMM1 >> 64) & m, XMM1 & m]
    q2 = [(XMM2 >> 64) & m, XMM2 & m]
    r = pclmulqdq(XMM1, XMM2, imm8)
    if r != clmul(q1[1], q2[0]) or f"{r:032x}" != "1bd17c8d556ab5a17fa540ac2a281315":
        raise SystemExit("the PCLMULQDQ data changed")
    body = [text(20, 20, "PCLMULQDQ xmm1, xmm2, imm8 = 0x10", weight_="600"),
            text(40, 44, "xmm1", weight_="600"), text(340, 44, "xmm2", weight_="600")]
    for x0, qs in ((40, q1), (340, q2)):
        for i, (q, sub) in enumerate(zip(qs, ("high, bits 127 to 64", "low, bits 63 to 0"))):
            body += [rect(x0 + 130 * i, 50, 130, 40, fill=BG2, width=1.5, rx=3),
                     text(x0 + 130 * i + 65, 68, f"{q:016x}", "middle", mono=True, size=11),
                     text(x0 + 130 * i + 65, 83, sub, "middle", size=9, fill=TEXT3)]
    body += [mux_down(170, 118), mux_down(470, 118),
             wire([(105, 90), (105, 104), (140, 104), (140, 117)], arrow=True),
             wire([(235, 90), (235, 104), (200, 104), (200, 117)], arrow=True, stroke=GREEN, width=1.5),
             wire([(405, 90), (405, 104), (440, 104), (440, 117)], arrow=True, stroke=GREEN, width=1.5),
             wire([(535, 90), (535, 104), (500, 104), (500, 117)], arrow=True),
             text(140, 131, "1", "middle", size=9), text(200, 131, "0", "middle", size=9),
             text(440, 131, "1", "middle", size=9), text(500, 131, "0", "middle", size=9),
             line(30, 133, 129, 133, arrow=True), text(30, 127, f"imm8 bit 0 = {imm8 & 1}", size=11),
             line(612, 133, 511, 133, arrow=True),
             text(612, 127, f"imm8 bit 4 = {imm8 >> 4 & 1}", "end", size=11),
             wire([(170, 148), (170, 166), (290, 166), (290, 183)], arrow=True, stroke=GREEN, width=1.5),
             wire([(470, 148), (470, 166), (350, 166), (350, 183)], arrow=True, stroke=GREEN, width=1.5),
             text(230, 161, f"{q1[1]:016x}", "middle", fill=GREEN, mono=True, size=10),
             text(410, 161, f"{q2[0]:016x}", "middle", fill=GREEN, mono=True, size=10),
             *block(250, 184, 140, 36, "carry-less multiply", size=11),
             line(320, 220, 320, 243, arrow=True, stroke=GREEN, width=1.5),
             rect(150, 244, 340, 34, fill=BG2, stroke=GREEN, width=1.5, rx=3),
             text(320, 265, f"{r:032x}", "middle", fill=GREEN, mono=True, weight_="600"),
             text(144, 265, "xmm1, 128 bits", "end", size=11, fill=TEXT3)]
    return svg("PCLMULQDQ with imm8 = 0x10 selecting the low quadword of xmm1 and the high quadword of xmm2",
               292, body)


# Fold ladders ---------------------------------------------------------------------------------------------

def fold_ladders() -> str:
    def ladder(n: int, d: int) -> list:
        top, out = 2 * n - 2, [2 * n - 2]
        while top >= n:
            top = max(n - 1, top - n + d)
            out.append(top)
        return out

    rows = [(8, 4, ""), (64, 4, ""), (128, 7, ", GCM"), (16, 12, "")]
    ladders = [ladder(n, d) for n, d, _ in rows]
    if (ladders != [[14, 10, 7], [126, 66, 63], [254, 133, 127], [30, 26, 22, 18, 15]]
            or [len(l_) - 1 for l_ in ladders] != [fold_count(n, d) for n, d, _ in rows]):
        raise SystemExit("the fold-ladder data changed")
    body = [text(14, 26, "field polynomial", size=11, fill=TEXT3),
            text(210, 26, "upper bound on the degree of the product, one arrow per fold", size=11, fill=TEXT3)]
    for i, ((n, d, tag), steps) in enumerate(zip(rows, ladders)):
        y = 44 + 52 * i
        colour = GREEN if n == 128 else ""
        body.append(text(14, y + 20, f"degree {n}, tail {d}{tag}", fill=colour, weight_="600" if colour else ""))
        for j, v in enumerate(steps):
            x = 210 + 82 * j
            body += cell(x, y, 52, 30, str(v), colour, size=13)
            if j:
                body.append(line(x - 30, y + 15, x - 1, y + 15, arrow=True, stroke=GREEN if colour else "currentColor",
                                 width=1.5 if colour else 1.2))
    body.append(text(14, 256, "The last box in each row is n - 1, the bound once the product fits the field.",
                     size=11, fill=TEXT3))
    return svg("Upper bounds on the degree of a product during folding, for four field polynomials", 268, body)


# The AES affine matrix ------------------------------------------------------------------------------------

def affine_grid() -> str:
    def aes_affine(v: int) -> int:
        r = 0
        for i in range(8):
            bit = 0
            for k in (0, 4, 5, 6, 7):
                bit ^= (v >> ((i + k) % 8)) & 1
            r |= bit << i
        return r

    q = qword_from_columns(columns_of(aes_affine))
    x = inverse(0x53, P_AES)
    out = affine(x, q, 0x63)
    if (q, x, out) != (0xF1E3C78F1F3E7CF8, 0xCA, 0xED):
        raise SystemExit("the affine-grid data changed")
    mat = [[(q >> (8 * (7 - i) + j)) & 1 for j in range(8)] for i in range(8)]
    body = [text(14, 20, "GF2P8AFFINEINVQB on 0x53: inversion gives 0xCA, then the matrix times 0xCA plus 0x63",
                 size=11),
            text(140, 52, "input bit", "end", size=10, fill=TEXT3),
            text(140, 68, "bit of 0xCA", "end", size=10, fill=TEXT3),
            text(400, 68, "parity", "middle", size=10, fill=TEXT3),
            text(456, 68, "0x63", "middle", size=10, fill=TEXT3),
            text(512, 68, "sum", "middle", size=10, fill=TEXT3)]
    for j in range(8):
        cx = 150 + 26 * (7 - j) + 13
        body += [text(cx, 52, str(j), "middle", fill=TEXT3, mono=True, size=10),
                 text(cx, 68, str((x >> j) & 1), "middle", mono=True)]
    for i in range(8):
        y = 76 + 26 * (7 - i)
        parity = bin(sum(mat[i][j] << j for j in range(8)) & x).count("1") & 1
        c = (0x63 >> i) & 1
        if parity ^ c != (out >> i) & 1:
            raise SystemExit("the affine-grid rows changed")
        body.append(text(140, y + 17, f"output bit {i}", "end", size=10, fill=TEXT3))
        for j in range(8):
            fill = (GREEN if (x >> j) & 1 else TEXT3) if mat[i][j] else BG2
            stroke = fill if mat[i][j] else TEXT3
            body.append(rect(150 + 26 * (7 - j) + 1, y + 1, 24, 24, fill=fill, stroke=stroke, rx=3))
        body += [text(400, y + 17, str(parity), "middle", mono=True),
                 text(428, y + 17, "+", "middle", fill=TEXT3),
                 text(456, y + 17, str(c), "middle", mono=True),
                 text(484, y + 17, "=", "middle", fill=TEXT3),
                 text(512, y + 17, str(parity ^ c), "middle", fill=GREEN, mono=True, weight_="600")]
    body += [text(14, 306, f"The sums, bit 7 down to bit 0, read {out >> 4:04b} {out & 15:04b} = 0x{out:02X}, "
                           "the AES S-box value of 0x53.", size=11, fill=GREEN, weight_="600"),
             text(14, 324, "Green cells are ones in the columns where 0xCA has a 1, and their count mod 2 is the "
                           "parity.", size=10, fill=TEXT3)]
    return svg("GF2P8AFFINEINVQB on 0x53, the AES affine matrix applied to 0xCA and the constant 0x63 added",
               334, body)


CHARTS = {
    "fig-43-1-doubled-antilog.svg": doubled_antilog,
    "fig-43-2-split-tables.svg": split_tables_figure,
    "fig-43-3-shuffle-lanes.svg": shuffle_lanes,
    "fig-43-4-carryless-partials.svg": carryless_partials,
    "fig-43-5-pclmulqdq-select.svg": pclmulqdq_select,
    "fig-43-6-fold-ladders.svg": fold_ladders,
    "fig-43-7-affine-grid.svg": affine_grid,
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
