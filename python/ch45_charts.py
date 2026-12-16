"""Write the seven figures of chapter 45 of Error Correction Coding as SVG files.

    python3 python/ch45_charts.py
    python3 python/ch45_charts.py --out figures

Every value drawn comes from ch45_project_gf_arithmetic_library.py or from the two records of the
chapter's tool runs in data/ch45/: the modules of the library with their gate counts in the AES field, the
columns of the matrix multiplier for a = 1101 in GF(2^4), the Itoh-Tsujii chain on 0x53 in the AES field,
the path from the reference model to the bench's record, the vectors a wrong field polynomial disturbs,
the number of operand pairs as the field grows with the measured and projected times, and the time of
each formal proof. A figure is corrected by fixing that script or rerunning the tools and running this
one again, never by editing its output. Inside the hub that holds both this repository and the book's
website, the default output folder is the site's figure folder for the book. In a clone of this
repository alone it is a folder named figures in the working directory. The SVG follows the book's figure
style sheet: real text in IBM Plex, colors from the page's tokens with paper fallbacks, and no element
that the site's figure check would refuse. Each figure is also checked here for text that would overlap
other text or run past the edge.
"""

import argparse
import math
import os
import re

from ch45_project_gf_arithmetic_library import (chain_counts, constant_rows, dec, itoh_tsujii, load, matrix_xor,
                                                mulmod, naive_cost, school_xor, square_rows, times_x)

P_AES = 0x11B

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
    """Text in which ^ raises the run of digits, or a minus sign and digits, after it, as in x^8 or a^-1."""
    out, cur = [], 0
    for part in re.split(r"(\^-?\d+)", s):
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


def cell(x: float, y: float, w: float, h: float, label: str, colour: str = "", size: int = 12) -> list:
    """A box of a table or register with its contents written inside, in green when it is the subject."""
    stroke, width_ = (GREEN, 1.5) if colour == GREEN else ("currentColor", 1)
    return [rect(x, y, w, h, fill=BG2, stroke=stroke, width=width_, rx=3),
            text(x + w / 2, y + h / 2 + size * 0.35, label, "middle", fill=colour, mono=True, size=size,
                 weight_="600" if colour == GREEN else "")]


def box2(x: float, y: float, w: float, h: float, first: str, second: str, mono_first: bool = True,
         size2: int = 10) -> list:
    """A block with a name on its first line and a note under it."""
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3),
            text(x + w / 2, y + h / 2 - 3, first, "middle", mono=mono_first, size=12, weight_="600"),
            text(x + w / 2, y + h / 2 + 13, second, "middle", size=size2, fill=TEXT3)]


def thousands(v: int) -> str:
    return f"{v:,}"


# The library and its counts --------------------------------------------------------------------------------

def library() -> str:
    mu, sq = chain_counts(8)
    sq_xor = naive_cost(square_rows(P_AES))
    cm_xor = naive_cost(constant_rows(0x02, P_AES))
    mods = (("gf_mul", "matrix form", f"64 AND, {matrix_xor(P_AES)} XOR"),
            ("gf_mul_school", "schoolbook form", f"64 AND, {school_xor(P_AES)} XOR"),
            ("gf_sqr", "squarer", f"{sq_xor} XOR"),
            ("gf_cmul", "times G = 0x02", f"{cm_xor} XOR"),
            ("gf_inv", "Itoh-Tsujii", f"{mu * 64} AND, {mu * matrix_xor(P_AES) + sq * sq_xor} XOR"))
    body = [rect(20, 20, 150, 56, fill=BG2, width=1.5, rx=3),
            text(95, 42, "parameters", "middle", size=12, weight_="600"),
            text(95, 62, "M = 8, POLY = 0x11B", "middle", mono=True, size=10),
            line(170, 48, 188, 48, arrow=True),
            rect(190, 20, 430, 56, fill=BG2, width=1.5, rx=3),
            text(405, 42, "gf_pkg: functions of M and POLY, run while the design is built", "middle", size=11,
                 weight_="600"),
            text(405, 62, "times_x(v, m, poly)   times_x_pow(g, j, m, poly)", "middle", mono=True, size=10)]
    for i, (name, role, count) in enumerate(mods):
        x = 20 + 124 * i
        cx = x + 52
        if name != "gf_mul":
            body.append(line(cx, 76, cx, 108, arrow=True))
        body += [rect(x, 110, 104, 72, fill=BG2, width=1.5, rx=3),
                 text(cx, 130, name, "middle", mono=True, size=12, weight_="600"),
                 text(cx, 149, role, "middle", size=10, fill=TEXT3),
                 text(cx, 170, count, "middle", size=10, fill=GREEN, weight_="600")]
    body += [wire([(72, 182), (72, 204), (568, 204), (568, 186)], arrow=True),
             line(320, 182, 320, 204),
             text(320, 222, f"gf_inv is built from {mu} gf_mul and {sq} gf_sqr when M = 8", "middle", size=11),
             text(20, 246, "Two-input gates in the AES field, row by row before synthesis.", size=11,
                  fill=TEXT3)]
    return svg("The five modules of the GF arithmetic library, all but gf_mul built from the functions of one package, "
               "with their gate counts in the AES field", 256, body)


# The matrix multiplier on a = 1101 -------------------------------------------------------------------------

def matrix_columns() -> str:
    p, a, b = 0x13, 0xD, 0x6
    cols = [a]
    for _ in range(3):
        cols.append(times_x(cols[-1], p))
    c = mulmod(a, b, p)
    heads = ("a", "x a", "x^2 a", "x^3 a")
    body = []
    for i in range(4):
        body.append(text(112, 77 + 30 * i, sup(f"x^{i}"), "end", size=12, fill=TEXT3))
    for j in range(4):
        x0 = 130 + 100 * j
        on = b >> j & 1
        body.append(text(x0 + 20, 48, sup(heads[j]), "middle", size=12))
        if j < 3:
            body += [line(x0 + 44, 44, x0 + 94, 44, arrow=True),
                     text(x0 + 69, 32, "times x", "middle", size=10, fill=TEXT3)]
        for i in range(4):
            body += cell(x0, 60 + 30 * i, 40, 26, str(cols[j] >> i & 1), GREEN if on else "")
        body += [text(x0 + 20, 200, format(cols[j], "04b"), "middle", mono=True, size=11),
                 text(x0 + 20, 224, f"b{j} = {on}", "middle", mono=True, size=11, fill=GREEN if on else TEXT3,
                      weight_="600" if on else "")]
    body.append(text(515, 112, "=", "middle", size=16))
    body.append(text(580, 48, "c", "middle", size=12, weight_="600"))
    for i in range(4):
        body += cell(560, 60 + 30 * i, 40, 26, str(c >> i & 1), GREEN)
    body += [text(580, 200, format(c, "04b"), "middle", mono=True, size=11, fill=GREEN, weight_="600"),
             text(20, 256, sup("Each step moves every bit down a row, and a 1 leaving row x^3 returns as x + 1."), size=11, fill=TEXT3),
             text(20, 276, sup("The green columns, where b = 0110 has a 1, add to c = 1001 + 0001 = 1000 = x^3."), size=11, fill=TEXT3)]
    return svg("The columns of the matrix multiplier for a = 1101 in GF(16) with x^4 + x + 1, and the product "
               "with b = 0110", 288, body)


# The inverter on 0x53 --------------------------------------------------------------------------------------

def inverter_chain() -> str:
    inv, ks, vals, muls, sqrs = itoh_tsujii(0x53, P_AES)
    names = [f"g{k}" for k in ks] + ["inverse"]
    values = vals + [inv]
    exps = [(1 << k) - 1 for k in ks] + [254]
    ops = ("square g1 once, then multiply by g1", "square g2, then multiply by a",
           "square g3 three times, then multiply by g3", "square g6, then multiply by a", "square g7")
    body = [text(106, 20, "value", "middle", size=11, fill=TEXT3),
            text(610, 20, "power of a", "end", size=11, fill=TEXT3)]
    for i, (nm, v, e) in enumerate(zip(names, values, exps)):
        y = 36 + 44 * i
        last = i == len(names) - 1
        body += [text(62, y + 19, nm, "end", size=12, fill=GREEN if last else ""),
                 *cell(70, y, 72, 28, hx(v), GREEN if last else ""),
                 text(610, y + 19, sup(f"a^{e}"), "end", size=12, fill=GREEN if last else "")]
        if not last:
            body += [line(106, y + 28, 106, y + 42, arrow=True),
                     text(160, y + 40, ops[i], size=11)]
    body.append(text(20, 304, f"n = m - 1 = 7 = 111 in binary: {muls} multiplications and {sqrs} squarings. "
                              f"Check: 53 times {hx(inv)} = {hx(mulmod(0x53, inv, P_AES))}.", size=11, fill=TEXT3))
    return svg("The Itoh-Tsujii chain that inverts 0x53 in the AES field, step by step, ending at 0xCA", 314,
               body)


# The bench and its inputs ----------------------------------------------------------------------------------

def bench_flow() -> str:
    body = [*box2(20, 30, 170, 50, "gf_model.py", "three methods, cross-checked"),
            rect(235, 30, 170, 50, fill=BG2, width=1.5, rx=3),
            text(320, 50, "aes_mul.hex  aes_sqr.hex", "middle", mono=True, size=10),
            text(320, 68, "aes_cmul.hex  aes_inv.hex", "middle", mono=True, size=10),
            *box2(450, 30, 170, 50, "gf_bench.sv", "$readmemh, then every pair"),
            *box2(20, 150, 170, 50, "run_gf.py", "writes data/ch45/gf_bench.json"),
            *box2(235, 150, 170, 50, "RESULT line", "a count of each mismatch", mono_first=False),
            *box2(450, 150, 170, 50, "hdl/gf/", "-GM=8 -GPOLY=64'h11B"),
            line(190, 55, 233, 55, arrow=True),
            line(405, 55, 448, 55, arrow=True),
            line(535, 150, 535, 82, arrow=True),
            wire([(480, 80), (480, 125), (320, 125), (320, 148)], arrow=True),
            line(235, 175, 192, 175, arrow=True),
            line(105, 150, 105, 82, dash="4 3", arrow=True),
            text(112, 112, "runs the model and Verilator", size=10, fill=TEXT3),
            text(20, 232, "Runs that read vectors: gf16, gf32, aes, raid6, aes_bug and wrong_poly.", size=11,
                 fill=TEXT3),
            text(20, 250, "Runs that sample: wide16 and wide32, matrix form against schoolbook and a inv(a) = 1.",
                 size=11, fill=TEXT3)]
    return svg("How the bench is fed: the reference model writes vector files, the bench reads them and checks "
               "the library built for one field, and a runner records the counts", 260, body)


# A wrong field polynomial ----------------------------------------------------------------------------------

def wrong_polynomial() -> str:
    runs = load("gf_bench.json")["runs"]
    c = runs["wrong_poly"]["counts"]
    rows_ = (("products a b", c["mul_matrix_bad"], 65536), ("squares", c["sqr_bad"], 256),
             ("products by 0x02", c["cmul_bad"], 256), ("inverses", c["inv_bad"], 256),
             ("self-check a inv(a) = 1", c["inv_check_bad"], 255))
    body = []
    for i, (label, bad, total) in enumerate(rows_):
        y = 30 + 36 * i
        colour = ORANGE if i == 4 else CYAN
        w = 250 * bad / total
        body += [text(20, y + 15, label, size=12),
                 rect(210, y, max(w, 0.5), 20, fill=colour, stroke=colour),
                 text(210 + w + 6, y + 15, f"{thousands(bad)} of {thousands(total)}", mono=True, size=11,
                      fill=ORANGE if i == 4 else "", weight_="600" if i == 4 else "")]
    body += [line(210, 204, 460, 204, width=1),
             *[line(210 + 125 * k, 204, 210 + 125 * k, 209, width=1) for k in range(3)],
             text(210, 222, "0", "middle", size=10, fill=TEXT3),
             text(335, 222, "50%", "middle", size=10, fill=TEXT3),
             text(460, 222, "100%", "middle", size=10, fill=TEXT3),
             text(20, 246, "Library built for 0x11B, checked against vectors the model wrote for 0x11D.", size=11,
                  fill=TEXT3)]
    return svg("Mismatches when the byte library built for 0x11B is checked against vectors for 0x11D: almost "
               "every product, square and inverse differs, and the self-check finds nothing", 256, body)


# The cost of exhaustive checking ---------------------------------------------------------------------------

def exhaustive_cost() -> str:
    runs = load("gf_bench.json")["runs"]
    s16 = runs["wide16"]["seconds"] * (1 << 32) / runs["wide16"]["counts"]["pairs"]
    rate32 = runs["wide32"]["counts"]["pairs"] / runs["wide32"]["seconds"]
    years = round(2.0 ** 64 / rate32 / (365.25 * 86400) / 1000) * 1000
    notes = {4: "256, every pair checked", 5: "1,024, every pair checked",
             8: f"65,536, every pair, {dec(runs['aes']['seconds'], 3)} s",
             16: f"4.29 × 10^9, about {round(s16 / 60)} minutes",
             32: f"1.84 × 10^19, about {thousands(years)} years"}
    body = []
    for i, m in enumerate((4, 5, 8, 16, 32)):
        y = 24 + 34 * i
        w = 14 * 2 * m * math.log10(2)
        colour = GREEN if m <= 8 else ORANGE
        body += [text(20, y + 15, f"m = {m}", size=12),
                 rect(80, y, w, 20, fill=colour, stroke=colour),
                 text(380, y + 15, sup(notes[m]), size=11, fill=colour if m > 8 else "",
                      weight_="600" if m > 8 else "")]
    body += [line(80, 196, 360, 196, width=1)]
    for k in range(0, 21, 5):
        x = 80 + 14 * k
        body += [line(x, 196, x, 201, width=1),
                 text(x, 214, sup(f"10^{k}") if k else "1", "middle", size=10, fill=TEXT3)]
    body.append(text(20, 238, "Pairs (a, b) on a log scale. The times for m = 16 and 32 are projected from the "
                              "sampled runs.", size=10, fill=TEXT3))
    return svg("How many operand pairs an exhaustive multiplier check needs as the field grows, from 256 at "
               "m = 4 to about 1.84 times 10 to the 19 at m = 32", 248, body)


# The formal proofs -----------------------------------------------------------------------------------------

def formal_times() -> str:
    rec = load("gf_formal.json")["tasks"]
    checks = (("equiv", "two multipliers agree"), ("comm", "a b = b a"), ("inv", "a inv(a) = 1, inv(0) = 0"),
              ("sqr", "squarer = a a"), ("cmul", "constant = G b"))
    fields = (("gf16", "GF(2^4)"), ("aes", "GF(2^8)"), ("wide16", "GF(2^16)"), ("wide32", "GF(2^32)"))
    body = []
    for j, (_, head) in enumerate(fields):
        body.append(text(258 + 105 * j, 30, sup(head), "middle", size=12, weight_="600"))
    for i, (key, label) in enumerate(checks):
        y = 44 + 34 * i
        body.append(text(20, y + 19, label, size=12))
        for j, (f, _) in enumerate(fields):
            t = rec[f"{key}_{f}"]
            ok = t["status"] == "PASS"
            s = f"{dec(t['seconds'], 1)} s" if ok else "over 300 s"
            body += cell(210 + 105 * j, y, 96, 28, s, GREEN if ok else "", size=11)
            if not ok:
                body[-1] = body[-1].replace('font-size="11"', f'fill="{ORANGE}" font-size="11"', 1)
    a = {f: dec(rec[f"all_{f}"]["seconds"], 1) for f in ("gf16", "gf32", "aes", "raid6")}
    body += [text(20, 232, f"All five at once: GF(16) {a['gf16']} s, GF(32) {a['gf32']} s, AES field {a['aes']} s, "
                           f"RAID-6 field {a['raid6']} s.", size=11, fill=TEXT3),
             text(20, 252, "Green: proved for every input. Orange: stopped at the 300-second limit without a "
                           "verdict.", size=11, fill=TEXT3)]
    return svg("Seconds each formal proof took, by guarantee and field size, with the proofs that ran past the "
               "time limit marked", 262, body)


CHARTS = {
    "fig-45-1-library.svg": library,
    "fig-45-2-matrix-columns.svg": matrix_columns,
    "fig-45-3-inverter-chain.svg": inverter_chain,
    "fig-45-4-bench-flow.svg": bench_flow,
    "fig-45-5-wrong-polynomial.svg": wrong_polynomial,
    "fig-45-6-exhaustive-cost.svg": exhaustive_cost,
    "fig-45-7-formal-times.svg": formal_times,
}


def default_out() -> str:
    here = os.path.dirname(os.path.abspath(__file__))
    site = os.path.join(here, "..", "..", "..", "Website-Building-Projects", "dranirbanchakraborty.com",
                        "public", "figures", "error-correction-coding")
    return os.path.normpath(site) if os.path.isdir(site) else "figures"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default=default_out(), help="folder to write the SVG files into")
    parser.add_argument("--only", nargs="*", help="write only the named figures")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    for name_, make in CHARTS.items():
        if args.only and name_ not in args.only:
            continue
        path = os.path.join(args.out, name_)
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write(make())
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
