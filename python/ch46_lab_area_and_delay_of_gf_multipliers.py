"""Recompute every number in chapter 46 of Error Correction Coding, Lab: Area and Delay of GF Multipliers.

    python3 python/ch46_lab_area_and_delay_of_gf_multipliers.py

The chapter synthesizes the GF(2^m) library of hdl/gf/ with Yosys and ABC and reads the netlists: how many
gates each multiplier has as written, after ABC's default mapping (the area flow) and after a mapping that
balances the logic first (the delay flow), how many AND and XOR levels lie on its longest paths, and what the
gates cost in transistors by Yosys's own estimate. synth/synth_gf.py ran the tools and left the measurements
in data/ch46/gf_synth.json. This script reads that record and checks every count, depth and price the
chapter quotes from it, and recomputes from the definitions every hand count the chapter sets beside them:
the gate formulas of the matrix, schoolbook, Karatsuba and digit-serial multipliers, the cost of the greedy
sharing pass on squarers, constant multipliers and the schoolbook reduction, the number of products behind
each output bit and the depth bound it gives, the flip-flops of the digit-serial wrapper and the prices of
whole netlists. Each value is printed beside the value the chapter gives, and the script stops with a
non-zero exit status at the first disagreement.

The algebra and the greedy pass are imported from the script of chapter 45, so both chapters count the same
way. A field element is an integer whose bit k is the coefficient of x^k, as in the SystemVerilog.

Python 3.10 or later, standard library only.
"""

import json
import math
import re
import sys
from pathlib import Path

from ch45_project_gf_arithmetic_library import (dec, deg, greedy_cost, matrix_xor, naive_cost, polymod, rabin,
                                                reduction_ones, require, same, school_xor, section, square_rows,
                                                constant_rows, weight)

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch46" / "gf_synth.json"

FIELDS = (("gf16", 4, 0x13), ("gf32", 5, 0x25), ("aes", 8, 0x11B), ("raid6", 8, 0x11D),
          ("wide16", 16, 0x1100B), ("wide32", 32, 0x10000008D))
RS528 = (432, 290, 945, 265, 592, 391, 614, 900, 925, 656, 32, 701, 6, 904)
FLOWS = ("written", "area", "delay")
DESIGNS = ("gf_mul", "gf_mul_school", "gf_mul_kara")

# What the chapter states for each multiplier and squarer: the cells as AND/XOR, with /NOT when NOT gates
# appear, then the depth front, then the transistors, each for the written, area and delay flows.
STATED = {
    ("gf_mul", "gf16"): ("16/15", "16/15", "16/15", "(1,4)", "(1,3)", "(1,3)", 276, 276, 276),
    ("gf_mul", "gf32"): ("25/24", "25/24", "25/24", "(1,5)", "(1,4)", "(1,4)", 438, 438, 438),
    ("gf_mul", "aes"): ("64/77", "64/77", "64/77/6", "(1,8)", "(1,6)", "(1,6)", 1308, 1308, 1320),
    ("gf_mul", "raid6"): ("64/77", "64/77", "64/78/14", "(1,8)", "(1,6)", "(1,6)", 1308, 1308, 1348),
    ("gf_mul", "wide16"): ("256/285", "259/285/5", "256/287/28", "(1,16)", "(1,8) (3,6)", "(1,8)", 4956, 4984,
                           5036),
    ("gf_mul", "wide32"): ("1024/1085", "1024/1085", "1024/1085/52", "(1,32)", "(1,10)", "(1,8)", 19164, 19164,
                           19268),
    ("gf_mul_school", "gf16"): ("16/15", "16/15", "16/15", "(1,4)", "(1,3)", "(1,3)", 276, 276, 276),
    ("gf_mul_school", "gf32"): ("25/25", "25/24", "25/25/6", "(1,6)", "(1,4)", "(1,4)", 450, 438, 462),
    ("gf_mul_school", "aes"): ("64/78", "64/76", "64/79/3", "(1,12)", "(1,6)", "(1,5)", 1320, 1296, 1338),
    ("gf_mul_school", "raid6"): ("64/77", "64/72", "64/77/4", "(1,10)", "(1,6)", "(1,5)", 1308, 1248, 1316),
    ("gf_mul_school", "wide16"): ("256/340", "260/321/15", "256/348/12", "(1,26)", "(1,8) (3,4) (4,3)", "(1,7)",
                                  5616, 5442, 5736),
    ("gf_mul_school", "wide32"): ("1024/1104", "1028/1102/19", "1024/1117/28", "(1,37)", "(1,9) (3,5) (4,4)",
                                  "(1,8)", 19392, 19430, 19604),
    ("gf_mul_kara", "gf16"): ("12/20", "12/19", "12/21/3", "(1,5)", "(1,4)", "(1,4)", 312, 300, 330),
    ("gf_mul_kara", "aes"): ("48/81", "48/73", "48/82/3", "(1,11)", "(1,6)", "(1,6)", 1260, 1164, 1278),
    ("gf_mul_kara", "raid6"): ("48/80", "48/73", "48/78/4", "(1,9)", "(1,6)", "(1,6)", 1248, 1164, 1232),
    ("gf_mul_kara", "wide16"): ("192/315", "192/286/9", "192/304/12", "(1,21)", "(1,9)", "(1,8)", 4932, 4602,
                                4824),
    ("gf_mul_kara", "wide32"): ("768/927", "772/922/35", "768/936/26", "(1,24)", "(1,10) (3,4) (4,3)", "(1,9)",
                                15732, 15766, 15892),
}


def load() -> dict:
    with open(DATA, encoding="utf-8") as f:
        return json.load(f)


REC = load()
RUNS = {}
for _r in REC["runs"]:
    _g = int(_r["g"], 16) if "g" in _r else 0
    RUNS[(_r["design"], _r["field"], _r["flow"], _g, _r.get("d", 0))] = _r


def run(design: str, field: str, flow: str, g: int = 0, d: int = 0) -> dict:
    return RUNS[(design, field, flow, g, d)]


def n_of(r: dict, cell: str) -> int:
    return r["cells"].get(cell, 0)


def cells(r: dict) -> str:
    """The cells of a netlist of AND, XOR and NOT gates as AND/XOR, or AND/XOR/NOT when NOT gates appear."""
    s = f"{n_of(r, 'AND')}/{n_of(r, 'XOR')}"
    return s + (f"/{n_of(r, 'NOT')}" if n_of(r, "NOT") else "")


def front(r: dict) -> str:
    return " ".join(f"({a},{x})" for a, x in r["front"])


def xor_levels(r: dict) -> int:
    """XOR levels on the path with one AND level; every multiplier front here has such a pair."""
    return max(x for a, x in r["front"] if a == 1)


def price(r: dict) -> int:
    return sum(REC["prices"][t] * n for t, n in r["cells"].items())


def units(r: dict) -> int:
    """The area of a netlist in ABC's own units, from the gate library Yosys hands ABC."""
    return sum(REC["abc_area"][t] * n for t, n in r["cells"].items())


def kara_xor(p: int) -> int:
    """XOR gates of hdl/gf/gf_mul_kara.sv as written: three half-size schoolbook products of n = m/2 bits,
    2n half sums, n - 1 shared overlap sums, 4(n - 1) + 2 to assemble the product, then the reduction."""
    n = deg(p) // 2
    return 3 * (n - 1) ** 2 + 7 * n - 3 + sum(reduction_ones(p))


def step_cost(m: int, p: int, d: int) -> tuple:
    """AND and XOR gates of one clock of the digit-serial multiplier, hdl/gf/gf_mul_digit_step.sv."""
    return d * m, d * m + (2 * d - 1) * (weight(p) - 2)


def flops(m: int, d: int) -> int:
    """Flip-flops of hdl/gf/gf_mul_digit.sv: the registers a, b and c, and a counter that holds 0 to m/D."""
    return 3 * m + math.ceil(math.log2(m // d + 1))


def terms(p: int) -> list:
    """For each output bit c_i of a product mod p(x), how many products a_j b_k land on it."""
    m = deg(p)
    n = [0] * m
    for s in range(2 * m - 1):
        r = polymod(1 << s, p)
        pairs = min(s, 2 * m - 2 - s) + 1
        for i in range(m):
            if r >> i & 1:
                n[i] += pairs
    return n


def bound(p: int) -> int:
    """The fewest XOR levels that can sum the largest output's products with two-input XOR gates."""
    return math.ceil(math.log2(max(terms(p))))


def reduction_rows(p: int) -> list:
    """The schoolbook reduction as rows over the unreduced bits d_0 .. d_2m-2: c_i is d_i plus each d_k,
    k >= m, whose x^k mod p(x) has a term x^i."""
    m = deg(p)
    rows = []
    for i in range(m):
        r = 1 << i
        for k in range(m, 2 * m - 1):
            if polymod(1 << k, p) >> i & 1:
                r |= 1 << k
        rows.append(r)
    return rows


def prefixes(rows: list, m: int) -> int:
    """XOR gates of a chain of row sums written in input order, as gf_cmul.sv and gf_sqr.sv write them, once
    gates with the same two inputs are merged: the distinct leading runs of two or more inputs."""
    seen = set()
    for r in rows:
        ks = [k for k in range(m) if r >> k & 1]
        for t in range(2, len(ks) + 1):
            seen.add(tuple(ks[:t]))
    return len(seen)


def pct(a: float, b: float) -> str:
    return dec(100 * (1 - a / b), 1)


# The sections of the chapter ----------------------------------------------------------------------------------

def check_record() -> None:
    section("The record, data/ch46/gf_synth.json")
    runs = REC["runs"]
    same("Yosys version", REC["yosys"].split(" (")[0], "Yosys 0.71+post")
    same("Yosys git commit, first seven digits", re.search(r"sha1 (\w+)", REC["yosys"]).group(1)[:7], "5628c13")
    same("netlists in the record", len(runs), 362)
    exhaustive = [r for r in runs if r["checked"].startswith("all ")]
    sampled = [r for r in runs if r["checked"] == "random 2048"]
    same("netlists checked on every input", len(exhaustive), 205)
    same("netlists checked on 2,048 random inputs", len(sampled), 157)
    require("every netlist agreed with the field model", len(exhaustive) + len(sampled) == len(runs))
    same("most input combinations in one exhaustive check", max(int(r["checked"][4:]) for r in exhaustive),
         1048576)
    pr = REC["prices"]
    same("transistors of AND, NAND, OR, NOR", f"{pr['AND']} {pr['NAND']} {pr['OR']} {pr['NOR']}", "6 4 6 4")
    same("transistors of XOR, XNOR, NOT, MUX", f"{pr['XOR']} {pr['XNOR']} {pr['NOT']} {pr['MUX']}", "12 12 2 12")
    same("transistors of a D flip-flop", pr["DFF_P"], 16)
    u = REC["abc_area"]
    same("ABC area units of NOT, AND, XOR", f"{u['NOT']} {u['AND']} {u['XOR']}", "2 4 5")
    require("every recorded price is the sum over the netlist's cells", all(price(r) == r["transistors"]
                                                                           for r in runs))


def check_gf4() -> None:
    section("A multiplier in GF(4), p(x) = x^2 + x + 1")
    p = 0x7
    require("x^2 + x + 1 is irreducible", rabin(p))
    same("products behind c0 and c1", " ".join(str(v) for v in terms(p)), "2 3")
    same("AND and XOR gates counted by hand", f"{deg(p) ** 2} {sum(v - 1 for v in terms(p))}", "4 3")
    same("matrix and schoolbook XOR formulas", f"{matrix_xor(p)} {school_xor(p)}", "3 3")
    w, a, dl = (run("gf_mul", "sweep2", f) for f in FLOWS)
    same("written: cells", cells(w), "4/3")
    same("written: front", front(w), "(1,2)")
    same("written: transistors, 4 x 6 + 3 x 12", w["transistors"], 60)
    same("written: ABC units, 4 x 4 + 3 x 5", units(w), 31)
    same("area flow: cells", cells(a), "9/1/10")
    same("area flow: front", front(a), "(1,1) (4,0)")
    same("area flow: ABC units, 9 x 4 + 1 x 5 + 10 x 2", units(a), 61)
    same("area flow: transistors", a["transistors"], 86)
    same("delay flow: cells and front", f"{cells(dl)} {front(dl)}", "4/3 (1,2)")
    s = run("gf_mul_school", "sweep2", "area")
    same("schoolbook source, area flow: cells", cells(s), "9/1/10")
    same("XOR levels a tree over 3 products needs", bound(p), 2)


def check_prices() -> None:
    section("Pricing a netlist")
    r = run("gf_mul", "raid6", "price")
    same("RAID-6 matrix, price flow: AND NAND NOR NOT XNOR XOR",
         " ".join(str(n_of(r, t)) for t in ("AND", "NAND", "NOR", "NOT", "XNOR", "XOR")), "44 16 4 3 64 13")
    same("its transistors", price(r), 1274)
    same("the same design with AND and XOR only, area flow", run("gf_mul", "raid6", "area")["transistors"], 1308)
    r = run("gf_mul", "gf16", "price")
    same("GF(16) matrix, price flow: AND NAND XNOR XOR",
         " ".join(str(n_of(r, t)) for t in ("AND", "NAND", "XNOR", "XOR")), "12 4 12 3")
    same("its transistors", price(r), 268)
    same("RAID-6 schoolbook and Karatsuba, price flow",
         f"{run('gf_mul_school', 'raid6', 'price')['transistors']} {run('gf_mul_kara', 'raid6', 'price')['transistors']}",
         "1226 1160")
    w = run("gf_mul", "wide16", "area")
    same("GF(2^16) matrix form, area flow: front", front(w), "(1,8) (3,6)")
    (a1, x1), (a2, x2) = w["front"]
    same("T_X / T_A at which its two paths tie", dec((a2 - a1) / (x1 - x2)), "1")
    s = run("gf_mul_school", "wide32", "area")
    same("GF(2^32) schoolbook, area flow: front", front(s), "(1,9) (3,5) (4,4)")
    for r_, st in ((0.5, "5.5 5.5 6"), (1, "10 8 8"), (2, "19 13 12")):
        same(f"its three paths' delays in T_A at T_X = {dec(r_)} T_A", " ".join(dec(a + r_ * x) for a, x in s["front"]),
             st)
    same("the delay, its slowest path, at T_X = 0.5, 1, 2 T_A",
         " ".join(dec(max(a + r_ * x for a, x in s["front"])) for r_ in (0.5, 1, 2)), "6 10 19")
    (p1, q1), (p2, q2), (p3, q3) = s["front"]
    same("T_X / T_A at which the path (1,9) overtakes (4,4)", dec((p3 - p1) / (q1 - q3)), "0.6")
    require("the path (3,5) is the slowest at no ratio", (p2 - p1) / (q1 - q2) < (p3 - p2) / (q2 - q3))


def check_six() -> None:
    section("The multipliers in the six fields")
    for (design, field), st in STATED.items():
        m = dict((f[0], f[1]) for f in FIELDS)[field]
        p = dict((f[0], f[2]) for f in FIELDS)[field]
        rs = [run(design, field, f) for f in FLOWS]
        for k, flow in enumerate(FLOWS):
            same(f"{design} {field} {flow}: cells, front",
                 f"{cells(rs[k])} {front(rs[k])}", f"{st[k]} {st[3 + k]}")
        same(f"{design} {field}: transistors, three flows", " ".join(str(r["transistors"]) for r in rs),
             " ".join(str(v) for v in st[6:]))
        formula = {"gf_mul": matrix_xor, "gf_mul_school": school_xor, "gf_mul_kara": kara_xor}[design](p)
        ands = m * m if design != "gf_mul_kara" else 3 * m * m // 4
        require(f"{design} {field}: written AND/XOR is the hand count", cells(rs[0]) == f"{ands}/{formula}")
    same("fields checked on every input pair", " ".join(f for f, m, p in FIELDS if 2 * m <= 20),
         "gf16 gf32 aes raid6")


def check_sharing() -> None:
    section("What synthesis shares")
    require("matrix form: area flow keeps every written XOR, six fields",
            all(n_of(run("gf_mul", f, "area"), "XOR") == n_of(run("gf_mul", f, "written"), "XOR")
                for f, m, p in FIELDS))
    same("schoolbook XOR, written, six fields",
         " ".join(str(n_of(run("gf_mul_school", f, "written"), "XOR")) for f, m, p in FIELDS),
         "15 25 78 77 340 1104")
    same("schoolbook XOR, area flow, six fields",
         " ".join(str(n_of(run("gf_mul_school", f, "area"), "XOR")) for f, m, p in FIELDS),
         "15 24 76 72 321 1102")
    same("schoolbook reduction, row by row", " ".join(str(sum(reduction_ones(p))) for f, m, p in FIELDS),
         "6 9 29 28 115 143")
    same("schoolbook reduction, greedy sharing",
         " ".join(str(greedy_cost(reduction_rows(p), 2 * m - 1)) for f, m, p in FIELDS), "6 8 23 23 61 125")
    same("product part plus greedy reduction",
         " ".join(str((m - 1) ** 2 + greedy_cost(reduction_rows(p), 2 * m - 1)) for f, m, p in FIELDS),
         "15 24 72 72 286 1086")
    same("Karatsuba XOR, written then area flow, RAID-6",
         f"{n_of(run('gf_mul_kara', 'raid6', 'written'), 'XOR')} {n_of(run('gf_mul_kara', 'raid6', 'area'), 'XOR')}",
         "80 73")
    same("AES reduction rows: x^8..x^14 mod 0x11B, ones",
         " ".join(str(v) for v in reduction_ones(0x11B)), "4 4 4 4 5 4 4")


def check_depth() -> None:
    section("Depth against the hand analysis")
    for f, m, p in FIELDS:
        t = terms(p)
        same(f"{f}: most products on one output bit, which bits, bound",
             f"{max(t)} {' '.join(f'c{i}' for i in range(m) if t[i] == max(t))} {bound(p)}",
             {"gf16": "7 c1 3", "gf32": "10 c2 4", "aes": "26 c3 5", "raid6": "24 c3 c4 5", "wide16": "94 c3 7",
              "wide32": "122 c7 7"}[f])
    on4 = [s for s in range(15) if polymod(1 << s, 0x11D) >> 4 & 1]
    same("RAID-6: powers x^s whose remainder has a term x^4", " ".join(map(str, on4)), "4 8 9 10 14")
    same("products a_j b_k with j + k = s, for each", " ".join(str(min(s, 14 - s) + 1) for s in on4), "5 7 6 5 1")
    same("their sum", sum(min(s, 14 - s) + 1 for s in on4), 24)
    same("RAID-6, written XOR levels: matrix, schoolbook, Karatsuba",
         " ".join(str(xor_levels(run(d, "raid6", "written"))) for d in DESIGNS), "8 10 9")
    same("RAID-6, delay flow XOR levels: matrix, schoolbook, Karatsuba",
         " ".join(str(xor_levels(run(d, "raid6", "delay"))) for d in DESIGNS), "6 5 6")
    hand = {"gf_mul": 6, "gf_mul_school": 6, "gf_mul_kara": 7}
    same("levels saved against GF Multiplier Architectures",
         " ".join(str(hand[d] - xor_levels(run(d, "raid6", "delay"))) for d in DESIGNS), "0 1 1")
    best = [min(xor_levels(run(d, f, "delay")) for d in DESIGNS[:2]) for f, m, p in FIELDS]
    same("delay flow, better of matrix and schoolbook, six fields", " ".join(map(str, best)), "3 4 5 5 7 8")
    same("bound, six fields", " ".join(str(bound(p)) for f, m, p in FIELDS), "3 4 5 5 7 7")
    same("AES inverter, AND levels on the written and delay paths",
         " ".join(str(run("gf_inv", "aes", f)["front"][0][0]) for f in ("written", "delay")), "4 4")


def check_karatsuba() -> None:
    section("Karatsuba in silicon")
    same("AND gates, 3 m^2 / 4: gf16 aes raid6 wide16 wide32",
         " ".join(str(n_of(run("gf_mul_kara", f, "written"), "AND")) for f, m, p in FIELDS if m % 2 == 0),
         "12 48 48 192 768")
    same("XOR before reduction, 3(n-1)^2 + 7n - 3, n = 4", 3 * 9 + 7 * 4 - 3, 52)
    same("RAID-6 area flow transistors: matrix, school, Karatsuba",
         " ".join(str(run(d, "raid6", "area")["transistors"]) for d in DESIGNS), "1308 1248 1164")
    same("Karatsuba below the matrix form, RAID-6 area flow, percent",
         pct(run("gf_mul_kara", "raid6", "area")["transistors"], run("gf_mul", "raid6", "area")["transistors"]),
         "11")
    same("GF(2^32) written transistors: matrix, Karatsuba",
         f"{run('gf_mul', 'wide32', 'written')['transistors']} {run('gf_mul_kara', 'wide32', 'written')['transistors']}",
         "19164 15732")
    same("Karatsuba below the matrix form, GF(2^32) written, percent",
         pct(run("gf_mul_kara", "wide32", "written")["transistors"], run("gf_mul", "wide32", "written")["transistors"]),
         "17.9")
    same("GF(16): 4 AND fewer, 5 XOR more, transistors added", -4 * 6 + 5 * 12, 36)
    same("GF(16) written: matrix, Karatsuba",
         f"{run('gf_mul', 'gf16', 'written')['transistors']} {run('gf_mul_kara', 'gf16', 'written')['transistors']}",
         "276 312")


def check_digit() -> None:
    section("Trading clocks for gates")
    for field, m, p, ds in (("gf16", 4, 0x13, (1, 2, 4)), ("raid6", 8, 0x11D, (1, 2, 4, 8))):
        for d in ds:
            a, x = step_cost(m, p, d)
            require(f"{field} D = {d}: written step is D m / D m + (2D - 1)(w - 2)",
                    cells(run("gf_mul_digit_step", field, "written", 0, d)) == f"{a}/{x}")
    same("RAID-6 step, written AND/XOR, D = 1 2 4 8",
         " ".join(cells(run("gf_mul_digit_step", "raid6", "written", 0, d)) for d in (1, 2, 4, 8)),
         "8/11 16/25 32/53 64/109")
    same("RAID-6 step, delay flow front, D = 1 2 4 8",
         " | ".join(front(run("gf_mul_digit_step", "raid6", "delay", 0, d)) for d in (1, 2, 4, 8)),
         "(0,2) (1,1) | (1,3) | (1,5) | (0,7) (1,6)")
    same("RAID-6 wrapper flip-flops, D = 1 2 4 8",
         " ".join(str(n_of(run("gf_mul_digit", "raid6", "price", 0, d), "DFF_P")) for d in (1, 2, 4, 8)),
         "28 27 26 25")
    require("flip-flops are 3m + ceil(log2(m/D + 1)) in all seven wrappers",
            all(n_of(run("gf_mul_digit", f, "price", 0, d), "DFF_P") == flops(m, d)
                for f, m, ds in (("gf16", 4, (1, 2, 4)), ("raid6", 8, (1, 2, 4, 8))) for d in ds))
    same("RAID-6 clocks per product back to back, m/D + 1", " ".join(str(8 // d + 1) for d in (1, 2, 4, 8)),
         "9 5 3 2")
    tr = [run("gf_mul_digit", "raid6", "price", 0, d)["transistors"] for d in (1, 2, 4, 8)]
    same("RAID-6 wrapper transistors, D = 1 2 4 8", " ".join(map(str, tr)), "1056 1216 1628 2352")
    same("flip-flops' share of the D = 1 wrapper, transistors", 28 * 16, 448)
    par = run("gf_mul", "raid6", "price")["transistors"] + 3 * 8 * 16
    same("matrix multiplier with a, b and c registered", par, 1658)
    same("D = 1 below the registered parallel one, percent", pct(tr[0], par), "36.3")
    same("transistors times clocks, D = 1 2 4 8",
         " ".join(str(t * (8 // d + 1)) for t, d in zip(tr, (1, 2, 4, 8))), "9504 6080 4884 4704")
    same("GF(16) wrapper transistors, D = 1 2 4",
         " ".join(str(run("gf_mul_digit", "gf16", "price", 0, d)["transistors"]) for d in (1, 2, 4)),
         "548 622 744")
    same("GF(16) matrix multiplier registered", run("gf_mul", "gf16", "price")["transistors"] + 3 * 4 * 16, 460)
    same("m = 16, D = 4: flip-flops", flops(16, 4), 51)
    sys_ff = [m * m + m * (m - 1) + m * (m - 1) // 2 for m in (4, 8)]
    same("pipelined systolic array flip-flops, m = 4 8", " ".join(map(str, sys_ff)), "34 148")
    same("their transistors against the matrix multiplier as written, m = 4 8",
         f"{sys_ff[0] * REC['prices']['DFF_P']} {run('gf_mul', 'gf16', 'written')['transistors']} "
         f"{sys_ff[1] * REC['prices']['DFF_P']} {run('gf_mul', 'raid6', 'written')['transistors']}",
         "544 276 2368 1308")


def check_small() -> None:
    section("Squarers, constant multipliers and the inverter")
    same("squarer XOR, row by row, six fields", " ".join(str(naive_cost(square_rows(p))) for f, m, p in FIELDS),
         "2 3 13 12 55 57")
    for flow, st in zip(FLOWS, ("2 3 13 12 55 57", "2 3 10 10 30 55", "2 3 11 11 43 54")):
        same(f"squarer XOR, {flow}",
             " ".join(str(n_of(run("gf_sqr", f, flow), "XOR")) for f, m, p in FIELDS), st)
    same("squarer XOR, greedy sharing", " ".join(str(greedy_cost(square_rows(p), m)) for f, m, p in FIELDS),
         "2 3 10 10 26 54")
    same("squarer NOT gates, delay flow, GF(2^16)", n_of(run("gf_sqr", "wide16", "delay"), "NOT"), 2)
    require("written squarer XOR is the chain count in every field",
            all(n_of(run("gf_sqr", f, "written"), "XOR") == prefixes(square_rows(p), m) for f, m, p in FIELDS))
    for field, p in (("aes", 0x11B), ("raid6", 0x11D)):
        for g in (0x02, 0x03):
            rows = constant_rows(g, p)
            same(f"{field} x {g:02X}: row by row, written, area, delay, greedy",
                 " ".join([str(naive_cost(rows))] + [str(n_of(run("gf_cmul", field, f, g), "XOR")) for f in FLOWS]
                          + [str(greedy_cost(rows, 8))]),
                 {("aes", 2): "3 3 3 3 3", ("aes", 3): "11 11 9 10 9", ("raid6", 2): "3 3 3 3 3",
                  ("raid6", 3): "11 11 10 10 10"}[(field, g)])
    same("AES x 03, rows c0 c1 c3 c4 as input bits",
         " ".join("{" + ",".join(str(k) for k in range(8) if r >> k & 1) + "}"
                  for i, r in enumerate(constant_rows(0x03, 0x11B)) if i in (0, 1, 3, 4)),
         "{0,7} {0,1,7} {2,3,7} {3,4,7}")
    same("RAID-6 x 03, rows c2 c3 c4 as input bits",
         " ".join("{" + ",".join(str(k) for k in range(8) if r >> k & 1) + "}"
                  for i, r in enumerate(constant_rows(0x03, 0x11D)) if i in (2, 3, 4)),
         "{1,2,7} {2,3,7} {3,4,7}")
    p = 0x409
    rows = {g: constant_rows(g, p) for g in RS528}
    same("RS(528,514), 14 constants: row by row", sum(naive_cost(r) for r in rows.values()), 456)
    same("written", sum(n_of(run("gf_cmul", "rs528", "written", g), "XOR") for g in RS528), 402)
    require("written is the chain count for every constant",
            all(n_of(run("gf_cmul", "rs528", "written", g), "XOR") == prefixes(rows[g], 10) for g in RS528))
    same("area flow", sum(n_of(run("gf_cmul", "rs528", "area", g), "XOR") for g in RS528), 304)
    same("delay flow, XOR then NOT", f"{sum(n_of(run('gf_cmul', 'rs528', 'delay', g), 'XOR') for g in RS528)} "
         f"{sum(n_of(run('gf_cmul', 'rs528', 'delay', g), 'NOT') for g in RS528)}", "356 28")
    gr = {g: greedy_cost(rows[g], 10) for g in RS528}
    same("greedy sharing", sum(gr.values()), 281)
    area = {g: n_of(run("gf_cmul", "rs528", "area", g), "XOR") for g in RS528}
    same("constants where area flow equals greedy, is worse, is better",
         f"{sum(area[g] == gr[g] for g in RS528)} {sum(area[g] > gr[g] for g in RS528)} "
         f"{sum(area[g] < gr[g] for g in RS528)}", "6 8 0")
    widest = max(RS528, key=lambda g: area[g] - gr[g])
    same("widest gap between area flow and greedy: constant, area, greedy",
         f"{widest} {area[widest]} {gr[widest]}", "925 34 28")
    same("g = 432: row by row, written, area, greedy",
         f"{naive_cost(rows[432])} {n_of(run('gf_cmul', 'rs528', 'written', 432), 'XOR')} {area[432]} {gr[432]}",
         "35 32 24 24")
    same("g = 904: row by row, written, area, greedy",
         f"{naive_cost(rows[904])} {n_of(run('gf_cmul', 'rs528', 'written', 904), 'XOR')} {area[904]} {gr[904]}",
         "60 51 26 21")
    same("14 general multipliers in GF(2^10): AND, XOR", f"{14 * 100} {14 * matrix_xor(p)}", "1400 1386")
    for field, st in (("aes", ("256/399", "279/365/55", "256/437/54", "(4,51)", "(4,35)", "55 38 39",
                               "6324 6164 6888")),
                      ("raid6", ("256/392", "280/349/68", "256/420/56", "(4,53)", "(4,36)", "57 40 40",
                                 "6240 6004 6688"))):
        rs = [run("gf_inv", field, f) for f in FLOWS]
        same(f"{field} inverter cells, three flows", " ".join(cells(r) for r in rs), " ".join(st[:3]))
        same(f"{field} inverter fronts, written and delay", f"{front(rs[0])} {front(rs[2])}", f"{st[3]} {st[4]}")
        same(f"{field} inverter levels, three flows", " ".join(str(r["levels"]) for r in rs), st[5])
        same(f"{field} inverter transistors, three flows", " ".join(str(r["transistors"]) for r in rs), st[6])
    same("AES inverter area-flow front, pairs", len(run("gf_inv", "aes", "area")["front"]), 6)


def check_sweep() -> None:
    section("Growth with m, 2 to 32")
    ms = range(2, 33)
    polys = {m: int(run("gf_mul", f"sweep{m}", "written")["poly"], 16) for m in ms}
    require("every sweep polynomial is irreducible", all(rabin(polys[m]) and deg(polys[m]) == m for m in ms))
    same("trinomials and pentanomials", f"{sum(weight(p) == 3 for p in polys.values())} "
         f"{sum(weight(p) == 5 for p in polys.values())}", "23 8")
    require("written matrix and schoolbook: m^2 AND and the hand XOR count",
            all(cells(run("gf_mul", f"sweep{m}", "written")) == f"{m * m}/{matrix_xor(polys[m])}"
                and cells(run("gf_mul_school", f"sweep{m}", "written")) == f"{m * m}/{school_xor(polys[m])}"
                for m in ms))
    require("written matrix XOR levels are m - 1 + 1 = m",
            all(front(run("gf_mul", f"sweep{m}", "written")) == f"(1,{m})" for m in ms))
    same("sizes where the area flow changes the matrix form's cells",
         " ".join(str(m) for m in ms if cells(run("gf_mul", f"sweep{m}", "area"))
                  != cells(run("gf_mul", f"sweep{m}", "written"))), "2 3 24 26 29")
    same("m = 24: written, area flow", f"{cells(run('gf_mul', 'sweep24', 'written'))} "
         f"{cells(run('gf_mul', 'sweep24', 'area'))}", "576/621 582/619/8")
    require("matrix form: area flow never cheaper in transistors",
            all(run("gf_mul", f"sweep{m}", "area")["transistors"] >= run("gf_mul", f"sweep{m}", "written")["transistors"]
                for m in ms))
    require("matrix form: area flow never cheaper in ABC units",
            all(units(run("gf_mul", f"sweep{m}", "area")) >= units(run("gf_mul", f"sweep{m}", "written"))
                for m in ms))
    same("m = 24: ABC units written, area flow", f"{units(run('gf_mul', 'sweep24', 'written'))} "
         f"{units(run('gf_mul', 'sweep24', 'area'))}", "5409 5439")
    best = {m: min(xor_levels(run(d, f"sweep{m}", "delay")) for d in DESIGNS[:2]) for m in ms}
    require("no delay-flow netlist goes below the bound", all(best[m] >= bound(polys[m]) for m in ms))
    same("sizes where the better one meets the bound", sum(best[m] == bound(polys[m]) for m in ms), 23)
    same("sizes one level above it", " ".join(str(m) for m in ms if best[m] == bound(polys[m]) + 1),
         "13 14 16 24 26 27 31 32")
    same("of those, sizes whose polynomial is a pentanomial",
         " ".join(str(m) for m in ms if best[m] == bound(polys[m]) + 1 and weight(polys[m]) == 5),
         "13 16 24 26 27 32")
    same("bound at m = 2, 8, 16, 32", " ".join(str(bound(polys[m])) for m in (2, 8, 16, 32)), "2 5 6 7")
    same("written schoolbook XOR levels, m = 8, 16, 32",
         " ".join(str(xor_levels(run("gf_mul_school", f"sweep{m}", "written"))) for m in (8, 16, 32)), "12 20 37")
    same("XOR per AND at m = 32: matrix, schoolbook written",
         f"{dec(1085 / 1024, 2)} {dec(1104 / 1024, 2)}", "1.06 1.08")


def main() -> None:
    check_record()
    check_gf4()
    check_prices()
    check_six()
    check_sharing()
    check_depth()
    check_karatsuba()
    check_digit()
    check_small()
    check_sweep()
    print("\nAll chapter 46 numbers reproduced.")


if __name__ == "__main__":
    main()
