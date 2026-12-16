"""Recompute every number in chapter 45 of Error Correction Coding, Project: GF Arithmetic Library.

    python3 python/ch45_project_gf_arithmetic_library.py

The chapter builds a SystemVerilog library for GF(2^m) whose two parameters are the size m and the field
polynomial p(x): a multiplier in two forms, the Mastrovito matrix and the schoolbook product followed by
reduction, a squarer, a multiplier by a fixed constant and an Itoh-Tsujii inverter. It checks them in
four fields exhaustively, GF(2^4) with x^4 + x + 1 (0x13), GF(2^5) with x^5 + x^2 + 1 (0x25) and the
two byte fields of AES (0x11B) and RAID-6 (0x11D), and in two wide fields by sampling, GF(2^16) with
x^16 + x^12 + x^3 + x + 1 (0x1100B) and GF(2^32) with x^32 + x^7 + x^3 + x^2 + 1 (0x10000008D). This
script recomputes from the definitions the gate counts of each part before synthesis, the steps of the
inverter, the values of FIPS 197 that the chapter checks, the two planted faults and how many vectors
each one disturbs, the arithmetic of random testing and the cost of exhaustive testing as m grows. It
then reads the two records the chapter's tool runs left in data/ch45/, gf_bench.json from
tb/gf/run_gf.py and gf_formal.json from formal/gf/run_formal_gf.py, and checks every count, verdict and
time the chapter quotes from them. Each value computed here is printed beside the value the chapter
gives, and the script stops with a non-zero exit status at the first disagreement.

A field element is held as an integer whose bit k is the coefficient of x^k, as in the SystemVerilog. A
gate count is a count of two-input gates with no sharing between rows unless the line says otherwise: an
output bit that is the sum of w terms costs w - 1 XOR gates.

Python 3.10 or later, standard library only.
"""

import json
import math
import sys
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch45"

# (name, m, p(x), the constant G of the constant multiplier), the four fields checked exhaustively.
FIELDS = (("gf16", 4, 0x13, 0x09), ("gf32", 5, 0x25, 0x02), ("aes", 8, 0x11B, 0x02), ("raid6", 8, 0x11D, 0x02))
# The two wide fields, checked by sampling.
WIDE = (("wide16", 16, 0x1100B), ("wide32", 32, 0x10000008D))
P_AES, P_RAID = 0x11B, 0x11D


def same(label: str, computed, stated) -> None:
    print(f"  {label:<62} {str(computed):<16} {stated}")
    if computed != stated:
        print(f"MISMATCH in '{label}': computed {computed!r}, the chapter states {stated!r}")
        sys.exit(1)


def require(label: str, condition: bool) -> None:
    print(f"  {label:<62} {'holds' if condition else 'FAILS'}")
    if not condition:
        print(f"MISMATCH: '{label}' does not hold")
        sys.exit(1)


def section(title: str) -> None:
    print(f"\n{title}")


def hx(v: int) -> str:
    return f"0x{v:02X}"


def bits(v: int, m: int) -> str:
    """An element written as m bits, the coefficient of x^(m-1) first."""
    return format(v, f"0{m}b")


def ints(vs) -> str:
    return " ".join(str(v) for v in vs)


def hexes(vs) -> str:
    return " ".join(f"{v:02X}" for v in vs)


def dec(v, places: int = 5) -> str:
    """A number as a decimal with at most `places` digits after the point and no trailing zeros."""
    s = f"{float(v):.{places}f}"
    return s.rstrip("0").rstrip(".") if "." in s else s


# Polynomials over GF(2) as integers ------------------------------------------------------------------------

def deg(p: int) -> int:
    return p.bit_length() - 1


def weight(v: int) -> int:
    return bin(v).count("1")


def clmul(a: int, b: int) -> int:
    """The carry-less product: the sum of a shifted by j places over the bits b_j that are 1."""
    d, j = 0, 0
    while b >> j:
        if b >> j & 1:
            d ^= a << j
        j += 1
    return d


def polymod(d: int, p: int) -> int:
    """The remainder of d(x) divided by p(x), by long division."""
    dp = deg(p)
    while d and deg(d) >= dp:
        d ^= p << (deg(d) - dp)
    return d


def mulmod(a: int, b: int, p: int) -> int:
    return polymod(clmul(a, b), p)


def times_x(v: int, p: int) -> int:
    """One step of a column of the matrix multiplier: shift up, and add p(x) when the top bit leaves."""
    v <<= 1
    return v ^ p if v >> deg(p) & 1 else v


def power(a: int, e: int, p: int) -> int:
    r = 1
    while e:
        if e & 1:
            r = mulmod(r, a, p)
        a = mulmod(a, a, p)
        e >>= 1
    return r


def polygcd(a: int, b: int) -> int:
    while b:
        a, b = b, polymod(a, b)
    return a


def prime_factors(n: int) -> list:
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def x_to_2_to(k: int, p: int) -> int:
    """x^(2^k) mod p(x), by squaring x k times."""
    v = 2
    for _ in range(k):
        v = mulmod(v, v, p)
    return v


def rabin(p: int) -> bool:
    """Rabin's test: p(x) of degree n is irreducible exactly when x^(2^n) = x mod p(x) and, for every
    prime r dividing n, x^(2^(n/r)) - x shares no factor with p(x)."""
    n = deg(p)
    if x_to_2_to(n, p) != 2:
        return False
    return all(polygcd(p, x_to_2_to(n // r, p) ^ 2) == 1 for r in prime_factors(n))


# Gate counts before synthesis ------------------------------------------------------------------------------

def matrix_xor(p: int) -> int:
    """XOR gates of the matrix multiplier built as hdl/gf/gf_mul.sv builds it: each of the m - 1 steps
    from one column to the next adds the outgoing top bit into the positions 1 to m - 1 where p(x) has a
    term, and each of the m rows sums m products."""
    m = deg(p)
    return (m - 1) * weight(p & ((1 << m) - 2)) + m * (m - 1)


def reduction_ones(p: int) -> list:
    """The ones in x^k mod p(x) for k = m to 2m - 2: where the schoolbook product's high bits land."""
    m = deg(p)
    return [weight(polymod(1 << k, p)) for k in range(m, 2 * m - 1)]


def school_xor(p: int) -> int:
    m = deg(p)
    return (m - 1) * (m - 1) + sum(reduction_ones(p))


def rows_of(cols: list, m: int) -> list:
    """Turn the columns of an m-by-m bit matrix into its rows, each row a mask over the inputs."""
    return [sum((cols[j] >> i & 1) << j for j in range(m)) for i in range(m)]


def square_rows(p: int) -> list:
    m = deg(p)
    return rows_of([polymod(1 << (2 * j), p) for j in range(m)], m)


def constant_rows(g: int, p: int) -> list:
    m = deg(p)
    return rows_of([mulmod(g, 1 << j, p) for j in range(m)], m)


def naive_cost(rows: list) -> int:
    return sum(max(weight(r) - 1, 0) for r in rows)


def greedy_cost(rows: list, m: int) -> int:
    """The greedy sharing pass of GF Multiplier Architectures: repeatedly compute the pair of signals
    that appears together in the most rows and replace the pair by its sum in those rows, ties going to
    the pair whose first and then second signal was made earliest, then sum what is left."""
    sets = [[k for k in range(m) if r >> k & 1] for r in rows]
    signals, made = m, 0
    while True:
        best, pair = 1, None
        for s in range(signals):
            for t in range(s + 1, signals):
                n = sum(1 for row in sets if s in row and t in row)
                if n > best:
                    best, pair = n, (s, t)
        if pair is None:
            break
        s, t = pair
        for row in sets:
            if s in row and t in row:
                row.remove(s)
                row.remove(t)
                row.append(signals)
        signals += 1
        made += 1
    return made + sum(max(len(row) - 1, 0) for row in sets)


# The inverter ----------------------------------------------------------------------------------------------

def itoh_tsujii(a: int, p: int) -> tuple:
    """The inverter of hdl/gf/gf_inv.sv step by step, with g_k = a^(2^k - 1). The bits of n = m - 1 are
    read from the top: each bit below the top doubles k, by g_2k = (g_k)^(2^k) g_k, and a bit equal to 1
    then adds one, by g_(k+1) = (g_k)^2 a. The inverse is (g_n)^2. Returns (inverse, the exponents k,
    the values g_k, multiplications, squarings)."""
    m = deg(p)
    n = m - 1
    g, k = a, 1
    ks, vals, muls, sqrs = [1], [a], 0, 0
    for i in range(n.bit_length() - 2, -1, -1):
        t = g
        for _ in range(k):
            t = mulmod(t, t, p)
            sqrs += 1
        g = mulmod(t, g, p)
        muls += 1
        k *= 2
        ks.append(k)
        vals.append(g)
        if n >> i & 1:
            g = mulmod(mulmod(g, g, p), a, p)
            sqrs += 1
            muls += 1
            k += 1
            ks.append(k)
            vals.append(g)
    return mulmod(g, g, p), ks, vals, muls, sqrs + 1


def chain_counts(m: int) -> tuple:
    """Multiplications and squarings of the chain for size m, by the formula."""
    n = m - 1
    return n.bit_length() - 1 + weight(n) - 1, m - 1


def zero_branch(m: int) -> bool:
    """Whether some bit of n = m - 1 below its top is 0, so the inverter builds a step with no add-one."""
    n = m - 1
    return weight(n) < n.bit_length()


def inverse_euclid(a: int, p: int) -> int:
    """The inverse by the extended Euclidean algorithm on polynomials, and 0 for a = 0."""
    if a == 0:
        return 0
    r0, r1, u0, u1 = p, a, 0, 1
    while r1 != 1:
        s = deg(r0) - deg(r1)
        if s < 0:
            r0, r1, u0, u1 = r1, r0, u1, u0
            continue
        r0 ^= r1 << s
        u0 ^= u1 << s
    return polymod(u1, p)


# The checks ------------------------------------------------------------------------------------------------

def check_fields() -> None:
    section("The fields of the library")
    stated = {"gf16": 3, "gf32": 3, "aes": 5, "raid6": 5, "wide16": 5, "wide32": 5}
    for name, m, p, *_ in FIELDS + WIDE:
        same(f"{name}: degree of p(x) = 0x{p:X}", deg(p), m)
        same(f"{name}: terms in p(x)", weight(p), stated[name])
        require(f"{name}: p(x) irreducible by Rabin's test", rabin(p))
    same("elements of GF(2^4)", 1 << 4, 16)
    same("elements of GF(2^32)", 1 << 32, 4294967296)


def check_multipliers() -> None:
    section("Multiplying two ways")
    p = 0x13
    a, b = 0xD, 0x6
    cols = [a]
    for _ in range(3):
        cols.append(times_x(cols[-1], p))
    same("GF(2^4): columns x^j a for a = 1101", " ".join(bits(c, 4) for c in cols), "1101 1001 0001 0010")
    c = 0
    for j in range(4):
        if b >> j & 1:
            c ^= cols[j]
    same("GF(2^4): product of 1101 and 0110 by the columns", bits(c, 4), "1000")
    same("GF(2^4): the carry-less product of 1101 and 0110", bits(clmul(a, b), 7), "0101110")
    same("GF(2^4): the same product reduced by long division", bits(mulmod(a, b, p), 4), "1000")
    same("GF(2^4): product of 1101 and 1011, the example in gf_mul.sv", bits(mulmod(a, 0b1011, p), 4), "0110")
    stated = {"gf16": (16, 15, 15, "2 2 2"), "gf32": (25, 24, 25, "2 2 2 3"),
              "aes": (64, 77, 78, "4 4 4 4 5 4 4"), "raid6": (64, 77, 77, "4 4 4 4 5 4 3"),
              "wide16": (256, 285, 340, ""), "wide32": (1024, 1085, 1104, "")}
    for name, m, p, *_ in FIELDS + WIDE:
        w = weight(p)
        and_, mx, sx, ones = stated[name]
        same(f"{name}: AND gates of either multiplier", m * m, and_)
        same(f"{name}: XOR gates, matrix form", matrix_xor(p), mx)
        require(f"{name}: matrix count equals (m - 1)(m + w - 2)", matrix_xor(p) == (m - 1) * (m + w - 2))
        same(f"{name}: XOR gates, schoolbook and reduction", school_xor(p), sx)
        if ones:
            same(f"{name}: ones in x^k mod p(x), k = m to 2m - 2", ints(reduction_ones(p)), ones)
    same("schoolbook product XOR gates at m = 8", 7 * 7, 49)
    same("wide16: reduction XOR gates", sum(reduction_ones(0x1100B)), 115)
    same("FIPS 197: {57}{83}", hx(mulmod(0x57, 0x83, P_AES)), "0xC1")
    same("FIPS 197: {57}{13}", hx(mulmod(0x57, 0x13, P_AES)), "0xFE")


def check_linear() -> None:
    section("Squaring and constant multiplication")
    rows = square_rows(0x13)
    same("GF(2^4): squarer rows c0 c1 c2 c3 as masks over a3..a0",
         " ".join(bits(r, 4) for r in rows), "0101 0100 1010 1000")
    stated = {"gf16": (6, 2, 2), "gf32": (8, 3, 3), "aes": (21, 13, 10), "raid6": (20, 12, 10),
              "wide16": (71, 55, 26)}
    for name, m, p, *_ in FIELDS + WIDE[:1]:
        rows = square_rows(p)
        ones, naive, greedy = stated[name]
        same(f"{name}: ones in the squaring matrix", sum(weight(r) for r in rows), ones)
        same(f"{name}: squarer XOR gates, row by row", naive_cost(rows), naive)
        same(f"{name}: squarer XOR gates, greedy sharing", greedy_cost(rows, m), greedy)
    same("wide32: squarer XOR gates, row by row", naive_cost(square_rows(0x10000008D)), 57)
    stated_c = {"gf16": 1, "gf32": 1, "aes": 3, "raid6": 3}
    for name, m, p, g in FIELDS:
        same(f"{name}: XOR gates to multiply by {hx(g)}", naive_cost(constant_rows(g, p)), stated_c[name])
    same("GF(2^4): rows of multiplication by 1001", " ".join(bits(r, 4) for r in constant_rows(0x9, 0x13)),
         "0011 0100 1000 0001")
    same("GF(2^4): 1001 is x^14", bits(power(2, 14, 0x13), 4), "1001")
    same("GF(2^4): x times 1001", bits(mulmod(2, 0x9, 0x13), 4), "0001")
    same("wide16: XOR gates to multiply by 0x0002", naive_cost(constant_rows(0x02, 0x1100B)), 3)
    same("wide32: XOR gates to multiply by 0x00000002", naive_cost(constant_rows(0x02, 0x10000008D)), 3)
    same("aes: XOR gates to multiply by 0x03", naive_cost(constant_rows(0x03, P_AES)), 11)


def check_inverter() -> None:
    section("The inverter")
    stated = {4: ("1 2 3", 2, 3, 2), 5: ("1 2 4", 2, 4, 3), 8: ("1 2 3 6 7", 4, 7, 6),
              10: ("1 2 4 8 9", 4, 9, 8), 16: ("1 2 3 6 7 14 15", 6, 15, 14),
              32: ("1 2 3 6 7 14 15 30 31", 8, 31, 30)}
    polys = {4: 0x13, 5: 0x25, 8: P_AES, 10: 0x409, 16: 0x1100B, 32: 0x10000008D}
    for m, (ks, mu, sq, fermat) in stated.items():
        _, kk, _, muls, sqrs = itoh_tsujii(2, polys[m])
        same(f"m = {m}: exponents k of the chain", ints(kk), ks)
        same(f"m = {m}: multiplications", muls, mu)
        same(f"m = {m}: squarings", sqrs, sq)
        require(f"m = {m}: counts match floor(log2 n) + wt(n) - 1 and m - 1", chain_counts(m) == (muls, sqrs))
        same(f"m = {m}: multiplications by Fermat's a^(2^m - 2)", m - 2, fermat)
    inv, kk, vals, muls, sqrs = itoh_tsujii(0x53, P_AES)
    same("aes: g_1 g_2 g_3 g_6 g_7 for a = 0x53", hexes(vals), "53 C3 9E 42 8C")
    same("aes: inverse of 0x53", hx(inv), "0xCA")
    same("aes: 0x53 times 0xCA", hx(mulmod(0x53, 0xCA, P_AES)), "0x01")
    same("aes: inverse of 0x00 by the chain", hx(itoh_tsujii(0, P_AES)[0]), "0x00")
    for name, m, p, _ in FIELDS:
        ok = all(itoh_tsujii(a, p)[0] == inverse_euclid(a, p) == power(a, (1 << m) - 2, p)
                 for a in range(1 << m))
        require(f"{name}: chain, Euclid and Fermat agree on every element", ok)
    binary = {4: "11", 5: "100", 8: "111", 10: "1001", 16: "1111", 32: "11111"}
    reached = {4: "no", 5: "yes", 8: "no", 10: "yes", 16: "no", 32: "no"}
    for m in binary:
        same(f"m = {m}: n = m - 1 in binary", format(m - 1, "b"), binary[m])
        same(f"m = {m}: a step with no add-one is built", "yes" if zero_branch(m) else "no", reached[m])
    gates = {"gf16": (32, 36), "gf32": (50, 60), "aes": (256, 399), "raid6": (256, 392)}
    for name, m, p, _ in FIELDS:
        mu, sq = chain_counts(m)
        and_, xor_ = gates[name]
        same(f"{name}: inverter AND gates", mu * m * m, and_)
        same(f"{name}: inverter XOR gates, row by row", mu * matrix_xor(p) + sq * naive_cost(square_rows(p)), xor_)
    same("aes: inverter XOR gates with the 10-gate squarer",
         4 * matrix_xor(P_AES) + 7 * greedy_cost(square_rows(P_AES), 8), 378)


def check_vectors() -> None:
    section("The vectors the model writes")
    stated = {"gf16": 304, "gf32": 1120, "aes": 66304, "raid6": 66304}
    for name, m, _, _ in FIELDS:
        same(f"{name}: products, squares, constant products and inverses", (1 << 2 * m) + 3 * (1 << m),
             stated[name])


def check_faults() -> None:
    section("Two faults the bench must catch")
    bug = sum(1 for a in range(256) for b in range(256)
              if polymod(clmul(a, b) ^ (a & b & 1), P_AES) != mulmod(a, b, P_AES))
    same("aes: products the dropped a0 b0 term changes", bug, 16384)
    same("aes: as a fraction of 65,536", dec(bug / 65536, 4), "0.25")
    differ = agree = no_reduction = 0
    agree_set_is_small = True
    for a in range(256):
        for b in range(256):
            if mulmod(a, b, P_AES) != mulmod(a, b, P_RAID):
                differ += 1
            else:
                agree += 1
                agree_set_is_small &= clmul(a, b) < 256
            no_reduction += clmul(a, b) < 256
    same("0x11B against 0x11D: products that differ", differ, 63232)
    same("0x11B against 0x11D: products that agree", agree, 2304)
    same("pairs whose carry-less product is below x^8", no_reduction, 2304)
    require("every agreeing pair is one that needs no reduction", agree_set_is_small and agree == no_reduction)
    same("pairs of nonzero a, b with deg a + deg b at most 7", sum((s + 1) << s for s in range(8)), 1793)
    same("pairs with a = 0 or b = 0", 256 + 256 - 1, 511)
    same("0x11B against 0x11D: squares that differ",
         sum(1 for a in range(256) if mulmod(a, a, P_AES) != mulmod(a, a, P_RAID)), 240)
    same("0x11B against 0x11D: products by 0x02 that differ",
         sum(1 for a in range(256) if mulmod(a, 2, P_AES) != mulmod(a, 2, P_RAID)), 128)
    same("0x11B against 0x11D: inverses that differ",
         sum(1 for a in range(256) if inverse_euclid(a, P_AES) != inverse_euclid(a, P_RAID)), 254)
    same("0x11B: elements failing a times inv(a) = 1",
         sum(1 for a in range(1, 256) if mulmod(a, inverse_euclid(a, P_AES), P_AES) != 1), 0)
    same("0x57 times 0x83 reduced by 0x11D", hx(mulmod(0x57, 0x83, P_RAID)), "0x31")
    same("0x05 times 0x07 by either polynomial", hx(mulmod(5, 7, P_AES)) + " " + hx(mulmod(5, 7, P_RAID)),
         "0x1B 0x1B")


def check_random() -> None:
    section("Why a random sample is not enough")
    n = math.ceil(math.log(1e-6) / math.log(0.75))
    same("draws to miss the a0 b0 fault with chance below 10^-6", n, 49)
    same("chance of missing it in 48 draws, times 10^6", dec(0.75 ** 48 * 1e6, 3), "1.007")
    same("chance of missing it in 49 draws, times 10^6", dec(0.75 ** 49 * 1e6, 3), "0.755")
    one = math.ceil(math.log(0.01) / math.log1p(-2.0 ** -16))
    same("draws to find a one-pair fault with chance 0.99, m = 8", one, 301803)
    same("as a multiple of the 65,536 exhaustive pairs", dec(one / 65536, 2), "4.61")
    same("chance 65,536 random draws find a one-pair fault", dec(1 - (1 - 2.0 ** -16) ** 65536, 3), "0.632")
    zero = math.ceil(math.log(0.01) / math.log1p(-1 / 256))
    same("draws to test inv(0) with chance 0.99", zero, 1177)
    same("as a multiple of the 256 elements", dec(zero / 256, 2), "4.6")
    same("zeros after the point in 0.75^10000", math.floor(-10000 * math.log10(0.75)), 1249)
    same("chance 10,000 random draws find a one-pair fault", dec(1 - (1 - 2.0 ** -16) ** 10000, 2), "0.14")


def load(name: str) -> dict:
    with open(DATA / name, encoding="utf-8") as f:
        return json.load(f)


def check_bench() -> None:
    section("The bench, from data/ch45/gf_bench.json")
    runs = load("gf_bench.json")["runs"]
    keys = ("mul_matrix_bad", "mul_school_bad", "sqr_bad", "cmul_bad", "inv_bad", "inv_check_bad")
    stated = {"gf16": (4, 0x13, 256, 16, "0 0 0 0 0 0"), "gf32": (5, 0x25, 1024, 32, "0 0 0 0 0 0"),
              "aes": (8, 0x11B, 65536, 256, "0 0 0 0 0 0"), "raid6": (8, 0x11D, 65536, 256, "0 0 0 0 0 0"),
              "aes_bug": (8, 0x11B, 65536, 256, "0 16384 0 0 0 0"),
              "wrong_poly": (8, 0x11B, 65536, 256, "63232 63232 240 128 254 0")}
    for name, (m, p, pairs, elems, bad) in stated.items():
        r = runs[name]
        same(f"{name}: m and p(x)", f"{r['m']} {r['poly']:X}", f"{m} {p:X}")
        same(f"{name}: pairs and elements checked", f"{r['counts']['pairs']} {r['counts']['elems']}",
             f"{pairs} {elems}")
        same(f"{name}: mismatches, mul mul_school sqr cmul inv inv_check",
             ints(r["counts"][k] for k in keys), bad)
    same("wrong_poly: vectors written for", f"{runs['wrong_poly']['checked_against']:X}", "11D")
    same("aes: seconds to check every pair and element", dec(runs["aes"]["seconds"], 3), "0.054")
    for name, m, p in WIDE:
        r = runs[name]
        same(f"{name}: values of a and of b sampled", f"{r['slice_a']} {r['span_b']}", "256 65536")
        same(f"{name}: pairs checked", r["counts"]["pairs"], 16777216)
        same(f"{name}: mismatches, matrix against schoolbook and a inv(a)",
             f"{r['counts']['mul_school_bad']} {r['counts']['inv_check_bad']}", "0 0")
    same("wide16: seconds for the sample", dec(runs["wide16"]["seconds"], 3), "4.249")
    same("wide32: seconds for the sample", dec(runs["wide32"]["seconds"], 3), "15.448")
    same("wide16: share of all pairs sampled, 1 in", (1 << 32) // 16777216, 256)


def check_cost() -> None:
    section("What exhaustive costs")
    stated = {4: 256, 5: 1024, 8: 65536, 10: 1048576, 16: 4294967296, 32: 18446744073709551616}
    for m, pairs in stated.items():
        same(f"m = {m}: pairs a, b", 1 << 2 * m, pairs)
    same("m = 32: pairs, rounded", f"{float(1 << 64):.2e}", "1.84e+19")
    runs = load("gf_bench.json")["runs"]
    s16 = runs["wide16"]["seconds"] * (1 << 32) / runs["wide16"]["counts"]["pairs"]
    same("m = 16: every pair at the measured rate, minutes", dec(s16 / 60, 1), "18.1")
    rate32 = runs["wide32"]["counts"]["pairs"] / runs["wide32"]["seconds"]
    years = 2.0 ** 64 / rate32 / (365.25 * 86400)
    same("m = 32: pairs per second measured", round(rate32), 1086045)
    same("m = 32: every pair at the measured rate, years", round(years / 1000) * 1000, 538000)


def check_formal() -> None:
    section("A proof instead of a count, from data/ch45/gf_formal.json")
    rec = load("gf_formal.json")
    same("time limit per task, seconds", dec(rec["limit_seconds"], 1), "300")
    stated = (("all_gf16", "PASS", "0.4"), ("all_gf32", "PASS", "0.4"), ("all_aes", "PASS", "46.9"),
              ("all_raid6", "PASS", "44"), ("equiv_gf16", "PASS", "0.6"), ("equiv_aes", "PASS", "13.3"),
              ("comm_gf16", "PASS", "0.4"), ("comm_aes", "PASS", "12.9"), ("inv_gf16", "PASS", "0.5"),
              ("inv_aes", "PASS", "0.4"), ("sqr_gf16", "PASS", "0.4"), ("sqr_aes", "PASS", "0.4"),
              ("cmul_gf16", "PASS", "0.4"), ("cmul_aes", "PASS", "0.4"), ("equiv_wide16", "TIMEOUT", "300"),
              ("equiv_wide32", "TIMEOUT", "300"), ("comm_wide16", "TIMEOUT", "300"),
              ("comm_wide32", "TIMEOUT", "300"), ("inv_wide16", "PASS", "102.4"),
              ("inv_wide32", "TIMEOUT", "300"), ("sqr_wide16", "PASS", "19.6"),
              ("sqr_wide32", "TIMEOUT", "300"), ("cmul_wide16", "PASS", "0.5"), ("cmul_wide32", "PASS", "0.9"),
              ("cover_aes", "PASS", "0.5"), ("vacuous_prove_aes", "PASS", "0.4"),
              ("vacuous_cover_aes", "FAIL", "0.5"), ("bug_aes", "FAIL", "0.6"))
    for task, status, seconds in stated:
        t = rec["tasks"][task]
        same(f"{task}: verdict and seconds", f"{t['status']} {dec(t['seconds'], 1)}", f"{status} {seconds}")
    same("tasks run", len(rec["tasks"]), 28)
    for status, count in (("PASS", 20), ("TIMEOUT", 6), ("FAIL", 2)):
        same(f"tasks ending {status}", sum(t["status"] == status for t in rec["tasks"].values()), count)
    apart = sum(rec["tasks"][f"{c}_aes"]["seconds"] for c in ("equiv", "comm", "inv", "sqr", "cmul"))
    same("aes: the five guarantees proved one at a time, seconds in all", dec(apart, 1), "27.4")
    unexpected = [k for k, t in rec["tasks"].items() if t["status"] not in t["expected"].split("|")]
    same("tasks whose verdict differs from the one expected", len(unexpected), 0)


def main() -> None:
    check_fields()
    check_multipliers()
    check_linear()
    check_inverter()
    check_vectors()
    check_faults()
    check_random()
    check_bench()
    check_cost()
    check_formal()
    print("\nAll chapter 45 numbers reproduced.")


if __name__ == "__main__":
    main()
