"""Reproduce every number in chapter 35 of Error Correction Coding, "Constructing Galois Fields".

Needs Python 3.10 or later and nothing beyond the standard library:

    python3 python/ch35_constructing_galois_fields.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees. All
the arithmetic is on whole numbers, so every comparison is exact.

An element of GF(2^m) is a whole number below 2^m whose bit i is the
coefficient of x^i, so a word, a polynomial of degree below m and a vector of m
bits are the same number. Addition is XOR, and multiplication is the carry-less
product followed by reduction modulo the field's polynomial, also held as a
whole number. An element c0 + c1*beta of GF(9) is the number c0 + 3*c1 and is
written as the two digits c1 c0, high digit first, the way the chapter writes
the bits of a binary word. A quadratic x^2 + b*x + c over GF(3) is the pair
(b, c).

The checks enumerate rather than sample. Every table multiplication is checked
against direct multiplication on every pair of nonzero elements, every Zech
addition against direct addition on every pair, and the counts of irreducible
and primitive polynomials come from testing every polynomial of each degree.

The module also holds the power tables that ch35_charts.py draws, so the charts
and this check share one source.
"""

import sys
from math import gcd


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


def joined(values) -> str:
    return " ".join(str(v) for v in values)


# ---------------------------------------------------------------------------
# Polynomials over GF(2) as whole numbers: bit i is the coefficient of x^i.

def deg2(a: int) -> int:
    """The degree, with -1 standing for the zero polynomial."""
    return a.bit_length() - 1


def clmul(a: int, b: int) -> int:
    """The carry-less product: shift and XOR, so no carry ever crosses a column."""
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def mod2(f: int, g: int) -> int:
    while f and deg2(f) >= deg2(g):
        f ^= g << (deg2(f) - deg2(g))
    return f


def mulmod(a: int, b: int, p: int) -> int:
    return mod2(clmul(a, b), p)


def bits(a: int, width: int) -> str:
    return format(a, f"0{width}b")


def words(values, width: int) -> str:
    return " ".join(bits(v, width) for v in values)


def times_alpha(a: int, p: int) -> int:
    """Multiply by x and reduce: one shift, then the modulus XORed in if the top bit fell out."""
    a <<= 1
    if a >> deg2(p) & 1:
        a ^= p
    return a


def power_list(a: int, p: int) -> list:
    """a^0, a^1, ... up to the power just before 1 comes back."""
    out, v = [1], a
    while v != 1:
        out.append(v)
        v = mulmod(v, a, p)
        if len(out) > 1 << deg2(p):
            raise SystemExit("the powers never return to 1")
    return out


def order2(a: int, p: int) -> int:
    return len(power_list(a, p))


def is_irreducible2(p: int) -> bool:
    m = deg2(p)
    return m >= 1 and all(mod2(p, d) for d in range(2, 1 << (m // 2 + 1)) if 1 <= deg2(d) <= m // 2)


def is_primitive2(p: int) -> bool:
    return is_irreducible2(p) and order2(2, p) == (1 << deg2(p)) - 1


def log_table(p: int) -> dict:
    return {v: k for k, v in enumerate(power_list(2, p))}


def zech2(p: int) -> list:
    """Z(n) for n = 1, ..., q - 2, where alpha^Z(n) = 1 + alpha^n."""
    pw, lg = power_list(2, p), log_table(p)
    return [lg[pw[n] ^ 1] for n in range(1, len(pw))]


def xor_count(p: int) -> int:
    """XOR gates in the multiply-by-alpha circuit: one for each middle term of p."""
    return bin(p).count("1") - 2


# ---------------------------------------------------------------------------
# GF(9) as GF(3)[x]/(x^2 + b x + c): c0 + c1*beta is the number c0 + 3*c1.

def mul9(u: int, v: int, b: int, c: int) -> int:
    u0, u1, v0, v1 = u % 3, u // 3, v % 3, v // 3
    k0, k1, k2 = u0 * v0, u0 * v1 + u1 * v0, u1 * v1
    # x^2 = -b x - c
    r0 = (k0 - c * k2) % 3
    r1 = (k1 - b * k2) % 3
    return r0 + 3 * r1


def add9(u: int, v: int) -> int:
    return (u % 3 + v % 3) % 3 + 3 * ((u // 3 + v // 3) % 3)


def word9(u: int) -> str:
    return f"{u // 3}{u % 3}"


def words9(values) -> str:
    return " ".join(word9(v) for v in values)


def power_list9(a: int, b: int, c: int) -> list:
    out, v = [1], a
    while v != 1:
        out.append(v)
        v = mul9(v, a, b, c)
        if len(out) > 9:
            raise SystemExit("the powers never return to 1")
    return out


def order9(a: int, b: int, c: int) -> int:
    return len(power_list9(a, b, c))


def irreducible_quadratic3(b: int, c: int) -> bool:
    return all((r * r + b * r + c) % 3 for r in range(3))


def zech9(b: int, c: int) -> list:
    """Z(n) for n = 0, ..., 7 as strings, with -inf where 1 + beta^n is 0."""
    pw = power_list9(3, b, c)
    lg = {v: k for k, v in enumerate(pw)}
    out = []
    for n in range(8):
        s = add9(1, pw[n])
        out.append("-inf" if s == 0 else str(lg[s]))
    return out


# Shared with ch35_charts.py --------------------------------------------------

GF4 = 0b111
GF8 = 0b1011
GF8_OTHER = 0b1101
GF16 = 0b10011
GF16_FLAT = 0b11111
GF16_MIRROR = 0b11001
GF9_PRIMITIVE = (1, 2)
GF9_ROOT_OF_MINUS_ONE = (0, 1)
BETA = 3


def gf16_powers(p: int = GF16) -> list:
    return power_list(2, p)


def gf9_powers() -> list:
    return power_list9(BETA, *GF9_PRIMITIVE)


# ---------------------------------------------------------------------------

def check_opening() -> None:
    section("The opening example: the powers of alpha in GF(2)[x]/(x^3 + x + 1)")
    pw = power_list(2, GF8)
    same("alpha^0 to alpha^6", words(pw, 3), "001 010 100 011 110 111 101")
    same("alpha^7", bits(mulmod(pw[6], 2, GF8), 3), "001")
    require("the seven powers are the seven nonzero words", sorted(pw) == list(range(1, 8)))
    lg = log_table(GF8)
    same("exponents of 110 and 111", joined([lg[0b110], lg[0b111]]), "4 5")
    same("4 + 5 reduced mod 7", (4 + 5) % 7, 2)
    same("110 times 111 through the exponents", bits(pw[(lg[0b110] + lg[0b111]) % 7], 3), "100")
    same("(x^2 + x)(x^2 + x + 1) before reduction", bits(clmul(0b110, 0b111), 5), "10010")
    same("110 times 111 by long multiplication", bits(mulmod(0b110, 0b111, GF8), 3), "100")
    inverses = [pw[(7 - lg[w]) % 7] for w in range(1, 8)]
    same("inverses of 001 to 111 through the exponents", words(inverses, 3), "001 101 110 111 010 011 100")


def check_powers() -> None:
    section("Powers of a single element")
    for name, p in (("GF(4)", GF4), ("GF(8)", GF8), ("GF(16)", GF16)):
        require(f"in {name} every nonzero element's powers return to 1",
                all(order2(a, p) <= (1 << deg2(p)) - 1 for a in range(1, 1 << deg2(p))))
    require("in GF(9) every nonzero element's powers return to 1",
            all(order9(a, *GF9_PRIMITIVE) <= 8 for a in range(1, 9)))
    orders8 = [order2(a, GF8) for a in range(1, 8)]
    same("orders of 001 to 111 in GF(8)", joined(orders8), "1 7 7 7 7 7 7")
    require("alpha^a = alpha^b exactly when a = b mod 7, a, b in 0..20",
            all((power_list(2, GF8)[a % 7] == power_list(2, GF8)[b % 7]) == ((a - b) % 7 == 0)
                for a in range(21) for b in range(21)))
    pw = power_list(2, GF8)
    require("alpha^a alpha^b = alpha^((a + b) mod 7) for all a, b",
            all(mulmod(pw[a], pw[b], GF8) == pw[(a + b) % 7] for a in range(7) for b in range(7)))


def check_gf4() -> None:
    section("The field with four elements")
    irr = [p for p in range(4, 8) if is_irreducible2(p)]
    same("irreducible polynomials of degree 2 over GF(2)", joined(bits(p, 3) for p in irr), "111")
    same("alpha^0, alpha^1, alpha^2 modulo x^2 + x + 1", words(power_list(2, GF4), 2), "01 10 11")
    same("alpha^3", bits(mulmod(0b11, 0b10, GF4), 2), "01")
    add_rows = [words([a ^ b for b in range(4)], 2) for a in range(4)]
    same("addition table, row 11", add_rows[3], "11 10 01 00")
    mul_rows = [words([mulmod(a, b, GF4) for b in range(4)], 2) for a in range(4)]
    same("multiplication table, row 10", mul_rows[2], "00 10 11 01")
    same("multiplication table, row 11", mul_rows[3], "00 11 01 10")
    same("orders of 01, 10, 11", joined(order2(a, GF4) for a in range(1, 4)), "1 3 3")
    same("11 times 11", bits(mulmod(3, 3, GF4), 2), "10")
    same("10 times 11", bits(mulmod(2, 3, GF4), 2), "01")


def check_gf8() -> None:
    section("Three representations of GF(8)")
    lg = log_table(GF8)
    same("exponent of each word 001 to 111", joined(lg[w] for w in range(1, 8)), "0 1 3 2 6 4 5")
    irr = [p for p in range(8, 16) if is_irreducible2(p)]
    same("irreducible cubics over GF(2)", joined(bits(p, 4) for p in irr), "1011 1101")
    same("how many of them are primitive", sum(is_primitive2(p) for p in irr), 2)
    same("powers of alpha modulo x^3 + x^2 + 1", words(power_list(2, GF8_OTHER), 3), "001 010 100 101 111 011 110")
    pw = power_list(2, GF8)
    same("101 times 011 (exercise)", bits(mulmod(0b101, 0b011, GF8), 3), "100")
    same("101 divided by 011 (exercise)", bits(pw[(lg[0b101] - lg[0b011]) % 7], 3), "011")
    require("011 times 011 equals 101 (the division check)", mulmod(0b011, 0b011, GF8) == 0b101)
    roots = [k for k in range(7) if pw[(3 * k) % 7] ^ pw[k] ^ 1 == 0]
    same("exponents k with alpha^k a root of x^3 + x + 1", joined(roots), "1 2 4")
    same("alpha^6 + alpha^2 + 1", bits(pw[6] ^ pw[2] ^ 1, 3), "000")
    same("alpha^12 = alpha^5, plus alpha^4 plus 1", bits(pw[12 % 7] ^ pw[4] ^ 1, 3), "000")


def check_gf16() -> None:
    section("Primitive polynomials and GF(16)")
    pw = power_list(2, GF16)
    same("alpha^0 to alpha^7 modulo x^4 + x + 1", words(pw[:8], 4), "0001 0010 0100 1000 0011 0110 1100 1011")
    same("alpha^8 to alpha^14", words(pw[8:], 4), "0101 1010 0111 1110 1111 1101 1001")
    same("alpha^15", bits(mulmod(pw[14], 2, GF16), 4), "0001")
    same("order of alpha modulo x^4 + x + 1", order2(2, GF16), 15)
    roots16 = [k for k in range(15) if pw[(4 * k) % 15] ^ pw[k] ^ 1 == 0]
    same("exponents k with alpha^k a root of x^4 + x + 1", joined(roots16), "1 2 4 8")
    same("(x + 1)(x^4 + x^3 + x^2 + x + 1)", bits(clmul(0b11, GF16_FLAT), 6), "100001")
    flat = power_list(2, GF16_FLAT)
    same("powers of alpha modulo x^4 + x^3 + x^2 + x + 1", words(flat, 4), "0001 0010 0100 1000 1111")
    same("order of alpha modulo x^4 + x^3 + x^2 + x + 1", order2(2, GF16_FLAT), 5)
    require("x^4 + x^3 + x^2 + x + 1 is irreducible", is_irreducible2(GF16_FLAT))
    same("order of alpha + 1 in that field", order2(0b11, GF16_FLAT), 15)
    b = 0b11
    b2 = mulmod(b, b, GF16_FLAT)
    b3 = mulmod(b2, b, GF16_FLAT)
    b4 = mulmod(b2, b2, GF16_FLAT)
    b5 = mulmod(b4, b, GF16_FLAT)
    same("(alpha + 1)^3 there", bits(b3, 4), "1111")
    same("(alpha + 1)^4 = alpha^4 + 1 there", bits(b4, 4), "1110")
    same("(alpha + 1)^5 there", bits(b5, 4), "1101")
    cyc, back = [], True
    for start in (0b0011, 0b0101):
        v = start
        for _ in range(5):
            cyc.append(v)
            v = times_alpha(v, GF16_FLAT)
        back = back and v == start
    same("times alpha from 0011 and from 0101 there", words(cyc, 4),
         "0011 0110 1100 0111 1110 0101 1010 1011 1001 1101")
    require("both return to their start after five steps", back)
    irr = [p for p in range(16, 32) if is_irreducible2(p)]
    same("irreducible quartics over GF(2)", joined(bits(p, 5) for p in irr), "10011 11001 11111")
    same("the primitive ones", joined(bits(p, 5) for p in irr if is_primitive2(p)), "10011 11001")
    same("powers of alpha modulo x^4 + x^3 + 1, first eight", words(power_list(2, GF16_MIRROR)[:8], 4),
         "0001 0010 0100 1000 1001 1011 1111 0111")
    same("the last seven", words(power_list(2, GF16_MIRROR)[8:], 4), "1110 0101 1010 1101 0011 0110 1100")
    counts = {}
    for a in range(1, 16):
        counts[order2(a, GF16)] = counts.get(order2(a, GF16), 0) + 1
    same("orders 1, 3, 5, 15: how many elements of each", joined(counts[k] for k in (1, 3, 5, 15)), "1 2 4 8")
    require("alpha^k has order 15 / gcd(k, 15) for k = 0 to 14",
            all(order2(pw[k], GF16) == 15 // gcd(k, 15) for k in range(15)))
    same("exponents k of the primitive elements", joined(k for k in range(15) if gcd(k, 15) == 1),
         "1 2 4 7 8 11 13 14")
    same("doubling chains of those exponents mod 15, from 1 and from 7",
         joined(joined((s0 * 2 ** i) % 15 for i in range(4)) for s0 in (1, 7)), "1 2 4 8 7 14 13 11")
    same("orders of alpha^3, alpha^5, alpha^6", joined(order2(pw[k], GF16) for k in (3, 5, 6)), "5 3 5")
    for q, stated in ((31, 30), (63, 36), (255, 128), (8, 4), (15, 8)):
        same(f"primitive elements of a field with {q + 1} elements", sum(gcd(k, q) == 1 for k in range(q)), stated)
    irr_counts, prim_counts = [], []
    for m in range(2, 9):
        irr_m = [p for p in range(1 << m, 1 << (m + 1)) if is_irreducible2(p)]
        irr_counts.append(len(irr_m))
        prim_counts.append(sum(is_primitive2(p) for p in irr_m))
    same("irreducible polynomials of degree 2 to 8", joined(irr_counts), "1 2 3 6 9 18 30")
    same("primitive polynomials of degree 2 to 8", joined(prim_counts), "1 2 2 6 6 18 16")
    same("nonzero elements of GF(2^m), m = 2 to 8", joined((1 << m) - 1 for m in range(2, 9)),
         "3 7 15 31 63 127 255")
    same("primitive polynomials times their degree, m = 2 to 8",
         joined(prim_counts[m - 2] * m for m in range(2, 9)), "2 6 8 30 36 126 128")
    require("that product is the number of primitive elements of GF(2^m)",
            all(prim_counts[m - 2] * m == sum(gcd(k, (1 << m) - 1) == 1 for k in range((1 << m) - 1))
                for m in range(2, 9)))
    require("x^8 + x^4 + x^3 + x^2 + 1 is primitive", is_primitive2(0b100011101))
    same("irreducible trinomials x^8 + x^k + 1, k = 1 to 7",
         sum(is_irreducible2((1 << 8) | (1 << k) | 1) for k in range(1, 8)), 0)


def check_gf9() -> None:
    section("GF(9), a field of characteristic three")
    irr = [(b, c) for b in range(3) for c in range(3) if irreducible_quadratic3(b, c)]
    same("irreducible monic quadratics x^2 + bx + c, as (b, c)", joined(f"({b},{c})" for b, c in irr),
         "(0,1) (1,2) (2,2)")
    alpha = 3
    same("powers of alpha modulo x^2 + 1", words9(power_list9(alpha, *GF9_ROOT_OF_MINUS_ONE)), "01 10 02 20")
    same("order of alpha modulo x^2 + 1", order9(alpha, *GF9_ROOT_OF_MINUS_ONE), 4)
    same("order of 1 + alpha modulo x^2 + 1", order9(4, *GF9_ROOT_OF_MINUS_ONE), 8)
    same("(1 + alpha)^2 modulo x^2 + 1", word9(mul9(4, 4, *GF9_ROOT_OF_MINUS_ONE)), "20")
    eight = [u for u in range(1, 9) if order9(u, *GF9_ROOT_OF_MINUS_ONE) == 8]
    same("elements of order 8 modulo x^2 + 1", words9(eight), "11 12 21 22")
    one_plus = 4
    sq = mul9(one_plus, one_plus, *GF9_ROOT_OF_MINUS_ONE)
    value = add9(add9(sq, one_plus), 2)
    same("(1 + alpha)^2 + (1 + alpha) + 2 modulo x^2 + 1", word9(value), "00")
    pw = gf9_powers()
    same("powers of beta modulo x^2 + x + 2", words9(pw), "01 10 21 22 02 20 12 11")
    same("beta^4", word9(pw[4]), "02")
    same("primitive monic quadratics, as (b, c)",
         joined(f"({b},{c})" for b, c in irr if order9(BETA, b, c) == 8), "(1,2) (2,2)")
    counts = {}
    for u in range(1, 9):
        k = order9(u, *GF9_PRIMITIVE)
        counts[k] = counts.get(k, 0) + 1
    same("orders 1, 2, 4, 8: how many elements of each", joined(counts[k] for k in (1, 2, 4, 8)), "1 1 2 4")
    same("1 + 1 + 1 in GF(9)", word9(add9(add9(1, 1), 1)), "00")
    require("beta^(k + 4) = -beta^k for k = 0 to 7",
            all(add9(pw[(k + 4) % 8], pw[k]) == 0 for k in range(8)))
    same("21 times 12", word9(mul9(7, 5, *GF9_PRIMITIVE)), "01")
    same("21 plus 12", word9(add9(7, 5)), "00")
    roots = [k for k in range(8) if add9(mul9(pw[k], pw[k], *GF9_PRIMITIVE), 1) == 0]
    same("exponents k with beta^k a root of x^2 + 1", joined(roots), "2 6")
    same("those roots as words", words9(pw[k] for k in roots), "21 12")


def check_logs() -> None:
    section("Log and antilog tables")
    pw = power_list(2, GF16)
    lg = log_table(GF16)
    same("antilog table of GF(16) as numbers, k = 0 to 14", joined(pw), "1 2 4 8 3 6 12 11 5 10 7 14 15 13 9")
    same("log table, words 1 to 15", joined(lg[w] for w in range(1, 16)), "0 1 4 2 8 5 10 3 14 9 7 6 13 11 12")
    same("logs of 1011 and 0111", joined([lg[0b1011], lg[0b0111]]), "7 10")
    same("1011 times 0111 through the tables", bits(pw[(lg[0b1011] + lg[0b0111]) % 15], 4), "0100")
    same("1011 times 0111 by long multiplication", bits(mulmod(0b1011, 0b0111, GF16), 4), "0100")
    same("5 - 13 reduced mod 15", (5 - 13) % 15, 7)
    same("0110 divided by 1101", bits(pw[(lg[0b0110] - lg[0b1101]) % 15], 4), "1011")
    same("1011 times 1101, the check", bits(mulmod(0b1011, 0b1101, GF16), 4), "0110")
    same("inverse of 1001", bits(pw[(15 - lg[0b1001]) % 15], 4), "0010")
    same("1001 times 0010, the check", bits(mulmod(0b1001, 0b0010, GF16), 4), "0001")
    same("7 times the log of 1100, mod 15", (7 * lg[0b1100]) % 15, 12)
    same("1100 to the seventh", bits(pw[(7 * lg[0b1100]) % 15], 4), "1111")
    require("table products equal direct products in GF(16), all 225 pairs",
            all(pw[(lg[a] + lg[b]) % 15] == mulmod(a, b, GF16) for a in range(1, 16) for b in range(1, 16)))
    lg8, pw8 = log_table(GF8), power_list(2, GF8)
    require("table products equal direct products in GF(8), all 49 pairs",
            all(pw8[(lg8[a] + lg8[b]) % 7] == mulmod(a, b, GF8) for a in range(1, 8) for b in range(1, 8)))
    pw9 = gf9_powers()
    lg9 = {v: k for k, v in enumerate(pw9)}
    require("table products equal direct products in GF(9), all 64 pairs",
            all(pw9[(lg9[a] + lg9[b]) % 8] == mul9(a, b, *GF9_PRIMITIVE) for a in range(1, 9) for b in range(1, 9)))
    same("bits in a full GF(16) product table", 16 * 16 * 4, 1024)
    same("bits in a log table and an antilog table of GF(16)", 2 * 16 * 4, 128)
    same("bytes in a full GF(256) product table", 256 * 256, 65536)
    same("bytes in its log and antilog tables", 2 * 256, 512)
    same("1101 times 1110 (worked example)", bits(pw[(lg[0b1101] + lg[0b1110]) % 15], 4), "1010")
    same("13 + 11 reduced mod 15", (13 + 11) % 15, 9)
    require("1101 times 1110 by long multiplication agrees", mulmod(0b1101, 0b1110, GF16) == 0b1010)
    same("0011 divided by 1011 (worked example)", bits(pw[(lg[0b0011] - lg[0b1011]) % 15], 4), "1111")
    same("4 - 7 reduced mod 15", (4 - 7) % 15, 12)
    require("1111 times 1011 is 0011", mulmod(0b1111, 0b1011, GF16) == 0b0011)


def check_zech() -> None:
    section("Zech logarithms")
    z16 = zech2(GF16)
    same("Z(1) to Z(14) in GF(16)", joined(z16), "4 8 14 1 10 13 9 2 7 5 12 11 6 3")
    pairs = sorted({tuple(sorted((n, z16[n - 1]))) for n in range(1, 15)})
    same("the pairs n, Z(n)", " ".join(f"{a}-{b}" for a, b in pairs), "1-4 2-8 3-14 5-10 6-13 7-9 11-12")
    z8 = zech2(GF8)
    same("Z(1) to Z(6) in GF(8)", joined(z8), "3 6 1 5 4 2")
    require("Z(Z(n)) = n in GF(8) and GF(16)",
            all(z8[z8[n - 1] - 1] == n for n in range(1, 7)) and all(z16[z16[n - 1] - 1] == n for n in range(1, 15)))
    pw = power_list(2, GF16)
    same("alpha^3 + alpha^7: exponent 3 + Z(4)", 3 + z16[3], 4)
    same("alpha^3 + alpha^7 as a word", bits(pw[(3 + z16[3]) % 15], 4), "0011")
    same("1000 XOR 1011", bits(0b1000 ^ 0b1011, 4), "0011")

    def zech_add(m: int, n: int) -> int:
        if m == n:
            return 0
        return pw[(m + z16[(n - m) % 15 - 1]) % 15]

    require("Zech addition equals XOR in GF(16), all 225 pairs",
            all(zech_add(m, n) == pw[m] ^ pw[n] for m in range(15) for n in range(15)))
    same("alpha^6 + alpha^9: exponent 6 + Z(3) mod 15", (6 + z16[2]) % 15, 5)
    same("then plus alpha^13: exponent 5 + Z(8)", 5 + z16[7], 7)
    same("alpha^6 + alpha^9 + alpha^13 as a word", bits(pw[6] ^ pw[9] ^ pw[13], 4), "1011")
    same("alpha^2 + alpha^5 in GF(8) (exercise)", bits(power_list(2, GF8)[(2 + z8[2]) % 7], 3), "011")
    require("100 XOR 111 is 011", 0b100 ^ 0b111 == 0b011)
    z9 = zech9(*GF9_PRIMITIVE)
    same("Z(0) to Z(7) in GF(9)", joined(z9), "4 7 3 5 -inf 2 1 6")
    require("Z(-n) = Z(n) - n in GF(9) where both are finite",
            all(z9[(-n) % 8] == str((int(z9[n]) - n) % 8) for n in range(8) if z9[n] != "-inf"))
    require("Z(-n) = Z(n) - n in GF(16)",
            all(z16[(-n) % 15 - 1] == (z16[n - 1] - n) % 15 for n in range(1, 15)))
    pw9 = gf9_powers()
    same("beta^6 - beta: exponent 6 + Z(5 - 6)", (6 + int(z9[(5 - 6) % 8])) % 8, 4)
    same("beta^6 - beta as a word", word9(add9(pw9[6], pw9[5])), "02")
    same("12 minus 10, digit by digit", word9(add9(5, mul9(3, 2, *GF9_PRIMITIVE))), "02")


def check_hardware() -> None:
    section("Multiplying by alpha in hardware")
    seq, s = [], 1
    for _ in range(15):
        seq.append(s)
        s = times_alpha(s, GF16)
    same("register after 15 clocks, from 0001", bits(s, 4), "0001")
    require("the 15 states are the antilog table", seq == power_list(2, GF16))
    same("states after clocks 3, 4, 5", words(seq[3:6], 4), "1000 0011 0110")
    require("next state is b2 b1 (b0 xor b3) b3 for all 16 words",
            all(times_alpha(w, GF16) == ((w << 1) & 0b1110 | (w >> 3)) ^ ((w >> 3) << 1) for w in range(16)))
    flat, s = [], 1
    for _ in range(5):
        flat.append(s)
        s = times_alpha(s, GF16_FLAT)
    same("register with x^4 + x^3 + x^2 + x + 1, period", 5 if s == 1 else 0, 5)
    same("XOR gates for x^4 + x + 1 and x^3 + x + 1", joined([xor_count(GF16), xor_count(GF8)]), "1 1")
    same("XOR gates for x^4 + x^3 + x^2 + x + 1", xor_count(GF16_FLAT), 3)
    same("XOR gates for x^8 + x^4 + x^3 + x^2 + 1", xor_count(0b100011101), 3)
    pw = power_list(2, GF16)
    lg = log_table(GF16)
    antilog16 = pw + [1]

    def end_around(a: int, b: int) -> int:
        t = a + b
        return (t & 15) + (t >> 4)

    require("end-around-carry sums stay in 0 to 15 for logs 0 to 14",
            all(0 <= end_around(a, b) <= 15 for a in range(15) for b in range(15)))
    require("antilog entry 15 = 0001 makes the end-around adder exact",
            all(antilog16[end_around(lg[a], lg[b])] == mulmod(a, b, GF16)
                for a in range(1, 16) for b in range(1, 16)))
    same("7 + 10 through the end-around adder", end_around(7, 10), 2)
    same("6 + 9 through the end-around adder", end_around(6, 9), 15)


def main() -> None:
    print("Chapter 35: Constructing Galois Fields")
    check_opening()
    check_powers()
    check_gf4()
    check_gf8()
    check_gf16()
    check_gf9()
    check_logs()
    check_zech()
    check_hardware()
    print("\nAll chapter 35 numbers reproduced.")


if __name__ == "__main__":
    main()
