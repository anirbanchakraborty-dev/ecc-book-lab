"""Reproduce every number in chapter 36 of Error Correction Coding, "Primitive Elements and Field Structure".

Needs Python 3.10 or later and nothing beyond the standard library:

    python3 python/ch36_primitive_elements_and_field_structure.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees. All
the arithmetic is on whole numbers, so every comparison is exact.

An element of GF(2^m) is a whole number below 2^m whose bit i is the
coefficient of x^i, so a word, a polynomial of degree below m and a vector of m
bits are the same number. Addition is XOR, and multiplication is the carry-less
product followed by reduction modulo the field's polynomial, also held as a
whole number. An element of GF(3^m) is the whole number c0 + 3*c1 + 9*c2 + ...
and is written as its digits high first, so GF(9) under x^2 + x + 2 matches the
two-digit words of chapter 35.

The checks compute rather than look up. Orders are found by multiplying until
1 comes back, the Frobenius map is checked on every pair of elements, and the
counts of primitive polynomials come from testing every polynomial of each
degree up to 10.

The module also holds the data that ch36_charts.py draws, so the charts and
the chapter read from one place.
"""

import sys
from math import comb, gcd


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
# Whole-number helpers.

def phi(n: int) -> int:
    return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)


def divisors(n: int) -> list:
    return [d for d in range(1, n + 1) if n % d == 0]


def prime_factors(n: int) -> list:
    """Prime factors with repeats, smallest first."""
    out, d = [], 2
    while d * d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def distinct_primes(n: int) -> list:
    return sorted(set(prime_factors(n)))


def order_mod(a: int, n: int) -> int:
    k, v = 1, a % n
    while v != 1:
        v = v * a % n
        k += 1
    return k


# ---------------------------------------------------------------------------
# GF(2^m) on whole numbers.

def deg2(a: int) -> int:
    return a.bit_length() - 1


def clmul(a: int, b: int) -> int:
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def mod2(f: int, g: int) -> int:
    dg = deg2(g)
    while f and deg2(f) >= dg:
        f ^= g << (deg2(f) - dg)
    return f


def mulmod(a: int, b: int, p: int) -> int:
    return mod2(clmul(a, b), p)


def powmod(a: int, e: int, p: int) -> int:
    r, a = 1, mod2(a, p)
    while e:
        if e & 1:
            r = mulmod(r, a, p)
        a = mulmod(a, a, p)
        e >>= 1
    return r


def bits(a: int, width: int) -> str:
    return format(a, f"0{width}b")


def words(values, width: int) -> str:
    return " ".join(bits(v, width) for v in values)


def order2(a: int, p: int) -> int:
    """Multiply by a until 1 comes back, and count the steps."""
    k, v = 1, a
    while v != 1:
        v = mulmod(v, a, p)
        k += 1
        if k > 1 << deg2(p):
            raise SystemExit("the powers never return to 1")
    return k


def power_list(a: int, p: int) -> list:
    out, v = [1], a
    while v != 1:
        out.append(v)
        v = mulmod(v, a, p)
    return out


def is_irreducible2(p: int) -> bool:
    m = deg2(p)
    return m >= 1 and all(mod2(p, d) for d in range(2, 1 << (m // 2 + 1)) if 1 <= deg2(d) <= m // 2)


def x_order(f: int) -> int:
    """Order of x modulo f, or 0 if x has no inverse because f(0) = 0."""
    if not f & 1:
        return 0
    return order2(2, f)


def passes_test2(g: int, p: int) -> bool:
    """The prime-divisor test for g in GF(2^m)."""
    n = (1 << deg2(p)) - 1
    return all(powmod(g, n // r, p) != 1 for r in distinct_primes(n))


def counts_by_order2(p: int) -> list:
    n = (1 << deg2(p)) - 1
    found = [order2(a, p) for a in range(1, n + 1)]
    return [found.count(d) for d in divisors(n)]


def poly2_mul(a: int, b: int) -> int:
    return clmul(a, b)


# Polynomials whose coefficients lie in GF(2^m): lists, constant term first.

def gfpoly_mul(f: list, g: list, p: int) -> list:
    out = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i + j] ^= mulmod(a, b, p)
    return out


def orbit_product(orbit: list, p: int, pw: list) -> list:
    prod = [1]
    for k in orbit:
        prod = gfpoly_mul(prod, [pw[k], 1], p)
    return prod


def as_bits(coeffs: list) -> str:
    """A polynomial over GF(2), constant term first, as bits high first."""
    return "".join(str(c) for c in reversed(coeffs))


# ---------------------------------------------------------------------------
# GF(3^m): c0 + 3*c1 + ... + 3^(m-1)*c_(m-1). The field polynomial is
# x^m + (lower terms), and red holds the digits of -(lower terms), so that
# x^m = red.

def digits3(a: int, m: int) -> list:
    return [(a // 3 ** i) % 3 for i in range(m)]


def from3(d: list) -> int:
    return sum(c * 3 ** i for i, c in enumerate(d))


def add3(a: int, b: int, m: int) -> int:
    return from3([(x + y) % 3 for x, y in zip(digits3(a, m), digits3(b, m))])


def scale3(c: int, a: int, m: int) -> int:
    return from3([(c * x) % 3 for x in digits3(a, m)])


def times_x3(a: int, red: int, m: int) -> int:
    d = digits3(a, m)
    return add3(from3([0] + d[:-1]), scale3(d[-1], red, m), m)


def mul3(a: int, b: int, red: int, m: int) -> int:
    """Horner on the digits of b, high first."""
    r = 0
    for c in reversed(digits3(b, m)):
        r = add3(times_x3(r, red, m), scale3(c, a, m), m)
    return r


def word3(a: int, m: int) -> str:
    return "".join(str(c) for c in reversed(digits3(a, m)))


def power_list3(a: int, red: int, m: int) -> list:
    out, v = [1], a
    while v != 1:
        out.append(v)
        v = mul3(v, a, red, m)
        if len(out) > 3 ** m:
            raise SystemExit("the powers never return to 1")
    return out


def pow3(a: int, e: int, red: int, m: int) -> int:
    r = 1
    for _ in range(e):
        r = mul3(r, a, red, m)
    return r


# ---------------------------------------------------------------------------
# The fields of the chapter.

GF13 = 13
GF8_A = 0b1011            # x^3 + x + 1
GF8_B = 0b1101            # x^3 + x^2 + 1
GF16 = 0b10011            # x^4 + x + 1
GF64 = 0b1000011          # x^6 + x + 1
P11D = 0x11D              # x^8 + x^4 + x^3 + x^2 + 1
P11B = 0x11B              # x^8 + x^4 + x^3 + x + 1
GF4096 = 0x1053           # x^12 + x^6 + x^4 + x + 1
GF4096_SLOW = 0x1009      # x^12 + x^3 + 1
GF9_RED = 7               # x^2 + x + 2, so x^2 = 2x + 1
GF81_RED = 7              # x^4 + x + 2, so x^4 = 2x + 1

# Data for ch36_charts.py.
GF13_POWERS = [pow(2, k, 13) for k in range(12)]
GF256_DIVISORS = divisors(255)
GF16_ORBITS = [[0], [1, 2, 4, 8], [3, 6, 12, 9], [5, 10], [7, 14, 13, 11]]
SHARE_RANGE = list(range(2, 17))
MERSENNE_M = [m for m in SHARE_RANGE if len(prime_factors((1 << m) - 1)) == 1]


def share_hundredths(m: int) -> int:
    """Percentage of the nonzero elements of GF(2^m) that are primitive, in hundredths, rounded half up."""
    n = (1 << m) - 1
    return (20000 * phi(n) + n) // (2 * n)


def share_text(h: int) -> str:
    return f"{h // 100}.{h % 100:02d}"


def gf256_order_counts() -> list:
    return counts_by_order2(P11D)


def gf8_isomorphism_rows() -> list:
    a_pw, b_pw = power_list(2, GF8_A), power_list(2, GF8_B)
    return [(k, a_pw[k], 3 * k % 7, b_pw[3 * k % 7]) for k in range(7)]


# ---------------------------------------------------------------------------

def check_gf13() -> None:
    section("Orders in a small prime field: GF(13)")
    same("powers of 2 modulo 13, exponents 0 to 11", joined(GF13_POWERS), "1 2 4 8 3 6 12 11 9 5 10 7")
    orders = [order_mod(a, 13) for a in range(1, 13)]
    same("orders of 1, 2, ..., 12 modulo 13", joined(orders), "1 12 3 6 4 12 12 4 3 6 12 2")
    require("every order divides 12", all(12 % d == 0 for d in orders))
    same("elements of order 1, 2, 3, 4, 6, 12", joined(orders.count(d) for d in divisors(12)), "1 1 2 2 2 4")
    same("elements of order 12, the primitive elements", joined(a for a in range(1, 13) if orders[a - 1] == 12), "2 6 7 11")
    same("exponents k with 2^k primitive", joined(k for k in range(12) if order_mod(GF13_POWERS[k], 13) == 12), "1 5 7 11")
    same("order of 2^k is 12 / gcd(k, 12), k = 1 to 11", joined(12 // gcd(k, 12) for k in range(1, 12)),
         joined(order_mod(GF13_POWERS[k], 13) for k in range(1, 12)))


def check_two_groups() -> None:
    section("Two groups of eight")
    units = [u for u in range(1, 15) if gcd(u, 15) == 1]
    same("units modulo 15", joined(units), "1 2 4 7 8 11 13 14")
    orders = [order_mod(u, 15) for u in units]
    same("their orders under multiplication modulo 15", joined(orders), "1 4 2 4 4 2 4 2")
    same("units of order 1, 2, 4, 8", joined(orders.count(d) for d in (1, 2, 4, 8)), "1 3 4 0")
    same("solutions of u^2 = 1 modulo 15", joined(u for u in units if u * u % 15 == 1), "1 4 11 14")
    pw = power_list3(3, GF9_RED, 2)
    same("powers of beta in GF(9), exponents 0 to 7", " ".join(word3(v, 2) for v in pw), "01 10 21 22 02 20 12 11")
    ords = [len(power_list3(a, GF9_RED, 2)) for a in range(1, 9)]
    same("nonzero elements of GF(9) of order 1, 2, 4, 8", joined(ords.count(d) for d in (1, 2, 4, 8)), "1 1 2 4")
    same("solutions of b^2 = 1 in GF(9)", " ".join(word3(a, 2) for a in range(1, 9) if mul3(a, a, GF9_RED, 2) == 1), "01 02")
    same("exponents k with beta^k of order 8", joined(k for k in range(8) if len(power_list3(pw[k], GF9_RED, 2)) == 8), "1 3 5 7")
    same("exponents k with beta^k of order 4", joined(k for k in range(8) if len(power_list3(pw[k], GF9_RED, 2)) == 4), "2 6")


def check_gauss() -> None:
    section("Euler's function summed over the divisors")
    ds = divisors(12)
    same("divisors of 12", joined(ds), "1 2 3 4 6 12")
    same("phi of each divisor of 12", joined(phi(d) for d in ds), "1 1 2 2 2 4")
    stated = {1: "12", 2: "6", 3: "4 8", 4: "3 9", 6: "2 10", 12: "1 5 7 11"}
    for d in ds:
        found = [k for k in range(1, 13) if 12 // gcd(k, 12) == d]
        same(f"numerators k of k/12 whose lowest terms have denominator {d}", joined(found), stated[d])
    same("sum of phi(d) over the divisors of 12", sum(phi(d) for d in ds), 12)
    require("sum of phi(d) over d dividing n is n, for n = 1 to 300", all(sum(phi(d) for d in divisors(n)) == n for n in range(1, 301)))


def check_cyclic() -> None:
    section("Elements of each order in GF(64) and GF(256)")
    require("x^6 + x + 1 is irreducible", is_irreducible2(GF64))
    same("divisors of 63", joined(divisors(63)), "1 3 7 9 21 63")
    same("GF(64): elements of order 1, 3, 7, 9, 21, 63", joined(counts_by_order2(GF64)), "1 2 6 6 12 36")
    same("phi of the same divisors", joined(phi(d) for d in divisors(63)), "1 2 6 6 12 36")
    require("0x11D and 0x11B are both irreducible", is_irreducible2(P11D) and is_irreducible2(P11B))
    same("divisors of 255", joined(GF256_DIVISORS), "1 3 5 15 17 51 85 255")
    counts = gf256_order_counts()
    same("GF(256) under 0x11D: elements of each order", joined(counts), "1 2 4 8 16 32 64 128")
    same("GF(256) under 0x11B: elements of each order", joined(counts_by_order2(P11B)), "1 2 4 8 16 32 64 128")
    same("phi of the same divisors", joined(phi(d) for d in GF256_DIVISORS), "1 2 4 8 16 32 64 128")
    same("primitive elements of GF(256)", counts[-1], 128)


def check_test() -> None:
    section("The prime-divisor test")
    same("prime factors of 12, and the test exponents 12/r", f"{joined(distinct_primes(12))} {joined(12 // r for r in distinct_primes(12))}", "2 3 6 4")
    same("a^6 modulo 13, a = 1 to 12", joined(pow(a, 6, 13) for a in range(1, 13)), "1 12 1 1 12 12 12 12 1 1 12 1")
    same("a^4 modulo 13, a = 1 to 12", joined(pow(a, 4, 13) for a in range(1, 13)), "1 3 3 9 1 9 9 1 9 3 3 1")
    same("elements of GF(13) passing both tests", joined(a for a in range(1, 13) if pow(a, 6, 13) != 1 and pow(a, 4, 13) != 1), "2 6 7 11")
    agree = all((order_mod(a, 13) == 12) == (pow(a, 6, 13) != 1 and pow(a, 4, 13) != 1) for a in range(1, 13))
    for p in (GF64, P11D, P11B):
        n = (1 << deg2(p)) - 1
        agree = agree and all((order2(a, p) == n) == passes_test2(a, p) for a in range(1, n + 1))
    require("the test agrees with the order on GF(13), GF(64), GF(256)", agree)
    same("prime factors of 255, and the test exponents 255/r", f"{joined(distinct_primes(255))} {joined(255 // r for r in distinct_primes(255))}", "3 5 17 85 51 15")
    rows = [("0x11D, element x", 2, P11D, "11010110 00001010 00100110", 255),
            ("0x11D, element x + 1", 3, P11D, "11010110 00000001 00111011", 51),
            ("0x11B, element x", 2, P11B, "10111101 00000001 00101111", 51),
            ("0x11B, element x + 1", 3, P11B, "10111101 00001100 00110101", 255)]
    for name, g, p, stated_words, stated_order in rows:
        same(f"{name}: g^85, g^51, g^15", words([powmod(g, e, p) for e in (85, 51, 15)], 8), stated_words)
        same(f"{name}: order", order2(g, p), stated_order)
    same("prime factors of 4095", joined(prime_factors(4095)), "3 3 5 7 13")
    same("test exponents 4095/r", joined(4095 // r for r in distinct_primes(4095)), "1365 819 585 315")
    require("x^12 + x^3 + 1 is irreducible", is_irreducible2(GF4096_SLOW))
    same("x^12 + x^3 + 1: x^1365, x^819, x^585, x^315 equal to 1", joined(int(powmod(2, e, GF4096_SLOW) == 1) for e in (1365, 819, 585, 315)), "0 0 1 1")
    same("x^12 + x^3 + 1: order of x", order2(2, GF4096_SLOW), 45)
    same("x^12 + x^6 + x^4 + x + 1: the same four tests", joined(int(powmod(2, e, GF4096) == 1) for e in (1365, 819, 585, 315)), "0 0 0 0")
    same("x^12 + x^6 + x^4 + x + 1: order of x", order2(2, GF4096), 4095)


def check_frobenius() -> None:
    section("The Frobenius map")
    same("binomial coefficients C(5, k), k = 0 to 5", joined(comb(5, k) for k in range(6)), "1 5 10 10 5 1")
    pw = power_list(2, GF16)
    lg = {v: k for k, v in enumerate(pw)}
    sq = [mulmod(a, a, GF16) for a in range(16)]
    same("squares of alpha^k, k = 0 to 14, as exponents", joined(lg[sq[pw[k]]] for k in range(15)), "0 2 4 6 8 10 12 14 1 3 5 7 9 11 13")
    same("(1 + alpha)^2 and 1 + alpha^2 in GF(16)", f"{bits(sq[3], 4)} {bits(1 ^ sq[2], 4)}", "0101 0101")
    require("squaring is additive on all 256 pairs of GF(16)", all(sq[a ^ b] == sq[a] ^ sq[b] for a in range(16) for b in range(16)))
    require("squaring is multiplicative on all 256 pairs", all(sq[mulmod(a, b, GF16)] == mulmod(sq[a], sq[b], GF16) for a in range(16) for b in range(16)))
    same("distinct squares in GF(16)", len(set(sq)), 16)
    same("elements of GF(16) with a^2 = a", words([a for a in range(16) if sq[a] == a], 4), "0000 0001")
    k, f = 1, sq[:]
    while any(f[a] != a for a in range(16)):
        f = [sq[v] for v in f]
        k += 1
    same("smallest k > 0 with sigma^k the identity on GF(16)", k, 4)
    sq2 = [sq[sq[a]] for a in range(16)]
    same("elements fixed by sigma^2", words([a for a in range(16) if sq2[a] == a], 4), "0000 0001 0110 0111")
    same("their exponents, zero left out", joined(sorted(lg[a] for a in range(1, 16) if sq2[a] == a)), "0 5 10")
    cube = [mul3(mul3(a, a, GF9_RED, 2), a, GF9_RED, 2) for a in range(9)]
    require("cubing is additive on all 81 pairs of GF(9)", all(cube[add3(a, b, 2)] == add3(cube[a], cube[b], 2) for a in range(9) for b in range(9)))
    require("cubing is multiplicative on all 81 pairs", all(cube[mul3(a, b, GF9_RED, 2)] == mul3(cube[a], cube[b], GF9_RED, 2) for a in range(9) for b in range(9)))
    same("elements of GF(9) with a^3 = a", " ".join(word3(a, 2) for a in range(9) if cube[a] == a), "00 01 02")


def check_conjugates() -> None:
    section("Conjugates as orbits")
    seen, orbits = set(), []
    for k in range(15):
        if k not in seen:
            orb, j = [], k
            while j not in orb:
                orb.append(j)
                j = 2 * j % 15
            orbits.append(orb)
            seen.update(orb)
    same("orbits of the exponents mod 15 under doubling", " | ".join(joined(o) for o in orbits), "0 | 1 2 4 8 | 3 6 12 9 | 5 10 | 7 14 13 11")
    require("the orbits are the ones the charts draw", orbits == GF16_ORBITS)
    same("orbit sizes", joined(len(o) for o in orbits), "1 4 4 2 4")
    pw = power_list(2, GF16)
    ords = [[order2(pw[k], GF16) for k in o] for o in orbits]
    require("conjugates in GF(16) share an order", all(len(set(o)) == 1 for o in ords))
    same("order of the elements in each orbit", joined(o[0] for o in ords), "1 15 5 3 15")
    same("conjugates of alpha^3 as words", words([pw[k] for k in orbits[2]], 4), "1000 1100 1111 1010")
    seen9, orbits9 = set(), []
    for k in range(8):
        if k not in seen9:
            orb, j = [], k
            while j not in orb:
                orb.append(j)
                j = 3 * j % 8
            orbits9.append(orb)
            seen9.update(orb)
    same("orbits of the exponents mod 8 under tripling", " | ".join(joined(o) for o in orbits9), "0 | 1 3 | 2 6 | 4 | 5 7")
    prods = [orbit_product(o, GF16, pw) for o in orbits]
    require("every orbit product has coefficients 0 and 1 only", all(c in (0, 1) for p in prods for c in p))
    same("orbit products as bits, high first", " ".join(as_bits(p) for p in prods), "11 10011 11111 111 11001")
    total = [1]
    for p in prods:
        total = gfpoly_mul(total, p, GF16)
    same("product of all five, as bits", as_bits(total), "1000000000000001")


def check_subfields() -> None:
    section("Subfields")
    pw = power_list(2, GF64)
    lg = {v: k for k, v in enumerate(pw)}
    for name, step, stated_exps, stated_words in (
            ("GF(4)", 21, "0 21 42", "000001 111011 111010"),
            ("GF(8)", 9, "0 9 18 27 36 45 54", "000001 011000 001111 001110 010110 011001 010111")):
        exps = list(range(0, 63, step))
        same(f"{name} inside GF(64): exponents", joined(exps), stated_exps)
        same(f"{name} inside GF(64): words", words([pw[k] for k in exps], 6), stated_words)
        members = {0} | {pw[k] for k in exps}
        require(f"{name} inside GF(64) is closed under + and x",
                all(a ^ b in members and mulmod(a, b, GF64) in members for a in members for b in members))
    fourth = [a for a in range(64) if powmod(a, 4, GF64) == a]
    eighth = [a for a in range(64) if powmod(a, 8, GF64) == a]
    same("elements of GF(64) with a^4 = a, and with a^8 = a", f"{len(fourth)} {len(eighth)}", "4 8")
    require("they are exactly GF(4) and GF(8) above", sorted(lg[a] for a in fourth if a) == [0, 21, 42] and sorted(lg[a] for a in eighth if a) == list(range(0, 63, 9)))
    same("elements of GF(16) with a^7 = 1", sum(1 for a in range(1, 16) if powmod(a, 7, GF16) == 1), 1)
    same("subfield degrees of GF(4096), the divisors of 12", joined(divisors(12)), "1 2 3 4 6 12")
    same("their sizes", joined(2 ** d for d in divisors(12)), "2 4 8 16 64 4096")
    same("exponent steps (4096 - 1) / (2^d - 1)", joined(4095 // (2 ** d - 1) for d in divisors(12)), "4095 1365 585 273 65 1")
    pw12 = power_list(2, GF4096)
    same("powers of x modulo x^12 + x^6 + x^4 + x + 1", len(pw12), 4095)
    gf16 = {0} | {pw12[k] for k in range(0, 4095, 273)}
    require("{0} and the powers alpha^(273k) are closed under +", all(a ^ b in gf16 for a in gf16 for b in gf16))
    in_proper = 0
    for a in range(4096):
        v, hit = a, False
        for d in range(1, 12):
            v = mulmod(v, v, GF4096)
            if 12 % d == 0 and v == a:
                hit = True
        in_proper += hit
    same("elements of GF(4096) in some proper subfield", in_proper, 76)
    same("nonzero elements in GF(16) or GF(64): 15 + 63 - 3", 15 + 63 - 3, 75)
    same("elements of GF(4096) in no proper subfield", 4096 - in_proper, 4020)


def check_uniqueness() -> None:
    section("Every finite field of a given size is the same")
    prod = [1]
    for a in range(8):
        prod = gfpoly_mul(prod, [a, 1], GF8_A)
    same("product of (x - a) over GF(8), coefficients high first", joined(reversed(prod)), "1 0 0 0 0 0 0 1 0")
    prod9 = [1]
    for a in range(9):
        neg = scale3(2, a, 2)
        new = [0] * (len(prod9) + 1)
        for i, c in enumerate(prod9):
            new[i + 1] = add3(new[i + 1], c, 2)
            new[i] = add3(new[i], mul3(c, neg, GF9_RED, 2), 2)
        prod9 = new
    same("product of (x - a) over GF(9), coefficients high first", joined(reversed(prod9)), "1 0 0 0 0 0 0 0 2 0")
    rows = gf8_isomorphism_rows()
    same("alpha^k in A = GF(2)[x]/(x^3 + x + 1), k = 0 to 6", words([r[1] for r in rows], 3), "001 010 100 011 110 111 101")
    same("beta^k in B = GF(2)[x]/(x^3 + x^2 + 1), k = 0 to 6", words(power_list(2, GF8_B), 3), "001 010 100 101 111 011 110")
    same("images beta^(3k mod 7), k = 0 to 6", words([r[3] for r in rows], 3), "001 101 110 100 011 010 111")
    a_pw, b_pw = power_list(2, GF8_A), power_list(2, GF8_B)
    good = []
    for j in range(7):
        image = {0: 0}
        for k in range(7):
            image[a_pw[k]] = b_pw[j * k % 7]
        if (len(set(image.values())) == 8
                and all(image[a ^ b] == image[a] ^ image[b] for a in range(8) for b in range(8))
                and all(image[mulmod(a, b, GF8_A)] == mulmod(image[a], image[b], GF8_B) for a in range(8) for b in range(8))):
            good.append(j)
    same("exponents j for which alpha -> beta^j gives an isomorphism", joined(good), "3 5 6")
    roots = [j for j in range(7) if (powmod(b_pw[j], 3, GF8_B) ^ b_pw[j] ^ 1) == 0]
    same("roots of x^3 + x + 1 in B, as powers of beta", joined(roots), "3 5 6")


def check_primitive_polys() -> None:
    section("Counting primitive polynomials")
    stated_factors = {2: "3", 3: "7", 4: "3 5", 5: "31", 6: "3 3 7", 7: "127", 8: "3 5 17", 9: "7 73", 10: "3 11 31"}
    for m in range(2, 11):
        same(f"m = {m}: prime factors of 2^m - 1 = {(1 << m) - 1}", joined(prime_factors((1 << m) - 1)), stated_factors[m])
    stated_rows = {2: "3 2 1 66.67", 3: "7 6 2 85.71", 4: "15 8 2 53.33", 5: "31 30 6 96.77",
                   6: "63 36 6 57.14", 7: "127 126 18 99.21", 8: "255 128 16 50.20", 9: "511 432 48 84.54",
                   10: "1023 600 60 58.65", 11: "2047 1936 176 94.58", 12: "4095 1728 144 42.20",
                   13: "8191 8190 630 99.99", 14: "16383 10584 756 64.60", 15: "32767 27000 1800 82.40",
                   16: "65535 32768 2048 50.00"}
    for m in SHARE_RANGE:
        n = (1 << m) - 1
        f = phi(n)
        require(f"m = {m}: m divides phi(2^m - 1)", f % m == 0)
        same(f"m = {m}: 2^m - 1, phi, phi/m, primitive share in %", f"{n} {f} {f // m} {share_text(share_hundredths(m))}", stated_rows[m])
    stated_counts = {2: 1, 3: 2, 4: 2, 5: 6, 6: 6, 7: 18, 8: 16, 9: 48, 10: 60}
    for m in range(2, 11):
        prim = [f for f in range(1 << m, 1 << (m + 1)) if x_order(f) == (1 << m) - 1]
        require(f"degree {m}: every polynomial found is irreducible", all(is_irreducible2(f) for f in prim))
        same(f"degree {m}: primitive polynomials, by testing every one", len(prim), stated_counts[m])
    same("m from 2 to 16 with 2^m - 1 prime", joined(MERSENNE_M), "2 3 5 7 13")
    stated_irr = {2: "1 1", 3: "2 2", 4: "3 2", 5: "6 6", 6: "9 6", 7: "18 18", 8: "30 16"}
    for m in range(2, 9):
        irr = sum(1 for f in range(1 << m, 1 << (m + 1)) if is_irreducible2(f))
        prim = sum(1 for f in range(1 << m, 1 << (m + 1)) if x_order(f) == (1 << m) - 1)
        same(f"degree {m}: irreducible, primitive", f"{irr} {prim}", stated_irr[m])


def check_coding() -> None:
    section("What coding takes from this")
    same("lengths 2^m - 1 for m = 3 to 8", joined((1 << m) - 1 for m in range(3, 9)), "7 15 31 63 127 255")
    same("prime factors of 2047", joined(prime_factors(2047)), "23 89")
    same("order of 2 modulo 23", order_mod(2, 23), 11)
    same("order of 3 modulo 11", order_mod(3, 11), 5)
    same("3^5, and 3^5 - 1 factored", f"{3 ** 5} {joined(prime_factors(3 ** 5 - 1))}", "243 2 11 11")
    closure, todo = set(), [1, 2, 3, 4]
    while todo:
        k = todo.pop()
        if k not in closure:
            closure.add(k)
            todo.append(2 * k % 15)
    same("exponents 1 to 4 closed under doubling mod 15", joined(sorted(closure)), "1 2 3 4 6 8 9 12")
    g = poly2_mul(0b10011, 0b11111)
    same("(x^4 + x + 1)(x^4 + x^3 + x^2 + x + 1) as bits", bits(g, 9), "111010001")
    pw = power_list(2, GF16)
    require("alpha^k is a root of it for every k in that set", all(
        _eval2(g, pw[k], GF16) == 0 for k in closure))
    same("its degree, and the dimension 15 minus the degree", f"{deg2(g)} {15 - deg2(g)}", "8 7")


def _eval2(f: int, a: int, p: int) -> int:
    """Evaluate a polynomial over GF(2), held as bits, at a in GF(2^m) by Horner's rule."""
    r = 0
    for i in range(deg2(f), -1, -1):
        r = mulmod(r, a, p) ^ (f >> i & 1)
    return r


def check_worked() -> None:
    section("Worked examples")
    same("16 = 2^4, so the one test exponent is", 16 // 2, 8)
    same("2^8 modulo 17, and the order of 2", f"{pow(2, 8, 17)} {order_mod(2, 17)}", "1 8")
    same("3^2, 3^4, 3^8 modulo 17", joined(pow(3, e, 17) for e in (2, 4, 8)), "9 13 16")
    same("primitive elements of GF(17)", joined(a for a in range(1, 17) if pow(a, 8, 17) != 1), "3 5 6 7 10 11 12 14")
    same("phi(16)", phi(16), 8)
    same("primitive elements of GF(32)", sum(1 for a in range(1, 32) if order2(a, 0b100101) == 31), 30)
    pw81 = power_list3(3, GF81_RED, 4)
    same("x^4 + x + 2 over GF(3): order of x", len(pw81), 80)
    same("gamma^(10k), k = 0 to 7, as words", " ".join(word3(pw81[10 * k], 4) for k in range(8)), "0001 1121 2210 2211 0002 2212 1120 1122")
    gf9 = {0} | {pw81[10 * k] for k in range(8)}
    require("{0} and the gamma^(10k) are closed under + and x",
            all(add3(a, b, 4) in gf9 and mul3(a, b, GF81_RED, 4) in gf9 for a in gf9 for b in gf9))
    same("gamma^40", word3(pw81[40], 4), "0002")
    same("elements of GF(81) with a^9 = a", sum(1 for a in range(81) if pow3(a, 9, GF81_RED, 4) == a), 9)


def check_exercises() -> None:
    section("Exercises")
    same("22 factored, and the test exponents 22/r", f"{joined(prime_factors(22))} {joined(22 // r for r in distinct_primes(22))}", "2 11 11 2")
    same("5^11 and 5^2 modulo 23", f"{pow(5, 11, 23)} {pow(5, 2, 23)}", "22 2")
    same("order of 5 modulo 23, and phi(22)", f"{order_mod(5, 23)} {phi(22)}", "22 10")
    same("1023 factored, phi(1023), phi(1023)/10", f"{joined(prime_factors(1023))} {phi(1023)} {phi(1023) // 10}", "3 11 31 600 60")
    same("subfield degrees and sizes inside GF(256)", f"{joined(divisors(8))} {joined(2 ** d for d in divisors(8))}", "1 2 4 8 2 4 16 256")
    same("elements of GF(256) with a^7 = 1 under 0x11D", sum(1 for a in range(1, 256) if powmod(a, 7, P11D) == 1), 1)
    pw = power_list(2, GF16)
    same("exponents k with alpha^k of order 5 in GF(16)", joined(k for k in range(15) if order2(pw[k], GF16) == 5), "3 6 9 12")
    units21 = [u for u in range(1, 21) if gcd(u, 21) == 1]
    same("solutions of u^2 = 1 modulo 21", joined(u for u in units21 if u * u % 21 == 1), "1 8 13 20")
    same("largest order of a unit modulo 21, and phi(21)", f"{max(order_mod(u, 21) for u in units21)} {phi(21)}", "6 12")
    same("GF(128): primitive elements, primitive polynomials", f"{phi(127)} {phi(127) // 7}", "126 18")
    b = 3
    b3 = mul3(mul3(b, b, GF9_RED, 2), b, GF9_RED, 2)
    same("beta^3, beta + beta^3, beta * beta^3 in GF(9)", f"{word3(b3, 2)} {word3(add3(b, b3, 2), 2)} {word3(mul3(b, b3, GF9_RED, 2), 2)}", "22 02 02")
    same("(x - beta)(x - beta^3) over GF(3), coefficients high first",
         f"1 {scale3(2, add3(b, b3, 2), 2)} {mul3(b, b3, GF9_RED, 2)}", "1 1 2")


def main() -> None:
    print("Chapter 36: Primitive Elements and Field Structure")
    check_gf13()
    check_two_groups()
    check_gauss()
    check_cyclic()
    check_test()
    check_frobenius()
    check_conjugates()
    check_subfields()
    check_uniqueness()
    check_primitive_polys()
    check_coding()
    check_worked()
    check_exercises()
    print("\nAll chapter 36 numbers reproduced.")


if __name__ == "__main__":
    main()
