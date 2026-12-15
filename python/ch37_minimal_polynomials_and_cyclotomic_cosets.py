"""Reproduce every number in chapter 37 of Error Correction Coding, "Minimal Polynomials and Cyclotomic Cosets".

Needs Python 3.10 or later and nothing beyond the standard library:

    python3 python/ch37_minimal_polynomials_and_cyclotomic_cosets.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees. All
the arithmetic is on whole numbers, so every comparison is exact.

An element of GF(2^m) is a whole number below 2^m whose bit i is the
coefficient of x^i, so a word, a polynomial of degree below m and a vector of m
bits are the same number. Addition is XOR, and multiplication is the carry-less
product followed by reduction modulo the field's polynomial. A binary
polynomial is held the same way and printed as its bits, highest power first,
so 10011 is x^4 + x + 1. A polynomial whose coefficients lie in GF(2^m) is a
list of field elements, constant term first.

The checks compute rather than look up. Each minimal polynomial is found twice,
once as the product over the conjugates and once as the first linear dependence
among the powers of the element, and the two must agree in every field from
GF(4) to GF(256). The binary words of the Reed-Solomon code of the subfield
subcode section are found by testing all 32768 binary words of length 15.

The module also holds the data that ch37_charts.py draws, so the charts and
the chapter read from one place.
"""

import sys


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
# Binary polynomials and GF(2^m) on whole numbers.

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


def pbits(f: int) -> str:
    return format(f, "b")


def weight(a: int) -> int:
    return bin(a).count("1")


def order_mod(a: int, n: int) -> int:
    k, v = 1, a % n
    while v != 1:
        v = v * a % n
        k += 1
    return k


def is_irreducible2(f: int) -> bool:
    m = deg2(f)
    return m >= 1 and all(mod2(f, d) for d in range(2, 1 << (m // 2 + 1)) if 1 <= deg2(d) <= m // 2)


def x_order(f: int) -> int:
    k, v = 1, mod2(2, f)
    while v != 1:
        v = mulmod(v, 2, f)
        k += 1
    return k


def x_order_of(v: int, p: int) -> int:
    k, w = 1, v
    while w != 1:
        w = mulmod(w, v, p)
        k += 1
    return k


def first_primitive(m: int) -> int:
    """The smallest polynomial of degree m whose root x has order 2^m - 1."""
    for f in range((1 << m) + 1, 1 << (m + 1), 2):
        if is_irreducible2(f) and x_order(f) == (1 << m) - 1:
            return f
    raise SystemExit(f"no primitive polynomial of degree {m}")


def reciprocal(f: int) -> int:
    return int(pbits(f)[::-1], 2)


GF8_A = 0b1011            # x^3 + x + 1
GF16 = 0b10011            # x^4 + x + 1
GF32 = 0b100101           # x^5 + x^2 + 1
GF64 = 0b1000011          # x^6 + x + 1
GF2048 = (1 << 11) | 0b101  # x^11 + x^2 + 1


# ---------------------------------------------------------------------------
# Polynomials over GF(2^m): lists of field elements, constant term first.

def ext_mul(f: list, g: list, p: int) -> list:
    out = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i + j] ^= mulmod(a, b, p)
    return out


def ext_from_roots(roots, p: int) -> list:
    P = [1]
    for r in roots:
        P = ext_mul(P, [r, 1], p)
    return P


def as_binary(P: list) -> int:
    """The binary polynomial a list stands for, or -1 if a coefficient is not 0 or 1."""
    if any(c not in (0, 1) for c in P):
        return -1
    return sum(c << i for i, c in enumerate(P))


def ext_str(P: list, log: dict) -> str:
    terms = []
    for k in range(len(P) - 1, -1, -1):
        c = P[k]
        if c == 0:
            continue
        coef = "" if c == 1 else f"a^{log[c]}"
        if k == 0 and c == 1:
            coef = "1"
        mono = "" if k == 0 else ("x" if k == 1 else f"x^{k}")
        terms.append(coef + (" " if coef and mono else "") + mono)
    return " + ".join(terms)


def log_table(p: int) -> dict:
    n = (1 << deg2(p)) - 1
    return {powmod(2, k, p): k for k in range(n)}


# ---------------------------------------------------------------------------
# Classes, cosets and minimal polynomials.

def conj_class(a: int, p: int) -> list:
    out, v = [], a
    while True:
        out.append(v)
        v = mulmod(v, v, p)
        if v == a:
            return out


def coset(s: int, n: int) -> list:
    out, v = [], s % n
    while v not in out:
        out.append(v)
        v = 2 * v % n
    return out


def cosets(n: int) -> list:
    seen, out = set(), []
    for s in range(n):
        if s not in seen:
            c = coset(s, n)
            seen |= set(c)
            out.append(c)
    return out


def coset_str(n: int) -> str:
    return " | ".join(joined(c) for c in cosets(n))


def rotate_left(s: int, m: int) -> int:
    return ((s << 1) | (s >> (m - 1))) & ((1 << m) - 1)


def minpoly_orbit(a: int, p: int) -> int:
    return as_binary(ext_from_roots(conj_class(a, p), p))


def minpoly_linear(a: int, p: int) -> int:
    """The first GF(2)-linear dependence among 1, a, a^2, ..., read as a polynomial."""
    basis = {}
    v, k = 1, 0
    while True:
        vec, combo = v, 1 << k
        while vec and deg2(vec) in basis:
            bv, bc = basis[deg2(vec)]
            vec ^= bv
            combo ^= bc
        if vec == 0:
            return combo
        basis[deg2(vec)] = (vec, combo)
        v = mulmod(v, a, p)
        k += 1


def factors_of_xn(n: int, p: int) -> list:
    """The orbit products over the cosets modulo n, with beta of order n in the field of p."""
    beta = powmod(2, ((1 << deg2(p)) - 1) // n, p)
    return [as_binary(ext_from_roots([powmod(beta, s, p) for s in c], p)) for c in cosets(n)]


def product2(fs) -> int:
    r = 1
    for f in fs:
        r = clmul(r, f)
    return r


def trace(a: int, p: int) -> int:
    s, v = 0, a
    for _ in range(deg2(p)):
        s ^= v
        v = mulmod(v, v, p)
    return s


def coset_counts(m: int) -> tuple:
    """(all cosets, cosets of the full size m) modulo 2^m - 1."""
    cs = cosets((1 << m) - 1)
    return len(cs), sum(1 for c in cs if len(c) == m)


def bch_dim(n: int, t: int) -> int:
    zeros = set()
    for i in range(1, 2 * t + 1):
        zeros |= set(coset(i, n))
    return n - len(zeros)


def bch_generator(n: int, t: int, p: int) -> int:
    """lcm of the minimal polynomials of beta, ..., beta^(2t), as the product over distinct cosets."""
    beta = powmod(2, ((1 << deg2(p)) - 1) // n, p)
    reps = []
    for i in range(1, 2 * t + 1):
        c = coset(i, n)
        if min(c) not in reps:
            reps.append(min(c))
    return product2(as_binary(ext_from_roots([powmod(beta, s, p) for s in coset(r, n)], p)) for r in reps)


# Chart data, shared with ch37_charts.py.
COUNT_RANGE = range(2, 11)
BCH_T_RANGE = range(1, 16)


def chart_coset_counts() -> list:
    return [(m,) + coset_counts(m) for m in COUNT_RANGE]


def chart_bch_dims() -> dict:
    return {n: [bch_dim(n, t) for t in BCH_T_RANGE] for n in (31, 63)}


# ---------------------------------------------------------------------------

def check_opening() -> None:
    section("Opening: pairing the conjugates of alpha^3 in GF(16)")
    log = log_table(GF16)
    a = lambda k: powmod(2, k, GF16)
    same("(x + a^3)(x + a^6)", ext_str(ext_from_roots([a(3), a(6)], GF16), log), "x^2 + a^2 x + a^9")
    same("(x + a^3)(x + a^12)", ext_str(ext_from_roots([a(3), a(12)], GF16), log), "x^2 + a^10 x + 1")
    same("(x + a^6)(x + a^9)", ext_str(ext_from_roots([a(6), a(9)], GF16), log), "x^2 + a^5 x + 1")
    same("a^3 + a^12 as a word", bits(a(3) ^ a(12), 4), "0111")
    same("a^3 + a^12 as a power", log[a(3) ^ a(12)], 10)
    same("a^5 + a^10 as a word", bits(a(5) ^ a(10), 4), "0001")
    whole = ext_mul(ext_from_roots([a(3), a(12)], GF16), ext_from_roots([a(6), a(9)], GF16), GF16)
    same("product of the two quadratics", ext_str(whole, log), "x^4 + x^3 + x^2 + x + 1")


def check_classes() -> None:
    section("Conjugacy classes")
    log = log_table(GF16)
    a = lambda k: powmod(2, k, GF16)
    same("squaring chain from a^3, as exponents", joined(log[v] for v in conj_class(a(3), GF16)), "3 6 12 9")
    sizes = [len(conj_class(v, GF16)) for v in range(16)]
    same("elements of GF(16) in classes of size 1, 2, 4", joined(sizes.count(d) for d in (1, 2, 4)), "2 2 12")
    same("the classes of size 1", words([v for v in range(16) if sizes[v] == 1], 4), "0000 0001")
    same("the class of size 2", words(conj_class(a(5), GF16), 4), "0110 0111")
    ok_div, ok_part = True, True
    for m in range(2, 9):
        p = first_primitive(m)
        covered = []
        for v in range(1 << m):
            cl = conj_class(v, p)
            ok_div &= m % len(cl) == 0 and len(set(cl)) == len(cl)
            if v == min(cl):
                covered += cl
        ok_part &= sorted(covered) == list(range(1 << m))
    require("every class size divides m, for m = 2 to 8", ok_div)
    require("the classes partition GF(2^m), for m = 2 to 8", ok_part)


def check_cosets() -> None:
    section("Cyclotomic cosets")
    same("cosets modulo 15", coset_str(15), "0 | 1 2 4 8 | 3 6 12 9 | 5 10 | 7 14 13 11")
    v, chain = 3, []
    for _ in range(4):
        chain.append(v)
        v = rotate_left(v, 4)
    same("rotations of 0011", words(chain, 4), "0011 0110 1100 1001")
    same("rotations of 0101", words([5, rotate_left(5, 4)], 4), "0101 1010")
    require("doubling mod 2^m - 1 is rotation, for m = 2 to 10",
            all(rotate_left(s, m) == 2 * s % ((1 << m) - 1) for m in range(2, 11) for s in range((1 << m) - 1)))
    data = chart_coset_counts()
    same("cosets modulo 2^m - 1, m = 2 to 10", joined(d[1] for d in data), "2 3 5 7 13 19 35 59 107")
    same("of those, cosets of the full size m", joined(d[2] for d in data), "1 2 3 6 9 18 30 56 99")
    same("(2^5 - 2)/5 and (2^7 - 2)/7", joined([(32 - 2) // 5, (128 - 2) // 7]), "6 18")
    same("cosets modulo 7", coset_str(7), "0 | 1 2 4 | 3 6 5")
    same("cosets modulo 31", coset_str(31),
         "0 | 1 2 4 8 16 | 3 6 12 24 17 | 5 10 20 9 18 | 7 14 28 25 19 | 11 22 13 26 21 | 15 30 29 27 23")
    same("coset sizes modulo 63", joined(len(c) for c in cosets(63)), "1 6 6 6 6 3 6 6 6 2 6 3 6")
    same("order of 2 modulo 9, 21 and 23", joined(order_mod(2, n) for n in (9, 21, 23)), "6 6 11")
    same("cosets modulo 23", coset_str(23),
         "0 | 1 2 4 8 16 9 18 13 3 6 12 | 5 10 20 17 11 22 21 19 15 7 14")


def check_minimal() -> None:
    section("Minimal polynomials")
    a = lambda k: powmod(2, k, GF16)
    same("1, a^5, a^10 as words", words([1, a(5), a(10)], 4), "0001 0110 0111")
    same("their sum", bits(1 ^ a(5) ^ a(10), 4), "0000")
    same("1, a^3, a^6, a^9, a^12 as words", words([a(0), a(3), a(6), a(9), a(12)], 4), "0001 1000 1100 1010 1111")
    same("their sum", bits(a(0) ^ a(3) ^ a(6) ^ a(9) ^ a(12), 4), "0000")
    same("M of a^5 by linear dependence", pbits(minpoly_linear(a(5), GF16)), "111")
    same("M of a^3 by linear dependence", pbits(minpoly_linear(a(3), GF16)), "11111")
    same("M of 0", pbits(minpoly_orbit(0, GF16)), "10")
    reps = [0, 1, 3, 5, 7]
    same("M over the cosets 0, 1, 3, 5, 7 (orbit products)", joined(pbits(minpoly_orbit(a(s), GF16)) for s in reps),
         "11 10011 11111 111 11001")
    same("the same five by linear dependence", joined(pbits(minpoly_linear(a(s), GF16)) for s in reps),
         "11 10011 11111 111 11001")
    ok = True
    for m in range(2, 9):
        p = first_primitive(m)
        for v in range(1 << m):
            mo, ml = minpoly_orbit(v, p), minpoly_linear(v, p)
            ok &= mo == ml and mo > 0 and is_irreducible2(mo) and deg2(mo) == len(conj_class(v, p))
            ok &= all(minpoly_orbit(c, p) == mo for c in conj_class(v, p))
    require("orbit product = dependence, irreducible, degree = class size", ok)
    same("primitive polynomials found for m = 2 to 8", joined(pbits(first_primitive(m)) for m in range(2, 9)),
         "111 1011 10011 100101 1000011 10000011 100011101")


def check_factoring() -> None:
    section("Factoring x^n - 1")
    f15 = factors_of_xn(15, GF16)
    same("factors of x^15 + 1 over the cosets mod 15", joined(pbits(f) for f in f15), "11 10011 11111 111 11001")
    same("degrees", joined(deg2(f) for f in f15), "1 4 4 2 4")
    same("their product", pbits(product2(f15)), "1" + "0" * 14 + "1")
    same("factors of x^7 + 1", joined(pbits(f) for f in factors_of_xn(7, GF8_A)), "11 1011 1101")
    f23 = factors_of_xn(23, GF2048)
    same("factors of x^23 + 1 (field x^11 + x^2 + 1)", joined(pbits(f) for f in f23),
         "11 101011100011 110001110101")
    require("product of the three is x^23 + 1", product2(f23) == (1 << 23) | 1)
    require("both degree-11 factors are irreducible", all(is_irreducible2(f) for f in f23[1:]))
    require("the two degree-11 factors are reciprocals", reciprocal(f23[1]) == f23[2])
    ok = True
    for n in range(3, 64, 2):
        m = order_mod(2, n)
        if m > 12:
            continue
        fs = factors_of_xn(n, first_primitive(m))
        ok &= product2(fs) == (1 << n) | 1 and all(f > 0 and is_irreducible2(f) for f in fs)
        ok &= len(set(fs)) == len(fs) and [deg2(f) for f in fs] == [len(c) for c in cosets(n)]
    require("the coset factorization of x^n + 1, odd n < 64, m <= 12", ok)
    same("(x^3 + 1)^2", pbits(clmul(0b1001, 0b1001)), "1000001")
    same("(x^3 + 1)^4", pbits(product2([0b1001] * 4)), "1000000000001")
    count15 = sum(1 for f in range(1, 1 << 16) if mod2((1 << 15) | 1, f) == 0)
    count7 = sum(1 for f in range(1, 1 << 8) if mod2((1 << 7) | 1, f) == 0)
    same("divisors of x^7 + 1 and of x^15 + 1", joined([count7, count15]), "8 32")
    for g in f23[1:]:
        wmin = min(weight(clmul(u, g)) for u in range(1, 1 << 12))
        same(f"min weight of the code generated by {pbits(g)}", wmin, 7)


def check_trace() -> None:
    section("The trace and the norm")
    a = lambda k: powmod(2, k, GF16)
    same("a^3, a^6, a^12, a^9 as words", words([a(3), a(6), a(12), a(9)], 4), "1000 1100 1111 1010")
    same("Tr(a^3)", trace(a(3), GF16), 1)
    same("a, a^2, a^4, a^8 as words", words([a(1), a(2), a(4), a(8)], 4), "0010 0100 0011 0101")
    same("Tr(a)", trace(a(1), GF16), 0)
    same("Tr(a^k), k = 0 to 14", joined(trace(a(k), GF16) for k in range(15)), "0 0 0 1 0 0 1 1 0 1 0 1 1 1 1")
    same("elements of GF(16) with trace 0 and trace 1",
         joined([sum(1 for v in range(16) if trace(v, GF16) == b) for b in (0, 1)]), "8 8")
    require("Tr(c3 c2 c1 c0) = c3 on all of GF(16)", all(trace(v, GF16) == v >> 3 for v in range(16)))
    require("Tr is additive on all 256 pairs of GF(16)",
            all(trace(u ^ v, GF16) == trace(u, GF16) ^ trace(v, GF16) for u in range(16) for v in range(16)))
    ok = True
    for m in range(2, 9):
        p = first_primitive(m)
        tr = [trace(v, p) for v in range(1 << m)]
        ok &= set(tr) <= {0, 1} and tr.count(1) == 1 << (m - 1)
        ok &= all(tr[mulmod(v, v, p)] == tr[v] for v in range(1 << m))
        for v in range(1 << m):
            mp, d = minpoly_orbit(v, p), len(conj_class(v, p))
            ok &= tr[v] == ((m // d) * ((mp >> (d - 1)) & 1)) % 2
    require("Tr in GF(2), onto, Tr(a^2) = Tr(a), Tr = (m/d) c_(d-1)", ok)
    require("a^15 = 1 for every nonzero a in GF(16)", all(powmod(v, 15, GF16) == 1 for v in range(1, 16)))
    log = log_table(GF16)
    gf4 = [v for v in range(16) if powmod(v, 4, GF16) == v]
    same("GF(4) inside GF(16)", words(gf4, 4), "0000 0001 0110 0111")
    same("Tr_16/4(a) = a + a^4", bits(a(1) ^ a(4), 4), "0001")
    same("N_16/4(a) = a^5, as a power", log[powmod(a(1), 5, GF16)], 5)
    require("a + a^4 and a^5 lie in GF(4) for all a",
            all((v ^ powmod(v, 4, GF16)) in gf4 and powmod(v, 5, GF16) in gf4 for v in range(16)))
    same("M of a over GF(4)", ext_str(ext_from_roots([a(1), a(4)], GF16), log), "x^2 + x + a^5")
    same("M of a^2 over GF(4)", ext_str(ext_from_roots([a(2), a(8)], GF16), log), "x^2 + x + a^10")
    prod = ext_mul(ext_from_roots([a(1), a(4)], GF16), ext_from_roots([a(2), a(8)], GF16), GF16)
    same("their product", ext_str(prod, log), "x^4 + x + 1")


def check_subfield() -> None:
    section("A first look at subfield subcodes")
    log = log_table(GF16)
    a = lambda k: powmod(2, k, GF16)
    g = ext_from_roots([a(1), a(2), a(3), a(4)], GF16)
    same("(x + a)(x + a^2)(x + a^3)(x + a^4)", ext_str(g, log), "x^4 + a^13 x^3 + a^6 x^2 + a^3 x + a^10")
    same("dimension over GF(16)", 15 - (len(g) - 1), 11)
    col = [a(j) | a(2 * j) << 4 | a(3 * j) << 8 | a(4 * j) << 12 for j in range(15)]
    syn = [0] * (1 << 15)
    for w in range(1, 1 << 15):
        low = (w & -w).bit_length() - 1
        syn[w] = syn[w & (w - 1)] ^ col[low]
    code = [w for w in range(1 << 15) if syn[w] == 0]
    same("binary words with roots a, a^2, a^3, a^4", len(code), 128)
    same("their minimum nonzero weight", min(weight(w) for w in code if w), 5)
    zeros = sorted(set(coset(1, 15)) | set(coset(3, 15)))
    same("closure of {1, 2, 3, 4} under doubling", joined(zeros), "1 2 3 4 6 8 9 12")
    gb = clmul(0b10011, 0b11111)
    same("M1 times M3", pbits(gb), "111010001")
    require("the 128 words are the multiples of M1 M3",
            sorted(code) == sorted(clmul(u, gb) for u in range(1 << 7)))


def check_bch() -> None:
    section("BCH generators")
    same("length 15, t = 1 to 4", joined(pbits(bch_generator(15, t, GF16)) for t in range(1, 5)),
         "10011 111010001 10100110111 111111111111111")
    same("dimensions k for t = 1 to 4", joined(bch_dim(15, t) for t in range(1, 5)), "11 7 5 1")
    require("M_2i = M_i: 2i lies in the coset of i, n = 15 and 31",
            all(2 * i % n in coset(i, n) for n in (15, 31) for i in range(1, n)))
    f31 = factors_of_xn(31, GF32)
    same("M over cosets 1, 3, 5, 7, 11, 15 mod 31", joined(pbits(f) for f in f31[1:]),
         "100101 111101 110111 101111 111011 101001")
    same("length 31, t = 1 to 3", joined(pbits(bch_generator(31, t, GF32)) for t in range(1, 4)),
         "100101 11101101001 1000111110101111")
    same("length 31, k for t = 1 to 8", joined(bch_dim(31, t) for t in range(1, 9)), "26 21 16 11 11 6 6 1")
    dims = chart_bch_dims()
    same("length 63, k for t = 1 to 15", joined(dims[63]), "57 51 45 39 36 30 24 18 18 18 16 10 10 7 7")


def check_worked() -> None:
    section("Worked example: the cyclotomic cosets modulo 21")
    same("cosets modulo 21", coset_str(21), "0 | 1 2 4 8 16 11 | 3 6 12 | 5 10 20 19 17 13 | 7 14 | 9 18 15")
    same("their sizes", joined(len(c) for c in cosets(21)), "1 6 3 6 2 3")
    beta = powmod(2, 3, GF64)
    same("order of a^3 in GF(64)", x_order_of(beta, GF64), 21)
    f21 = factors_of_xn(21, GF64)
    same("factors of x^21 + 1", joined(pbits(f) for f in f21), "11 1010111 1101 1110101 111 1011")
    require("their product is x^21 + 1", product2(f21) == (1 << 21) | 1)

    section("Worked example: a minimal polynomial by linear algebra")
    b = lambda k: powmod(2, k, GF64)
    same("coset of 9 modulo 63", joined(coset(9, 63)), "9 18 36")
    same("order of a^9 in GF(64)", x_order_of(b(9), GF64), 7)
    same("1, a^9, a^18, a^27 as words", words([b(0), b(9), b(18), b(27)], 6), "000001 011000 001111 001110")
    same("1 + a^18 + a^27", bits(b(0) ^ b(18) ^ b(27), 6), "000000")
    same("M of a^9", pbits(minpoly_linear(b(9), GF64)), "1101")

    section("Worked example: factoring x^9 + 1")
    same("cosets modulo 9", coset_str(9), "0 | 1 2 4 8 7 5 | 3 6")
    same("order of a^7 in GF(64)", x_order_of(b(7), GF64), 9)
    f9 = factors_of_xn(9, GF64)
    same("factors of x^9 + 1", joined(pbits(f) for f in f9), "11 1001001 111")
    same("(x + 1)(x^2 + x + 1)", pbits(clmul(0b11, 0b111)), "1001")
    same("(x^3 + 1)(x^6 + x^3 + 1)", pbits(clmul(0b1001, 0b1001001)), "1000000001")

    section("Worked example: trace and norm from GF(16) down to GF(4)")
    log = log_table(GF16)
    a = lambda k: powmod(2, k, GF16)
    same("Tr_16/4(a^3) = a^3 + a^12, as a power", log[a(3) ^ a(12)], 10)
    same("N_16/4(a^3) = a^15", bits(powmod(a(3), 5, GF16), 4), "0001")
    same("M of a^3 over GF(4)", ext_str(ext_from_roots([a(3), a(12)], GF16), log), "x^2 + a^10 x + 1")
    norms = [log.get(powmod(v, 5, GF16), -1) for v in range(1, 16)]
    same("nonzero a with norm 1, a^5, a^10", joined(norms.count(e) for e in (0, 5, 10)), "5 5 5")
    traces = [v ^ powmod(v, 4, GF16) for v in range(16)]
    same("a with relative trace 0, 1, a^5, a^10", joined(traces.count(c) for c in (0, 1, a(5), a(10))), "4 4 4 4")

    section("Worked example: BCH generators of length 31")
    same("M1 M3 M5 degree", deg2(bch_generator(31, 3, GF32)), 15)
    same("coset of 9 and of 13 modulo 31", joined([min(coset(9, 31)), min(coset(13, 31))]), "5 11")


def check_exercises() -> None:
    section("Exercises")
    same("ex: cosets modulo 31, count and sizes", joined([len(cosets(31))] + [len(c) for c in cosets(31)]),
         "7 1 5 5 5 5 5 5")
    v, chain = 11, []
    for _ in range(5):
        chain.append(v)
        v = rotate_left(v, 5)
    same("ex: rotations of 01011", words(chain, 5), "01011 10110 01101 11010 10101")
    same("ex: as numbers", joined(chain), "11 22 13 26 21")
    c = lambda k: powmod(2, k, GF8_A)
    same("ex: GF(8) A, M of a and of a^3", joined(pbits(minpoly_orbit(c(s), GF8_A)) for s in (1, 3)), "1011 1101")
    same("ex: 1, a^6, a^9 in GF(8) A", words([c(0), c(6), c(9)], 3), "001 101 100")
    same("ex: their sum", bits(c(0) ^ c(6) ^ c(9), 3), "000")
    same("ex: Tr(a^k) in GF(8) A, k = 0 to 6", joined(trace(c(k), GF8_A) for k in range(7)), "1 0 0 1 0 1 1")
    require("ex: Tr(c2 c1 c0) = c0 on all of GF(8) A", all(trace(v, GF8_A) == v & 1 for v in range(8)))
    same("ex: (x + 1)^2 (x^2 + x + 1)^2", pbits(product2([0b11, 0b11, 0b111, 0b111])), "1000001")
    same("ex: (x + 1)^4 (x^2 + x + 1)^4", pbits(product2([0b11] * 4 + [0b111] * 4)), "1000000000001")
    same("ex: M1 M3 M5 for length 15", pbits(product2([0b10011, 0b11111, 0b111])), "10100110111")
    log = log_table(GF16)
    fibres = [joined(k for k in range(15) if 5 * k % 15 == r) for r in (0, 5, 10)]
    same("ex: k with 5k = 0, 5, 10 mod 15", " | ".join(fibres), "0 3 6 9 12 | 1 4 7 10 13 | 2 5 8 11 14")
    require("ex: N(a^k) = a^(5k) for every k",
            all(log[powmod(powmod(2, k, GF16), 5, GF16)] == 5 * k % 15 for k in range(15)))
    same("ex: M of a^14 in GF(16)", pbits(minpoly_orbit(powmod(2, 14, GF16), GF16)), "11001")
    ok = True
    for p in (GF16, GF32, GF64):
        for v in range(1, 1 << deg2(p)):
            inv = powmod(v, (1 << deg2(p)) - 2, p)
            ok &= minpoly_orbit(inv, p) == reciprocal(minpoly_orbit(v, p))
    require("ex: M of 1/a is the reciprocal of M of a, GF(16), GF(32), GF(64)", ok)


def main() -> None:
    print("Chapter 37: Minimal Polynomials and Cyclotomic Cosets")
    check_opening()
    check_classes()
    check_cosets()
    check_minimal()
    check_factoring()
    check_trace()
    check_subfield()
    check_bch()
    check_worked()
    check_exercises()
    print("\nAll chapter 37 numbers reproduced.")


if __name__ == "__main__":
    main()
