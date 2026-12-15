"""Reproduce every number in chapter 38 of Error Correction Coding, "Irreducible Polynomials and Root Finding".

Needs Python 3.10 or later and nothing beyond the standard library:

    python3 python/ch38_irreducible_polynomials_and_root_finding.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees. All
the arithmetic is on whole numbers, so every comparison is exact.

An element of GF(2^m) is a whole number below 2^m whose bit i is the
coefficient of x^i, so a word, a polynomial of degree below m and a vector of m
bits are the same number. Addition is XOR, and multiplication is the carry-less
product followed by reduction modulo the field's polynomial. A binary
polynomial is held the same way and printed as its bits, highest power first,
so 10011 is x^4 + x + 1. A polynomial over GF(3) or GF(5) is a list of
coefficients, constant term first. A row of Berlekamp's matrix is printed
constant term first as well, because that is how the chapter writes it.

The checks compute rather than look up. The counting formula is compared with
a count by trial division for every degree up to 10, Rabin's test and the
prime-divisor test are compared with trial division and with stepping the
powers of x over every polynomial up to degree 10, and Berlekamp's count of
factors is compared with trial division over every square-free polynomial up
to degree 8. The double-error decoder is run on every pattern of one, two and
three errors in the length-15 BCH code.

The module also holds the data that ch38_charts.py draws, so the charts and
the chapter read from one place.
"""

import sys
from itertools import combinations, product
from math import comb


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


def divmod2(f: int, g: int) -> tuple:
    q, dg = 0, deg2(g)
    while f and deg2(f) >= dg:
        s = deg2(f) - dg
        q ^= 1 << s
        f ^= g << s
    return q, f


def gcd2(a: int, b: int) -> int:
    while b:
        a, b = b, mod2(a, b)
    return a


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


def is_irreducible2(f: int) -> bool:
    """Trial division by every polynomial of degree 1 to half the degree."""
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


def frob_x(f: int, i: int) -> int:
    """x^(2^i) modulo f, by i squarings."""
    v = mod2(2, f)
    for _ in range(i):
        v = mulmod(v, v, f)
    return v


def log_table(p: int) -> dict:
    n = (1 << deg2(p)) - 1
    return {powmod(2, k, p): k for k in range(n)}


def trace(a: int, p: int) -> int:
    s, v = 0, a
    for _ in range(deg2(p)):
        s ^= v
        v = mulmod(v, v, p)
    return s


def eval2(f: int, a: int, p: int) -> int:
    """A binary polynomial evaluated at an element of GF(2^m), by Horner's rule."""
    r = 0
    for i in range(deg2(f), -1, -1):
        r = mulmod(r, a, p) ^ (f >> i & 1)
    return r


GF8 = 0b1011              # x^3 + x + 1
GF16 = 0b10011            # x^4 + x + 1
GF32 = 0b100101           # x^5 + x^2 + 1
GF128 = 0b10000011        # x^7 + x + 1
AES = 0x11B               # x^8 + x^4 + x^3 + x + 1
RS8 = 0x11D               # x^8 + x^4 + x^3 + x^2 + 1
F16 = 0x1100B             # x^16 + x^12 + x^3 + x + 1
LOG16 = log_table(GF16)


def a16(k: int) -> int:
    return powmod(2, k % 15, GF16)


def ename(v: int, log: dict = LOG16) -> str:
    """An element of a field written as a power of alpha, or 0."""
    return "0" if v == 0 else f"a^{log[v]}"


def enames(values, log: dict = LOG16) -> str:
    vals = sorted(values, key=lambda v: -1 if v == 0 else log[v])
    return " ".join(ename(v, log) for v in vals) if vals else "none"


def inv16(v: int) -> int:
    return a16(15 - LOG16[v])


# ---------------------------------------------------------------------------
# Counting.

def divisors(n: int) -> list:
    return [d for d in range(1, n + 1) if n % d == 0]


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


def mobius(n: int) -> int:
    k, d = 0, 2
    while d * d <= n:
        if n % d == 0:
            n //= d
            if n % d == 0:
                return 0
            k += 1
        d += 1
    if n > 1:
        k += 1
    return -1 if k % 2 else 1


def count_irreducible(q: int, n: int) -> int:
    total = sum(mobius(d) * q ** (n // d) for d in divisors(n))
    assert total % n == 0
    return total // n


def phi(n: int) -> int:
    out = n
    for r in prime_factors(n):
        out = out // r * (r - 1)
    return out


def primitive_count(q: int, n: int) -> int:
    return phi(q ** n - 1) // n


def fraction(n: int) -> str:
    return f"{n * count_irreducible(2, n) / 2 ** n:.4f}"


def lower_bound(n: int, q: int = 2) -> float:
    return 1 - q ** (n // 2 + 1 - n)


# ---------------------------------------------------------------------------
# Tests.

def rabin2(f: int) -> bool:
    """Rabin's test over GF(2): f divides x^(2^n) - x, and is prime to x^(2^(n/r)) - x for each prime r of n."""
    n = deg2(f)
    if n < 1:
        return False
    if frob_x(f, n) != mod2(2, f):
        return False
    return all(gcd2(f, frob_x(f, n // r) ^ mod2(2, f)) == 1 for r in prime_factors(n))


def primitive_test2(f: int) -> bool:
    """The prime-divisor test on the class of x, for an irreducible f."""
    n = (1 << deg2(f)) - 1
    if f & 1 == 0:
        return False
    return powmod(2, n, f) == 1 and all(powmod(2, n // r, f) != 1 for r in prime_factors(n))


# ---------------------------------------------------------------------------
# Polynomials over GF(p) as lists, constant term first.

def pp_trim(a: list) -> list:
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def pp_add(a: list, b: list, p: int) -> list:
    n = max(len(a), len(b))
    return pp_trim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)])


def pp_neg(a: list, p: int) -> list:
    return [(-c) % p for c in a]


def pp_mul(a: list, b: list, p: int) -> list:
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, c in enumerate(a):
        for j, d in enumerate(b):
            out[i + j] = (out[i + j] + c * d) % p
    return pp_trim(out)


def pp_divmod(a: list, b: list, p: int) -> tuple:
    a, b = pp_trim(a), pp_trim(b)
    inv = pow(b[-1], p - 2, p)
    q = [0] * max(len(a) - len(b) + 1, 1)
    while len(a) >= len(b) and a:
        s = len(a) - len(b)
        c = a[-1] * inv % p
        q[s] = c
        a = pp_trim([(a[i] - c * b[i - s]) % p if i >= s else a[i] for i in range(len(a))])
    return pp_trim(q), a


def pp_monic(a: list, p: int) -> list:
    inv = pow(a[-1], p - 2, p)
    return [c * inv % p for c in a]


def pp_gcd(a: list, b: list, p: int) -> list:
    a, b = pp_trim(a), pp_trim(b)
    while b:
        a, b = b, pp_divmod(a, b, p)[1]
    return pp_monic(a, p)


def pp_powmod(base: list, e: int, f: list, p: int) -> list:
    r, base = [1], pp_divmod(base, f, p)[1]
    while e:
        if e & 1:
            r = pp_divmod(pp_mul(r, base, p), f, p)[1]
        base = pp_divmod(pp_mul(base, base, p), f, p)[1]
        e >>= 1
    return r


def pp_eval(a: list, x: int, p: int) -> int:
    r = 0
    for c in reversed(a):
        r = (r * x + c) % p
    return r


def pp_all_monic(p: int, n: int):
    for tail in product(range(p), repeat=n):
        yield list(tail) + [1]


def pp_irreducible(f: list, p: int) -> bool:
    n = len(f) - 1
    for d in range(1, n // 2 + 1):
        for g in pp_all_monic(p, d):
            if not pp_divmod(f, g, p)[1]:
                return False
    return n >= 1


def pp_x_order(f: list, p: int) -> int:
    k, v = 1, pp_divmod([0, 1], f, p)[1]
    while v != [1]:
        v = pp_divmod(pp_mul(v, [0, 1], p), f, p)[1]
        k += 1
    return k


def pp_str(a: list) -> str:
    terms = []
    for k in range(len(a) - 1, -1, -1):
        c = a[k]
        if c == 0:
            continue
        mono = "" if k == 0 else ("x" if k == 1 else f"x^{k}")
        coef = str(c) if (c != 1 or k == 0) else ""
        terms.append(coef + mono)
    return " + ".join(terms) if terms else "0"


# ---------------------------------------------------------------------------
# Berlekamp's matrix over GF(2). A row is a whole number whose bit j is the
# coefficient of x^j.

def q_rows(f: int) -> list:
    return [powmod(2, 2 * i, f) for i in range(deg2(f))]


def rowstr(v: int, n: int) -> str:
    """A row written constant term first."""
    return "".join(str(v >> j & 1) for j in range(n))


def rank2(rows: list) -> int:
    pivots = {}
    for v in rows:
        while v:
            h = deg2(v)
            if h not in pivots:
                pivots[h] = v
                break
            v ^= pivots[h]
    return len(pivots)


def null_space(rows: list) -> list:
    """Every combination g of the rows, bit i choosing row i, whose sum is 0."""
    n = len(rows)
    return [g for g in range(1, 1 << n) if not _combo(rows, g)]


def _combo(rows: list, g: int) -> int:
    s = 0
    for i, v in enumerate(rows):
        if g >> i & 1:
            s ^= v
    return s


def berlekamp_rows(f: int) -> list:
    n = deg2(f)
    return [v ^ (1 << i) for i, v in enumerate(q_rows(f))]


def derivative2(f: int) -> int:
    """The formal derivative over GF(2): i x^(i-1) survives only for odd i."""
    return sum(1 << (i - 1) for i in range(1, deg2(f) + 1, 2) if f >> i & 1)


def factor2(f: int) -> list:
    """Irreducible factors by trial division, with repeats, smallest first."""
    out, d = [], 2
    while deg2(f) >= 1:
        if deg2(d) > deg2(f) // 2 and deg2(d) >= 1:
            out.append(f)
            break
        while mod2(f, d) == 0 and deg2(f) >= deg2(d) >= 1:
            out.append(d)
            f = divmod2(f, d)[0]
        d += 1
    return sorted(out)


# ---------------------------------------------------------------------------
# The length-15 double-error BCH code over GF(16).

BCH_G = 0b111010001       # x^8 + x^7 + x^6 + x^4 + 1, the product M1 M3


def syndromes(positions) -> tuple:
    s1 = s3 = 0
    for i in positions:
        s1 ^= a16(i)
        s3 ^= a16(3 * i)
    return s1, s3


def solve_quadratic16(k: int) -> int:
    """The root of y^2 + y = k with its constant bit 0, by the chapter's XOR network, for Tr(k) = 0."""
    k0, k1, k2 = k & 1, k >> 1 & 1, k >> 2 & 1
    return (k1 ^ k2) << 3 | k0 << 2 | (k0 ^ k1) << 1


def bch_decode(positions) -> tuple:
    """(verdict, error positions found) for the double-error decoder of the chapter."""
    s1, s3 = syndromes(positions)
    if s1 == 0:
        return ("clean", []) if s3 == 0 else ("flag", [])
    k = 1 ^ mulmod(s3, inv16(powmod(s1, 3, GF16)), GF16)
    if trace(k, GF16):
        return "flag", []
    y = solve_quadratic16(k)
    xs = [mulmod(s1, y, GF16), mulmod(s1, y ^ 1, GF16)]
    return "fix", sorted(LOG16[x] for x in xs if x)


def bch_codewords() -> list:
    return [clmul(m, BCH_G) for m in range(1 << 7)]


# ---------------------------------------------------------------------------
# Data for the charts.

def chart_x16_factors() -> list:
    """(factor, roots in GF(16)) for the six monic irreducible factors of x^16 - x."""
    factors = [f for f in range(2, 1 << 5) if deg2(f) in (1, 2, 4) and is_irreducible2(f)]
    return [(f, sorted((v for v in range(16) if eval2(f, v, GF16) == 0),
                       key=lambda v: -1 if v == 0 else LOG16[v])) for f in factors]


def chart_fraction() -> list:
    return [(n, n * count_irreducible(2, n) / 2 ** n, max(lower_bound(n), 0.0)) for n in range(1, 17)]


def chart_rabin_powers() -> list:
    return [frob_x(AES, i) for i in range(9)]


def chart_primitivity() -> dict:
    return {f: [(e, powmod(2, e, f)) for e in (85, 51, 15)] for f in (AES, RS8)}


def lin_L(y: int) -> int:
    """L(y) = y^4 + alpha^10 y^2 + alpha^5 y over GF(16)."""
    return powmod(y, 4, GF16) ^ mulmod(a16(10), mulmod(y, y, GF16), GF16) ^ mulmod(a16(5), y, GF16)


def chart_linearized() -> list:
    """The fibers of L: (image value, the four elements mapped to it), the kernel first."""
    fibers = {}
    for y in range(16):
        fibers.setdefault(lin_L(y), []).append(y)
    order = sorted(fibers, key=lambda v: -1 if v == 0 else LOG16[v])
    return [(v, sorted(fibers[v], key=lambda u: -1 if u == 0 else LOG16[u])) for v in order]


LAMBDA = [1, a16(12), a16(13)]   # 1 + alpha^12 x + alpha^13 x^2, errors at 3 and 10


def chart_chien() -> list:
    """(i, register 1, register 2, sum) as the Chien search steps through i = 0 to 14."""
    out, r1, r2 = [], LAMBDA[1], LAMBDA[2]
    for i in range(15):
        out.append((i, r1, r2, 1 ^ r1 ^ r2))
        r1 = mulmod(r1, a16(14), GF16)
        r2 = mulmod(r2, a16(13), GF16)
    return out


def chart_quadratic() -> list:
    """The columns of the solver: the root with constant bit 0 for k = 1, alpha, alpha^2, alpha^3."""
    return [solve_quadratic16(1 << j) for j in range(4)]


# ---------------------------------------------------------------------------
# The checks, in the order of the chapter.

def check_opening() -> None:
    section("The factors of x^16 - x")
    data = chart_x16_factors()
    same("monic irreducibles of degree 1, 2 and 4", joined(pbits(f) for f, _ in data), "10 11 111 10011 11001 11111")
    prod = 1
    for f, _ in data:
        prod = clmul(prod, f)
    same("their product", pbits(prod), pbits((1 << 16) | 2))
    same("16 = 1*2 + 2*1 + 4*3", sum(deg2(f) for f, _ in data), 16)
    same("roots of x", enames(data[0][1]), "0")
    same("roots of x + 1", enames(data[1][1]), "a^0")
    same("roots of x^2 + x + 1", enames(data[2][1]), "a^5 a^10")
    same("roots of x^4 + x + 1", enames(data[3][1]), "a^1 a^2 a^4 a^8")
    same("roots of x^4 + x^3 + 1", enames(data[4][1]), "a^7 a^11 a^13 a^14")
    same("roots of x^4 + x^3 + x^2 + x + 1", enames(data[5][1]), "a^3 a^6 a^9 a^12")


def check_counting() -> None:
    section("Counting irreducible polynomials")
    same("2^4 - 1 mod 2^2 - 1, and mod 2^3 - 1", joined([15 % 3, 15 % 7]), "0 1")
    same("degree sum for n = 6: 1*2 + 2*1 + 3*2 + 6*9",
         sum(d * count_irreducible(2, d) for d in divisors(6)), 64)
    same("mu(1) to mu(12)", joined(mobius(n) for n in range(1, 13)), "1 -1 -1 0 -1 1 -1 0 0 1 -1 0")
    same("mu over the divisors 1 2 3 4 6 12 of 12", joined(mobius(d) for d in divisors(12)), "1 -1 -1 0 1 0")
    require("sum of mu(d) over d | n is 0 for n = 2 to 1000", all(sum(mobius(d) for d in divisors(n)) == 0
                                                                for n in range(2, 1001)))
    same("N_2(6) terms, d = 1 2 3 6", joined(mobius(d) * 2 ** (6 // d) for d in divisors(6)), "64 -8 -4 2")
    same("N_2(6)", count_irreducible(2, 6), 9)
    same("N_2(12) numerator", sum(mobius(d) * 2 ** (12 // d) for d in divisors(12)), 4020)
    same("N_2(12)", count_irreducible(2, 12), 335)
    same("N_2(n), n = 1 to 16", joined(count_irreducible(2, n) for n in range(1, 17)),
         "2 1 2 3 6 9 18 30 56 99 186 335 630 1161 2182 4080")
    require("N_2(n) by trial division agrees for n = 1 to 10",
            all(sum(1 for f in range(1 << n, 1 << (n + 1)) if is_irreducible2(f)) == count_irreducible(2, n)
                for n in range(1, 11)))
    same("n N_2(n) / 2^n, n = 1 to 8", joined(fraction(n) for n in range(1, 9)),
         "1.0000 0.5000 0.7500 0.7500 0.9375 0.8438 0.9844 0.9375")
    same("n N_2(n) / 2^n, n = 9 to 16", joined(fraction(n) for n in range(9, 17)),
         "0.9844 0.9668 0.9990 0.9814 0.9998 0.9921 0.9988 0.9961")
    same("primitive, phi(2^n - 1)/n, n = 1 to 16", joined(primitive_count(2, n) for n in range(1, 17)),
         "1 1 2 2 6 6 18 16 48 60 176 144 630 756 1800 2048")
    require("primitive counts by stepping powers of x agree for n = 1 to 10",
            all(sum(1 for f in range(1 << n, 1 << (n + 1))
                    if is_irreducible2(f) and f & 1 and x_order(f) == 2 ** n - 1) == primitive_count(2, n)
                for n in range(1, 11)))
    same("N_3(n), n = 1 to 6", joined(count_irreducible(3, n) for n in range(1, 7)), "3 3 8 18 48 116")
    require("q^n - q^(n//2 + 1) < n N_q(n) <= q^n, q = 2 3 5, n = 1 to 64",
            all(q ** n - q ** (n // 2 + 1) < n * count_irreducible(q, n) <= q ** n
                for q in (2, 3, 5) for n in range(1, 65)))
    same("lower bound and value at n = 16", f"{lower_bound(16):.4f} {fraction(16)}", "0.9922 0.9961")
    same("divisors of 64 with mu nonzero", joined(d for d in divisors(64) if mobius(d)), "1 2")
    require("64 N_2(64) = 2^64 - 2^32", 64 * count_irreducible(2, 64) == 2 ** 64 - 2 ** 32)
    same("Mersenne m = 7: (2^7 - 2)/7 and phi(127)/7", f"{(2 ** 7 - 2) // 7} {primitive_count(2, 7)}", "18 18")
    same("Mersenne m = 13: (2^13 - 2)/13 and phi(8191)/13",
         f"{(2 ** 13 - 2) // 13} {primitive_count(2, 13)}", "630 630")
    same("10 N_2(10) / 1024", f"{10 * count_irreducible(2, 10) / 1024:.3f}", "0.967")
    same("trial divisors for degree 8: irreducibles of degree <= 4", sum(count_irreducible(2, d) for d in range(1, 5)), 8)
    same("trial divisors for degree 64: degree <= 32",
         sum(count_irreducible(2, d) for d in range(1, 33)), 277737797)


def check_irreducibility() -> None:
    section("Rabin's test on x^8 + x^4 + x^3 + x + 1")
    same("x^(2^i) mod f, i = 0 to 8", joined(pbits(v) for v in chart_rabin_powers()),
         "10 100 10000 11011 1011110 11100100 1001101 11111010 10")
    r = frob_x(AES, 4) ^ 2
    same("x^16 - x mod f", pbits(r), "1011100")
    chain, a, b = [], AES, r
    while b:
        q, rem = divmod2(a, b)
        chain.append(f"{pbits(q)}:{pbits(rem) if rem else 0}")
        a, b = b, rem
    same("Euclid quotients and remainders", joined(chain), "101:110111 11:101 1110:1 101:0")
    same("gcd(f, x^16 - x)", gcd2(AES, r), 1)
    require("Rabin's test agrees with trial division, every degree 1 to 10",
            all(rabin2(f) == is_irreducible2(f) for f in range(2, 1 << 11)))


def check_primitivity() -> None:
    section("Testing primitivity")
    same("prime factors of 255, test exponents", f"{joined(prime_factors(255))} | {joined(255 // r for r in prime_factors(255))}",
         "3 5 17 | 85 51 15")
    data = chart_primitivity()
    same("x^85, x^51, x^15 mod x^8 + x^4 + x^3 + x + 1", words((v for _, v in data[AES]), 8),
         "10111101 00000001 00101111")
    same("order of x mod 100011011", x_order(AES), 51)
    same("order of x + 1 mod 100011011", x_order_of(3, AES), 255)
    same("x^85, x^51, x^15 mod x^8 + x^4 + x^3 + x^2 + 1", words((v for _, v in data[RS8]), 8),
         "11010110 00001010 00100110")
    same("order of x mod 100011101", x_order(RS8), 255)
    deg8 = [f for f in range(1 << 8, 1 << 9) if is_irreducible2(f)]
    tally = {}
    for f in deg8:
        tally[x_order(f)] = tally.get(x_order(f), 0) + 1
    same("degree-8 irreducibles by order of x", joined(f"{e}:{tally[e]}" for e in sorted(tally)),
         "17:2 51:4 85:8 255:16")
    same("phi(e)/8 for e = 17 51 85 255", joined(phi(e) // 8 for e in (17, 51, 85, 255)), "2 4 8 16")
    same("sum of phi(e), and 256 - 16", f"{sum(phi(e) for e in (17, 51, 85, 255))} {256 - 16}", "240 240")
    same("divisors of 255 that do not divide 15", joined(d for d in divisors(255) if 15 % d), "17 51 85 255")
    require("prime-divisor test agrees with the order of x, every irreducible to degree 10",
            all(primitive_test2(f) == (x_order(f) == 2 ** deg2(f) - 1)
                for f in range(3, 1 << 11) if is_irreducible2(f) and f & 1))


def check_linearized() -> None:
    section("A linearized polynomial over GF(16)")
    same("L(1), L(a), L(a^2), L(a^3)", words((lin_L(1 << j) for j in range(4)), 4), "0000 0000 0111 1000")
    same("L(a^2) and L(a^3) as powers", f"{ename(lin_L(4))} {ename(lin_L(8))}", "a^10 a^3")
    require("L(u + v) = L(u) + L(v) for all u, v", all(lin_L(u ^ v) == lin_L(u) ^ lin_L(v)
                                                     for u in range(16) for v in range(16)))
    fib = chart_linearized()
    same("kernel", enames(fib[0][1]), "0 a^0 a^1 a^4")
    same("image", enames(v for v, _ in fib), "0 a^3 a^10 a^12")
    same("a^10 + a^3", f"{bits(a16(10) ^ a16(3), 4)} {ename(a16(10) ^ a16(3))}", "1111 a^12")
    same("roots of L(y) = a^10", enames(y for y in range(16) if lin_L(y) == a16(10)), "a^2 a^5 a^8 a^10")
    same("a^2 plus each kernel element", enames(a16(2) ^ u for u in fib[0][1]), "a^2 a^5 a^8 a^10")
    same("roots of L(y) = a", enames(y for y in range(16) if lin_L(y) == a16(1)), "none")
    same("fiber sizes", joined(len(f) for _, f in fib), "4 4 4 4")
    prod = [1]
    for root in (0, 1, a16(1), a16(4)):
        nxt = [0] * (len(prod) + 1)
        for i, c in enumerate(prod):
            nxt[i] ^= mulmod(c, root, GF16)
            nxt[i + 1] ^= c
        prod = nxt
    same("y(y + 1)(y + a)(y + a^4), coefficients of y^0 to y^4", joined(ename(c) for c in prod), "0 a^5 a^10 0 a^0")
    same("roots of y^4 + y", enames(y for y in range(16) if powmod(y, 4, GF16) ^ y == 0), "0 a^0 a^5 a^10")


def cubic_coeffs() -> list:
    """(x + a^3)(x + a^7)(x + a^12), constant term first."""
    prod = [1]
    for root in (a16(3), a16(7), a16(12)):
        nxt = [0] * (len(prod) + 1)
        for i, c in enumerate(prod):
            nxt[i] ^= mulmod(c, root, GF16)
            nxt[i + 1] ^= c
        prod = nxt
    return prod


def check_cubic() -> None:
    section("Worked example: a cubic solved by a linearized polynomial")
    c = cubic_coeffs()
    same("coefficients of x^0 to x^3", joined(ename(v) for v in c), "a^7 a^8 a^6 a^0")
    a, b, cc = c[2], c[1], c[0]
    m = lambda u, v: mulmod(u, v, GF16)
    require("(y+a)^3 + a(y+a)^2 + b(y+a) + c = y^3 + (a^2+b)y + (ab+c), all of GF(16)",
            all(powmod(y ^ aa, 3, GF16) ^ m(aa, m(y ^ aa, y ^ aa)) ^ m(bb, y ^ aa) ^ c0
                == powmod(y, 3, GF16) ^ m(m(aa, aa) ^ bb, y) ^ m(aa, bb) ^ c0
                for aa in range(16) for bb in range(16) for c0 in range(16) for y in range(16)))
    s, t = m(a, a) ^ b, m(a, b) ^ cc
    same("s = a^2 + b, t = ab + c", f"{ename(s)} {ename(t)}", "a^9 a^1")
    L = lambda y: powmod(y, 4, GF16) ^ m(s, m(y, y)) ^ m(t, y)
    same("L(1), L(a), L(a^2), L(a^3)", words((L(1 << j) for j in range(4)), 4), "1001 1001 0000 1101")
    same("as powers", joined(ename(L(1 << j)) for j in range(4)), "a^14 a^14 0 a^13")
    ker = [y for y in range(16) if L(y) == 0]
    same("kernel of y^4 + a^9 y^2 + a y", enames(ker), "0 a^2 a^4 a^10")
    same("x = y + a^6 for the nonzero y", enames(y ^ a for y in ker if y), "a^3 a^7 a^12")


def check_roots() -> None:
    section("Finding roots")
    f = 0b110001
    same("gcd(x^5 + x^4 + 1, x^16 - x)", pbits(gcd2(f, frob_x(f, 4) ^ 2)), "111")
    same("gcd(x^5 + x^4 + 1, x^8 - x)", pbits(gcd2(f, frob_x(f, 3) ^ 2)), "1011")
    same("its roots in GF(16)", enames(v for v in range(16) if eval2(f, v, GF16) == 0), "a^5 a^10")
    same("Lambda = (1 + a^3 x)(1 + a^10 x), coefficients", joined(ename(v) for v in LAMBDA), "a^0 a^12 a^13")
    require("Lambda is that product", LAMBDA == [1, a16(3) ^ a16(10), a16(13)])
    rows = chart_chien()
    same("Lambda(a^-i), i = 0 to 7", words((s for _, _, _, s in rows[:8]), 4),
         "0011 0001 1100 0000 0010 0010 1111 1110")
    same("Lambda(a^-i), i = 8 to 14", words((s for _, _, _, s in rows[8:]), 4),
         "1101 1110 0000 1111 0011 1100 1101")
    same("positions where the sum is zero", joined(i for i, _, _, s in rows if s == 0), "3 10")
    same("registers at i = 0 to 3", joined(f"{bits(r1, 4)},{bits(r2, 4)}" for _, r1, r2, _ in rows[:4]),
         "1111,1101 1110,1110 0111,1010 1010,1011")
    require("each sum equals Lambda evaluated directly", all(
        s == 1 ^ mulmod(LAMBDA[1], a16(-i), GF16) ^ mulmod(LAMBDA[2], a16(-2 * i), GF16) for i, _, _, s in rows))
    same("register factors a^-1 and a^-2", f"{ename(a16(-1))} {ename(a16(-2))}", "a^14 a^13")
    same("constant multiplications, RS(255, 239) with t = 8", 255 * 8, 2040)


def check_berlekamp() -> None:
    section("Berlekamp's algorithm on x^5 + x^4 + 1")
    f = 0b110001
    same("x^5, x^6, x^7, x^8 mod f", joined(pbits(powmod(2, e, f)) for e in range(5, 9)), "10001 10011 10111 11111")
    Q = q_rows(f)
    same("rows of Q, constant term first", joined(rowstr(v, 5) for v in Q), "10000 00100 00001 11001 11111")
    B = berlekamp_rows(f)
    same("rows of Q - I", joined(rowstr(v, 5) for v in B), "00000 01100 00101 11011 11110")
    same("rank of Q - I, and k = 5 - rank", f"{rank2(B)} {5 - rank2(B)}", "3 2")
    ns = null_space(B)
    same("nonzero members of the null space", joined(pbits(g) for g in ns), "1 11100 11101")
    g = 0b11100
    require("g^2 = g mod f for g = x^4 + x^3 + x^2", mulmod(g, g, f) == g)
    same("gcd(f, g) and gcd(f, g + 1)", f"{pbits(gcd2(f, g))} {pbits(gcd2(f, g ^ 1))}", "111 1011")
    same("their product", pbits(clmul(0b111, 0b1011)), "110001")
    f2 = 0x187
    same("nullity for x^8 + x^7 + x^2 + x + 1", len(berlekamp_rows(f2)) - rank2(berlekamp_rows(f2)), 1)
    require("x^8 + x^7 + x^2 + x + 1 is irreducible by trial division", is_irreducible2(f2))
    same("derivative of x^5 + x^4 + 1 and its gcd with f",
         f"{pbits(derivative2(f))} {pbits(gcd2(f, derivative2(f)))}", "10000 1")
    f3 = 0b10001
    same("x^4 + 1: derivative, nullity, factors",
         f"{derivative2(f3)} {4 - rank2(berlekamp_rows(f3))} {joined(pbits(h) for h in factor2(f3))}",
         "0 1 11 11 11 11")
    ok_sf = ok_k = True
    for h in range(2, 1 << 11):
        fac = factor2(h)
        square_free = len(set(fac)) == len(fac)
        ok_sf &= square_free == (gcd2(h, derivative2(h)) == 1)
        if square_free and deg2(h) <= 8:
            rows = berlekamp_rows(h)
            ok_k &= len(rows) - rank2(rows) == len(fac)
    require("square-free exactly when gcd(f, f') = 1, degree 1 to 10", ok_sf)
    require("nullity of Q - I = number of factors, square-free, degree <= 8", ok_k)


def check_cz() -> None:
    section("Distinct degrees and the trace split")
    f = 0b1111111
    same("gcd(f, x^2 - x), gcd(f, x^4 - x), gcd(f, x^8 - x)",
         joined(pbits(gcd2(f, frob_x(f, d) ^ 2)) for d in (1, 2, 3)), "1 1 1111111")
    same("factors of f", joined(pbits(h) for h in factor2(f)), "1011 1101")
    T = mod2(2 ^ 4 ^ 16, f)
    same("T = x + x^2 + x^4", pbits(T), "10110")
    same("gcd(f, T) and gcd(f, T + 1)", f"{pbits(gcd2(f, T))} {pbits(gcd2(f, T ^ 1))}", "1011 1101")
    splits = 0
    for h in range(64):
        tr = h ^ mulmod(h, h, f) ^ powmod(h, 4, f)
        if gcd2(f, tr) not in (1, f):
            splits += 1
    same("residues h whose trace splits f, of 64", splits, 32)
    same("traces of the roots of 1011 and 1101 in GF(8)",
         f"{trace(2, GF8)} {trace(eval_root(0b1101), GF8)}", "0 1")
    section("Cantor and Zassenhaus over GF(5)")
    p, F = 5, [1, 0, 1]
    same("roots of x^2 + 1", joined(x for x in range(5) if pp_eval(F, x, p) == 0), "2 3")
    sq = pp_powmod([1, 1], 2, F, p)
    same("(x + 1)^2 mod x^2 + 1", pp_str(sq), "2x")
    g = pp_gcd(F, pp_add(sq, [p - 1], p), p)
    same("gcd(x^2 + 1, 2x - 1), that is x - 3", pp_str(g), "x + 2")
    h3, h2 = pp_eval([1, 1], 3, p), pp_eval([1, 1], 2, p)
    same("h(3), h(3)^2 and h(2), h(2)^2", f"{h3} {h3 * h3 % p} {h2} {h2 * h2 % p}", "4 1 3 4")
    same("squares in GF(5) and a^2 for a = 1 2 3 4", f"{joined(sorted({a * a % 5 for a in range(1, 5)}))} | "
         f"{joined(pow(a, 2, 5) for a in range(1, 5))}", "1 4 | 1 4 4 1")


def eval_root(f: int) -> int:
    """A root in GF(8) of a cubic, the one of smallest log."""
    log8 = log_table(GF8)
    return min((v for v in range(1, 8) if eval2(f, v, GF8) == 0), key=lambda v: log8[v])


def check_quadratics() -> None:
    section("Quadratics in GF(16)")
    same("Tr(1), Tr(a), Tr(a^2), Tr(a^3)", joined(trace(1 << j, GF16) for j in range(4)), "0 0 0 1")
    require("Tr(c) is the bit of a^3, every c", all(trace(c, GF16) == c >> 3 for c in range(16)))
    S = lambda y: mulmod(y, y, GF16) ^ y
    same("y^2 + y = 1", enames(y for y in range(16) if S(y) == 1), "a^5 a^10")
    same("y^2 + y = a", enames(y for y in range(16) if S(y) == a16(1)), "a^7 a^9")
    same("y^2 + y = a^2", enames(y for y in range(16) if S(y) == a16(2)), "a^3 a^14")
    same("y^2 + y = a^3", enames(y for y in range(16) if S(y) == a16(3)), "none")
    image = {S(y) for y in range(16)}
    same("size of the image of y^2 + y, and of the kernel of Tr",
         f"{len(image)} {sum(1 for k in range(16) if trace(k, GF16) == 0)}", "8 8")
    require("image of y^2 + y = kernel of Tr in GF(8), GF(16), GF(32), GF(128)",
            all({mulmod(y, y, p) ^ y for y in range(1 << deg2(p))} == {k for k in range(1 << deg2(p))
                if trace(k, p) == 0} for p in (GF8, GF16, GF32, GF128)))
    same("solver columns for k = 1, a, a^2, a^3", words(chart_quadratic(), 4), "0110 1010 1000 0000")
    require("solver output solves y^2 + y = k for all 8 trace-zero k",
            all(S(solve_quadratic16(k)) == k for k in range(16) if trace(k, GF16) == 0))
    same("k = 0011: y and y + 1", f"{bits(solve_quadratic16(3), 4)} {enames([solve_quadratic16(3)])} "
         f"{enames([solve_quadratic16(3) ^ 1])}", "1100 a^6 a^13")
    same("a^12 + a^6", bits(a16(12) ^ a16(6), 4), "0011")
    same("square root of a^3, as (a^3)^8", ename(powmod(a16(3), 8, GF16)), "a^9")
    ok = True
    for a in range(1, 16):
        for b in range(1, 16):
            for c in range(16):
                roots = sum(1 for x in range(16) if mulmod(a, mulmod(x, x, GF16), GF16) ^ mulmod(b, x, GF16) ^ c == 0)
                k = mulmod(mulmod(a, c, GF16), inv16(mulmod(b, b, GF16)), GF16)
                ok &= roots == (2 if trace(k, GF16) == 0 else 0)
    require("ax^2 + bx + c has 2 roots when Tr(ac/b^2) = 0, else 0", ok)
    section("The half-trace")
    for p in (GF8, GF32, GF128):
        m = deg2(p)
        H = lambda k, p=p, m=m: half_trace(k, p)
        require(f"H^2 + H = Tr(k) + k for every k in GF({2 ** m})",
                all(mulmod(H(k), H(k), p) ^ H(k) == trace(k, p) ^ k for k in range(1 << m)))
    log8 = log_table(GF8)
    same("GF(8): H(1), Tr(1)", f"{bits(half_trace(1, GF8), 3)} {trace(1, GF8)}", "000 1")
    same("GF(8): H(a), Tr(a)", f"{ename(half_trace(2, GF8), log8)} {trace(2, GF8)}", "a^2 0")
    same("GF(8): H(a^2)", f"{bits(half_trace(4, GF8), 3)} {ename(half_trace(4, GF8), log8)}", "110 a^4")
    same("GF(8): Tr(a^3)", trace(powmod(2, 3, GF8), GF8), 1)


def half_trace(k: int, p: int) -> int:
    m, s, v = deg2(p), 0, k
    for _ in range((m - 1) // 2 + 1):
        s ^= v
        v = powmod(v, 4, p)
    return s


def check_coding() -> None:
    section("Two errors in the length-15 BCH code")
    s1, s3 = syndromes([3, 10])
    same("S1, S3 for errors at 3 and 10", f"{bits(s1, 4)} {bits(s3, 4)}", "1111 1011")
    same("as powers", f"{ename(s1)} {ename(s3)}", "a^12 a^7")
    same("X1 X2 = S3/S1 + S1^2", ename(mulmod(s3, inv16(s1), GF16) ^ mulmod(s1, s1, GF16)), "a^13")
    k = 1 ^ mulmod(s3, inv16(powmod(s1, 3, GF16)), GF16)
    same("k = 1 + S3/S1^3 and Tr(k)", f"{bits(k, 4)} {ename(k)} {trace(k, GF16)}", "0011 a^4 0")
    y = solve_quadratic16(k)
    same("y, y + 1", enames([y, y ^ 1]), "a^6 a^13")
    same("X = S1 y", enames([mulmod(s1, y, GF16), mulmod(s1, y ^ 1, GF16)]), "a^3 a^10")
    require("every single and double error is located", all(
        bch_decode(e) == ("fix", sorted(e)) for w in (1, 2) for e in combinations(range(15), w)))
    tally = {"zero S1": 0, "trace 1": 0, "wrong": 0, "other": 0}
    words_ = set(bch_codewords())
    for e in combinations(range(15), 3):
        s1, s3 = syndromes(e)
        verdict, found = bch_decode(e)
        if verdict == "flag":
            tally["zero S1" if s1 == 0 else "trace 1"] += 1
        else:
            word = sum(1 << i for i in e) ^ sum(1 << i for i in found)
            tally["wrong" if word in words_ and word else "other"] += 1
    same("three errors: patterns, S1 = 0, Tr(k) = 1, miscorrected",
         joined([comb(15, 3), tally["zero S1"], tally["trace 1"], tally["wrong"]]), "455 35 240 180")
    require("every three-error pattern is flagged or lands on another codeword", tally["other"] == 0)
    same("weight-5 codewords, times C(5, 3)", f"{sum(1 for c in words_ if weight(c) == 5)} "
         f"{sum(1 for c in words_ if weight(c) == 5) * comb(5, 3)}", "18 180")
    same("triples a, b, a + b of nonzero elements", 15 * 14 // 6, 35)


def check_worked() -> None:
    section("Worked example: irreducible polynomials over GF(3)")
    p = 3
    same("N_3(4) terms, d = 1 2 4", joined(mobius(d) * 3 ** (4 // d) for d in divisors(4)), "81 -9 0")
    same("N_3(4)", count_irreducible(3, 4), 18)
    same("degree sum 1*3 + 2*3 + 4*18", sum(d * count_irreducible(3, d) for d in divisors(4)), 81)
    require("N_3(n) by trial division agrees for n = 1 to 4",
            all(sum(1 for f in pp_all_monic(3, n) if pp_irreducible(f, 3)) == count_irreducible(3, n)
                for n in range(1, 5)))
    f = [1, 2, 0, 1]
    same("x^3 + 2x + 1 at 0, 1, 2", joined(pp_eval(f, x, p) for x in range(3)), "1 1 1")
    same("x^2 and x^13 mod f", f"{pp_str(pp_powmod([0, 1], 2, f, p))} | {pp_str(pp_powmod([0, 1], 13, f, p))}",
         "x^2 | 2")
    same("order of x", pp_x_order(f, p), 26)
    cubics = [g for g in pp_all_monic(3, 3) if pp_irreducible(g, 3)]
    same("irreducible and primitive cubics over GF(3)",
         f"{len(cubics)} {sum(1 for g in cubics if g[0] and pp_x_order(g, 3) == 26)}", "8 4")
    same("phi(26)/3", phi(26) // 3, 4)

    section("Worked example: a degree-16 primitive polynomial")
    same("prime factors of 65535", joined(prime_factors(65535)), "3 5 17 257")
    exps = [65535 // r for r in prime_factors(65535)]
    same("test exponents", joined(exps), "21845 13107 3855 255")
    same("x^256 mod f in hexadecimal", format(frob_x(F16, 8), "X"), "B2F")
    same("gcd(f, x^256 - x)", gcd2(F16, frob_x(F16, 8) ^ 2), 1)
    same("x^65536 mod f", pbits(frob_x(F16, 16)), "10")
    vals = [powmod(2, e, F16) for e in exps]
    same("x^e mod f, decimal", joined(vals), "350 7400 19832 36242")
    same("x^e mod f, hexadecimal", joined(format(v, "04X") for v in vals), "015E 1CE8 4D78 8D92")
    same("phi(65535), and phi(65535)/16", f"{phi(65535)} {phi(65535) // 16}", "32768 2048")
    require("x^16 + x^5 + x^3 + x^2 + 1 is primitive too", rabin2(0x1002D) and primitive_test2(0x1002D))

    section("Worked example: two errors at positions 5 and 11")
    s1, s3 = syndromes([5, 11])
    same("S1, S3", f"{bits(s1, 4)} {ename(s1)} {bits(s3, 4)} {ename(s3)}", "1000 a^3 1001 a^14")
    same("S3/S1^3", ename(mulmod(s3, inv16(powmod(s1, 3, GF16)), GF16)), "a^5")
    k = 1 ^ mulmod(s3, inv16(powmod(s1, 3, GF16)), GF16)
    same("k and Tr(k)", f"{bits(k, 4)} {ename(k)} {trace(k, GF16)}", "0111 a^10 0")
    y = solve_quadratic16(k)
    same("y from the network, and y + 1", f"{bits(y, 4)} {ename(y)} {ename(y ^ 1)}", "0100 a^2 a^8")
    same("X = S1 y", enames([mulmod(s1, y, GF16), mulmod(s1, y ^ 1, GF16)]), "a^5 a^11")

    section("Worked example: the half-trace in GF(32)")
    log32 = log_table(GF32)
    same("H of 1, a, a^2, a^3, a^4", words((half_trace(1 << j, GF32) for j in range(5)), 5),
         "00001 01001 01011 10101 01111")
    same("Tr of 1, a, a^2, a^3, a^4", joined(trace(1 << j, GF32) for j in range(5)), "1 0 0 1 0")
    for e, want in ((1, "01001 a^29"), (7, "00100 a^2"), (19, "00010 a^1")):
        kk = powmod(2, e, GF32)
        h = half_trace(kk, GF32)
        require(f"Tr(a^{e}) = 0 and H^2 + H = a^{e}", trace(kk, GF32) == 0 and mulmod(h, h, GF32) ^ h == kk)
        same(f"H(a^{e})", f"{bits(h, 5)} {ename(h, log32)}", want)


def check_exercises() -> None:
    section("Exercises")
    same("ex: N_2(9), 511 = 7 * 73, phi(511), primitive",
         f"{count_irreducible(2, 9)} {joined(prime_factors(511))} {phi(511)} {primitive_count(2, 9)}", "56 7 73 432 48")
    same("ex: degree-9 irreducibles whose x has order 73", sum(1 for f in range(1 << 9, 1 << 10)
                                                              if is_irreducible2(f) and x_order(f) == 73), 8)
    quads = [g for g in pp_all_monic(3, 2) if pp_irreducible(g, 3)]
    same("ex: monic irreducible quadratics over GF(3)", " , ".join(pp_str(g) for g in quads),
         "x^2 + 1 , x^2 + x + 2 , x^2 + 2x + 2")
    same("ex: orders of x for them", joined(pp_x_order(g, 3) for g in quads), "4 8 8")
    f = 0b1111111
    same("ex: sextic, r = 2 and r = 3 gcds", f"{pbits(gcd2(f, frob_x(f, 3) ^ 2))} {pbits(gcd2(f, frob_x(f, 2) ^ 2))}",
         "1111111 1")
    f = 0b11111
    same("ex: all-ones quartic, gcd with x^4 - x, x^16 mod f, order",
         f"{gcd2(f, frob_x(f, 2) ^ 2)} {pbits(frob_x(f, 4))} {x_order(f)}", "1 10 5")
    same("ex: phi(5)/4", phi(5) // 4, 1)
    same("ex: Tr(a^3) in GF(16)", trace(a16(3), GF16), 1)
    same("ex: a^5 + a^10", bits(a16(5) ^ a16(10), 4), "0001")
    same("ex: Chien for the length-15 code, t = 2", 15 * 2, 30)
    same("ex: x^4 + 1 = (x + 1)^4", pbits(powmod(0b11, 4, 1 << 20)), "10001")
    same("ex: gcd(x^4 + 1, its derivative)", pbits(gcd2(0b10001, derivative2(0b10001))), "10001")


def main() -> None:
    print("Chapter 38: Irreducible Polynomials and Root Finding")
    check_opening()
    check_counting()
    check_irreducibility()
    check_primitivity()
    check_linearized()
    check_roots()
    check_berlekamp()
    check_cz()
    check_quadratics()
    check_coding()
    check_cubic()
    check_worked()
    check_exercises()
    print("\nAll chapter 38 numbers reproduced.")


if __name__ == "__main__":
    main()
