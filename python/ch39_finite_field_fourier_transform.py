"""Reproduce every number in chapter 39 of Error Correction Coding, "Finite-Field Fourier Transform".

Needs Python 3.10 or later and nothing beyond the standard library:

    python3 python/ch39_finite_field_fourier_transform.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees. All
the arithmetic is on whole numbers, so every comparison is exact.

An element of GF(2^m) is a whole number below 2^m whose bit i is the
coefficient of x^i, so a 4-bit word, a polynomial of degree below 4 and an
element of GF(16) are the same number, printed highest bit first. Addition is
XOR, and multiplication is the carry-less product followed by reduction modulo
the field's polynomial, x^4 + x + 1 for GF(16) and x^3 + x + 1 for GF(8). An
element is printed as a^k for alpha^k, or as 0. A word over GF(5) or GF(7) is a
list of residues, position 0 first, and so is every spectrum.

The checks compute rather than look up. The inverse transform is checked
against the forward one on every word of length 4 over GF(5), the convolution
theorem on 90 x 625 pairs of words over GF(5), the conjugacy constraint and
Blahut's theorem on every binary word of length 15 with up to three ones, the
minimum distance of the BCH code on all 128 of its codewords, the weight
distribution of the Reed-Solomon code on all 512 of its codewords, and the
transform decoder on every pattern of up to two errors.

The module also holds the data that ch39_charts.py draws, so the charts and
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
# Binary polynomials and GF(2^m) on whole numbers, by shift and XOR.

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


def inv2(a: int, p: int) -> int:
    return powmod(a, (1 << deg2(p)) - 2, p)


def bits(a: int, width: int) -> str:
    return format(a, f"0{width}b")


def weight(v) -> int:
    return sum(1 for x in v if x)


GF8 = 0b1011              # x^3 + x + 1
GF16 = 0b10011            # x^4 + x + 1
LOG16 = {powmod(2, k, GF16): k for k in range(15)}
LOG8 = {powmod(2, k, GF8): k for k in range(7)}


def a16(k: int) -> int:
    return powmod(2, k % 15, GF16)


def a8(k: int) -> int:
    return powmod(2, k % 7, GF8)


def ename(v: int, log: dict = LOG16) -> str:
    return "0" if v == 0 else f"a^{log[v]}"


def enames(values, log: dict = LOG16) -> str:
    return " ".join(ename(v, log) for v in values)


def order2(v: int, p: int) -> int:
    k, w = 1, v
    while w != 1:
        w = mulmod(w, v, p)
        k += 1
    return k


# ---------------------------------------------------------------------------
# The transform over GF(2^m), straight from the defining sum. The length n is
# odd, so 1/n is 1 and the inverse needs no scale factor.

def dft2(v: list, w: int, p: int) -> list:
    n = len(v)
    out = []
    for j in range(n):
        s = 0
        for i in range(n):
            s ^= mulmod(v[i], powmod(w, i * j, p), p)
        out.append(s)
    return out


def idft2(V: list, w: int, p: int) -> list:
    n = len(V)
    out = []
    for i in range(n):
        s = 0
        for j in range(n):
            s ^= mulmod(V[j], powmod(w, (n - i * j % n) % n, p), p)
        out.append(s)
    return out


def evalpoly2(coeffs: list, x: int, p: int) -> int:
    """A polynomial with coefficients in GF(2^m), constant term first, at x, by Horner's rule."""
    r = 0
    for c in reversed(coeffs):
        r = mulmod(r, x, p) ^ c
    return r


# The transform over a prime field GF(q).

def dftp(v: list, w: int, q: int) -> list:
    n = len(v)
    return [sum(v[i] * pow(w, i * j, q) for i in range(n)) % q for j in range(n)]


def idftp(V: list, w: int, q: int) -> list:
    n = len(V)
    ninv, winv = pow(n, q - 2, q), pow(w, q - 2, q)
    return [ninv * sum(V[j] * pow(winv, i * j, q) for j in range(n)) % q for i in range(n)]


def cyclic_conv(f: list, g: list, q: int) -> list:
    n = len(f)
    return [sum(f[k] * g[(i - k) % n] for k in range(n)) % q for i in range(n)]


# ---------------------------------------------------------------------------
# Berlekamp-Massey over GF(2^m): the shortest recursion that generates s.

def berlekamp_massey(s: list, p: int) -> tuple:
    C, B, L, m, b = [1], [1], 0, 1, 1
    for k in range(len(s)):
        d = s[k]
        for i in range(1, L + 1):
            if i < len(C):
                d ^= mulmod(C[i], s[k - i], p)
        if d == 0:
            m += 1
            continue
        coef = mulmod(d, inv2(b, p), p)
        T = C[:]
        shifted = [0] * m + [mulmod(coef, x, p) for x in B]
        C = C + [0] * max(0, len(shifted) - len(C))
        for i, x in enumerate(shifted):
            C[i] ^= x
        if 2 * L <= k:
            L, B, b, m = k + 1 - L, T, d, 1
        else:
            m += 1
    C = (C + [0] * (L + 1))[:L + 1]
    return L, C


def linear_complexity(V: list, p: int) -> int:
    """Linear complexity of the spectrum taken as a periodic sequence: two periods are enough."""
    return berlekamp_massey(V + V, p)[0]


def word_at(positions, n: int = 15) -> list:
    v = [0] * n
    for i in positions:
        v[i] = 1
    return v


# ---------------------------------------------------------------------------
# The objects the chapter keeps returning to.

LAMBDA = [1, a16(12), a16(13)] + [0] * 12          # 1 + alpha^12 x + alpha^13 x^2
G_BCH = 0b111010001                                # x^8 + x^7 + x^6 + x^4 + 1
G_HAM8 = 0b1011                                    # 1 + x + x^3, the Hamming code of length 7
F5, G5 = [1, 2, 0, 0], [0, 0, 1, 3]                # 1 + 2x and x^2 + 3x^3 over GF(5)


def poly_word(f: int, n: int) -> list:
    return [f >> i & 1 for i in range(n)]


def cosets(q: int, n: int) -> list:
    seen, out = set(), []
    for s in range(n):
        if s in seen:
            continue
        c, j = [], s
        while j not in c:
            c.append(j)
            j = j * q % n
        seen.update(c)
        out.append(c)
    return out


def bch_spectrum() -> list:
    return dft2(poly_word(G_BCH, 15), 2, GF16)


def rs_codeword(V0: int, V5: int, V6: int) -> list:
    return idft2([V0, 0, 0, 0, 0, V5, V6], 2, GF8)


def extend(known: dict, lam: list, n: int = 15) -> list:
    """Fill E_1..E_n from the known components by the recursion E_j = sum Lambda_k E_{j-k}."""
    E = dict(known)
    for j in range(1, n + 1):
        if j not in E:
            s = 0
            for k in range(1, len(lam)):
                s ^= mulmod(lam[k], E[j - k], GF16)
            E[j] = s
    return [E[j] for j in range(1, n + 1)]


def good_thomas(v: list) -> tuple:
    """Length 15 as 3 by 5: rows of length-5 transforms with alpha^3, then columns with alpha^5."""
    X = [[v[(5 * i1 + 3 * i2) % 15] for i2 in range(5)] for i1 in range(3)]
    W = [[0] * 5 for _ in range(3)]
    for i1 in range(3):
        for j2 in range(5):
            s = 0
            for i2 in range(5):
                s ^= mulmod(X[i1][i2], a16(3 * i2 * j2), GF16)
            W[i1][j2] = s
    Y = [[0] * 5 for _ in range(3)]
    for j1 in range(3):
        for j2 in range(5):
            s = 0
            for i1 in range(3):
                s ^= mulmod(W[i1][j2], a16(5 * i1 * j1), GF16)
            Y[j1][j2] = s
    V = [0] * 15
    for j1 in range(3):
        for j2 in range(5):
            V[(10 * j1 + 6 * j2) % 15] = Y[j1][j2]
    return X, W, Y, V


def gt_costs() -> list:
    rows = []
    for n, factors in [(15, [3, 5]), (63, [7, 9]), (255, [3, 5, 17]), (1023, [3, 11, 31])]:
        rows.append((n, factors, n * n, n * sum(factors), sum(factors) / n))
    return rows


# Data for ch39_charts.py ---------------------------------------------------

def chart_gf5() -> tuple:
    M = [[pow(2, i * j, 5) for i in range(4)] for j in range(4)]
    v = [1, 3, 0, 2]
    return M, v, dftp(v, 2, 5)


def chart_locator() -> tuple:
    return dft2(LAMBDA, 2, GF16), idft2(LAMBDA, 2, GF16)


def chart_convolution() -> tuple:
    return (F5, G5, cyclic_conv(F5, G5, 5), dftp(F5, 2, 5), dftp(G5, 2, 5),
            dftp(cyclic_conv(F5, G5, 5), 2, 5))


def chart_cosets() -> list:
    return cosets(2, 15)


def chart_bch_spectrum() -> list:
    return bch_spectrum()


def chart_extension() -> list:
    S = dft2(word_at([3, 10]), 2, GF16)
    E = extend({j: S[j] for j in range(1, 5)}, [1, a16(12), a16(13)])
    return [(j, E[j - 1], j <= 4) for j in range(1, 16)]


def chart_costs() -> list:
    return gt_costs()


# ---------------------------------------------------------------------------
# The checks, in the order of the chapter.

def check_opening() -> None:
    section("A transform small enough to check by hand: GF(5), n = 4, omega = 2")
    same("powers of 2 modulo 5", joined(pow(2, k, 5) for k in range(5)), "1 2 4 3 1")
    M, v, V = chart_gf5()
    same("matrix rows 2^(ij) mod 5", " | ".join(joined(r) for r in M), "1 1 1 1 | 1 2 4 3 | 1 4 1 4 | 1 3 4 2")
    same("V_1 term by term, then the sum", joined([v[i] * M[1][i] for i in range(4)] + [sum(v[i] * M[1][i] for i in range(4))]),
         "1 6 0 6 13")
    same("V = transform of (1, 3, 0, 2)", joined(V), "1 3 1 4")
    same("1/4 in GF(5)", pow(4, 3, 5), 4)
    same("2^-1, 2^-2, 2^-3 in GF(5)", joined(pow(3, k, 5) for k in range(1, 4)), "3 4 2")
    s = sum(V[j] * pow(3, j, 5) for j in range(4))
    same("sum of V_j 2^-j, then 4 times it, then mod 5", f"{s} {4 * s} {4 * s % 5}", "22 88 3")
    same("inverse transform of V", joined(idftp(V, 2, 5)), "1 3 0 2")
    require("inverse undoes forward on all 625 words over GF(5)",
            all(idftp(dftp(list(w), 2, 5), 2, 5) == list(w) for w in product(range(5), repeat=4)))
    ev = lambda x: sum(c * x ** k for k, c in enumerate(v))
    same("v(1), v(4), v(3) before reduction", joined([ev(1), ev(4), ev(3)]), "6 141 64")
    same("the same modulo 5", joined([ev(1) % 5, ev(4) % 5, ev(3) % 5]), "1 1 4")
    require("they are V_0, V_2, V_3", [ev(1) % 5, ev(4) % 5, ev(3) % 5] == [V[0], V[2], V[3]])
    same("v(4) reduced as it goes: 3 4, 4^3, 2 4^3, the sum", f"{3 * 4 % 5} {4 ** 3 % 5} {2 * 4 % 5} {(1 + 2 + 0 + 3) % 5}", "2 4 3 1")
    same("orders of 1, 2, 3, 4 modulo 5", joined(next(k for k in range(1, 5) if pow(a, k, 5) == 1) for a in range(1, 5)), "1 4 4 2")
    same("length 2, omega = 4: transform of (1, 3)", joined(dftp([1, 3], 4, 5)), "4 3")
    same("inverse: sum, difference, 1/2, then the pair", f"{4 + 3} {4 - 3} {pow(2, 3, 5)} {joined(idftp([4, 3], 4, 5))}", "7 1 3 1 3")


def check_definition() -> None:
    section("The definition and the inverse")
    same("sum of 2^(ik), i = 0..3, k = 0..3, in GF(5)", joined(sum(pow(2, i * k, 5) for i in range(4)) % 5 for k in range(4)),
         "4 0 0 0")
    sums = []
    for k in range(15):
        s = 0
        for i in range(15):
            s ^= a16(i * k)
        sums.append(s)
    same("sum of alpha^(ik) over i, GF(16), k = 0..14", joined(sums), "1 0 0 0 0 0 0 0 0 0 0 0 0 0 0")
    same("lengths n over GF(16): divisors of 15", joined(d for d in range(1, 16) if 15 % d == 0), "1 3 5 15")
    same("lengths n over GF(8): divisors of 7", joined(d for d in range(1, 8) if 7 % d == 0), "1 7")
    same("smallest m with 7 | 2^m - 1", next(m for m in range(1, 10) if (2 ** m - 1) % 7 == 0), 3)
    same("15 times 1 in characteristic 2", 15 % 2, 1)
    require("inverse undoes forward on 240 distinct words over GF(16)",
            all(idft2(dft2(v, 2, GF16), 2, GF16) == v
                for v in ([(a * 7 + i * b) % 16 for i in range(15)] for a in range(15) for b in range(16))))


def check_evaluation() -> None:
    section("The transform as evaluation: the locator of chapter 38")
    fwd, inv = chart_locator()
    same("Lambda(alpha^j), j = 0..14", enames(fwd), "a^4 a^13 a^6 a^4 a^12 0 a^11 a^13 a^11 a^12 a^1 a^1 0 a^6 a^0")
    same("zeros of the forward transform", joined(j for j in range(15) if fwd[j] == 0), "5 12")
    same("lambda_i = Lambda(alpha^-i), i = 0..14", enames(inv), "a^4 a^0 a^6 0 a^1 a^1 a^12 a^11 a^13 a^11 0 a^12 a^4 a^6 a^13")
    same("zeros of the inverse transform", joined(i for i in range(15) if inv[i] == 0), "3 10")
    same("Lambda(1) = 1 + alpha^12 + alpha^13", f"{bits(1 ^ a16(12) ^ a16(13), 4)} {ename(1 ^ a16(12) ^ a16(13))}", "0011 a^4")
    same("-5 and -12 modulo 15", f"{-5 % 15} {-12 % 15}", "10 3")
    require("V_j = v(alpha^j) for the locator, every j",
            all(fwd[j] == evalpoly2(LAMBDA, a16(j), GF16) for j in range(15)))


def check_convolution() -> None:
    section("The convolution theorem over GF(5)")
    f, g, c, F, G, C = chart_convolution()
    same("c = f cyclically convolved with g", joined(c), "1 0 1 0")
    same("c_0, c_1, c_2, c_3 term by term", f"{f[1] * g[3]} 0 {f[0] * g[2]} {f[0] * g[3] + f[1] * g[2]}", "6 0 1 5")
    same("F", joined(F), "3 0 4 2")
    same("G", joined(G), "4 3 3 0")
    same("F_j G_j", joined(F[j] * G[j] % 5 for j in range(4)), "2 0 2 0")
    same("C, transformed directly", joined(C), "2 0 2 0")
    same("C_1 and C_2 term by term: 1 + 4 and 1 + 16", f"{(1 + 4) % 5} {(1 + 16) % 5}", "0 2")
    words = [list(w) for w in product(range(5), repeat=4)]
    require("C = F G for 90 x 625 pairs of words over GF(5)",
            all(dftp(cyclic_conv(x, y, 5), 2, 5) == [a * b % 5 for a, b in zip(dftp(x, 2, 5), dftp(y, 2, 5))]
                for x in words[::7] for y in words))
    require("product in time is (1/n) times convolution in frequency",
            all(dftp([a * b % 5 for a, b in zip(x, y)], 2, 5)
                == [4 * v % 5 for v in cyclic_conv(dftp(x, 2, 5), dftp(y, 2, 5), 5)]
                for x in words[::7] for y in words))


def check_conjugacy() -> None:
    section("Conjugacy constraints")
    cs = chart_cosets()
    same("cyclotomic cosets of 2 modulo 15", " | ".join(joined(c) for c in cs), "0 | 1 2 4 8 | 3 6 12 9 | 5 10 | 7 14 13 11")
    same("bits per coset: 1 + 4 + 4 + 2 + 4", f"{joined(len(c) for c in cs)} {sum(len(c) for c in cs)}", "1 4 4 2 4 15")
    gf4 = [v for v in range(16) if mulmod(v, mulmod(v, mulmod(v, v, GF16), GF16), GF16) == v]
    same("solutions of x^4 = x in GF(16)", enames(sorted(gf4, key=lambda v: -1 if v == 0 else LOG16[v])), "0 a^0 a^5 a^10")
    ok, in2, in4 = True, True, True
    for w in range(4):
        for pos in combinations(range(15), w):
            V = dft2(word_at(pos), 2, GF16)
            ok &= all(V[2 * j % 15] == mulmod(V[j], V[j], GF16) for j in range(15))
            in2 &= V[0] in (0, 1)
            in4 &= V[5] in gf4
    require("V_2j = V_j^2 for all 576 binary words of weight up to 3", ok)
    require("V_0 lies in GF(2) and V_5 in GF(4) for all of them", in2 and in4)
    v = word_at([3, 10])
    same("V_1 of the word with ones at 3 and 10: alpha^3 + alpha^10",
         f"{bits(a16(3), 4)} {bits(a16(10), 4)} {bits(a16(3) ^ a16(10), 4)} {ename(dft2(v, 2, GF16)[1])}",
         "1000 0111 1111 a^12")


def lc_prime(V: list, q: int) -> int:
    """Linear complexity of a periodic sequence over GF(q), by the shortest-recursion search."""
    s = V + V
    for L in range(0, len(V) + 1):
        for coeffs in product(range(q), repeat=L):
            if all((s[j] + sum(coeffs[k - 1] * s[j - k] for k in range(1, L + 1))) % q == 0
                   for j in range(L, len(s))):
                return L
    return len(V)


def check_blahut() -> None:
    section("Linear complexity and Blahut's theorem")
    E = dft2(word_at([3, 10]), 2, GF16)
    same("E for ones at 3 and 10, j = 0..14", enames(E), "0 a^12 a^9 a^7 a^3 a^10 a^14 a^7 a^6 a^11 a^5 a^11 a^13 a^13 a^14")
    L, C = berlekamp_massey(E + E, GF16)
    same("shortest recursion: length, then Lambda", f"{L} {enames(C)}", "2 a^0 a^12 a^13")
    same("E_3 = alpha^12 E_2 + alpha^13 E_1", f"{enames([mulmod(a16(12), E[2], GF16), mulmod(a16(13), E[1], GF16)])} "
         f"{ename(mulmod(a16(12), E[2], GF16) ^ mulmod(a16(13), E[1], GF16))}", "a^6 a^10 a^7")
    E3 = dft2(word_at([0, 5, 10]), 2, GF16)
    same("E for ones at 0, 5 and 10", joined(1 if x else 0 for x in E3), "1 0 0 1 0 0 1 0 0 1 0 0 1 0 0")
    same("its recursion: length, then Lambda", f"{linear_complexity(E3, GF16)} {enames(berlekamp_massey(E3 + E3, GF16)[1])}",
         "3 a^0 0 0 a^0")
    lam_full = [1] + [0] * 14 + [1]
    same("all fifteen ones: Lambda = 1 - x^15, spectrum", f"{enames(dft2([1] * 15, 2, GF16))}",
         "a^0 0 0 0 0 0 0 0 0 0 0 0 0 0 0")
    same("linear complexity of the all-ones spectrum (1, 0, ..., 0)", linear_complexity(dft2([1] * 15, 2, GF16), GF16), 15)
    same("degree of 1 - x^15", len(lam_full) - 1, 15)
    ok = True
    for w in range(4):
        for pos in combinations(range(15), w):
            ok &= linear_complexity(dft2(word_at(pos), 2, GF16), GF16) == w
    require("linear complexity = weight for all 576 binary words of weight <= 3", ok)
    ok = True
    for v in product(range(5), repeat=4):
        V = dftp(list(v), 2, 5)
        ok &= lc_prime(V, 5) == weight(v)
    require("linear complexity = weight for all 625 words over GF(5)", ok)


def check_spectral_codes() -> None:
    section("The spectral view of cyclic codes")
    same("M_1 times M_3 = g", f"{bits(clmul(0b10011, 0b11111), 9)}", "111010001")
    same("support of g", joined(i for i in range(9) if G_BCH >> i & 1), "0 4 6 7 8")
    Gs = bch_spectrum()
    same("spectrum of g, j = 0..14", enames(Gs), "a^0 0 0 0 0 a^10 0 a^11 0 0 a^5 a^13 0 a^14 a^7")
    same("zero frequencies of g", joined(j for j in range(15) if Gs[j] == 0), "1 2 3 4 6 8 9 12")
    same("V_10 = V_5^2, V_14 = V_7^2", f"{ename(mulmod(Gs[5], Gs[5], GF16))} {ename(mulmod(Gs[7], Gs[7], GF16))}", "a^5 a^7")
    same("free bits: cosets {0}, {5, 10}, {7, 14, 13, 11}", 1 + 2 + 4, 7)
    weights = [weight(poly_word(clmul(m, G_BCH), 15)) for m in range(1, 128)]
    same("smallest weight among the 127 nonzero codewords", min(weights), 5)
    same("codewords of weight 5", weights.count(5), 18)
    require("every codeword's spectrum vanishes at 1, 2, 3, 4",
            all(all(x == 0 for x in dft2(poly_word(clmul(m, G_BCH), 15), 2, GF16)[1:5]) for m in range(128)))
    section("Reed-Solomon codes by consecutive spectral zeros: RS(7, 3) over GF(8)")
    dist = {}
    for V0, V5, V6 in product(range(8), repeat=3):
        w = weight(rs_codeword(V0, V5, V6))
        dist[w] = dist.get(w, 0) + 1
    same("weight distribution of RS(7, 3)", joined(f"{w}:{dist[w]}" for w in sorted(dist)), "0:1 5:147 6:147 7:217")
    same("A_5 = C(7, 5) times 7", comb(7, 5) * 7, 147)
    same("codewords in all", sum(dist.values()), 512)
    same("V = (0, 0, 0, 0, 0, 1, 0) gives c_i = alpha^2i", enames(rs_codeword(0, 1, 0), LOG8), "a^0 a^2 a^4 a^6 a^1 a^3 a^5")
    same("-5 and -6 modulo 7", f"{-5 % 7} {-6 % 7}", "2 1")
    require("every codeword lists P(alpha^i) for P(x) = V_0 + V_6 x + V_5 x^2",
            all(rs_codeword(V0, V5, V6) == [V0 ^ mulmod(V6, a8(i), GF8) ^ mulmod(V5, a8(2 * i), GF8) for i in range(7)]
                for V0, V5, V6 in product(range(8), repeat=3)))


def check_syndromes() -> None:
    section("Syndromes are spectrum components")
    E = dft2(word_at([3, 10]), 2, GF16)
    S1, S2, S3, S4 = E[1:5]
    same("S_1, S_2, S_3, S_4", enames([S1, S2, S3, S4]), "a^12 a^9 a^7 a^3")
    same("S_1^2 and S_2^2", enames([mulmod(S1, S1, GF16), mulmod(S2, S2, GF16)]), "a^9 a^3")
    m = lambda x, y: mulmod(x, y, GF16)
    D = m(S2, S2) ^ m(S1, S3)
    same("D = S_2^2 + S_1 S_3 = alpha^18 + alpha^19", f"{enames([m(S2, S2), m(S1, S3)])} {ename(D)}", "a^3 a^4 a^7")
    n1 = m(S3, S2) ^ m(S1, S4)
    n2 = m(S2, S4) ^ m(S3, S3)
    same("numerator of Lambda_1: S_3 S_2 + S_1 S_4", f"{enames([m(S3, S2), m(S1, S4)])} {ename(n1)}", "a^1 a^0 a^4")
    same("numerator of Lambda_2: S_2 S_4 + S_3^2", f"{enames([m(S2, S4), m(S3, S3)])} {ename(n2)}", "a^12 a^14 a^5")
    same("Lambda_1 and Lambda_2", enames([m(n1, inv2(D, GF16)), m(n2, inv2(D, GF16))]), "a^12 a^13")
    same("Berlekamp-Massey on S_1..S_4", enames(berlekamp_massey([S1, S2, S3, S4], GF16)[1]), "a^0 a^12 a^13")
    X, Y = a16(3), a16(10)
    same("X + Y, XY, XY (X + Y)^2 for X = alpha^3, Y = alpha^10", enames([X ^ Y, m(X, Y), m(m(X, Y), m(X ^ Y, X ^ Y))]), "a^12 a^13 a^7")
    ok = True
    for a, b in combinations(range(15), 2):
        X, Y = a16(a), a16(b)
        T = [a16(a * j) ^ a16(b * j) for j in range(5)]
        Dp = m(T[2], T[2]) ^ m(T[1], T[3])
        ok &= Dp != 0 and Dp == m(m(X, Y), m(X ^ Y, X ^ Y))
        ok &= m(T[3], T[2]) ^ m(T[1], T[4]) == m(Dp, X ^ Y) and m(T[2], T[4]) ^ m(T[3], T[3]) == m(Dp, m(X, Y))
    require("D = XY (X + Y)^2 is nonzero, Lambda = (X + Y, XY), all 105 pairs", ok)
    T = [a16(3 * j) for j in range(5)]
    same("one error at 3: S_1, S_2, S_3, then D", f"{enames(T[1:4])} {ename(m(T[2], T[2]) ^ m(T[1], T[3]))}", "a^3 a^6 a^9 0")
    require("D = 0 and S_(j+1) = X S_j for all 15 single errors",
            all(m(a16(2 * a), a16(2 * a)) ^ m(a16(a), a16(3 * a)) == 0
                and all(m(a16(a), a16(a * j)) == a16(a * (j + 1)) for j in range(1, 4)) for a in range(15)))
    ext = [x for _, x, _ in chart_extension()]
    same("E_1..E_15 by recursive extension", enames(ext),
         "a^12 a^9 a^7 a^3 a^10 a^14 a^7 a^6 a^11 a^5 a^11 a^13 a^13 a^14 0")
    same("E_5 = alpha^12 alpha^3 + alpha^13 alpha^7 = 1 + alpha^5", f"{bits(1 ^ a16(5), 4)} {ename(ext[4])}", "0111 a^10")
    same("E_15 = alpha^26 + alpha^26", ename(m(a16(12), ext[13]) ^ m(a16(13), ext[12])), "0")
    e = idft2([ext[14]] + ext[:14], 2, GF16)
    same("inverse transform of the extended spectrum: ones at", joined(i for i in range(15) if e[i]), "3 10")
    same("and it is binary", joined(sorted(set(e))), "0 1")
    c = poly_word(G_BCH, 15)
    ok = True
    for w in range(3):
        for pos in combinations(range(15), w):
            r = [x ^ y for x, y in zip(c, word_at(pos))]
            R = dft2(r, 2, GF16)
            L, lam = berlekamp_massey(R[1:5], GF16)
            Ext = extend({j: R[j] for j in range(1, 5)}, lam)
            est = idft2([Ext[14]] + Ext[:14], 2, GF16)
            ok &= L == w and [x ^ y for x, y in zip(r, est)] == c
    require("the transform decoder corrects all 121 patterns of <= 2 errors", ok)


def check_fast() -> None:
    section("Fast transforms: Good-Thomas for n = 15 = 3 x 5")
    same("input map i = 5 i1 + 3 i2, rows i1 = 0, 1, 2",
         " | ".join(joined((5 * i1 + 3 * i2) % 15 for i2 in range(5)) for i1 in range(3)), "0 3 6 9 12 | 5 8 11 14 2 | 10 13 1 4 7")
    same("output map j = 10 j1 + 6 j2, rows j1 = 0, 1, 2",
         " | ".join(joined((10 * j1 + 6 * j2) % 15 for j2 in range(5)) for j1 in range(3)), "0 6 12 3 9 | 10 1 7 13 4 | 5 11 2 8 14")
    same("50, 30, 18 modulo 15", f"{50 % 15} {30 % 15} {18 % 15}", "5 0 3")
    require("ij = 5 i1 j1 + 3 i2 j2 modulo 15 for all 225 pairs",
            all((5 * i1 + 3 * i2) * (10 * j1 + 6 * j2) % 15 == (5 * i1 * j1 + 3 * i2 * j2) % 15
                for i1 in range(3) for i2 in range(5) for j1 in range(3) for j2 in range(5)))
    same("orders of alpha^5 and alpha^3", f"{order2(a16(5), GF16)} {order2(a16(3), GF16)}", "3 5")
    same("orders of alpha^9 and alpha^7 in GF(64)", f"{order2(powmod(2, 9, 0b1000011), 0b1000011)} "
         f"{order2(powmod(2, 7, 0b1000011), 0b1000011)}", "7 9")
    for n, factors, direct, gt, ratio in gt_costs():
        same(f"n = {n}: n^2, then n times ({' + '.join(map(str, factors))}), ratio",
             f"{direct} {gt} {ratio:.3f}",
             {15: "225 120 0.533", 63: "3969 1008 0.254", 255: "65025 6375 0.098", 1023: "1046529 46035 0.044"}[n])
    same("nontrivial products: (n - 1)^2 against 3 x 16 + 5 x 4", f"{14 * 14} {3 * 16 + 5 * 4}", "196 68")
    X, W, Y, V = good_thomas(poly_word(G_BCH, 15))
    same("g in the 3 by 5 array, rows i1 = 0, 1, 2", " | ".join(joined(r) for r in X), "1 0 1 0 0 | 0 1 0 0 0 | 0 0 0 1 1")
    same("row 0 after length-5 transforms", enames(W[0]), "0 a^13 a^11 a^14 a^7")
    same("row 1 after length-5 transforms", enames(W[1]), "a^0 a^3 a^6 a^9 a^12")
    same("row 2 after length-5 transforms", enames(W[2]), "0 a^8 a^1 a^4 a^2")
    same("1 + alpha^6, alpha^9 + alpha^12", f"{bits(1 ^ a16(6), 4)} {bits(a16(9) ^ a16(12), 4)}", "1101 0101")
    same("after length-3 transforms, rows j1 = 0, 1, 2", " | ".join(enames(r) for r in Y),
         "a^0 0 0 0 0 | a^5 0 a^11 a^14 0 | a^10 a^13 0 0 a^7")
    require("Good-Thomas agrees with the direct transform of g", V == bch_spectrum())
    require("Good-Thomas agrees with the direct transform on 240 distinct words",
            all(good_thomas(v)[3] == dft2(v, 2, GF16)
                for v in ([(a * 7 + i * b) % 16 for i in range(15)] for a in range(15) for b in range(16))))
    same("n = 9: i = 0, 3, 6 modulo 3 and modulo 3", " | ".join(f"{i % 3} {i % 3}" for i in (0, 3, 6)), "0 0 | 0 0 | 0 0")
    require("i = 3 i1 + i2 reaches each of 0..8 once", sorted(3 * i1 + i2 for i1 in range(3) for i2 in range(3)) == list(range(9)))
    require("ij = 3 i1 j1 + i2 j1 + 3 i2 j2 modulo 9, all 81 index sets",
            all(((3 * i1 + i2) * (j1 + 3 * j2) - (3 * i1 * j1 + i2 * j1 + 3 * i2 * j2)) % 9 == 0
                for i1, i2, j1, j2 in product(range(3), repeat=4)))


def check_worked() -> None:
    section("Worked example: a length-7 transform over GF(8)")
    g = poly_word(G_HAM8, 7)
    Gs = dft2(g, 2, GF8)
    same("spectrum of 1 + x + x^3, j = 0..6", enames(Gs, LOG8), "a^0 0 0 a^4 0 a^2 a^1")
    same("G_3 = 1 + alpha^3 + alpha^9", f"{bits(1 ^ a8(3) ^ a8(9), 3)} {ename(1 ^ a8(3) ^ a8(9), LOG8)}", "110 a^4")
    same("G_6 = G_3^2 and G_5 = G_6^2", enames([mulmod(Gs[3], Gs[3], GF8), mulmod(Gs[6], Gs[6], GF8)], LOG8), "a^1 a^2")
    same("cyclotomic cosets of 2 modulo 7", " | ".join(joined(c) for c in cosets(2, 7)), "0 | 1 2 4 | 3 6 5")
    same("g_0 and g_2 from the inverse transform",
         f"{bits(1 ^ a8(4) ^ a8(2) ^ a8(1), 3)} {bits(1 ^ a8(12) ^ a8(6) ^ a8(3), 3)}", "001 000")
    same("inverse transform of the spectrum", joined(idft2(Gs, 2, GF8)), "1 1 0 1 0 0 0")

    section("Worked example: encoding Reed-Solomon in the frequency domain")
    c = rs_codeword(1, 1, a8(3))
    same("c for (V_0, V_5, V_6) = (1, 1, alpha^3)", enames(c, LOG8), "a^3 a^3 0 a^0 a^1 0 a^1")
    same("its weight", weight(c), 5)
    same("c_1 = 1 + alpha^2 + alpha^4", bits(1 ^ a8(2) ^ a8(4), 3), "011")
    same("c_2 = 1 + alpha^4 + alpha^5", bits(1 ^ a8(4) ^ a8(5), 3), "000")
    same("c(alpha) = alpha^4 + alpha^5 + 1", bits(a8(4) ^ a8(5) ^ 1, 3), "000")
    same("spectrum of c", enames(dft2(c, 2, GF8), LOG8), "a^0 0 0 0 0 a^0 a^3")

    section("Worked example: Blahut's theorem on a weight-three word")
    E = dft2(word_at([1, 4, 9]), 2, GF16)
    same("E for ones at 1, 4 and 9, j = 0..14", enames(E), "a^0 a^7 a^14 a^3 a^13 a^0 a^6 a^11 a^11 a^9 a^0 a^13 a^12 a^14 a^7")
    s1 = a16(1) ^ a16(4) ^ a16(9)
    s2 = a16(5) ^ a16(10) ^ a16(13)
    s3 = a16(14)
    same("alpha + alpha^4 + alpha^9", f"{bits(s1, 4)} {ename(s1)}", "1011 a^7")
    same("alpha^5 + alpha^10 + alpha^13", f"{bits(s2, 4)} {ename(s2)}", "1100 a^6")
    same("Berlekamp-Massey on two periods", f"{linear_complexity(E, GF16)} {enames(berlekamp_massey(E + E, GF16)[1])}",
         "3 a^0 a^7 a^6 a^14")
    m = lambda x, y: mulmod(x, y, GF16)
    same("E_3 = alpha^21 + alpha^13 + alpha^14", f"{bits(a16(6) ^ a16(13) ^ a16(14), 4)} {ename(m(s1, E[2]) ^ m(s2, E[1]) ^ m(s3, E[0]))}",
         "1000 a^3")
    same("E_4 = alpha^10 + alpha^20 + alpha^21", ename(m(s1, E[3]) ^ m(s2, E[2]) ^ m(s3, E[1])), "a^13")
    same("E_5 = alpha^5 + alpha^20 + alpha^45", ename(a16(5) ^ a16(20) ^ a16(45)), "a^0")

    section("Worked example: decoding a single error by transform")
    E11 = dft2(word_at([11]), 2, GF16)
    same("S_1..S_4 for an error at 11", enames(E11[1:5]), "a^11 a^7 a^3 a^14")
    same("D = S_2^2 + S_1 S_3", ename(m(E11[2], E11[2]) ^ m(E11[1], E11[3])), "0")
    lam1 = m(E11[2], inv2(E11[1], GF16))
    same("Lambda_1 = S_2 / S_1, Lambda_1 S_2, Lambda_1 S_3", enames([lam1, m(lam1, E11[2]), m(lam1, E11[3])]), "a^11 a^3 a^14")
    Ext = extend({j: E11[j] for j in range(1, 5)}, [1, lam1])
    same("E_5 and E_15 by recursive extension", enames([Ext[4], Ext[14]]), "a^10 a^0")
    e = idft2([Ext[14]] + Ext[:14], 2, GF16)
    same("inverse transform: ones at", joined(i for i in range(15) if e[i]), "11")
    same("1 + alpha^11 x at x = alpha^4", ename(1 ^ m(lam1, a16(4))), "0")

    section("Worked example: a Good-Thomas transform of length 15")
    X, W, Y, V = good_thomas(poly_word(G_BCH, 15))
    same("V_5 from row j1 = 2, column j2 = 0", f"{(10 * 2 + 6 * 0) % 15} {ename(Y[2][0])}", "5 a^10")
    same("V_1 from row j1 = 1, column j2 = 1", f"{(10 + 6) % 15} {ename(Y[1][1])}", "1 0")
    same("W_0,1 + W_1,1 alpha^5 + W_2,1 alpha^10",
         enames([W[0][1], mulmod(W[1][1], a16(5), GF16), mulmod(W[2][1], a16(10), GF16)]), "a^13 a^8 a^3")
    same("alpha^13 + alpha^8 + alpha^3", bits(a16(13) ^ a16(8) ^ a16(3), 4), "0000")


def check_exercises() -> None:
    section("Exercises")
    same("powers of 3 modulo 7", joined(pow(3, k, 7) for k in range(7)), "1 3 2 6 4 5 1")
    V7 = dftp([1, 1, 0, 0, 0, 0], 3, 7)
    same("GF(7), n = 6: transform of (1, 1, 0, 0, 0, 0)", joined(V7), "2 4 3 0 5 6")
    same("3^-1 and 1/6 in GF(7)", f"{pow(3, 5, 7)} {pow(6, 5, 7)}", "5 6")
    same("3^-j, j = 0..5", joined(pow(5, j, 7) for j in range(6)), "1 5 4 6 2 3")
    s = sum(V7[j] * pow(5, j, 7) for j in range(6))
    same("sum of V_j 3^-j, then 6 times it mod 7", f"{s} {s % 7} {6 * s % 7}", "62 6 1")
    same("inverse transform", joined(idftp(V7, 3, 7)), "1 1 0 0 0 0")
    same("V_0 of g = weight of g modulo 2", f"{bch_spectrum()[0]} {weight(poly_word(G_BCH, 15)) % 2}", "1 1")
    same("Hamming (15, 11): free bits outside C_1", 15 - 4, 11)
    same("1 + 4 + 2 + 4", 1 + 4 + 2 + 4, 11)
    H = dft2(poly_word(0b10011, 15), 2, GF16)
    same("zeros of the spectrum of x^4 + x + 1", joined(j for j in range(15) if H[j] == 0), "1 2 4 8")
    u = [2, 1, 3, 0]
    same("U = transform of the shifted word (2, 1, 3, 0)", joined(dftp(u, 2, 5)), "1 1 4 2")
    same("omega^j V_j", joined(pow(2, j, 5) * v % 5 for j, v in enumerate([1, 3, 1, 4])), "1 1 4 2")
    E6 = dft2(word_at([6]), 2, GF16)
    same("single error at 6: E_j for j = 0..4", enames(E6[:5]), "a^0 a^6 a^12 a^3 a^9")
    same("its recursion", f"{linear_complexity(E6, GF16)} {enames(berlekamp_massey(E6 + E6, GF16)[1])}", "1 a^0 a^6")
    m = lambda x, y: mulmod(x, y, GF16)
    S1, S2, S3, S4 = dft2(word_at([0, 1]), 2, GF16)[1:5]
    same("errors at 0 and 1: S_1..S_4", enames([S1, S2, S3, S4]), "a^4 a^8 a^14 a^1")
    D = m(S2, S2) ^ m(S1, S3)
    n1, n2 = m(S3, S2) ^ m(S1, S4), m(S2, S4) ^ m(S3, S3)
    same("D and the two numerators", enames([D, n1, n2]), "a^9 a^13 a^10")
    same("Lambda_1 and Lambda_2", enames([m(n1, inv2(D, GF16)), m(n2, inv2(D, GF16))]), "a^4 a^1")
    same("X + Y, XY, XY (X + Y)^2 for X = 1, Y = alpha", enames([1 ^ a16(1), a16(1), m(a16(1), m(1 ^ a16(1), 1 ^ a16(1)))]), "a^4 a^1 a^9")
    same("n = 63: 63 x 63 and 63 x (7 + 9)", f"{63 * 63} {63 * 16}", "3969 1008")


def main() -> None:
    check_opening()
    check_definition()
    check_evaluation()
    check_convolution()
    check_conjugacy()
    check_blahut()
    check_spectral_codes()
    check_syndromes()
    check_fast()
    check_worked()
    check_exercises()
    print("\nAll chapter 39 numbers reproduced.")


if __name__ == "__main__":
    main()
