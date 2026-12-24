"""Reproduce every number in chapter 60 of Error Correction Coding,
"Syndromes and the Key Equation".

Needs Python 3.10 or later and nothing beyond the standard library. Run it from
the repository root:

    python3 python/ch60_syndromes_and_the_key_equation.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees.

A binary word is one whole number whose bit i is the coefficient of x^i, and bit
strings print the highest power first. A nonzero field element prints as its
exponent of alpha. A polynomial over a field is a list that starts with the
constant term. The error-locator polynomial is the product of (1 + X x) over the
locators X, so its roots are the inverses of the locators.
"""

import sys
from itertools import combinations, product

from ch59_bch_codes import EXP, LOG, TABLES, bits, coset, determinant, generator, mul, name, power, rem, word, zero_set

G15_5 = generator(zero_set(15, 1, 7), 15)
MESSAGE = 0b10110
CODEWORD = MESSAGE << 10 ^ rem(MESSAGE << 10, G15_5)
THREE, TWO, ONE = (1, 6, 13), (4, 10), (5,)
GOLAY_THREE = (2, 10, 19)
SYMBOL_ERRORS = ((3, EXP[5]), (10, EXP[9]))


def same(label: str, computed, stated) -> None:
    print(f"  {label:<66} {str(computed):<16} {stated}")
    if str(computed) != str(stated):
        print(f"MISMATCH in '{label}': computed {computed}, the chapter states {stated}")
        sys.exit(1)


def require(label: str, condition: bool) -> None:
    print(f"  {label:<66} {'holds' if condition else 'FAILS'}")
    if not condition:
        print(f"MISMATCH: '{label}' does not hold")
        sys.exit(1)


def section(title: str) -> None:
    print(f"\n{title}")


def names(values) -> str:
    return " ".join(name(v) for v in values)


def listed(values) -> str:
    return " ".join(str(v) for v in values) or "none"


def inverse(a: int) -> int:
    return power(a, 14)


def at(poly, j: int) -> int:
    """The value of a polynomial over GF(16) at alpha^j."""
    v = 0
    for i, c in enumerate(poly):
        v ^= mul(c, EXP[i * j % 15])
    return v


def spectrum(errors, count: int) -> list:
    """S_1 to S_count for a list of (position, value) pairs over GF(16)."""
    out = []
    for j in range(1, count + 1):
        s = 0
        for i, y in errors:
            s ^= mul(y, EXP[i * j % 15])
        out.append(s)
    return out


def binary(positions, count: int) -> list:
    return spectrum([(i, 1) for i in positions], count)


def locator(positions) -> list:
    """The product of (1 + alpha^i x)."""
    out = [1]
    for i in positions:
        out = [a ^ mul(b, EXP[i]) for a, b in zip(out + [0], [0] + out)]
    return out


def places(poly) -> list:
    """The positions i for which alpha^(-i) is a root."""
    return [i for i in range(15) if at(poly, -i) == 0]


def direct(s1: int, s3: int, s5: int):
    """The locator polynomial for at most three errors in a binary code, or None."""
    a = power(s1, 3) ^ s3
    if a == 0:
        if s5 != power(s1, 5):
            return None
        return [1, s1] if s1 else [1]
    l2 = mul(mul(power(s1, 2), s3) ^ s5, inverse(a))
    l3 = a ^ mul(s1, l2)
    return [1, s1, l2, l3] if l3 else [1, s1, l2]


def decode(s1: int, s3: int, s5: int):
    """The positions to flip, or None when the word is only detected as wrong."""
    poly = direct(s1, s3, s5)
    if poly is None:
        return None
    found = places(poly)
    return found if len(found) == len(poly) - 1 else None


def hankel(s, m: int) -> list:
    return [[s[i + j] for j in range(m)] for i in range(m)]


class Counter:
    """Gaussian elimination over GF(16) that counts its multiplications and inversions."""

    def __init__(self):
        self.mults = 0
        self.inversions = 0

    def times(self, a: int, b: int) -> int:
        self.mults += 1
        return mul(a, b)

    def solve(self, matrix, right):
        m = len(matrix)
        rows = [list(r) + [b] for r, b in zip(matrix, right)]
        pivots = []
        for p in range(m):
            k = next((i for i in range(p, m) if rows[i][p]), None)
            if k is None:
                return None
            rows[p], rows[k] = rows[k], rows[p]
            self.inversions += 1
            pivots.append(inverse(rows[p][p]))
            for i in range(p + 1, m):
                f = self.times(rows[i][p], pivots[p])
                for j in range(p + 1, m + 1):
                    rows[i][j] ^= self.times(f, rows[p][j])
        x = [0] * m
        for p in range(m - 1, -1, -1):
            v = rows[p][m]
            for j in range(p + 1, m):
                v ^= self.times(rows[p][j], x[j])
            x[p] = self.times(v, pivots[p])
        return x


def pgz(s, t: int):
    """The locator polynomial of at most t errors from S_1 to S_2t."""
    for m in range(t, 0, -1):
        if determinant(hankel(s, m)):
            x = Counter().solve(hankel(s, m), s[m:2 * m])
            return [1] + x[::-1]
    return [1]


def times_mod(a, b, n: int) -> list:
    out = [0] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i + j < n:
                out[i + j] ^= mul(x, y)
    return out


def newton(poly, s, k: int) -> int:
    """The left side of identity k, S_k + L_1 S_(k-1) + ... + k L_k."""
    v = poly[k] if k % 2 and k < len(poly) else 0
    for i in range(min(k, len(poly))):
        v ^= mul(poly[i], s[k - i - 1])
    return v


# The Golay code: locators are powers of beta of order 23 in GF(2^11).

G_EXP, G_LOG, G_STEP = TABLES[23]


def g_mul(a: int, b: int) -> int:
    return G_EXP[(G_LOG[a] + G_LOG[b]) % 2047] if a and b else 0


def g_pow(a: int, e: int) -> int:
    return G_EXP[G_LOG[a] * e % 2047] if a else 0


def g_name(a: int) -> str:
    return str(G_LOG[a]) if a else "zero"


def g_syndrome(positions, j: int) -> int:
    v = 0
    for i in positions:
        v ^= G_EXP[i * j * G_STEP % 2047]
    return v


def golay_locator(s1: int, s3: int, s9: int) -> list:
    a = g_pow(s1, 3) ^ s3
    if a == 0:
        return [1, s1] if s1 else [1]
    d = g_mul(a, a) ^ g_mul(s9 ^ g_pow(s1, 9), g_pow(a, 2046))
    l2 = g_pow(s1, 2) ^ g_pow(d, 1365)
    l3 = a ^ g_mul(s1, l2)
    return [1, s1, l2, l3] if l3 else [1, s1, l2]


def golay_places(poly) -> list:
    out = []
    for i in range(23):
        v = 0
        for k, c in enumerate(poly):
            v ^= g_mul(c, G_EXP[-i * k * G_STEP % 2047])
        if v == 0:
            out.append(i)
    return out


def golay_decode(positions) -> list:
    s1 = g_syndrome(positions, 1)
    return golay_places(golay_locator(s1, g_syndrome(positions, 3), g_syndrome(positions, 9)))


def fates() -> list:
    """For each weight, the patterns corrected, miscorrected and detected in the (15,5) code."""
    table = {}
    out = [[0, 0, 0] for _ in range(16)]
    column = [binary((i,), 5) for i in range(15)]
    for e in range(1 << 15):
        s1 = s3 = s5 = 0
        ones = [i for i in range(15) if e >> i & 1]
        for i in ones:
            s1 ^= column[i][0]
            s3 ^= column[i][2]
            s5 ^= column[i][4]
        if (s1, s3, s5) not in table:
            table[s1, s3, s5] = decode(s1, s3, s5)
        found = table[s1, s3, s5]
        out[len(ones)][2 if found is None else 0 if found == ones else 1] += 1
    return out


def singular() -> list:
    """singular()[e][m - 1] counts the patterns of e errors for which the m by m matrix is singular."""
    out = []
    for e in range(4):
        row = [0, 0, 0]
        for pos in combinations(range(15), e):
            s = binary(pos, 5)
            for m in (1, 2, 3):
                row[m - 1] += determinant(hankel(s, m)) == 0
        out.append(row)
    return out


def elimination_cost(m: int) -> int:
    return (m - 1) * m * (2 * m - 1) // 6 + m * (m - 1) + m * (m + 1) // 2


def three_errors() -> None:
    section("Three errors in the (15,5) code")
    received = CODEWORD ^ word(THREE)
    same("generator polynomial", bits(G15_5), "10100110111")
    same("codeword for the message 10110", bits(CODEWORD, 15), "101100100011110")
    same("received word", bits(received, 15), "111100101011100")
    s = binary(THREE, 6)
    require("syndromes of the word equal syndromes of the errors",
            all(s[j - 1] == spectrum([(i, 1) for i in range(15) if received >> i & 1], 6)[j - 1] for j in range(1, 7)))
    same("exponents of S1 to S6", names(s), "4 8 9 1 0 3")
    p = mul(s[2] ^ power(s[0], 3), inverse(s[0]))
    same("exponent of the constant term of the two-error quadratic", name(p), "4")
    found = [i for i in range(15) if EXP[2 * i % 15] ^ mul(s[0], EXP[i]) ^ p == 0]
    same("positions the two-error quadratic gives", listed(found), "none")


def direct_solution() -> None:
    section("The direct solution for at most three errors")
    s = binary(THREE, 6)
    a = power(s[0], 3) ^ s[2]
    top = mul(power(s[0], 2), s[2]) ^ s[4]
    same("exponent of A = S1^3 + S3", name(a), "8")
    same("exponent of S1^2 S3 + S5", name(top), "8")
    poly = direct(s[0], s[2], s[4])
    same("exponents of the locator polynomial, constant term first", names(poly), "0 4 0 5")
    require("the product over the three locators is the same polynomial", poly == locator(THREE))
    same("exponents of the roots", listed(j for j in range(15) if at(poly, j) == 0), "2 9 14")
    same("positions in error", listed(places(poly)), "1 6 13")
    for pos, stated in ((TWO, "2 4 11 8 zero 7"), (ONE, "5 10 0 5 10 0")):
        s = binary(pos, 6)
        same(f"exponents of S1 to S6 for errors at {listed(pos)}", names(s), stated)
    s = binary(TWO, 6)
    a = power(s[0], 3) ^ s[2]
    same("exponent of A for errors at 4 10", name(a), "1")
    l2 = mul(mul(power(s[0], 2), s[2]) ^ s[4], inverse(a))
    same("exponent of L2 for errors at 4 10", name(l2), "14")
    same("L3 for errors at 4 10", name(a ^ mul(s[0], l2)), "zero")
    s = binary(ONE, 6)
    same("A for an error at 5", name(power(s[0], 3) ^ s[2]), "zero")
    right = 0
    for e in range(4):
        for pos in combinations(range(15), e):
            s = binary(pos, 5)
            right += decode(s[0], s[2], s[4]) == list(pos)
    same("patterns of at most three errors corrected, of 576", right, 576)


def matrices() -> None:
    section("The syndrome matrix")
    for pos, stated in ((THREE, "4 12 6"), (TWO, "2 3 zero"), (ONE, "5 zero zero")):
        s = binary(pos, 6)
        same(f"determinants for m = 1, 2, 3 with errors at {listed(pos)}",
             names(determinant(hankel(s, m)) for m in (1, 2, 3)), stated)
    for e, row in enumerate(singular()):
        same(f"patterns of {e} errors with a singular matrix, m = 1, 2, 3", listed(row),
             ("1 1 1", "0 15 15", "0 0 105", "35 35 0")[e])
    agree = 0
    for e in range(4):
        for pos in combinations(range(15), e):
            agree += pgz(binary(pos, 6), 3) == locator(pos)
    same("patterns for which the matrix method gives the locator polynomial", agree, 576)


def symbols() -> None:
    section("Errors with values in GF(16)")
    s = spectrum(SYMBOL_ERRORS, 4)
    same("exponents of S1 to S4", names(s), "5 10 4 10")
    same("exponent of the determinant for m = 2", name(determinant(hankel(s, 2))), "6")
    poly = pgz(s, 2)
    same("exponents of the locator polynomial", names(poly), "0 12 13")
    same("positions in error", listed(places(poly)), "3 10")
    pos = places(poly)
    y = Counter().solve([[EXP[i * j % 15] for i in pos] for j in (1, 2)], s[:2])
    same("exponents of the error values", names(y), "5 9")
    right = total = 0
    for i, j in combinations(range(15), 2):
        for u, v in product(range(1, 16), repeat=2):
            if (u + v + i + j) % 5 == 0:
                total += 1
                right += pgz(spectrum(((i, u), (j, v)), 4), 2) == locator((i, j))
    same("two-error cases tried", total, 4725)
    same("of these, given the right locator polynomial", right, 4725)


def identities() -> None:
    section("Newton's identities")
    good = 0
    for e in range(4):
        for pos in combinations(range(15), e):
            s, poly = binary(pos, 12), locator(pos)
            good += all(newton(poly, s, k) == 0 for k in range(1, 13))
    same("patterns that satisfy identities 1 to 12, of 576", good, 576)
    s = [0] * 13
    s[1], s[3], s[5], s[7], s[9], s[11] = EXP[1], EXP[7], EXP[2], EXP[12], EXP[4], 0
    for k in range(2, 13, 2):
        s[k] = power(s[k // 2], 2)
    held = nonzero = 0
    for a, b in product(range(16), repeat=2):
        poly = [1, a, b, EXP[3]]
        q = [0] + [newton(poly, s[1:], k) for k in range(1, 13)]
        ok = True
        for k in range(2, 13, 2):
            v = power(q[k // 2], 2)
            for i in range(1, 4):
                if k - i > 0:
                    v ^= mul(poly[i], q[k - i])
            ok = ok and v == q[k]
        held += ok
        nonzero += any(q)
    same("arbitrary cases that satisfy the relation for even identities", held, 256)
    same("of these, cases in which some identity fails", nonzero, 256)


def golay() -> None:
    section("The binary (23,12) Golay code")
    zeros = coset(1, 23)
    same("zeros", listed(sorted(zeros)), "1 2 3 4 6 8 9 12 13 16 18")
    same("squares modulo 23", listed(sorted({i * i % 23 for i in range(1, 23)})), "1 2 3 4 6 8 9 12 13 16 18")
    require("5 and 7 are not zeros", 5 not in zeros and 7 not in zeros)
    same("2^5 and 2^8 modulo 23", listed((2 ** 5 % 23, 2 ** 8 % 23)), "9 3")
    same("3 times 1365 modulo 2047", 3 * 1365 % 2047, 1)
    s = {j: g_syndrome(GOLAY_THREE, j) for j in (1, 3, 5, 9)}
    same("exponents of S1, S3 and S9 for errors at 2 10 19", listed(g_name(s[j]) for j in (1, 3, 9)), "938 629 1358")
    a = g_pow(s[1], 3) ^ s[3]
    d = g_mul(a, a) ^ g_mul(s[9] ^ g_pow(s[1], 9), g_pow(a, 2046))
    same("exponent of A", g_name(a), 1793)
    same("exponent of D", g_name(d), 1881)
    same("exponent of the cube root U", g_name(g_pow(d, 1365)), 627)
    poly = golay_locator(s[1], s[3], s[9])
    same("exponents of L1, L2 and L3", listed(map(g_name, poly[1:])), "938 1680 712")
    same("positions in error", listed(golay_places(poly)), "2 10 19")
    require("the unknown S5 equals S1^5 + A U", s[5] == g_pow(s[1], 5) ^ g_mul(a, g_pow(d, 1365)))
    for e, stated in enumerate((1, 23, 253, 1771)):
        same(f"patterns of {e} errors corrected", sum(golay_decode(p) == list(p) for p in combinations(range(23), e)), stated)
    seen = {g_syndrome(p, 1) for e in range(4) for p in combinations(range(23), e)}
    same("different values of S1 among those patterns", len(seen), 2048)
    weight7 = failures = 0
    for p in combinations(range(23), 4):
        found = golay_decode(p)
        failures += len(found) != 3
        weight7 += len(set(p) ^ set(found)) == 7
    same("patterns of four errors that end in a word of weight 7", weight7, 8855)
    same("patterns of four errors that are detected", failures, 0)


def key_equation() -> None:
    section("The key equation")
    s, poly = binary(THREE, 6), locator(THREE)
    same("exponents of the product modulo x^6, errors at 1 6 13", names(times_mod(poly, s, 6)), "4 zero 5 zero zero zero")
    agree = 0
    for e in range(4):
        for pos in combinations(range(15), e):
            p = locator(pos) + [0, 0, 0, 0, 0]
            agree += times_mod(locator(pos), binary(pos, 6), 6) == [p[1], 0, p[3], 0, 0, 0]
    same("binary patterns whose evaluator is L1 + L3 x^2, of 576", agree, 576)
    s = spectrum(SYMBOL_ERRORS, 4)
    same("exponents of the product modulo x^4, two symbol errors", names(times_mod(pgz(s, 2), s, 4)), "5 4 zero zero")

    def solutions(s) -> list:
        out = []
        for a, b in product(range(16), repeat=2):
            if not any(times_mod([1, a, b], s, 4)[2:]):
                out.append((a, b))
        return out

    same("solutions of degree at most 2 for the two symbol errors", len(solutions(s)), 1)
    s = spectrum(SYMBOL_ERRORS[:1], 4)
    found = solutions(s)
    same("solutions of degree at most 2 for the symbol error at 3 alone", len(found), 16)
    require("each is a multiple of the true locator polynomial",
            all(at([1, a, b], -3) == 0 for a, b in found))


def beyond() -> None:
    section("More than three errors in the (15,5) code")
    stated = ("1 0 0", "15 0 0", "105 0 0", "455 0 0", "0 525 840", "0 1155 1848", "0 3045 1960", "0 3915 2520",
              "0 3915 2520", "0 3045 1960", "0 1155 1848", "0 525 840", "0 455 0", "0 105 0", "0 15 0", "0 1 0")
    total = [0, 0, 0]
    for e, row in enumerate(fates()):
        same(f"{e} errors: corrected, miscorrected, detected", listed(row), stated[e])
        if e > 3:
            total = [a + b for a, b in zip(total, row)]
    same("4 or more errors: corrected, miscorrected, detected", listed(total), "0 17856 14336")
    same("syndrome triples within reach of three errors", 1 + 15 + 105 + 455, 576)
    same("syndrome triples out of reach, of 1024", 1024 - 576, 448)
    for pos, triple, formed, flips in (((0, 1, 2, 4), "2 9 5", "0 2 2 8", "5 8 10"), ((0, 1, 2, 3), "12 12 0", "0 12 9 12", "none")):
        s = binary(pos, 5)
        same(f"errors at {listed(pos)}: exponents of S1, S3 and S5", names((s[0], s[2], s[4])), triple)
        same(f"errors at {listed(pos)}: exponents of the polynomial formed", names(direct(s[0], s[2], s[4])), formed)
        same(f"errors at {listed(pos)}: positions the decoder flips", listed(decode(s[0], s[2], s[4]) or ()), flips)


def costs() -> None:
    section("Multiplications to solve the m by m system")
    for m, stated in ((1, 1), (2, 6), (3, 17), (4, 36), (8, 232), (16, 1616)):
        same(f"m = {m}", elimination_cost(m), stated)
    for m, pos in ((2, TWO), (3, THREE)):
        c = Counter()
        c.solve(hankel(binary(pos, 6), m), binary(pos, 6)[m:2 * m])
        same(f"counted in a run with m = {m}: multiplications, inversions", listed((c.mults, c.inversions)), f"{elimination_cost(m)} {m}")


def exercises() -> None:
    section("Exercises")
    s = binary((0, 5, 10), 5)
    same("errors at 0 5 10: S1, S3 and S5", names((s[0], s[2], s[4])), "zero 0 zero")
    same("errors at 0 5 10: exponents of the locator polynomial", names(direct(s[0], s[2], s[4])), "0 zero zero 0")
    s = binary((3, 8, 10), 5)
    same("errors at 3 8 10: S1, S3 and S5", names((s[0], s[2], s[4])), "9 0 zero")
    same("errors at 3 8 10: exponents of A and of the polynomial",
         names([power(s[0], 3) ^ s[2]] + direct(s[0], s[2], s[4])), "11 0 9 7 6")
    same("errors at 3 8 10: positions found", listed(decode(s[0], s[2], s[4])), "3 8 10")
    same("different cubes of nonzero elements of GF(16)", len({power(a, 3) for a in range(1, 16)}), 5)
    same("different cubes of nonzero elements of GF(2048)", len({g_pow(a, 3) for a in range(1, 2048)}), 2047)
    s = spectrum(((6, EXP[2]),), 4)
    same("symbol error alpha^2 at 6: exponents of S1 to S4", names(s), "8 14 5 11")


def main() -> None:
    three_errors()
    direct_solution()
    matrices()
    symbols()
    identities()
    golay()
    key_equation()
    beyond()
    costs()
    exercises()
    print("\nAll chapter 60 numbers reproduced.")


if __name__ == "__main__":
    main()
