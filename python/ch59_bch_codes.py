"""Reproduce every number in chapter 59 of Error Correction Coding, "BCH Codes".

Needs Python 3.10 or later and nothing beyond the standard library. Run it from
the repository root:

    python3 python/ch59_bch_codes.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees. A
binary word of length n and a polynomial over GF(2) of degree below n are the
same whole number, whose bit i is the coefficient of x^i. Bit strings print the
highest power first. A set of zeros is a Python set of exponents modulo n.

A true minimum distance comes from going through the codewords, or through the
words of the dual code and the MacWilliams identity when the dual is smaller.
Four codes of length 63 would be slow with either. For those the BCH bound says
that no word is lighter than the designed distance, and one listed codeword of
exactly that weight settles the matter.
"""

import sys
from itertools import combinations
from math import comb

FIELDS = {15: (4, 0b10011), 17: (8, 0b100011101), 21: (6, 0b1000011), 23: (11, 0b100000000101),
          31: (5, 0b100101), 33: (10, 0b10000001001), 63: (6, 0b1000011), 73: (9, 0b1000010001)}

LIGHT = {9: [0, 13, 19, 21, 26, 38, 41, 42, 52],
         11: [2, 3, 4, 9, 16, 24, 27, 28, 32, 35, 36],
         13: [1, 4, 5, 6, 16, 17, 20, 24, 26, 33, 38, 41, 42],
         15: [0, 9, 11, 18, 21, 22, 25, 27, 36, 37, 42, 44, 45, 50, 54]}

SENT = 0b101100100011110
FLIPPED = (3, 11)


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


def section(name: str) -> None:
    print(f"\n{name}")


def joined(values) -> str:
    return " ".join(str(v) for v in values)


def bits(a: int, width: int = 0) -> str:
    return format(a, f"0{width}b")


# Binary polynomials

def degree(a: int) -> int:
    return a.bit_length() - 1


def clmul(a: int, b: int) -> int:
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def rem(a: int, g: int) -> int:
    while a.bit_length() >= g.bit_length():
        a ^= g << (a.bit_length() - g.bit_length())
    return a


def quotient(a: int, g: int) -> int:
    q = 0
    while a.bit_length() >= g.bit_length():
        s = a.bit_length() - g.bit_length()
        q |= 1 << s
        a ^= g << s
    return q


def word(exponents) -> int:
    return sum(1 << i for i in exponents)


def support(c: int) -> list:
    return [i for i in range(c.bit_length()) if c >> i & 1]


# Zeros

def coset(i: int, n: int) -> list:
    """The cyclotomic coset of 2 modulo n that holds i, sorted."""
    out, j = [], i % n
    while j not in out:
        out.append(j)
        j = 2 * j % n
    return sorted(out)


def zero_set(n: int, first: int, delta: int) -> set:
    """The zeros of the BCH code of length n with delta - 1 consecutive exponents from first."""
    return {j for i in range(first, first + delta - 1) for j in coset(i, n)}


def reach(Z: set, n: int, first: int = 1) -> int:
    """One more than the length of the run of zeros that starts at first."""
    run = 0
    while (first + run) % n in Z:
        run += 1
    return run + 1


def order(n: int) -> int:
    """The least m such that n divides 2^m - 1."""
    return len(coset(1, n))


def powers(n: int) -> tuple:
    """Exponent and logarithm tables of the field that holds the n-th roots of 1, and the step from alpha to beta."""
    m, p = FIELDS[n]
    exp = [1]
    for _ in range((1 << m) - 2):
        v = exp[-1] << 1
        exp.append(v ^ p if v >> m else v)
    assert len(set(exp)) == len(exp)
    return exp, {v: i for i, v in enumerate(exp)}, len(exp) // n


TABLES = {n: powers(n) for n in FIELDS}
EXP, LOG, _ = TABLES[15]


def value(c: int, i: int, n: int) -> int:
    """c(beta^i) as a field element."""
    exp, _, s = TABLES[n]
    out = 0
    for j in support(c):
        out ^= exp[i * j * s % len(exp)]
    return out


def generator(Z, n: int) -> int:
    """The product of (x - beta^i) over i in Z, for a set Z closed under doubling."""
    exp, log, s = TABLES[n]
    poly = [1]
    for i in Z:
        r = i * s % len(exp)
        new = [0] * (len(poly) + 1)
        for j, a in enumerate(poly):
            new[j + 1] ^= a
            if a:
                new[j] ^= exp[(log[a] + r) % len(exp)]
        poly = new
    assert set(poly) <= {0, 1}
    return word(i for i, a in enumerate(poly) if a)


def minimal(i: int, n: int) -> int:
    return generator(coset(i, n), n)


# GF(16)

def mul(a: int, b: int) -> int:
    return EXP[(LOG[a] + LOG[b]) % 15] if a and b else 0


def power(a: int, e: int) -> int:
    return EXP[LOG[a] * e % 15] if a else 0


def name(a: int) -> str:
    """A field element as the exponent of alpha, or as the word zero."""
    return str(LOG[a]) if a else "zero"


def determinant(M: list) -> int:
    """Expansion along the first row. In characteristic 2 every sign is plus."""
    if not M:
        return 1
    out = 0
    for j, a in enumerate(M[0]):
        out ^= mul(a, determinant([row[:j] + row[j + 1:] for row in M[1:]]))
    return out


def rows_at(positions, first: int, count: int) -> list:
    return [[EXP[r * j % 15] for j in positions] for r in range(first, first + count)]


# Distances

def weights(g: int, n: int) -> list:
    """The number of codewords of each weight in the cyclic code generated by g."""
    k = n - degree(g)
    count = [0] * (n + 1)
    if k > n - k:
        h = quotient((1 << n) | 1, g)
        dual = weights(int(bits(h)[::-1], 2), n)
        for j in range(n + 1):
            total = 0
            for i, a in enumerate(dual):
                if a:
                    total += a * sum((-1) ** s * comb(i, s) * comb(n - i, j - s) for s in range(min(i, j) + 1))
            count[j] = total >> (n - k)
        return count
    c = 0
    count[0] = 1
    for i in range(1, 1 << k):
        c ^= g << ((i & -i).bit_length() - 1)
        count[c.bit_count()] += 1
    return count


def distance(g: int, n: int) -> int:
    count = weights(g, n)
    return next(w for w in range(1, n + 1) if count[w])


def family(n: int) -> list:
    """The distinct narrow-sense codes of length n: the least delta asked for, k, the reach, the zeros."""
    out = []
    for delta in range(3, n, 2):
        Z = zero_set(n, 1, delta)
        if len(Z) < n - 1 and (not out or Z != out[-1][3]):
            out.append((delta, n - len(Z), reach(Z, n), Z))
    return out


def checks(m: int, t: int) -> int:
    """The number of check bits of the narrow-sense code of length 2^m - 1 designed for t errors."""
    return len(zero_set((1 << m) - 1, 1, 2 * t + 1))


def full_price(m: int) -> int:
    """The largest t whose code still costs m t check bits."""
    t = 1
    while checks(m, t + 1) == m * (t + 1):
        t += 1
    return t


# Two errors in the (15,7) code

G15 = generator(zero_set(15, 1, 5), 15)


def syndromes(r: int) -> tuple:
    return value(r, 1, 15), value(r, 3, 15)


def correct(r: int):
    """The positions the hand method flips, or None when no pattern of at most two errors fits."""
    s1, s3 = syndromes(r)
    if s1 == 0:
        return [] if s3 == 0 else None
    cube = power(s1, 3)
    if s3 == cube:
        return [LOG[s1]]
    p = mul(s3 ^ cube, power(s1, 14))
    found = [j for j in range(15) if EXP[2 * j % 15] ^ mul(s1, EXP[j]) ^ p == 0]
    return found if len(found) == 2 else None


def main() -> None:
    section("One error is easy, two are wanted")
    same("alpha^0 + alpha^1 as a power of alpha", name(EXP[0] ^ EXP[1]), "4")
    ham = minimal(1, 15)
    same("generator of the (15,11) Hamming code", bits(ham), "10011")
    pairs = list(combinations(range(15), 2))
    same("double errors of length 15", len(pairs), 105)
    require("each has the syndrome of a single error", all(EXP[i] ^ EXP[j] in LOG for i, j in pairs))
    require("with alpha^2 added the pair 0, 1 still looks like 4", all(value(0b11, i, 15) == value(1 << 4, i, 15) for i in (1, 2)))
    same("exponents of the word 11 at alpha^3 and of x^4 at alpha^3", joined([name(value(0b11, 3, 15)), name(value(1 << 4, 3, 15))]), "14 12")
    same("patterns of at most two errors", 1 + 15 + 105, 121)
    seen = {syndromes(word(p)) for w in range(3) for p in combinations(range(15), w)}
    same("different pairs of values at alpha and alpha^3", len(seen), 121)

    section("The bound on a small case")
    M = rows_at([0, 1, 4], 1, 3)
    same("exponents in the row for alpha", joined(name(a) for a in M[0]), "0 1 4")
    same("exponents in the row for alpha^2", joined(name(a) for a in M[1]), "0 2 8")
    same("exponents in the row for alpha^3", joined(name(a) for a in M[2]), "0 3 12")
    products = [mul(M[0][a], mul(M[1][b], M[2][c])) for a, b, c in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))]
    same("exponents of the six products", joined(name(p) for p in products), "14 11 13 9 7 6")
    same("the determinant", name(determinant(M)), "10")
    same("the three sums of two locators", joined(name(EXP[a] ^ EXP[b]) for a, b in ((0, 1), (0, 4), (1, 4))), "4 1 0")
    same("the word x^4 + x + 1 at alpha^3", name(value(0b10011, 3, 15)), "5")
    require("every 4 by 4 determinant of rows 1 to 4 is nonzero", all(determinant(rows_at(p, 1, 4)) for p in combinations(range(15), 4)))
    same("choices of four columns", comb(15, 4), 1365)
    bad = sum(determinant([[EXP[r * j % 15] for j in p] for r in (1, 2, 4)]) == 0 for p in combinations(range(15), 3))
    same("zero 3 by 3 determinants with rows 1, 2 and 4", bad, 35)
    same("words of weight 3 in the Hamming code", weights(ham, 15)[3], 35)

    section("Even powers come free")
    require("c(a^2i) = c(a^i)^2 for all words of length 15 and i = 1, 3", all(value(c, 2 * i, 15) == power(value(c, i, 15), 2) for c in range(0, 1 << 15, 7) for i in (1, 3)))
    same("coset of 1 modulo 15", joined(coset(1, 15)), "1 2 4 8")
    same("coset of 3 modulo 15", joined(coset(3, 15)), "3 6 9 12")
    same("coset of 5 modulo 15", joined(coset(5, 15)), "5 10")

    section("Narrow-sense codes of length 15 and 31")
    for i, text in ((1, "10011"), (3, "11111"), (5, "111")):
        same(f"minimal polynomial of alpha^{i} in GF(16)", bits(minimal(i, 15)), text)
    for i, text in ((1, "100101"), (3, "111101"), (5, "110111"), (7, "101111"), (11, "111011")):
        same(f"minimal polynomial of alpha^{i} in GF(32)", bits(minimal(i, 31)), text)
    stated = {15: [(3, 11, 3, 3, "10011"), (5, 7, 5, 5, "111010001"), (7, 5, 7, 7, "10100110111")],
              31: [(3, 26, 3, 3, "100101"), (5, 21, 5, 5, "11101101001"), (7, 16, 7, 7, "1000111110101111"),
                   (9, 11, 11, 11, "101100010011011010101"), (13, 6, 15, 15, "11001011011110101000100111")]}
    for n in (15, 31):
        for (delta, k, far, Z), row in zip(family(n), stated[n], strict=True):
            g = generator(Z, n)
            same(f"({n},{k}): least delta, k, reach, true distance", joined((delta, k, far, distance(g, n))), joined(row[:4]))
            same(f"({n},{k}): generator", bits(g), row[4])
    same("zeros of the (31,11) code from 1 on", joined(i for i in range(1, 12) if i in zero_set(31, 1, 9)), "1 2 3 4 5 6 7 8 9 10")
    same("t = 3 at length 31: weights 7, 8, 11, 12, 15, 16", joined(weights(generator(zero_set(31, 1, 7), 31), 31)[w] for w in (7, 8, 11, 12, 15, 16)), "155 465 5208 8680 18259 18259")

    section("The (15,7) code by hand")
    same("generator", bits(G15), "111010001")
    same("weights 0, 5, 6, 7, 8, 9, 10, 15", joined(weights(G15, 15)[w] for w in (0, 5, 6, 7, 8, 9, 10, 15)), "1 18 30 15 15 30 18 1")
    u = SENT >> 8
    same("message", bits(u, 7), "1011001")
    same("remainder of x^8 u(x) modulo g(x)", bits(rem(u << 8, G15), 8), "00011110")
    same("codeword", bits(SENT, 15), "101100100011110")
    require("the codeword is a multiple of g(x)", rem(SENT, G15) == 0)
    r = SENT ^ word(FLIPPED)
    same("received with positions 3 and 11 flipped", bits(r, 15), "101000100010110")
    same("ones of the received word", joined(support(r)), "1 2 4 8 12 14")
    s1, s3 = syndromes(r)
    same("S1 and S3 as powers of alpha", joined((name(s1), name(s3))), "5 1")
    same("S1^3, S3 + S1^3 and the product of the locators", joined((name(power(s1, 3)), name(s3 ^ power(s1, 3)), name(mul(s3 ^ power(s1, 3), power(s1, 14))))), "0 4 14")
    p = mul(s3 ^ power(s1, 3), power(s1, 14))
    trial = [EXP[2 * j % 15] ^ mul(s1, EXP[j]) ^ p for j in range(15)]
    same("the quadratic at alpha^0 to alpha^7", joined(name(v) for v in trial[:8]), "11 0 0 zero 5 14 3 12")
    same("the quadratic at alpha^8 to alpha^14", joined(name(v) for v in trial[8:]), "5 3 11 zero 10 12 10")
    same("positions found", joined(correct(r)), "3 11")
    require("every pattern of at most two errors is corrected", all(correct(word(q)) == list(q) for w in range(3) for q in combinations(range(15), w)))
    triples = [correct(word(q)) for q in combinations(range(15), 3)]
    same("patterns of three errors", len(triples), 455)
    same("of these, sent to a wrong codeword", sum(t is not None for t in triples), 180)
    same("of these, detected", sum(t is None for t in triples), 275)

    section("The price in check bits")
    same("check bits at length 63 for t = 1 to 5", joined(checks(6, t) for t in range(1, 6)), "6 12 18 24 27")
    same("check bits at length 127 for t = 1 to 10", joined(checks(7, t) for t in range(1, 11)), "7 14 21 28 35 42 49 56 56 63")
    for m, t, k in ((4, 2, 7), (5, 4, 11), (6, 4, 39), (7, 8, 71), (8, 8, 191), (9, 16, 367), (10, 16, 863)):
        n = (1 << m) - 1
        same(f"m = {m}: length, largest t that costs m t, k there", joined((n, full_price(m), n - checks(m, full_price(m)))), joined((n, t, k)))

    count = 1 + 1023 + comb(1023, 2)
    same("patterns of at most two errors at length 1023, bits to number them", joined((count, (count - 1).bit_length())), "523777 19")
    same("check bits at length 1023 for t = 2 and t = 5", joined((checks(10, 2), checks(10, 5))), "20 50")

    section("Designed and true distance")
    table = [(3, 57, 3), (5, 51, 5), (7, 45, 7), (9, 39, 9), (11, 36, 11), (13, 30, 13), (15, 24, 15),
             (17, 18, 21), (23, 16, 23), (25, 10, 27), (29, 7, 31)]
    for (delta, k, far, Z), row in zip(family(63), table, strict=True):
        same(f"(63,{k}): least delta, k, reach", joined((delta, k, far)), joined(row))
        if min(k, 63 - k) <= 18:
            same(f"(63,{k}): true distance, all words counted", distance(generator(Z, 63), 63), far)
        else:
            c = word(LIGHT[far])
            require(f"(63,{k}): the listed word of weight {far} is a codeword", c.bit_count() == far and all(value(c, i, 63) == 0 for i in Z))

    section("Lengths that are not one less than a power of 2")
    rows = [(17, 3, 8, 15, 9, 3, 5, "111010111"), (21, 3, 6, 3, 15, 3, 3, "1010111"), (21, 5, 6, 3, 12, 5, 5, "1110110011"),
            (21, 7, 6, 3, 6, 7, 7, "1010110011101111"), (23, 3, 11, 89, 12, 5, 7, "101011100011"),
            (33, 3, 10, 31, 23, 3, 3, "11000100011"), (33, 5, 10, 31, 13, 5, 10, "100001111010111100001"),
            (73, 3, 9, 7, 64, 3, 3, "1010011001"), (73, 5, 9, 7, 55, 5, 6, "")]
    for n, delta, m, step, k, far, d, text in rows:
        Z = zero_set(n, 1, delta)
        g = generator(Z, n)
        same(f"length {n}, delta {delta}: m, step, k, reach, true distance",
             joined((order(n), ((1 << order(n)) - 1) // n, n - len(Z), reach(Z, n), distance(g, n))), joined((m, step, k, far, d)))
        if text:
            same(f"length {n}, delta {delta}: generator", bits(g), text)
    Z = zero_set(33, 29, 10)
    same("length 33 with 0 added: zeros 29 to 4, k, true distance", joined((sum((29 + i) % 33 in Z for i in range(9)), 33 - len(Z), distance(generator(Z, 33), 33))), "9 12 10")
    same("coset of 1 modulo 21", joined(coset(1, 21)), "1 2 4 8 11 16")
    same("coset of 3 modulo 21", joined(coset(3, 21)), "3 6 12")
    same("minimal polynomials of beta and beta^3 at length 21", joined((bits(minimal(1, 21)), bits(minimal(3, 21)))), "1010111 1101")
    same("coset of 1 modulo 23", joined(coset(1, 23)), "1 2 3 4 6 8 9 12 13 16 18")

    section("Worked examples and exercises")
    Z = zero_set(15, 0, 6)
    same("(15,6) code from b = 0: zeros", joined(sorted(Z)), "0 1 2 3 4 6 8 9 12")
    same("(15,6) code: k, true distance, generator", joined((15 - len(Z), distance(generator(Z, 15), 15), bits(generator(Z, 15)))), "6 6 1001110011")
    same("length 127, t = 3: check bits and k", joined((checks(7, 3), 127 - checks(7, 3))), "21 106")
    r = 0b110011010001001
    same("second received word: ones", joined(support(r)), "0 3 7 9 10 13 14")
    same("second received word: S1, S3", joined(name(s) for s in syndromes(r)), "7 6")
    same("second received word: positions flipped", joined(correct(r)), "7")
    c = r ^ word(correct(r))
    same("second received word: corrected", bits(c, 15), "110011000001001")
    require("the corrected word is a codeword", rem(c, G15) == 0)
    same("determinant for positions 0, 2 and 5", name(determinant(rows_at([0, 2, 5], 1, 3))), "11")
    same("the sums for positions 0, 2 and 5", joined(name(EXP[a] ^ EXP[b]) for a, b in ((0, 2), (0, 5), (2, 5))), "8 10 1")
    Z = zero_set(17, 15, 6)
    same("length 17 from b = 15, delta 6: zeros", joined(sorted(Z)), "0 1 2 4 8 9 13 15 16")
    same("length 17 from b = 15: k, true distance, generator", joined((17 - len(Z), distance(generator(Z, 17), 17), bits(generator(Z, 17)))), "8 6 1001111001")

    section("Tables and lists written out in the text")
    same("alpha^0 to alpha^7 as bits", joined(bits(EXP[j], 4) for j in range(8)), "0001 0010 0100 1000 0011 0110 1100 1011")
    same("alpha^8 to alpha^14 as bits", joined(bits(EXP[j], 4) for j in range(8, 15)), "0101 1010 0111 1110 1111 1101 1001")
    same("quotient of x^8 u(x) by g(x)", bits(quotient(u << 8, G15)), "1111110")
    for i, n, text in ((7, 15, "7 11 13 14"), (1, 31, "1 2 4 8 16"), (3, 31, "3 6 12 17 24"), (5, 31, "5 9 10 18 20"), (7, 31, "7 14 19 25 28"),
                       (9, 63, "9 18 36"), (1, 127, "1 2 4 8 16 32 64"), (3, 127, "3 6 12 24 48 65 96"), (5, 127, "5 10 20 33 40 66 80")):
        same(f"coset of {i} modulo {n}", joined(coset(i, n)), text)
    same("generator 11111 at length 15: true distance", distance(minimal(3, 15), 15), 2)
    five = [c for c in (clmul(a, G15) for a in range(1 << 7)) if c.bit_count() == 5]
    same("words of weight 5 in the (15,7) code, triples inside them", joined((len(five), len({t for c in five for t in combinations(support(c), 3)}))), "18 180")
    same("(31,21) cut to 21 bits and (127,113) cut to 73: k", joined((21 - checks(5, 2), 73 - checks(7, 2))), "11 59")

    print("\nAll chapter 59 numbers reproduced.")


if __name__ == "__main__":
    main()
