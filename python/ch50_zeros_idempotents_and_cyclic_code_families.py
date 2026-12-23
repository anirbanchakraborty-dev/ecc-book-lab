"""Reproduce every number in chapter 50 of Error Correction Coding, "Zeros, Idempotents and Cyclic Code Families".

Needs Python 3.10 or later and nothing beyond the standard library. Run it from
the repository root:

    python3 python/ch50_zeros_idempotents_and_cyclic_code_families.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees. A
binary word of length n and a polynomial over GF(2) of degree below n are the
same whole number, whose bit i is the coefficient of x^i. A set of zeros is a
Python set of exponents modulo n.

The bounds are searched by brute force. A set A is a progression with step c1,
B is a progression with step c2 from which some members may be missing, both
steps are prime to n, and every sum a + b has to be a zero. The largest value of
|A| + |B| over all choices is the bound. BCH takes one element in B,
Hartmann-Tzeng takes B with nothing missing, and Roos allows |A| - 1 members to
be missing. True minimum distances come from going through the codewords, or
through the words of the dual code and the MacWilliams identity when the dual
is the smaller of the two.
"""

import sys
from itertools import combinations
from math import comb, gcd

FIELDS = {7: (3, 0b1011), 15: (4, 0b10011), 17: (8, 0b100011101), 21: (6, 0b1000011),
          23: (11, 0b100000000101), 31: (5, 0b100101)}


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


def gcd2(a: int, b: int) -> int:
    while b:
        a, b = b, rem(a, b)
    return a


def times(a: int, b: int, n: int) -> int:
    """a(x) b(x) with exponents taken modulo n."""
    return rem(clmul(a, b), (1 << n) | 1)


def word(exponents) -> int:
    return sum(1 << i for i in exponents)


def support(c: int) -> list:
    return [i for i in range(c.bit_length()) if c >> i & 1]


# Zeros

def cosets(n: int) -> list:
    """The cyclotomic cosets of 2 modulo n, each sorted, in order of smallest member."""
    seen, out = set(), []
    for i in range(n):
        if i not in seen:
            c, j = [], i
            while j not in c:
                c.append(j)
                j = 2 * j % n
            seen.update(c)
            out.append(sorted(c))
    return out


def union(n: int, leaders) -> set:
    return {j for c in cosets(n) if c[0] in set(leaders) for j in c}


def powers(n: int) -> tuple:
    """Exponent and logarithm tables of the field that holds the n-th roots of 1, and the step from alpha to beta."""
    m, p = FIELDS[n]
    exp = [1]
    for _ in range((1 << m) - 2):
        v = exp[-1] << 1
        exp.append(v ^ p if v >> m else v)
    return exp, {v: i for i, v in enumerate(exp)}, len(exp) // n


TABLES = {n: powers(n) for n in FIELDS}


def value(c: int, i: int, n: int) -> int:
    """c(beta^i) as a field element."""
    exp, _, s = TABLES[n]
    out = 0
    for j in support(c):
        out ^= exp[i * j * s % len(exp)]
    return out


def zeros(c: int, n: int) -> set:
    return {i for i in range(n) if value(c, i, n) == 0}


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


# The bounds

def steps(n: int) -> tuple:
    """Steps prime to n for A and for B. A step s and its negative give the same sets, and doubling keeps every zero set."""
    units = [u for u in range(1, n) if gcd(u, n) == 1]
    first, seen = [], set()
    for u in units:
        if u not in seen:
            first.append(u)
            v = u
            while v not in seen:
                seen |= {v, n - v}
                v = 2 * v % n
    return first, [u for u in units if u <= n // 2]


def bounds(Z: set, n: int) -> list:
    """The best BCH, Hartmann-Tzeng and Roos bounds for the zero set Z."""
    best = [1, 1, 1]
    first, second = steps(n)
    for c1 in first:
        good = [b in Z for b in range(n)]
        size = 1
        while any(good):
            best = [max(b, size + 1) for b in best]
            for c2 in second:
                for start in range(n):
                    if not good[start]:
                        continue
                    found, holes = 0, 0
                    for t in range(n):
                        if good[(start + t * c2) % n]:
                            found += 1
                            if not holes:
                                best[1] = max(best[1], size + found)
                            best[2] = max(best[2], size + found)
                        else:
                            holes += 1
                            if holes > size - 1:
                                break
            good = [good[b] and (b + size * c1) % n in Z for b in range(n)]
            size += 1
    return best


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


def even_and_odd(g: int, n: int) -> tuple:
    """Least nonzero even weight and least odd weight of a code of odd length that holds the all-ones word."""
    assert rem((1 << n) - 1, g) == 0
    even = g ^ (g << 1)
    shifted = [even << j for j in range(n)]
    c, low, high = 0, n, 0
    for i in range(1, 1 << (n - degree(g) - 1)):
        c ^= shifted[(i & -i).bit_length() - 1]
        w = c.bit_count()
        if w < low:
            low = w
        elif w > high:
            high = w
    return low, n - high


# Families

def squares(p: int) -> set:
    return {i * i % p for i in range(1, p)}


def residue_idempotent(p: int) -> int:
    """The sum of x^r over the nonzero squares, with 1 added when that sum has even weight."""
    e = word(squares(p))
    return e if e.bit_count() % 2 else e ^ 1


def residue_generator(p: int) -> int:
    return gcd2(residue_idempotent(p), (1 << p) | 1)


def prime(n: int) -> bool:
    return n > 1 and all(n % f for f in range(2, int(n ** 0.5) + 1))


def root_bound(n: int, minus: bool) -> int:
    """The least odd d with d^2 >= n, or with d^2 - d + 1 >= n when the splitting is given by -1."""
    d = 1
    while (d * d - d + 1 if minus else d * d) < n:
        d += 2
    return d


def splittings(n: int) -> list:
    """Every (S1, a) with S1 holding 1, the leaders of S1 listed, and multiplication by a swapping S1 with the rest."""
    reps = cosets(n)[1:]
    out = []
    for r in range(len(reps)):
        for pick in combinations(reps[1:], r):
            s1 = set(reps[0]).union(*pick)
            if 2 * len(s1) != n - 1:
                continue
            rest = set(range(1, n)) - s1
            found = [a for a in range(2, n) if gcd(a, n) == 1 and {a * i % n for i in s1} == rest]
            if found:
                out.append(([reps[0][0], *(c[0] for c in pick)], found))
    return out


def reduce_on(rows: list, order: list) -> list:
    """Row reduce so that the columns in order become the identity matrix."""
    rows = rows[:]
    for i, p in enumerate(order):
        pivot = next(r for r in range(i, len(rows)) if rows[r] >> p & 1)
        rows[i], rows[pivot] = rows[pivot], rows[i]
        for r in range(len(rows)):
            if r != i and rows[r] >> p & 1:
                rows[r] ^= rows[i]
    return rows


INFO = [pow(2, (6 - i) % 11, 23) for i in range(11)] + [0]
CHECK = [23 - pow(2, j, 23) for j in range(11)] + [23]


def golay_b() -> list:
    """The matrix B of the Golay chapter: a 1 where i + j modulo 11 is 0 or a square, bordered by 1s."""
    s = squares(11) | {0}
    return ["".join("1" if (i + j) % 11 in s else "0" for j in range(11)) + "1" for i in range(11)] + ["1" * 11 + "0"]


def arranged() -> list:
    """The extended residue code of length 23, reduced on INFO and read on CHECK."""
    g = residue_generator(23)
    rows = [(g << i) | ((g.bit_count() & 1) << 23) for i in range(12)]
    return ["".join(str(r >> p & 1) for p in CHECK) for r in reduce_on(rows, INFO)]


def idempotent(g: int, n: int) -> int:
    """The idempotent of the code generated by g: the union of cosets whose zeros are those of g."""
    want = zeros(g, n)
    for r in range(len(cosets(n)) + 1):
        for pick in combinations([c[0] for c in cosets(n)], r):
            e = word(union(n, pick))
            if e and zeros(e, n) == want:
                return e
    return 0


def trace_word(m_n: int) -> int:
    """The word whose coefficient of x^j is the trace of beta^j."""
    exp, _, s = TABLES[m_n]
    m = FIELDS[m_n][0]
    out = 0
    for j in range(m_n):
        t = 0
        for i in range(m):
            t ^= exp[(j << i) * s % len(exp)]
        assert t in (0, 1)
        out |= t << j
    return out


def rotations(c: int, n: int) -> list:
    return [((c << i) | (c >> (n - i))) & ((1 << n) - 1) for i in range(n)]


def main() -> None:
    section("A word that is its own square, length 7")
    e = word([1, 2, 4])
    same("x + x^2 + x^4 and its square", bits(e, 7) + " " + bits(times(e, e, 7), 7), "0010110 0010110")
    same("its zeros", joined(sorted(zeros(e, 7))), "1 2 4")
    same("its values at beta^0 to beta^6", joined(value(e, i, 7) for i in range(7)), "1 0 0 1 0 1 1")
    same("gcd with x^7 + 1", bits(gcd2(e, 129)), "1011")
    same("weights 0 to 7 of the code it generates", joined(weights(0b1011, 7)), "1 0 0 7 7 0 0 1")

    section("Zeros")
    same("cosets modulo 7", " | ".join(joined(c) for c in cosets(7)), "0 | 1 2 4 | 3 5 6")
    rows = []
    for r in range(4):
        for pick in combinations([0, 1, 3], r):
            Z = union(7, pick)
            if len(Z) < 7:
                g = generator(Z, 7)
                rows.append(f"{bits(g)}:{7 - len(Z)}:{distance(g, 7)}")
    same("generator, dimension and distance of each code of length 7", joined(rows),
         "1:7:1 11:6:2 1011:4:3 1101:4:3 11101:3:4 10111:3:4 1111111:1:7")
    same("cosets modulo 15", " | ".join(joined(c) for c in cosets(15)),
         "0 | 1 2 4 8 | 3 6 9 12 | 5 10 | 7 11 13 14")
    g = generator(union(15, [3, 5]), 15)
    same("generator with zeros C3 and C5 at length 15", bits(g), "1011101")
    same("BCH, HT and Roos bounds, then the distance", joined([*bounds(union(15, [3, 5]), 15), distance(g, 15)]), "3 4 4 4")
    h = quotient((1 << 15) | 1, g)
    same("zeros of its dual", joined(sorted(zeros(int(bits(h)[::-1], 2), 15))), "0 1 2 4 7 8 11 13 14")
    require("they are the negatives of the nonzeros",
            zeros(int(bits(h)[::-1], 2), 15) == {-i % 15 for i in range(15) if i not in union(15, [3, 5])})

    section("The (17,9) code")
    Z = union(17, [1])
    g = generator(Z, 17)
    same("zeros", joined(sorted(Z)), "1 2 4 8 9 13 15 16")
    same("generator", bits(g), "111010111")
    same("BCH, HT and Roos bounds, then the distance", joined([*bounds(Z, 17), distance(g, 17)]), "4 5 5 5")
    same("sums of {1, 2} and {0, 7, 14} modulo 17", joined(sorted({(a + b) % 17 for a in (1, 2) for b in (0, 7, 14)})),
         "1 2 8 9 15 16")
    runs = [(a, s) for s in range(1, 9) for a in range(17) if all((a + i * s) % 17 in Z for i in range(3))]
    same("first three zeros in progression, as start and step", joined(runs[0]), "13 3")
    require("no progression of four zeros",
            not any(all((a + i * s) % 17 in Z for i in range(4)) for s in range(1, 17) for a in range(17)))

    section("The (21,7) code")
    Z = union(21, [1, 3, 7, 9])
    g = generator(Z, 21)
    A, B = (0, 1), (3, 7, 11, 15, 2, 6)
    same("zeros", joined(sorted(Z)), "1 2 3 4 6 7 8 9 11 12 14 15 16 18")
    same("generator", bits(g), "100111011100011")
    same("4j + 3 modulo 21 for j = 0 to 6", joined((3 + 4 * j) % 21 for j in range(7)), "3 7 11 15 19 2 6")
    require("every a + b is a zero", all((a + b) % 21 in Z for a in A for b in B))
    require("20 is not a zero", 20 not in Z)
    same("BCH, HT and Roos bounds, then the distance", joined([*bounds(Z, 21), distance(g, 21)]), "5 6 8 8")

    section("How often each bound is the distance")
    stated = {7: "7 7 7 7", 15: "31 29 31 31", 17: "7 5 7 7", 21: "63 51 53 57", 23: "7 3 3 3",
              31: "127 93 96 96"}
    for n in (7, 15, 17, 21, 23, 31):
        leaders = [c[0] for c in cosets(n)]
        hits, total = [0, 0, 0], 0
        for r in range(len(leaders)):
            for pick in combinations(leaders, r):
                Z = union(n, pick)
                b, d = bounds(Z, n), distance(generator(Z, n), n)
                assert b[0] <= b[1] <= b[2] <= d
                hits = [x + (y == d) for x, y in zip(hits, b)]
                total += 1
        same(f"length {n}: codes, then exact BCH, HT and Roos bounds", joined([total, *hits]), stated[n])

    section("Idempotents")
    same("idempotents among the 128 words of length 7", sum(times(c, c, 7) == c for c in range(128)), 8)
    same("idempotents among the 32768 words of length 15", sum(times(c, c, 15) == c for c in range(1 << 15)), 32)
    pairs = []
    for r in range(4):
        for pick in combinations([0, 1, 3], r):
            c = word(union(7, pick))
            if c:
                pairs.append(f"{bits(c, 7)}:{bits(gcd2(c, 129))}")
    same("idempotent and generator at length 7", joined(pairs),
         "0000001:1 0010110:1011 1101000:1101 0010111:10111 1101001:11101 1111110:11 1111111:1111111")
    same("idempotent of the (15,11) Hamming code", joined(support(idempotent(generator(union(15, [1]), 15), 15))),
         "0 1 2 3 4 6 8 9 12")
    e = word([3, 6, 9, 12])
    same("zeros and generator of x^3 + x^6 + x^9 + x^12", joined(sorted(zeros(e, 15))) + " " + bits(gcd2(e, (1 << 15) | 1)),
         "0 5 10 1001")
    e = word([5, 10])
    same("zeros and generator of x^5 + x^10", joined(sorted(zeros(e, 15))) + " " + bits(gcd2(e, (1 << 15) | 1)),
         "0 3 6 9 12 100001")

    section("Quadratic-residue codes")
    same("squares modulo 7, 17 and 23", " | ".join(joined(sorted(squares(p))) for p in (7, 17, 23)),
         "1 2 4 | 1 2 4 8 9 13 15 16 | 1 2 3 4 6 8 9 12 13 16 18")
    good = [p for p in range(3, 1000) if prime(p) and 2 in squares(p)]
    require("below 1000, 2 is a square modulo p exactly when p is 1 or 7 modulo 8",
            good == [p for p in range(3, 1000) if prime(p) and p % 8 in (1, 7)])
    same("the first of them", joined(good[:8]), "7 17 23 31 41 47 71 73")
    same("generators for 7, 17 and 23", joined(bits(residue_generator(p)) for p in (7, 17, 23)),
         "1011 111010111 101011100011")
    for p, want in ((7, "4 3 3"), (17, "9 5 5"), (23, "12 7 7"), (31, "16 7 7"), (41, "21 7 9"), (47, "24 9 11")):
        low, odd = even_and_odd(residue_generator(p), p)
        same(f"length {p}: dimension, square-root bound, distance",
             joined([p - degree(residue_generator(p)), root_bound(p, p % 4 == 3), min(low, odd)]), want)
        assert odd < low
    same("least d with d^2 - d + 1 >= 23 and least odd one", joined([next(d for d in range(23) if d * d - d + 1 >= 23),
                                                                   root_bound(23, True)]), "6 7")
    same("BCH bounds for the same six lengths", joined(bounds(squares(p), p)[0] for p in (7, 17, 23, 31, 41, 47)), "3 4 5 5 6 5")
    same("weights of the length-23 code with nonzero counts", joined(f"{w}:{a}" for w, a in enumerate(weights(residue_generator(23), 23)) if a),
         "0:1 7:253 8:506 11:1288 12:1288 15:506 16:253 23:1")

    section("Back to the squares modulo 11")
    same("message positions", joined(INFO), "18 9 16 8 4 2 1 12 6 3 13 0")
    same("check positions", joined(CHECK), "22 21 19 15 7 14 5 10 20 17 11 23")
    same("first row of the check part", arranged()[0], "110111000101")
    require("the check part is the matrix B of the Golay chapter", arranged() == golay_b())

    section("Duadic codes")
    found = splittings(31)
    same("splittings of 31", " | ".join(joined(s) for s, _ in found), "1 3 5 | 1 3 11 | 1 5 7 | 1 7 11")
    require("-1 gives every one of them", all(30 in a for _, a in found))
    same("their distances", joined(distance(generator(union(31, s), 31), 31) for s, _ in found), "7 7 7 7")
    same("Roos bounds for the four", joined(bounds(union(31, s), 31)[2] for s, _ in found), "7 7 6 7")
    same("lengths below 80 with a splitting", joined(n for n in range(3, 80, 2) if splittings(n)), "7 17 23 31 41 47 49 71 73 79")
    square = [n for n in range(3, 1000, 2) if any(i * i % n == 2 for i in range(n))]
    same("lengths below 200 modulo which 2 is a square", joined(n for n in square if n < 200),
         "7 17 23 31 41 47 49 71 73 79 89 97 103 113 119 127 137 151 161 167 191 193 199")
    same("cosets modulo 49, by leader and size", joined(f"{c[0]}:{len(c)}" for c in cosets(49)), "0:1 1:21 3:21 7:3 21:3")
    same("splittings of 49", " | ".join(joined(s) for s, _ in splittings(49)), "1 7 | 1 21")
    f1, f3 = word([21, 7, 0]), word([21, 14, 0])
    require("x^49 + 1 is the product of x + 1, 1011, 1101, f1 and f3",
            clmul(clmul(f1, f3), clmul(0b11, clmul(0b1011, 0b1101))) == (1 << 49) | 1)
    for name, f in (("x^3 + x + 1", 0b1011), ("x^3 + x^2 + 1", 0b1101)):
        g = clmul(f1, f)
        same(f"(49,{49 - degree(g)}) code with {name}: least even and odd weight", joined(even_and_odd(g, 49)), "4 9")
    v = word([0, 14, 21, 28])
    require("1 + x^14 + x^21 + x^28 is in the first of them", rem(v, clmul(f1, 0b1011)) == 0)
    same("square-root bound for 49 with -1", root_bound(49, True), 9)

    section("Maximal-length and simplex codes")
    n = 15
    Z = set(range(15)) - {-i % 15 for i in union(15, [1])}
    g = generator(Z, 15)
    same("zeros of the dual of the (15,11) Hamming code", joined(sorted(Z)), "0 1 2 3 4 5 6 8 9 10 12")
    same("generator", bits(g), "111101011001")
    same("weights with nonzero counts", joined(f"{w}:{a}" for w, a in enumerate(weights(g, 15)) if a), "0:1 8:15")
    t = trace_word(15)
    same("trace word, its support, its weight", f"{bits(t, 15)} | {joined(support(t))} | {t.bit_count()}",
         "111101011001000 | 3 6 7 9 11 12 13 14 | 8")
    require("the trace word is an idempotent with those zeros", times(t, t, 15) == t and zeros(t, 15) == Z)
    require("its 15 rotations are the 15 nonzero codewords",
            len(set(rotations(t, 15))) == 15 and all(rem(c, g) == 0 for c in rotations(t, 15)))
    same("bounds for that zero set", joined(bounds(Z, 15)), "8 8 8")
    for m, n in ((3, 7), (5, 31)):
        Z = set(range(n)) - {-i % n for i in union(n, [1])}
        g = generator(Z, n)
        same(f"m = {m}: dimension, consecutive zeros from 0, weights present",
             joined([n - degree(g), next(i for i in range(n) if i not in Z),
                     *(w for w, a in enumerate(weights(g, n)) if a)]), {3: "3 3 0 4", 5: "5 15 0 16"}[m])
    Z = set(range(15)) - union(15, [3])
    g = generator(Z, 15)
    same("only C3 left out of the zeros: generator and weights",
         f"{bits(g)} " + joined(f"{w}:{a}" for w, a in enumerate(weights(g, 15)) if a), "110001100011 0:1 6:10 12:5")

    section("Exercises")
    e1, e2 = idempotent(generator(union(15, [1]), 15), 15), idempotent(generator(union(15, [3]), 15), 15)
    meet = times(e1, e2, 15)
    require("e1 e2 has the zeros C1 and C3", zeros(meet, 15) == union(15, [1, 3]))
    require("e1 + e2 + e1 e2 has the zeros common to both", zeros(e1 ^ e2 ^ meet, 15) == set())
    same("square-root bounds for 71, 73 and 79", joined(root_bound(p, p % 4 == 3) for p in (71, 73, 79)), "9 9 11")
    Z = union(17, [0, 1])
    same("(17,8) code with zeros C0 and C1: BCH bound and distance", joined([bounds(Z, 17)[0], distance(generator(Z, 17), 17)]), "6 6")
    same("number of cosets modulo 31 and of idempotents", joined([len(cosets(31)), 1 << len(cosets(31))]), "7 128")
    same("squares modulo 15", joined(sorted({i * i % 15 for i in range(15)})), "0 1 4 6 9 10")
    Z = union(31, [1, 3, 5])
    same("(31,16) code with zeros C1, C3, C5: bounds and distance", joined([*bounds(Z, 31), distance(generator(Z, 31), 31)]), "7 7 7 7")

    print("\nAll chapter 50 numbers reproduced.")


if __name__ == "__main__":
    main()
