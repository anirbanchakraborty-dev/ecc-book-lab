"""Recompute the numbers of chapter 65 of Error Correction Coding, "Transform and
Interpolation Decoding".

The script decodes the chapter's words with five decoders: the linear system of the
interpolation view, the algorithm that takes one point at a time, Gao's decoder,
Blahut's transform decoder, and the syndrome decoder of the earlier chapters for
comparison.

Field elements of GF(16) are printed as exponents of alpha, with "zero" for the element
0, and polynomials and words are listed with the constant term first. A count of
multiplications is the number of products the program forms, whatever their factors,
where a leading coefficient that is always 1 is not multiplied by. The point-by-point
algorithm is an exception and multiplies by it. Newton's interpolation is counted in full
even when a discrepancy is 0.

Needs Python 3.10 or later and nothing beyond the standard library. Run it from the
repository root:

    python3 python/ch65_transform_and_interpolation_decoding.py
"""

from itertools import combinations, product

from ch60_syndromes_and_the_key_equation import listed, names, require, same, section


class Field:
    """GF(p) for a prime p, or GF(2^m) from a primitive polynomial, with a tally."""

    def __init__(self, size: int, modulus: int = 0):
        self.size, self.binary = size, modulus > 0
        self.products = self.inversions = 0
        if self.binary:
            self.exp, self.log, x = [], {}, 1
            for i in range(size - 1):
                self.exp.append(x)
                self.log[x] = i
                x <<= 1
                if x >= size:
                    x ^= modulus

    def add(self, a: int, b: int) -> int:
        return a ^ b if self.binary else (a + b) % self.size

    def sub(self, a: int, b: int) -> int:
        return a ^ b if self.binary else (a - b) % self.size

    def mul(self, a: int, b: int) -> int:
        self.products += 1
        if not self.binary:
            return a * b % self.size
        return self.exp[(self.log[a] + self.log[b]) % (self.size - 1)] if a and b else 0

    def inv(self, a: int) -> int:
        self.inversions += 1
        if not self.binary:
            return pow(a, -1, self.size)
        return self.exp[-self.log[a] % (self.size - 1)]

    def power(self, a: int, e: int) -> int:
        """A power of a nonzero element. Used for constants, so it is not counted."""
        if not self.binary:
            return pow(a, e % (self.size - 1), self.size)
        return self.exp[self.log[a] * e % (self.size - 1)]

    def spent(self, work):
        """The result of work() with the products and inversions it took."""
        before = self.products, self.inversions
        out = work()
        return out, (self.products - before[0], self.inversions - before[1])


F7 = Field(7)
F16 = Field(16, 0b10011)
F256 = Field(256, 0b100011101)
ALPHA = F16.exp

POINTS = [1, 2, 3, 4, 5, 6]
WORD = [6, 5, 6, 5, 0, 0]              # the word 6 5 6 2 0 0 with a wrong value at the point 4
LONG_POINTS = ALPHA                    # a_i = alpha^i for i = 0, ..., 14
LONG_MESSAGE = [1, 0, 0, ALPHA[1]] + [0] * 7
LONG_ERRORS = {7: 1, 8: ALPHA[12]}


# Polynomials are lists with the constant term first and no leading zero.

def trim(p) -> list:
    out = list(p)
    while out and out[-1] == 0:
        out.pop()
    return out


def deg(p) -> int:
    """The degree, with -1 for the zero polynomial."""
    return len(p) - 1


def value(F, p, x: int) -> int:
    """Horner's rule, one product for each coefficient below the leading one."""
    if not p:
        return 0
    out = p[-1]
    for c in reversed(p[:-1]):
        out = F.add(F.mul(out, x), c)
    return out


def minus(F, a, c: int, b) -> list:
    """a - c b."""
    out = list(a) + [0] * (len(b) - len(a))
    for i, v in enumerate(b):
        out[i] = F.sub(out[i], F.mul(c, v))
    return trim(out)


def times_root(F, p, a: int) -> list:
    """(x - a) p."""
    out = [0] + list(p)
    for i, v in enumerate(p):
        out[i] = F.sub(out[i], F.mul(a, v))
    return trim(out)


def times(F, a, b) -> list:
    out = [0] * (len(a) + len(b) - 1) if a and b else []
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            out[i + j] = F.add(out[i + j], F.mul(v, w))
    return trim(out)


def divide(F, a, b) -> tuple:
    """Quotient and remainder. One inversion, then deg b + 1 products a quotient place."""
    rest, q = list(a), [0] * max(len(a) - len(b) + 1, 0)
    if not q:
        return [], trim(rest)
    c = F.inv(b[-1])
    for s in range(len(q) - 1, -1, -1):
        q[s] = F.mul(rest[s + len(b) - 1], c)
        for i in range(len(b) - 1):
            rest[s + i] = F.sub(rest[s + i], F.mul(q[s], b[i]))
    return trim(q), trim(rest[:len(b) - 1])


def encode(F, points, message) -> list:
    return [value(F, trim(message), a) for a in points]


def finish(F, numerator, denominator, n: int, k: int):
    """The quotient N/E when it passes the test of the chapter, otherwise None."""
    if not denominator or 2 * deg(denominator) > n - k:
        return None
    f, rest = divide(F, numerator, denominator)
    return None if rest or len(f) > k else f + [0] * (k - len(f))


def system(F, points, word, k: int, e: int):
    """A nonzero solution (N, E) of N(a) = r E(a), deg E <= e, deg N <= e + k - 1."""
    rows = []
    for a, r in zip(points, word):
        powers = [1]
        for _ in range(e + k - 1):
            powers.append(F.mul(powers[-1], a))
        rows.append(powers + [F.sub(0, F.mul(r, p)) for p in powers[:e + 1]])
    width, pivots = 2 * e + k + 1, []
    for col in range(width):
        at = next((i for i in range(len(pivots), len(rows)) if rows[i][col]), None)
        if at is None:
            continue
        here = len(pivots)
        rows[here], rows[at] = rows[at], rows[here]
        c = F.inv(rows[here][col])
        rows[here][col:] = [1] + [F.mul(c, v) for v in rows[here][col + 1:]]
        for i, row in enumerate(rows):
            if i != here and row[col]:
                c = row[col]
                row[col:] = [0] + [F.sub(v, F.mul(c, w)) for v, w in zip(row[col + 1:], rows[here][col + 1:])]
        pivots.append(col)
    free = [c for c in range(width) if c not in pivots]
    if not free:
        return None
    out = [0] * width
    out[free[0]] = 1
    for i, col in enumerate(pivots):
        out[col] = F.sub(0, rows[i][free[0]])
    return trim(out[:e + k]), trim(out[e + k:])


def by_system(F, points, word, k: int):
    pair = system(F, points, word, k, (len(points) - k) // 2)
    return None if pair is None else finish(F, *pair, len(points), k)


def pointwise(F, points, word, k: int, trace=None) -> tuple:
    """The two pairs (N, E) after all the points, the one of smaller rank first."""
    pairs = [([1], []), ([], [1])]
    ranks = [0, 2 * k - 1]
    for a, r in zip(points, word):
        low = 0 if ranks[0] < ranks[1] else 1
        high = 1 - low
        miss = [F.sub(value(F, p[0], a), F.mul(r, value(F, p[1], a)) if p[1] else 0) for p in pairs]
        if miss[low] == 0:
            pairs[high] = tuple(times_root(F, p, a) for p in pairs[high])
            ranks[high] += 2
        else:
            if miss[high]:
                c = F.mul(miss[high], F.inv(miss[low]))
                pairs[high] = tuple(minus(F, p, c, s) for p, s in zip(pairs[high], pairs[low]))
            pairs[low] = tuple(times_root(F, p, a) for p in pairs[low])
            ranks[low] += 2
        if trace is not None:
            trace.append((a, r, miss, list(pairs), list(ranks)))
    low = 0 if ranks[0] < ranks[1] else 1
    return pairs[low], pairs[1 - low]


def by_points(F, points, word, k: int):
    return finish(F, *pointwise(F, points, word, k)[0], len(points), k)


def newton(F, points, word) -> tuple:
    """The interpolating polynomial by Newton's rule, and the product of the x - a_i.

    The products M(x) of the first factors and the inverses of M(a_i) depend only on the
    points, so a decoder stores them, and they are left out of the count.
    """
    P, M = [], [1]
    for j, (a, r) in enumerate(zip(points, word)):
        saved = F.products, F.inversions
        c = F.inv(value(F, M, a))
        F.products, F.inversions = saved
        out = P + [0] * (j + 1 - len(P))
        if j:
            here = out[j - 1]
            for v in reversed(out[:j - 1]):
                here = F.add(F.mul(here, a), v)
            c = F.mul(F.sub(r, here), c)
        else:
            c = r
        for i in range(j):
            out[i] = F.add(out[i], F.mul(c, M[i]))
        out[j] = c
        P = out
        saved = F.products
        M = times_root(F, M, a)
        F.products = saved
    return trim(P), M


def euclid(F, top, rest, n: int, k: int) -> list:
    """Rows (q, r, u) until the first remainder with 2 deg r < n + k."""
    rows = [([], top, []), ([], rest, [1])]
    while 2 * deg(rows[-1][1]) >= n + k:
        (_, before, u_before), (_, last, u_last) = rows[-2:]
        q, r = divide(F, before, last)
        step = list(q) if u_last == [1] else times(F, q, u_last)
        width = max(len(step), len(u_before))
        step += [0] * (width - len(step))
        u = trim(F.sub(u_before[i] if i < len(u_before) else 0, step[i]) for i in range(width))
        rows.append((q, r, u))
    return rows


def gao(F, points, word, k: int):
    P, M = newton(F, points, word)
    _, r, u = euclid(F, M, P, len(points), k)[-1]
    if u == [1]:                                         # no division was needed
        return P + [0] * (k - len(P)) if len(P) <= k else None
    return finish(F, r, u, len(points), k)


def massey(F, s) -> tuple:
    """The Berlekamp-Massey algorithm of chapter 61: the length L and the register."""
    c, b, length, m, b_inverse = [1], [1], 0, 1, 1
    for n, term in enumerate(s):
        d = term
        for i in range(1, min(length, len(c) - 1) + 1):
            d = F.add(d, F.mul(c[i], s[n - i]))
        if d == 0:
            m += 1
            continue
        factor = d if b_inverse == 1 else F.mul(d, b_inverse)
        new = c + [0] * (len(b) + m - len(c))
        new[m] = F.sub(new[m], factor)
        for i in range(1, len(b)):
            new[m + i] = F.sub(new[m + i], F.mul(factor, b[i]))
        if 2 * length <= n:
            b, length, m, b_inverse = c, n + 1 - length, 1, F.inv(d)
        else:
            m += 1
        c = new
    return length, trim(c)


def extend(F, known, register, length: int, total: int) -> list:
    """The sequence continued by E_j = - sum of Lambda_i E_(j-i), up to total terms."""
    out = list(known)
    while len(out) < total:
        term = 0
        for i in range(1, len(register)):
            term = F.sub(term, F.mul(register[i], out[len(out) - i]))
        out.append(term)
    return out


def spectrum(F, beta: int, word, places) -> list:
    """The values r(beta^j) for the j in places. At beta^0 = 1 no product is needed."""
    n = len(word)
    out = []
    for j in places:
        x = F.power(beta, j)
        if x == 1:
            total = 0
            for v in word:
                total = F.add(total, v)
            out.append(total)
            continue
        here = word[-1]
        for v in reversed(word[:-1]):
            here = F.add(F.mul(here, x), v)
        out.append(here)
    return out


def blahut(F, beta: int, word, k: int, b: int = 1, trace=None):
    """The transform decoder for c_i = beta^(i(1-b)) f(beta^i), i = 0, ..., n - 1."""
    n = len(word)
    V = spectrum(F, beta, word, range(b, b + n))         # V_b, V_(b+1), ..., V_(b+n-1)
    known = V[:n - k]
    length, register = massey(F, known)
    if trace is not None:
        trace.update(V=V, length=length, register=register)
    if 2 * length > n - k:
        return None
    E = extend(F, known, register, length, n + length)
    if trace is not None:
        trace.update(E=E)
    if E[n:] != E[:length]:
        return None
    scale = 1 if F.binary else pow(n, -1, F.size)
    f = [0] * k
    for i in range(n - k, n):                            # the place j = b + i holds n f_l
        c = F.sub(V[i], E[i])
        f[n - 1 - i] = c if scale == 1 else F.mul(c, scale)
    return f


def classical(F, beta: int, word, k: int):
    """Syndromes, Berlekamp-Massey, search and Forney's formula with b = 1, for GF(2^m)."""
    n = len(word)
    s = spectrum(F, beta, word, range(1, n - k + 1))
    length, register = massey(F, s)
    if len(register) - 1 != length or 2 * length > n - k:
        return None
    omega = list(s[:length])
    for i in range(length):
        for j in range(1, i + 1):
            omega[i] = F.add(omega[i], F.mul(register[j], s[i - j]))
    places = [i for i, v in enumerate(spectrum_of(F, beta, register, n)) if v == 0]
    if len(places) != length:
        return None
    out = list(word)
    odd = [v if i % 2 == 0 else 0 for i, v in enumerate(register[1:])]
    for i in places:
        x = F.power(beta, -i)
        slope = sum_even(F, odd, x)
        out[i] = F.sub(out[i], F.mul(value(F, omega, x), F.inv(slope)))
    return out


def spectrum_of(F, beta: int, register, n: int) -> list:
    """Lambda(beta^(-i)) for every i, each term updated by one constant product a step."""
    terms, out = list(register), []
    for i in range(n):
        if i:
            terms = [terms[0]] + [F.mul(v, F.power(beta, -m)) for m, v in enumerate(terms) if m]
        total = 0
        for v in terms:
            total = F.add(total, v)
        out.append(total)
    return out


def sum_even(F, p, x: int) -> int:
    """A polynomial with even powers only, by Horner's rule in x^2."""
    even = p[::2]
    if len(even) == 1:
        return even[0]
    return value(F, even, F.mul(x, x))


def nearest(code, word) -> tuple:
    """The smallest distance from the word to a codeword, and one codeword that attains it."""
    return min((sum(a != b for a, b in zip(word, c)), c) for c in code)


def corrupt(F, word, errors) -> list:
    out = list(word)
    for i, y in errors.items():
        out[i] = F.add(out[i], y)
    return out


def shown(message) -> str:
    return "failure" if message is None else listed(message)


POWERS = [pow(3, i, 7) for i in range(6)]                # 1 3 2 6 4 5


def in_power_order(word) -> list:
    """A word on the points 1, ..., 6, listed at 1, 3, 9, ... modulo 7 instead."""
    return [word[p - 1] for p in POWERS]


def small_system() -> None:
    section("One wrong value modulo 7")
    same("codeword of 2 + 3x + x^2", listed(encode(F7, POINTS, [2, 3, 1])), "6 5 6 2 0 0")
    N, E = system(F7, POINTS, WORD, 3, 1)
    same("N(x)", listed(N), "6 4 6 1")
    same("E(x)", listed(E), "3 1")
    same("E at the six points", listed(value(F7, E, a) for a in POINTS), "4 5 6 0 1 2")
    same("N at the six points", listed(value(F7, N, a) for a in POINTS), "3 4 1 0 0 0")
    same("N / E", shown(by_system(F7, POINTS, WORD, 3)), "2 3 1")


def small_points() -> None:
    section("The points one at a time modulo 7")
    trace = []
    pointwise(F7, POINTS, WORD, 3, trace)
    table = [("1 1", "6 1 / 0", "6 / 1", "2 5"),
             ("1 1", "2 4 1 / 0", "0 6 / 1", "4 5"),
             ("2 5", "1 4 1 1 / 0", "2 3 1 / 1", "6 5"),
             ("6 4", "5 3 3 1 / 2", "6 4 6 1 / 3 1", "6 7"),
             ("3 0", "3 4 2 5 1 / 4 2", "6 4 6 1 / 3 1", "8 7"),
             ("4 0", "3 0 6 0 6 1 / 4 6 2", "6 4 6 1 / 3 1", "10 7")]
    for (a, _, miss, pairs, ranks), row in zip(trace, table):
        same(f"point {a}, misses of the two pairs", listed(miss), row[0])
        for label, (N, E), stated in zip(("first", "second"), pairs, row[1:3]):
            same(f"point {a}, {label} pair", f"{listed(N)} / {listed(E or [0])}", stated)
        same(f"point {a}, ranks", listed(ranks), row[3])


def small_gao() -> None:
    section("Gao's decoder modulo 7")
    P, M = newton(F7, POINTS, WORD)
    same("product of the x - a", listed(M), "6 0 0 0 0 0 1")
    same("interpolating polynomial", listed(P), "6 4 3 4 1 2")
    q, R, u = euclid(F7, M, P, 6, 3)[-1]
    same("quotient, remainder, multiplier", " / ".join(map(listed, (q, R, u))), "5 4 / 4 5 4 3 / 2 3")
    same("message", shown(gao(F7, POINTS, WORD, 3)), "2 3 1")


def small_blahut() -> None:
    section("The transform decoder modulo 7")
    word, trace = in_power_order(WORD), {}
    same("points and word in the order of powers of 3", f"{listed(POWERS)} / {listed(word)}",
         "1 3 2 6 4 5 / 6 6 5 0 5 0")
    message = blahut(F7, 3, word, 3, 1, trace)
    same("transform V_1, ..., V_6", listed(trace["V"]), "5 6 3 4 3 1")
    same("register", listed(trace["register"]), "1 3")
    same("error spectrum E_1, ..., E_7", listed(trace["E"]), "5 6 3 5 6 3 5")
    same("message", shown(message), "2 3 1")


def beyond_the_radius() -> None:
    section("Two and three wrong values modulo 7")
    code = [encode(F7, POINTS, trim(f)) for f in product(range(7), repeat=3)]
    two = [6, 5, 6, 5, 1, 0]
    same("distance of 6 5 6 5 1 0 from the nearest codeword", nearest(code, two)[0], "2")
    same("its interpolating polynomial", listed(newton(F7, POINTS, two)[0]), "5 1 1 5 4 4")
    same("Gao's rows end with remainder and multiplier",
         " / ".join(map(listed, euclid(F7, newton(F7, POINTS, two)[1], newton(F7, POINTS, two)[0], 6, 3)[-1][1:])),
         "2 6 0 1 5 / 2 5")
    same("its linear system has a nonzero solution", system(F7, POINTS, two, 3, 1) is not None, "False")
    three = [6, 5, 1, 1, 5, 0]
    same("message decoded from 6 5 1 1 5 0", shown(by_points(F7, POINTS, three, 3)), "4 0 2")
    same("its codeword", listed(encode(F7, POINTS, [4, 0, 2])), "6 5 1 1 5 6")
    counts, solvable, agree, exact = {}, 0, True, True
    for tail in product(range(7), repeat=3):
        word = [0, 0, 0, *tail]
        d, _ = nearest(code, word)
        answers = [by_system(F7, POINTS, word, 3), by_points(F7, POINTS, word, 3), gao(F7, POINTS, word, 3),
                   blahut(F7, 3, in_power_order(word), 3)]
        agree = agree and all(a == answers[0] for a in answers)
        if answers[0] is None:
            exact = exact and d > 1
        else:
            exact = exact and sum(a != b for a, b in zip(encode(F7, POINTS, trim(answers[0])), word)) <= 1
        counts[d] = counts.get(d, 0) + 1
        solvable += system(F7, POINTS, word, 3, 1) is not None
    require("four decoders agree on the 343 words that start 0 0 0", agree)
    require("they answer with the codeword within distance 1, or fail", exact)
    same("words 0 0 0 r r r at distance 0, 1, 2, 3 from the code", listed(counts[d] for d in range(4)), "1 36 294 12")
    same("of these, words whose system has a nonzero solution", solvable, "49")


def other_points() -> None:
    section("The point 0, dimension 1 and a dropped point")
    word = [2, 6, 5, 6, 5, 0, 3]
    same("message from 2 6 5 6 5 0 3 at the points 0 to 6", shown(gao(F7, list(range(7)), word, 3)), "2 3 1")
    word = [3, 3, 5, 3, 1]
    P, M = newton(F7, list(range(5)), word)
    rows = euclid(F7, M, P, 5, 1)
    same("interpolating polynomial of 3 3 5 3 1 at the points 0 to 4", listed(P), "3 5 1 0 1")
    same("last remainder and multiplier for k = 1", " / ".join(map(listed, rows[-1][1:])), "4 4 4 / 6 6 6")
    same("message", shown(gao(F7, list(range(5)), word, 1)), "3")
    same("message with the sixth point dropped", shown(by_points(F7, POINTS[:5], WORD[:5], 3)), "2 3 1")
    zero = [0, 0, 0, 5, 0, 0]
    same("message from 0 0 0 5 0 0", shown(gao(F7, POINTS, zero, 3)), "0 0 0")


def long_word() -> list:
    return corrupt(F16, encode(F16, LONG_POINTS, trim(LONG_MESSAGE)), LONG_ERRORS)


def long_run() -> None:
    section("Two errors in the (15,11) code over GF(16)")
    word, answer = long_word(), names(LONG_MESSAGE)
    same("received word", names(word), "4 1 9 5 6 4 1 7 14 6 4 1 9 5 6")
    N, E = pointwise(F16, LONG_POINTS, word, 11)[0]
    same("point by point, E", names(E), "0 11 0")
    same("point by point, N", names(N), "0 11 0 1 12 1")
    steps = []
    pointwise(F16, LONG_POINTS, word, 11, steps)
    same("point by point, ranks after 10, 11 and 15 points",
         " / ".join(listed(steps[i][4]) for i in (9, 10, 14)), "20 21 / 22 21 / 26 25")
    P, M = newton(F16, LONG_POINTS, word)
    same("interpolating polynomial", names(P), "12 5 6 zero 4 4 1 6 5 11 13 2 zero 2 13")
    rows = euclid(F16, M, P, 15, 11)
    same("Gao, quotients", f"{names(rows[2][0])} / {names(rows[3][0])}", "6 2 / 3 5")
    same("Gao, last remainder", names(rows[-1][1]), "7 3 7 8 4 8")
    same("Gao, last multiplier", names(rows[-1][2]), "7 3 7")
    trace = {}
    blahut(F16, 2, word, 11, 1, trace)
    same("transform V_1, ..., V_15", names(trace["V"]), "13 2 zero 2 13 11 5 6 1 4 4 zero 6 5 12")
    same("register", names(trace["register"]), "0 11 0")
    same("error spectrum E_1, ..., E_17", names(trace["E"]), "13 2 zero 2 13 11 5 6 1 4 4 1 6 5 11 13 2")
    for label, message in (("linear system", by_system(F16, LONG_POINTS, word, 11)),
                           ("point by point", by_points(F16, LONG_POINTS, word, 11)),
                           ("Gao", gao(F16, LONG_POINTS, word, 11)),
                           ("transform", blahut(F16, 2, word, 11))):
        same(f"message by the {label}" if label != "Gao" else "message by Gao", names(message), answer)
    third, trace = corrupt(F16, word, {2: ALPHA[5]}), {}
    result = blahut(F16, 2, third, 11, 1, trace)
    same("a third error at position 2, register", names(trace["register"]), "0 4 7")
    same("its E_1, E_2 and E_16, E_17", f"{names(trace['E'][:2])} / {names(trace['E'][15:])}", "5 11 / 12 2")
    same("answers of the transform, points and Gao",
         " ".join(shown(m) for m in (result, by_points(F16, LONG_POINTS, third, 11), gao(F16, LONG_POINTS, third, 11))),
         "failure failure failure")
    clean, patterns = encode(F16, LONG_POINTS, trim(LONG_MESSAGE)), []
    singles = [{i: ALPHA[i]} for i in range(15)]
    pairs = [{i: ALPHA[(i + j) % 15], j: ALPHA[i * j % 15]} for i, j in combinations(range(15), 2)]
    for errors in singles + pairs:
        bad = corrupt(F16, clean, errors)
        patterns.append(all(m == LONG_MESSAGE for m in (
            by_points(F16, LONG_POINTS, bad, 11), gao(F16, LONG_POINTS, bad, 11), blahut(F16, 2, bad, 11))))
    same("patterns of one or two errors tried, and corrected by all three", f"{len(patterns)} {sum(patterns)}", "120 120")


ROUTES = (("linear system", by_system), ("point by point", by_points), ("Gao", gao))


def costs(F, points, word, k: int, beta: int, with_system: bool = True) -> list:
    """(name, products, inversions) for each decoder, and for reading out a message."""
    out = [(name, *F.spent(lambda: route(F, points, word, k))[1]) for name, route in ROUTES
           if with_system or route is not by_system]
    out.append(("transform", *F.spent(lambda: blahut(F, beta, word, k))[1]))
    out.append(("syndromes", *F.spent(lambda: classical(F, beta, word, k))[1]))
    out.append(("read out", *F.spent(lambda: spectrum(F, beta, word, range(1 - k, 1)))[1]))
    return out


def long_word_256(errors: int) -> list:
    code = encode(F256, F256.exp, [F256.exp[i] for i in range(239)])
    return corrupt(F256, code, {20 * i + 3: F256.exp[i] for i in range(errors)})


def counts() -> None:
    section("Products and inversions")
    clean = encode(F16, LONG_POINTS, trim(LONG_MESSAGE))
    stated = {0: "1984/14 294/5 210/0 196/0 56/0 140/0", 1: "2016/15 408/11 248/2 211/1 74/2 140/0",
              2: "2036/16 440/12 284/3 230/2 97/4 140/0"}
    for errors, cells in (({}, 0), ({7: 1}, 1), (LONG_ERRORS, 2)):
        found = costs(F16, LONG_POINTS, corrupt(F16, clean, errors), 11, 2)
        same(f"(15,11), errors: {cells}. system points Gao transform syndromes read-out",
             " ".join(f"{m}/{i}" for _, m, i in found), stated[cells])
    require("the syndrome decoder finds the codeword", classical(F16, 2, long_word(), 11) == clean)
    word = long_word_256(8)
    message = [F256.exp[i] for i in range(239)]
    require("three decoders correct eight errors", all(
        m == message for m in (by_points(F256, F256.exp, word, 239), gao(F256, F256.exp, word, 239),
                               blahut(F256, 2, word, 239))))
    require("the syndrome decoder agrees", classical(F256, 2, word, 239) == long_word_256(0))
    found = costs(F256, F256.exp, word, 239, 2, with_system=False)
    same("(255,239), errors: 8. points Gao transform syndromes read-out",
         " ".join(f"{m}/{i}" for _, m, i in found), "132363/255 71015/9 66620/8 6348/16 60452/0")


def main() -> None:
    print(f"  {'quantity':<66} {'computed':<16} chapter")
    small_system()
    small_points()
    small_gao()
    small_blahut()
    beyond_the_radius()
    other_points()
    long_run()
    counts()
    print("\nAll chapter 65 numbers reproduced.")


if __name__ == "__main__":
    main()
