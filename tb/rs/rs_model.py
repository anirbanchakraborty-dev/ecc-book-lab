"""Reference model of a Reed-Solomon code and of the decoder's clock-by-clock ports.

The model takes another route than the hardware. The hardware solves the key
equation with the reformulated Berlekamp-Massey algorithm and finds the values
from the high part of the evaluator. This file uses Euclid's algorithm and the
ordinary evaluator with the formal derivative, and then computes the syndromes
of its own answer again, so a word is reported as corrected only when the result
is a codeword at most t symbols from the received word. For the small code there is
a second reference, a table of the syndromes of every pattern of up to t errors.

From "Project: A Reed-Solomon Decoder" in Error Correction Coding.
"""

from itertools import combinations, product


class Code:
    """RS(n, n-2t) over GF(2^m), alpha = x, roots alpha^b .. alpha^(b+2t-1)."""

    def __init__(self, m, poly, n, t, b):
        self.m, self.poly, self.n, self.t, self.b = m, poly, n, t, b
        self.q1 = (1 << m) - 1
        self.exp, self.log = [], [0] * (1 << m)
        v = 1
        for i in range(self.q1):
            self.exp.append(v)
            self.log[v] = i
            v <<= 1
            if v >> m:
                v ^= poly
        self.gen = [1]                              # low coefficient first
        for i in range(2 * t):
            root = self.a(b + i)
            up = [0] + self.gen
            self.gen = [u ^ self.mul(root, g) for u, g in zip(up, self.gen + [0])]

    def a(self, e):
        return self.exp[e % self.q1]

    def mul(self, x, y):
        return self.exp[(self.log[x] + self.log[y]) % self.q1] if x and y else 0

    def div(self, x, y):
        return self.exp[(self.log[x] - self.log[y]) % self.q1] if x else 0

    def value(self, poly, x):
        v = 0
        for c in reversed(poly):
            v = self.mul(v, x) ^ c
        return v

    def encode(self, data):
        """Word as a list indexed by position, from n-2t data symbols, highest first."""
        r = [0] * (2 * self.t)
        for u in data:
            f = u ^ r[-1]
            r = [x ^ self.mul(f, g) for x, g in zip([0] + r[:-1], self.gen)]
        return r + list(reversed(data))

    def syndromes(self, word):
        return [self.value(word, self.a(self.b + i)) for i in range(2 * self.t)]

    def decode(self, word):
        """(corrected word, number of changes), or None when no codeword is near."""
        s = self.syndromes(word)
        if not any(s):
            return list(word), 0
        pattern = self.pattern(s)
        if pattern is None:
            return None
        out = list(word)
        for i, y in pattern.items():
            out[i] ^= y
        return (out, len(pattern)) if not any(self.syndromes(out)) else None

    def pattern(self, s):
        """Euclid's algorithm on x^2t and S(x), then roots and Forney's formula."""
        t = self.t
        r0, r1 = [0] * (2 * t) + [1], trim(s)
        v0, v1 = [], [1]
        while len(r1) - 1 >= t:
            q, r = self.divmod(r0, r1)
            r0, r1 = r1, r
            v0, v1 = v1, add(v0, self.pmul(q, v1))
        loc, ev = trim(v1), trim(r1)
        deriv = [c if i % 2 else 0 for i, c in enumerate(loc)][1:]
        found = {}
        for i in range(self.n):
            x = self.a(-i)
            if self.value(loc, x) == 0:
                d = self.value(deriv, x)
                if d == 0:
                    return None
                y = self.mul(self.a(i * (1 - self.b)), self.div(self.value(ev, x), d))
                if y == 0:
                    return None
                found[i] = y
        return found if len(found) == len(loc) - 1 and len(found) <= t else None

    def pmul(self, p, q):
        out = [0] * max(len(p) + len(q) - 1, 0)
        for i, x in enumerate(p):
            for j, y in enumerate(q):
                out[i + j] ^= self.mul(x, y)
        return out

    def divmod(self, p, d):
        p, q = list(p), [0] * max(len(p) - len(d) + 1, 1)
        while len(p) >= len(d):
            c, s = self.div(p[-1], d[-1]), len(p) - len(d)
            q[s] = c
            p = trim([x ^ (self.mul(c, d[i - s]) if s <= i else 0) for i, x in enumerate(p)])
            if not p:
                break
        return q, p

    def table(self):
        """Syndromes of every pattern of up to t errors, found by trying them all."""
        out = {}
        for w in range(self.t + 1):
            for places in combinations(range(self.n), w):
                for values in product(range(1, self.q1 + 1), repeat=w):
                    word = [0] * self.n
                    for i, y in zip(places, values):
                        word[i] = y
                    out[tuple(self.syndromes(word))] = dict(zip(places, values))
        return out


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def add(p, q):
    n = max(len(p), len(q))
    p, q = p + [0] * (n - len(p)), q + [0] * (n - len(q))
    return [x ^ y for x, y in zip(p, q)]


def solver_clocks(t, p):
    return 2 * t * -(-(3 * t + 1) // p)


class Stream:
    """The input of the decoder in every clock, and the output it must give."""

    def __init__(self, code, p):
        self.code = code
        self.wait = code.n + solver_clocks(code.t, p) + 4   # last symbol in to first out
        self.inp = []                      # (rst, valid, first, last, data)
        self.out = {}                      # clock -> (first, last, ok, count, data)
        self.words = self.fixed = self.refused = 0

    def idle(self, clocks=1, rng=None):
        for _ in range(clocks):
            self.inp.append((0, 0, rng.getrandbits(1), rng.getrandbits(1),
                             rng.getrandbits(self.code.m)) if rng else (0, 0, 0, 0, 0))

    def reset(self, rng):
        """One clock of reset with a symbol on the input, which is lost too."""
        now = len(self.inp)
        self.inp.append((1, 1, 1, 0, rng.getrandbits(self.code.m)))
        self.out = {c: v for c, v in self.out.items() if c <= now}

    def symbols(self, symbols, rng=None, gap=0.0, first=True, last=True):
        for i, u in enumerate(symbols):
            while gap and rng.random() < gap:
                self.idle(1, rng)
            self.inp.append((0, 1, int(first and i == 0),
                             int(last and i == len(symbols) - 1), u))

    def word(self, received, answer, rng=None, gap=0.0):
        """A whole word. answer is (corrected word, changes) or None."""
        n = self.code.n
        self.symbols(list(reversed(received)), rng, gap)
        start = len(self.inp) - 1 + self.wait
        ok = answer is not None
        sent, count = answer if ok else (received, 0)
        for i in range(n):
            self.out[start + i] = (int(i == 0), int(i == n - 1), int(ok), count, sent[n - 1 - i])
        self.words += 1
        self.fixed += ok
        self.refused += not ok

    def lines(self):
        self.idle(self.wait + self.code.n + 4)
        for c, (rst, v, f, l, d) in enumerate(self.inp):
            x = rst << 31 | v << 30 | f << 29 | l << 28 | d << 20
            if c in self.out:
                f, l, ok, count, d = self.out[c]
                x |= 1 << 19 | f << 18 | l << 17 | ok << 16 | count << 8 | d
            yield f"{x:08x}\n"
