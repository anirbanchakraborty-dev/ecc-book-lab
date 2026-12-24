"""Reproduce the numbers in chapter 66 of Error Correction Coding, "Reed-Solomon Encoder
and Syndrome Architectures".

The script steps the registers of the chapter clock by clock: the serial encoder, the
encoder that takes p symbols a clock, the encoder that works from values, and the
syndrome cells. It then counts the XOR gates of the constant multipliers from their
binary matrices.

Elements of GF(16) are printed as exponents of alpha, with "zero" for the element 0.
Register contents and polynomials are listed with the constant term first.

The gate count follows these rules, with no exception. A constant multiplier is a
binary matrix, and a row with w ones costs w - 1 two-input XOR gates. Each row is
counted alone, so a gate that two rows could share is counted twice. The constants 0
and 1 cost nothing. An adder of two symbols of m bits costs m gates, and it stays in the
count even where one of its inputs comes from the constant 0. Registers, wires, switches and control are not
counted. A product that two places of the serial encoder use is counted once where the
label says "distinct" and at every place otherwise. A sum of s signals has
ceil(log2 s) levels.

Needs Python 3.10 or later and nothing beyond the standard library. Run it from the
repository root:

    python3 python/ch66_rs_encoder_and_syndrome_architectures.py

Each check prints the value computed here beside the value the chapter states, and the
program stops with exit status 1 at the first pair that disagrees.
"""

from ch60_syndromes_and_the_key_equation import require, same, section


class Field:
    """GF(2^m) with alpha a root of the given polynomial."""

    def __init__(self, m: int, poly: int):
        self.m, self.n = m, (1 << m) - 1
        self.exp, self.log, x = [], {}, 1
        for i in range(self.n):
            self.exp.append(x)
            self.log[x] = i
            x <<= 1
            if x >> m:
                x ^= poly
        self.table = {}

    def a(self, i: int) -> int:
        return self.exp[i % self.n]

    def mul(self, x: int, y: int) -> int:
        return self.exp[(self.log[x] + self.log[y]) % self.n] if x and y else 0

    def inv(self, x: int) -> int:
        return self.a(-self.log[x])

    def ones(self, c: int) -> list:
        """The number of ones in each row of the matrix of multiplication by c."""
        if c not in self.table:
            columns = [self.mul(c, 1 << i) for i in range(self.m)]
            self.table[c] = [sum(v >> b & 1 for v in columns) for b in range(self.m)]
        return self.table[c]

    def cost(self, c: int) -> int:
        return sum(w - 1 for w in self.ones(c)) if c else 0


F16 = Field(4, 0b10011)
F256 = Field(8, 0b110000111)
F1024 = Field(10, 0b10000001001)

R = 4
ZEROS = [F16.a(j) for j in range(1, 5)]
MESSAGE = [1, F16.a(2), F16.a(5)]
RECEIVED = [1, F16.a(1), F16.a(5), F16.a(1), F16.a(9), F16.a(2), F16.a(3)]
WIDTHS = (1, 2, 4, 8, 16, 32)


def names(field: Field, values) -> str:
    return " ".join("zero" if v == 0 else str(field.log[v]) for v in values)


def listed(values) -> str:
    return " ".join(str(v) for v in values)


def levels(signals: int) -> int:
    return (signals - 1).bit_length()


def generator(field: Field, zeros) -> list:
    g = [1]
    for z in zeros:
        g = [a ^ field.mul(b, z) for a, b in zip([0] + g, g + [0])]
    return g


def at(field: Field, poly, z: int) -> int:
    v = 0
    for c in reversed(poly):
        v = field.mul(v, z) ^ c
    return v


def clock(field: Field, g: list, s: list, m: int) -> tuple:
    """One clock of the serial encoder: the feedback symbol and the new contents."""
    f = m ^ s[-1]
    return f, [(s[i - 1] if i else 0) ^ field.mul(f, g[i]) for i in range(len(s))]


def encode(field: Field, g: list, symbols) -> list:
    s, rows = [0] * (len(g) - 1), []
    for m in symbols:
        f, s = clock(field, g, s, m)
        rows.append((f, s))
    return rows


def columns(field: Field, g: list, p: int) -> list:
    """x^r, x^(r+1), ..., x^(r+p-1) reduced modulo g."""
    out, c = [], g[:-1]
    for _ in range(p):
        out.append(c)
        c = clock(field, g, c, 0)[1]
    return out


def wide_clock(field: Field, cols: list, s: list, word) -> tuple:
    """One clock with p symbols, the first to arrive at the head of the list."""
    p, r = len(cols), len(s)
    f = []
    for i in range(p):
        k = i + r - p
        f.append(word[p - 1 - i] ^ (s[k] if k >= 0 else 0))
    new = [s[i - p] if i >= p else 0 for i in range(r)]
    for i in range(p):
        new = [a ^ field.mul(f[i], c) for a, c in zip(new, cols[i])]
    return f, new


def words(symbols, p: int) -> list:
    """The symbols in words of p, with zeros in front of an incomplete first word."""
    full = [0] * (-len(symbols) % p) + list(symbols)
    return [full[i:i + p] for i in range(0, len(full), p)]


def wide_encode(field: Field, g: list, symbols, p: int) -> list:
    cols, s, rows = columns(field, g, p), [0] * (len(g) - 1), []
    for w in words(symbols, p):
        f, s = wide_clock(field, cols, s, w)
        rows.append((f, s))
    return rows


def lagrange(field: Field, zeros) -> list:
    """The polynomials L_j of degree below r with L_j = 1 at zero j and 0 at the others."""
    g, r, out = generator(field, zeros), len(zeros), []
    for z in zeros:
        q, c = [0] * r, 0
        for i in range(r, 0, -1):
            c = field.mul(c, z) ^ g[i]
            q[i - 1] = c
        k = field.inv(at(field, q, z))
        out.append([field.mul(k, v) for v in q])
    return out


def cells(field: Field, zeros, symbols, p: int = 1) -> list:
    """The contents of the syndrome cells after each word of p symbols."""
    s, rows = [0] * len(zeros), []
    for w in words(symbols, p):
        new = []
        for v, z in zip(s, zeros):
            t, power = 0, 1
            for y in reversed(w):
                t ^= field.mul(y, power)
                power = field.mul(power, z)
            new.append(field.mul(v, power) ^ t)
        s = new
        rows.append(s)
    return rows


def from_values(field: Field, basis: list, values) -> list:
    out = [0] * len(values)
    for v, poly in zip(values, basis):
        out = [a ^ field.mul(v, c) for a, c in zip(out, poly)]
    return out


def distinct_cost(field: Field, g: list) -> int:
    return sum(field.cost(c) for c in set(g[:-1]))


def palindrome(g: list) -> bool:
    return g == g[::-1]


# The Ethernet code with 30 check symbols at p symbols per clock ------------------------------------

def link_costs(r: int = 30) -> dict:
    field = F1024
    m = field.m
    zeros = [field.a(j) for j in range(r)]
    g = generator(field, zeros)
    basis = lagrange(field, zeros)
    matrix = sum(field.cost(c) for poly in basis for c in poly)
    out = {"matrix": matrix, "matrix adders": r * (r - 1) * m,
           "matrix shifted": sum(field.cost(field.mul(field.a(j * r), c)) for j, poly in enumerate(basis) for c in poly)}
    for p in WIDTHS:
        cols = columns(field, g, p)
        q = min(p, r)
        products = sum(field.cost(c) for col in cols for c in col)
        signals = max(sum(field.ones(col[i])[b] if col[i] else 0 for col in cols) + (i >= p)
                      for i in range(r) for b in range(m))
        again = sum(field.cost(c) for col in cols[p - q:] for c in col)
        alone = max(sum(field.ones(col[i])[b] if col[i] else 0 for col in cols[p - q:]) + (i >= p)
                    for i in range(r) for b in range(m))
        flat = sum(field.cost(field.a(j * i)) for j in range(r) for i in range(1, p + 1)) + r * p * m
        heaviest = max(max(field.ones(field.a(j * p))) for j in range(r))
        single = max(max(field.ones(z)) for z in zeros)
        out[p] = {
            "direct": products + r * p * m, "direct levels": 1 + levels(signals),
            "split": products + again + m * (r * (p - 1) + r * q + max(r - p, 0)), "split levels": levels(alone + 1),
            "flat": flat, "flat levels": levels(heaviest + 1),
            "chain": p * sum(field.cost(z) for z in zeros) + r * p * m, "chain levels": p * levels(single + 1),
            "values": flat + matrix + r * (r - 1) * m,
        }
    return out


# The checks ----------------------------------------------------------------------------------------

def check_serial() -> None:
    section("The serial encoder over GF(16)")
    g = generator(F16, ZEROS)
    same("g(x), constant term first", names(F16, g), "10 3 6 13 0")
    rows = encode(F16, g, MESSAGE)
    same("feedback symbols", names(F16, [f for f, _ in rows]), "0 14 8")
    for (_, s), stated in zip(rows, ("10 3 6 13", "9 4 11 4", "3 2 9 1")):
        same("register after the next symbol", names(F16, s), stated)
    word = MESSAGE + rows[-1][1][::-1]
    same("codeword in the order sent", names(F16, word), "0 2 5 1 9 2 3")
    same("its values at the four zeros", names(F16, [at(F16, word[::-1], z) for z in ZEROS]), "zero zero zero zero")
    same("XOR gates of the products by g0 g1 g2 g3", listed(F16.cost(c) for c in g[:4]), "9 3 5 3")
    same("XOR gates of the four products and four adders", sum(F16.cost(c) for c in g[:4]) + 16, 36)


def check_palindromes() -> None:
    section("The first exponent of the generator")
    stated = ("6 0 4 12 0", "10 3 6 13 0", "14 6 8 14 0", "3 9 10 0 0", "7 12 12 1 0", "11 0 14 2 0", "0 3 1 3 0",
              "4 6 3 4 0", "8 9 5 5 0", "12 12 7 6 0", "1 0 9 7 0", "5 3 11 8 0", "9 6 13 9 0", "13 9 0 10 0", "2 12 2 11 0")
    costs = (16, 20, 12, 20, 13, 11, 4, 13, 19, 17, 15, 22, 16, 20, 16)
    for b in range(15):
        g = generator(F16, [F16.a(b + i) for i in range(4)])
        same(f"b = {b}, g(x)", names(F16, g), stated[b])
        same(f"b = {b}, XOR gates of the distinct products", distinct_cost(F16, g), costs[b])
    good = all(palindrome(generator(F16, [F16.a(b + i) for i in range(r)])) == ((2 * b + r - 1) % 15 == 0)
               for r in range(1, 15) for b in range(15))
    require("n = 15: g is its own reversal exactly when 15 divides 2b + r - 1", good)
    for r, b, few, many, cost, plain, second in ((32, 112, 15, 30, 316, 690, 599), (16, 120, 8, 15, 213, 346, 281)):
        gs = [generator(F256, [F256.a(11 * (c + i)) for i in range(r)]) for c in range(255)]
        same(f"CCSDS field, r = {r}: first exponents with a palindrome", listed(c for c in range(255) if palindrome(gs[c])), b)
        same(f"r = {r}, b = {b}: distinct constants other than 1", len(set(gs[b]) - {1}), few)
        same(f"r = {r}, b = 1: distinct constants other than 1", len(set(gs[1]) - {1}), many)
        same(f"r = {r}, b = {b}: XOR gates of the distinct products", distinct_cost(F256, gs[b]), cost)
        same(f"r = {r}, b = 1: XOR gates of the distinct products", distinct_cost(F256, gs[1]), plain)
        same(f"r = {r}: the smallest count for any other b", min(distinct_cost(F256, gs[c]) for c in range(255) if c != b), second)


def check_wide() -> None:
    section("Two symbols per clock")
    g = generator(F16, ZEROS)
    cols = columns(F16, g, 2)
    same("x^4 modulo g", names(F16, cols[0]), "10 3 6 13")
    same("x^5 modulo g", names(F16, cols[1]), "8 8 7 1")
    rows = wide_encode(F16, g, MESSAGE, 2)
    same("f0 and f1 at the first clock", names(F16, rows[0][0]), "0 zero")
    same("register after the first clock", names(F16, rows[0][1]), "10 3 6 13")
    same("f0 and f1 at the second clock", names(F16, rows[1][0]), "9 14")
    same("register after the second clock", names(F16, rows[1][1]), "3 2 9 1")
    same("XOR gates of the eight products", sum(F16.cost(c) for col in cols for c in col), 39)
    same("XOR gates with the adders", sum(F16.cost(c) for col in cols for c in col) + 32, 71)


def check_values() -> None:
    section("The check symbols from values")
    basis = lagrange(F16, ZEROS)
    for poly, stated in zip(basis, ("10 1 13 1", "2 5 8 9", "0 9 1 8", "4 11 9 13")):
        same("next L_j(x)", names(F16, poly), stated)
    rows = cells(F16, ZEROS, MESSAGE + [0] * 4)
    same("cells after the three message symbols", names(F16, rows[2]), "9 5 6 12")
    same("cells after four zeros more", names(F16, rows[6]), "13 13 3 13")
    same("check symbols c0 to c3", names(F16, from_values(F16, basis, rows[6])), "3 2 9 1")
    g = generator(F16, ZEROS)
    good = True
    for place in range(11):
        for bit in range(4):
            message = [0] * 11
            message[place] = 1 << bit
            want = encode(F16, g, message)[-1][1]
            good &= all(wide_encode(F16, g, message, p)[-1][1] == want for p in range(2, 7))
            good &= from_values(F16, basis, cells(F16, ZEROS, message + [0] * 4, 3)[-1]) == want
    require("three encoders agree on the 44 one-bit messages of length 11", good)


def check_syndromes() -> None:
    section("The syndrome cells")
    stated = ("0 0 0 0", "zero 5 9 0", "5 13 14 8", "11 4 5 13", "8 5 12 11", "11 12 8 8", "10 0 5 10")
    for y, s, want in zip(RECEIVED, cells(F16, ZEROS, RECEIVED), stated):
        same(f"cells after the symbol {names(F16, [y])}", names(F16, s), want)
    same("5 + 5k modulo 15 for k = 1 to 4", listed((5 + 5 * k) % 15 for k in range(1, 5)), "10 0 5 10")
    for s, want in zip(cells(F16, ZEROS, RECEIVED, 2), ("0 0 0 0", "5 13 14 8", "8 5 12 11", "10 0 5 10")):
        same("cells after the next word of two", names(F16, s), want)
    g = generator(F16, ZEROS)
    again = encode(F16, g, RECEIVED[:3])[-1][1]
    same("check symbols computed again, c0 to c3", names(F16, again), "8 14 8 11")
    rest = [a ^ b for a, b in zip(again, RECEIVED[:2:-1])]
    same("sum with the received check symbols", names(F16, rest), "13 13 12 6")
    same("its values at the four zeros", names(F16, [at(F16, rest, z) for z in ZEROS]), "10 0 5 10")
    whole = encode(F16, g, RECEIVED)[-1][1]
    same("register after all seven symbols", names(F16, whole), "3 14 4 3")
    same("its values at the four zeros", names(F16, [at(F16, whole, z) for z in ZEROS]), "14 8 2 11")


def check_link() -> None:
    section("The Ethernet codes")
    g14 = generator(F1024, [F1024.a(j) for j in range(14)])
    checks = encode(F1024, g14, range(1023, 509, -1))[-1][1][::-1]
    same("RS(528,514), published example", listed(checks), "451 952 674 140 539 287 460 438 559 883 542 885 930 191")
    c = link_costs()
    same("products of the matrix L", c["matrix"], 35584)
    same("adders of the matrix L", c["matrix adders"], 8700)
    same("matrix L with its adders", c["matrix"] + c["matrix adders"], 44284)
    same("products with the powers of the zeros inside", c["matrix shifted"], 35370)
    table = {
        "direct": (1460, 2968, 5944, 11636, 23868, 48508), "direct levels": (5, 6, 6, 7, 8, 9),
        "split": (2910, 5916, 11848, 23192, 47576, 93748), "split levels": (4, 5, 5, 6, 7, 8),
        "values": (45028, 46080, 48406, 53636, 64580, 87473),
        "flat": (744, 1796, 4122, 9352, 20296, 43189), "flat levels": (3, 4, 4, 4, 4, 4),
        "chain": (744, 1488, 2976, 5952, 11904, 23808), "chain levels": (3, 6, 12, 24, 48, 96),
    }
    for name, stated in table.items():
        for p, want in zip(WIDTHS, stated):
            same(f"RS(544,514), {p} symbols per clock, {name}", c[p][name], want)
    g0 = generator(F1024, [F1024.a(j) for j in range(30)])
    g497 = generator(F1024, [F1024.a(497 + j) for j in range(30)])
    same("distinct products at b = 0", distinct_cost(F1024, g0), 1125)
    same("distinct products at b = 497", distinct_cost(F1024, g497), 566)
    require("the generator at b = 497 is its own reversal", palindrome(g497))
    section("The link at 425 Gb/s")
    same("clock in kHz with 64 symbols of 10 bits", 425 * 10**6 // 640, 664062)
    same("remainder of that division", 425 * 10**6 % 640, 320)
    same("words of 32 symbols in 544", 544 // 32, 17)
    same("message symbols in the last word", 514 % 32, 2)
    same("picoseconds for 17 clocks", 17 * 640 * 1000 // 425, 25600)
    same("syndrome cells' constant multipliers, two codewords", 2 * 30 * 32, 1920)
    same("syndrome XOR gates, two codewords", 2 * c[32]["flat"], 86378)
    same("direct encoder XOR gates, two codewords", 2 * c[32]["direct"], 97016)
    same("value encoder XOR gates, two codewords", 2 * c[32]["values"], 174946)
    same("two-input OR gates that test 300 bits", 30 * 10 - 1, 299)
    same("levels of those OR gates", levels(300), 9)


def main() -> None:
    check_serial()
    check_palindromes()
    check_wide()
    check_values()
    check_syndromes()
    check_link()
    print("\nAll chapter 66 numbers reproduced.")


if __name__ == "__main__":
    main()
