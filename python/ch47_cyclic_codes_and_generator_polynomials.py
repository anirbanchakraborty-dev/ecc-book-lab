"""Reproduce every number in chapter 47 of Error Correction Coding, "Cyclic Codes and Generator Polynomials".

Needs Python 3.10 or later and nothing beyond the standard library:

    python3 python/ch47_cyclic_codes_and_generator_polynomials.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees. All
the arithmetic is on whole numbers, so every comparison is exact.

A binary word of length n and a polynomial over GF(2) of degree below n are the
same whole number: bit i is the coefficient of x^i, so the leftmost printed bit
is the coefficient of x^(n-1). Addition is XOR and multiplication is the
carry-less product. A polynomial over GF(3) is a list of digits, lowest degree
first, and is printed highest degree first like the binary words.

The checks enumerate. Every minimum distance comes from listing all the words of
the code, every statement that a code is or is not closed under rotation comes
from rotating all of its words, and the 30 binary (7,4) Hamming codes come from
applying all 5,040 orders of the seven coordinates to one of them.

The module also holds the tables that ch47_charts.py draws, so the charts and
this check share one source.
"""

import sys
from itertools import permutations, product


def same(label: str, computed, stated) -> None:
    print(f"  {label:<62} {str(computed):<16} {stated}")
    if str(computed) != str(stated):
        print(f"MISMATCH in '{label}': computed {computed}, the chapter states {stated}")
        sys.exit(1)


def require(label: str, condition: bool) -> None:
    print(f"  {label:<62} {'holds' if condition else 'FAILS'}")
    if not condition:
        print(f"MISMATCH: '{label}' does not hold")
        sys.exit(1)


def section(name: str) -> None:
    print(f"\n{name}")


# Binary polynomials and words ---------------------------------------------------------------------

def degree(a: int) -> int:
    return a.bit_length() - 1


def clmul(a: int, b: int) -> int:
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def divmod2(a: int, g: int) -> tuple:
    """Quotient and remainder of a by g over GF(2)."""
    q = 0
    while a and degree(a) >= degree(g):
        s = degree(a) - degree(g)
        q ^= 1 << s
        a ^= g << s
    return q, a


def rem(a: int, g: int) -> int:
    return divmod2(a, g)[1]


def gcd2(a: int, b: int) -> int:
    while b:
        a, b = b, rem(a, b)
    return a


def bits(a: int, width: int) -> str:
    return format(a, f"0{width}b")


def poly(a: int) -> str:
    """A binary polynomial as its bits, highest degree first."""
    return format(a, "b")


def joined(values) -> str:
    return " ".join(str(v) for v in values)


def weight(a: int) -> int:
    return bin(a).count("1")


def rotate(c: int, n: int, j: int = 1) -> int:
    """The word moved j places to the left, the bits that fall off returning on the right."""
    for _ in range(j):
        c = ((c << 1) & ((1 << n) - 1)) | (c >> (n - 1))
    return c


def reverse(a: int, width: int) -> int:
    return int(bits(a, width)[::-1], 2)


def span(rows: list) -> list:
    out = [0]
    for b in rows:
        out += [w ^ b for w in out]
    return sorted(set(out))


def shifts(g: int, n: int) -> list:
    """The rows x^(k-1) g(x), ..., x g(x), g(x)."""
    return [g << i for i in range(n - degree(g) - 1, -1, -1)]


def multiples(g: int, n: int) -> list:
    """Every multiple of g of degree below n."""
    return span(shifts(g, n))


def is_cyclic(words, n: int) -> bool:
    s = set(words)
    return all(rotate(w, n) in s for w in s)


def min_weight(words) -> int:
    return min((weight(w) for w in words if w), default=0)


def weight_counts(words, n: int) -> str:
    """The number of words of each weight that occurs, as weight:count."""
    counts = [0] * (n + 1)
    for w in words:
        counts[weight(w)] += 1
    return joined(f"{i}:{c}" for i, c in enumerate(counts) if c)


def is_irreducible(p: int) -> bool:
    return all(rem(p, d) for d in range(2, 1 << (degree(p) // 2 + 1)))


def factors(n: int) -> list:
    """The irreducible factors of x^n + 1 over GF(2) with repetition, smallest first."""
    f, out, d = (1 << n) | 1, [], 2
    while degree(f) > 0:
        if 2 * degree(d) > degree(f):
            out.append(f)
            break
        q, r = divmod2(f, d)
        if r == 0:
            out.append(d)
            f = q
        else:
            d += 1
    return out


def divisors(fs: list) -> list:
    out = {1}
    for f in fs:
        out |= {clmul(d, f) for d in out}
    return sorted(out)


def order_of_x(p: int) -> int:
    a, e = rem(2, p), 1
    while a != 1:
        a, e = rem(a << 1, p), e + 1
    return e


def check_poly(g: int, n: int) -> int:
    q, r = divmod2((1 << n) | 1, g)
    if r:
        raise SystemExit("not a divisor of x^n + 1")
    return q


def reciprocal(a: int) -> int:
    return reverse(a, degree(a) + 1)


def systematic(m: int, g: int) -> int:
    r = degree(g)
    return (m << r) ^ rem(m << r, g)


# Ternary polynomials --------------------------------------------------------------------------------

def mul3(a: list, b: list) -> list:
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] = (out[i + j] + x * y) % 3
    return out


def rem3(a: list, g: list) -> list:
    """The remainder of a by a monic g over GF(3), padded to deg g digits."""
    a, r = list(a), len(g) - 1
    for i in range(len(a) - 1, r - 1, -1):
        c = a[i]
        for j, y in enumerate(g):
            a[i - r + j] = (a[i - r + j] - c * y) % 3
    return (a + [0] * r)[:r]


def digits(a: list) -> str:
    return "".join(str(v) for v in reversed(a))


def multiples3(g: list, n: int) -> list:
    k = n - len(g) + 1
    out = []
    for m in product(range(3), repeat=k):
        c = mul3(list(m), g) if k else []
        out.append(tuple((c + [0] * n)[:n]))
    return out


# What the charts draw ---------------------------------------------------------------------------------

G7 = 0b1011
SEVEN = [0b1, 0b11, 0b1011, 0b1101, 0b11101, 0b10111, 0b1111111, 0b10000001]


def chart_orbits() -> list:
    """The words of the (7,4) code of 1011 grouped into the rows that rotation runs through."""
    left, out = set(multiples(G7, 7)), []
    for start in (0, G7, 0b0011101, 0b1111111):
        orbit = [rotate(start, 7, j) for j in range(7)]
        if not set(orbit) <= left:
            raise SystemExit("an orbit left the code")
        out.append(sorted(set(orbit), key=orbit.index))
        left -= set(orbit)
    if left:
        raise SystemExit("words left over")
    return out


def chart_seven() -> list:
    """Generator, dimension and minimum distance of each cyclic code of length 7."""
    return [(g, 7 - degree(g), min_weight(multiples(g, 7)) if degree(g) < 7 else 0) for g in SEVEN]


def chart_fifteen() -> list:
    """Dimension and minimum distance of the 31 cyclic codes of length 15 with a nonzero word."""
    return [(15 - degree(g), min_weight(multiples(g, 15))) for g in divisors(factors(15)) if degree(g) < 15]


def linear_codes_rows() -> list:
    """The generator matrix of the (7,4) Hamming code in the chapter Linear Codes."""
    return [0b1000110, 0b0100011, 0b0010101, 0b0001111]


# The checks -------------------------------------------------------------------------------------------

def check_opening() -> None:
    section("Opening")
    code = multiples(G7, 7)
    same("words of the code", len(code), 16)
    require("every rotation of every word is a word", is_cyclic(code, 7))
    same("rotations of 0001011", joined(bits(rotate(G7, 7, j), 7) for j in range(7)),
         "0001011 0010110 0101100 1011000 0110001 1100010 1000101")
    same("sizes of the groups that rotation runs through", joined(len(o) for o in chart_orbits()), "1 7 7 1")
    same("first word of the weight-4 group", bits(chart_orbits()[2][0], 7), "0011101")
    same("words of each weight", weight_counts(code, 7), "0:1 3:7 4:7 7:1")
    same("bits in the block P of a (127,120) code", 120 * 7, 840)
    same("bits in the coefficients of a degree-7 generator", 8, 8)
    require("x^7 + x + 1 divides x^127 + 1", rem((1 << 127) | 1, 0b10000011) == 0)
    same("order of x modulo x^7 + x + 1", order_of_x(0b10000011), 127)


def check_shift() -> None:
    section("A shift is multiplication by x")
    c = 0b1000101
    same("x c(x) for c = 1000101, before reduction", poly(c << 1), "10001010")
    same("reduced modulo x^7 + 1", bits(rem(c << 1, 0b10000001), 7), "0001011")
    same("rotated one place left", bits(rotate(c, 7), 7), "0001011")
    require("x^j c(x) mod x^7 + 1 is c rotated j places, all 128 words",
            all(rem(w << j, 0b10000001) == rotate(w, 7, j) for w in range(128) for j in range(7)))
    a = [2, 1, 0, 2]
    same("ternary 2012 times x modulo x^4 - 1", digits(rem3([0] + a, [2, 0, 0, 0, 1])), "0122")
    require("{000, 110} is not cyclic", not is_cyclic([0, 0b110], 3))
    same("110 rotated", bits(rotate(0b110, 3), 3), "101")


def check_ideals() -> None:
    section("Cyclic codes are ideals")
    subspaces = {tuple(span(list(rows))) for rows in product(range(8), repeat=3)}
    same("subspaces of the words of length 3", len(subspaces), 16)
    cyc = sorted((s for s in subspaces if is_cyclic(s, 3)), key=len, reverse=True)
    same("of which cyclic", len(cyc), 4)
    same("their sizes", joined(len(s) for s in cyc), "8 4 2 1")
    same("the cyclic code with four words", joined(bits(w, 3) for w in cyc[1]), "000 011 101 110")
    same("the cyclic code with two words", joined(bits(w, 3) for w in cyc[2]), "000 111")
    same("divisors of x^3 + 1", joined(poly(d) for d in divisors(factors(3))), "1 11 111 1001")
    require("they are the multiples of the divisors",
            sorted(cyc) == sorted(tuple(multiples(d, 3)) if d != 9 else (0,) for d in divisors(factors(3))))


def check_generator() -> None:
    section("The generator polynomial")
    same("factors of x^7 + 1", joined(poly(f) for f in factors(7)), "11 1011 1101")
    divs = divisors(factors(7))
    same("divisors of x^7 + 1", len(divs), 8)
    require("they are the eight in the table", sorted(SEVEN) == divs)
    stated = {0b1: "7 128 1", 0b11: "6 64 2", 0b1011: "4 16 3", 0b1101: "4 16 3", 0b11101: "3 8 4",
              0b10111: "3 8 4", 0b1111111: "1 2 7", 0b10000001: "0 1 0"}
    for g, k, d in chart_seven():
        words = multiples(g, 7) if degree(g) < 7 else [0]
        same(f"k, words, d for {poly(g)}", joined([k, len(words), d]), stated[g])
        require(f"{poly(g)} gives a cyclic code", is_cyclic(words, 7))
    same("remainder of x^7 + 1 by x^2 + x + 1", poly(rem(0b10000001, 0b111)), "11")
    bad = multiples(0b111, 7)
    same("multiples of 111 of degree below 7", len(bad), 32)
    require("they are not closed under rotation", not is_cyclic(bad, 7))
    same("1110000 rotated", bits(rotate(0b1110000, 7), 7), "1100001")
    same("its remainder by 111", poly(rem(0b1100001, 0b111)), "11")
    same("gcd of 111 and x^7 + 1", poly(gcd2(0b111, 0b10000001)), "1")
    fifteen = chart_fifteen()
    same("factors of x^15 + 1", joined(poly(f) for f in factors(15)), "11 111 10011 11001 11111")
    same("cyclic codes of length 15, the zero code included", len(fifteen) + 1, 32)
    best = {}
    for k, d in fifteen:
        best[k] = max(best.get(k, 0), d)
    same("dimensions that occur", joined(sorted(best)), "1 2 3 4 5 6 7 8 9 10 11 12 13 14 15")
    same("largest distance, k = 1 to 15", joined(best[k] for k in range(1, 16)),
         "15 10 5 8 7 6 5 4 4 4 3 2 2 2 1")
    same("smallest distance at k = 11", min(d for k, d in fifteen if k == 11), 2)
    same("distances of the codes with k = 11", joined(sorted(d for k, d in fifteen if k == 11)), "2 3 3")


def check_matrix() -> None:
    section("The generator matrix")
    same("rows of G for 1011", joined(bits(r, 7) for r in shifts(G7, 7)), "1011000 0101100 0010110 0001011")
    same("m(x) g(x) for the message 1101", bits(clmul(0b1101, G7), 7), "1111111")
    same("m(x) g(x) for the message 1010", bits(clmul(0b1010, G7), 7), "1001110")
    same("m(x) g(x) for the message 1111", bits(clmul(0b1111, G7), 7), "1101001")


def check_parity() -> None:
    section("The parity-check polynomial")
    h = check_poly(G7, 7)
    same("h for g = 1011", poly(h), "10111")
    same("its reciprocal", poly(reciprocal(h)), "11101")
    same("(x + 1)(x^3 + x^2 + 1)", poly(clmul(0b11, 0b1101)), "10111")
    same("(x + 1)(x^3 + x + 1)", poly(clmul(0b11, 0b1011)), "11101")
    hrows = shifts(reciprocal(h), 7)
    same("rows of H", joined(bits(r, 7) for r in hrows), "1110100 0111010 0011101")
    code, dual = multiples(G7, 7), span(hrows)
    require("every row of G meets every row of H evenly",
            all(weight(a & b) % 2 == 0 for a in shifts(G7, 7) for b in hrows))
    require("H gives exactly the words orthogonal to the code",
            dual == [w for w in range(128) if all(weight(w & c) % 2 == 0 for c in code)])
    require("the dual lies inside the code", set(dual) <= set(code))
    same("weights of the dual", weight_counts(dual, 7), "0:1 4:7")
    x7 = 0b10000001
    require("c(x) h(x) = 0 modulo x^7 + 1 exactly for the 16 words",
            [w for w in range(128) if rem(clmul(w, h), x7) == 0] == code)
    same("c(x) h(x) for c = 1101001", poly(clmul(0b1101001, h)), "11110001111")
    same("reduced modulo x^7 + 1", poly(rem(clmul(0b1101001, h), x7)), "0")
    same("with the bit of x^4 flipped, 1111001", bits(rem(clmul(0b1111001, h), x7), 7), "1110010")
    same("x^4 h(x) modulo x^7 + 1", bits(rem(h << 4, x7), 7), "1110010")
    for g, want in ((0b1, "10000001"), (0b11, "1111111"), (0b1011, "11101"), (0b1101, "10111"),
                    (0b11101, "1011"), (0b10111, "1101"), (0b1111111, "11"), (0b10000001, "1")):
        dg = reciprocal(check_poly(g, 7))
        same(f"generator of the dual for {poly(g)}", poly(dg), want)
        words = multiples(g, 7) if degree(g) < 7 else [0]
        dwords = multiples(dg, 7) if degree(dg) < 7 else [0]
        require(f"checked against all 128 words for {poly(g)}",
                dwords == [w for w in range(128) if all(weight(w & c) % 2 == 0 for c in words)])


def check_systematic() -> None:
    section("Systematic encoding by division")
    same("x^3, x^4, x^5, x^6 modulo 1011", joined(bits(rem(1 << i, G7), 3) for i in range(3, 7)), "011 110 111 101")
    q, r = divmod2(0b1101000, G7)
    same("1101000 divided by 1011, quotient", poly(q), "1111")
    same("and remainder", bits(r, 3), "001")
    a, seen = 0b1101000, []
    while a and degree(a) >= 3:
        a ^= G7 << (degree(a) - 3)
        seen.append(bits(a, 7))
    same("the dividend after each subtraction", joined(seen), "0110000 0011100 0001010 0000001")
    same("the codeword for 1101", bits(systematic(0b1101, G7), 7), "1101001")
    same("101 + 111 + 011", bits(0b101 ^ 0b111 ^ 0b011, 3), "001")
    rows = [systematic(1 << i, G7) for i in range(3, -1, -1)]
    same("rows of the systematic G", joined(bits(w, 7) for w in rows), "1000101 0100111 0010110 0001011")
    require("both matrices give the same 16 words", span(rows) == multiples(G7, 7))
    require("the four bits on the left take all 16 values",
            sorted(w >> 3 for w in multiples(G7, 7)) == list(range(16)))
    same("remainder of 1111001 by 1011", bits(rem(0b1111001, G7), 3), "110")
    same("remainder of x^4 by 1011", bits(rem(0b10000, G7), 3), "110")


def check_hamming() -> None:
    section("The Hamming code seen as cyclic")
    cols = [rem(1 << i, G7) for i in range(6, -1, -1)]
    same("x^6 to x^0 modulo 1011", joined(bits(c, 3) for c in cols), "101 111 110 011 100 010 001")
    require("they are the seven nonzero triples", sorted(cols) == list(range(1, 8)))
    for p, n in ((0b111, 3), (0b1011, 7), (0b10011, 15), (0b100101, 31), (0b1000011, 63), (0b10000011, 127),
                 (0b100011101, 255)):
        same(f"order of x modulo {poly(p)}", order_of_x(p), n)
        require(f"its {n} powers are the nonzero {degree(p)}-bit words",
                sorted(rem(1 << i, p) for i in range(n)) == list(range(1, n + 1)))
    same("least distance for 10011 at length 15", min_weight(multiples(0b10011, 15)), 3)
    same("order of x modulo 11111", order_of_x(0b11111), 5)
    require("11111 is irreducible and divides x^15 + 1",
            is_irreducible(0b11111) and rem((1 << 15) | 1, 0b11111) == 0)
    same("least distance for 11111 at length 15", min_weight(multiples(0b11111, 15)), 2)
    require("x^5 + 1 is one of its words", rem(0b100001, 0b11111) == 0)
    rows = linear_codes_rows()
    code = span(rows)
    require("the code of Linear Codes is not cyclic", not is_cyclic(code, 7))
    same("1000110 rotated", bits(rotate(0b1000110, 7), 7), "0001101")
    require("0001101 is not one of its words", 0b0001101 not in code)
    same("its word with message 0001", bits([w for w in code if w >> 3 == 1][0], 7), "0001111")

    def swap34(w: int) -> int:
        s = bits(w, 7)
        return int(s[:2] + s[3] + s[2] + s[4:], 2)

    swapped = sorted(swap34(w) for w in code)
    require("with coordinates 3 and 4 swapped it is cyclic", is_cyclic(swapped, 7))
    require("and it is the code of 1101", swapped == multiples(0b1101, 7))
    same("x^3, x^4, x^5, x^6 modulo 1101", joined(bits(rem(1 << i, 0b1101), 3) for i in range(3, 7)),
         "101 111 011 110")
    checks = [w & 7 for w in rows]
    good = [p for p in permutations(checks)
            if is_cyclic(span([(1 << (6 - i)) | c for i, c in enumerate(p)]), 7)]
    same("orders of the four check rows that give a cyclic code", len(good), 2)
    require("the cyclic code of 1011 is one of them", tuple(rem(1 << i, G7) for i in (6, 5, 4, 3)) in good)
    words = [bits(w, 7) for w in code]
    all_codes = {tuple(sorted(int("".join(w[i] for i in p), 2) for w in words)) for p in permutations(range(7))}
    same("different codes from all 5,040 orders of the coordinates", len(all_codes), 30)
    same("of which cyclic", sum(is_cyclic(c, 7) for c in all_codes), 2)


def check_worked() -> None:
    section("Worked examples")
    g, m = 0b10011, 0b10010110100
    same("powers x^4 to x^14 modulo 10011", joined(bits(rem(1 << i, g), 4) for i in range(4, 15)),
         "0011 0110 1100 1011 0101 1010 0111 1110 1111 1101 1001")
    same("weight of the message", weight(m), 5)
    same("degrees present in x^4 m(x)", joined(i for i in range(14, -1, -1) if (m << 4) >> i & 1), "14 11 9 8 6")
    same("1001 + 1110 + 1010 + 0101 + 1100", bits(0b1001 ^ 0b1110 ^ 0b1010 ^ 0b0101 ^ 0b1100, 4), "0100")
    c = systematic(m, g)
    same("the codeword", bits(c, 15), "100101101000100")
    same("its weight", weight(c), 6)
    same("its remainder by 10011", rem(c, g), 0)
    same("generator of the (15,11) code's dual", poly(reciprocal(check_poly(g, 15))), "111101011001")
    g = 0b11101
    h = check_poly(g, 7)
    same("h for g = 11101", poly(h), "1101")
    same("its reciprocal", poly(reciprocal(h)), "1011")
    same("rows of H", joined(bits(r, 7) for r in shifts(reciprocal(h), 7)), "1011000 0101100 0010110 0001011")
    same("the eight words", joined(bits(w, 7) for w in multiples(g, 7)),
         "0000000 0011101 0100111 0111010 1001110 1010011 1101001 1110100")
    same("the word for the message 101", bits(systematic(0b101, g), 7), "1010011")
    same("x^4, x^5, x^6 modulo 11101", joined(bits(rem(1 << i, g), 4) for i in (4, 5, 6)), "1101 0111 1110")
    xn = [2, 0, 0, 0, 1]
    same("(x + 2)(x + 1)(x^2 + 1) over GF(3)", digits(mul3(mul3([2, 1], [1, 1]), [1, 0, 1])), digits(xn))
    require("x^2 + 1 has no root in GF(3)", all((a * a + 1) % 3 for a in range(3)))
    monic = [list(low) + [1] for r in range(5) for low in product(range(3), repeat=r)]
    divs3 = [d for d in monic if not any(rem3(xn, d))]
    same("monic divisors of x^4 - 1 over GF(3)", joined(sorted((digits(d) for d in divs3), key=lambda s: (len(s), s))),
         "1 11 12 101 102 1111 1212 10002")
    g3 = [1, 0, 1]
    mm = [2, 1]
    same("x^2 m(x) for the message 12", digits([0, 0] + mm), "1200")
    same("its remainder by x^2 + 1", digits(rem3([0, 0] + mm, g3)), "21")
    word = [(-v) % 3 for v in rem3([0, 0] + mm, g3)] + mm
    same("the codeword", digits(word), "1212")
    same("without the change of sign", digits(rem3([0, 0] + mm, g3) + mm), "1221")
    same("remainder of 1221 by x^2 + 1", digits(rem3(rem3([0, 0] + mm, g3) + mm, g3)), "12")
    words3 = multiples3(g3, 4)
    same("words of the code", len(words3), 9)
    same("its minimum distance", min(sum(v != 0 for v in w) for w in words3 if any(w)), 2)
    same("factors of x^6 + 1", joined(poly(f) for f in factors(6)), "11 11 111 111")
    d6 = divisors(factors(6))
    same("divisors of x^6 + 1", joined(poly(d) for d in d6), "1 11 101 111 1001 10101 11011 111111 1000001")
    same("their dimensions", joined(6 - degree(d) for d in d6), "6 5 4 4 3 2 2 1 0")
    same("their distances", joined(min_weight(multiples(d, 6)) if degree(d) < 6 else 0 for d in d6),
         "1 2 2 2 2 3 4 6 0")
    same("words for 10101", joined(bits(w, 6) for w in multiples(0b10101, 6)), "000000 010101 101010 111111")
    same("words for 11011", joined(bits(w, 6) for w in multiples(0b11011, 6)), "000000 011011 101101 110110")
    same("products of a subset of the four listed factors", 2 ** 4, 16)


def check_exercises() -> None:
    section("Exercises")
    same("1011000 rotated three places", bits(rotate(0b1011000, 7, 3), 7), "1000101")
    same("rotated one place", bits(rotate(0b1011000, 7), 7), "0110001")
    same("x^3 (x^6 + x^4 + x^3) modulo x^7 + 1", bits(rem(0b1011000 << 3, 0b10000001), 7), "1000101")
    q, r = divmod2(0b1010000, G7)
    same("1010000 divided by 1011", joined([poly(q), bits(r, 3)]), "1001 011")
    same("the systematic word for 1010", bits(systematic(0b1010, G7), 7), "1010011")
    same("1001 times 1011", bits(clmul(0b1001, G7), 7), "1010011")
    same("factors of x^9 + 1", joined(poly(f) for f in factors(9)), "11 111 1001001")
    d9 = divisors(factors(9))
    same("divisors of x^9 + 1", len(d9), 8)
    same("dimensions, largest first", joined(sorted((9 - degree(d) for d in d9), reverse=True)), "9 8 7 6 3 2 1 0")
    same("distance for x^6 + x^3 + 1", min_weight(multiples(0b1001001, 9)), 3)
    ok_even = ok_ones = True
    for n in (7, 9, 15):
        for g in divisors(factors(n)):
            if degree(g) == n:
                continue
            words = multiples(g, n)
            even = all(weight(w) % 2 == 0 for w in words)
            ok_even = ok_even and even == (rem(g, 0b11) == 0)
            ok_ones = ok_ones and (((1 << n) - 1) in words) == (rem(g, 0b11) != 0)
    require("x + 1 divides g exactly when all weights are even, n = 7, 9, 15", ok_even)
    require("and the all-ones word is present exactly when it does not", ok_ones)
    a, b = set(multiples(0b1011, 7)), set(multiples(0b1101, 7))
    same("words shared by the codes of 1011 and 1101", joined(bits(w, 7) for w in sorted(a & b)), "0000000 1111111")
    same("words of their sum", len({u ^ v for u in a for v in b}), 128)
    ok = True
    for n in (7, 9):
        table = {d: set(multiples(d, n)) if degree(d) < n else {0} for d in divisors(factors(n))}
        for u in table:
            for v in table:
                common = gcd2(u, v)
                lcm = divmod2(clmul(u, v), common)[0]
                ok = ok and table[u] & table[v] == table[lcm]
                ok = ok and {a ^ b for a in table[u] for b in table[v]} == table[common]
    require("lcm for the intersection, gcd for the sum, every pair, n = 7, 9", ok)
    require("reversing every word of 1011 gives the code of 1101",
            sorted(reverse(w, 7) for w in multiples(0b1011, 7)) == multiples(0b1101, 7))
    dist = {}
    for g3 in ([1, 0, 1], [2, 0, 1]):
        words3 = multiples3(g3, 4)
        dist[digits(g3)] = min(sum(v != 0 for v in w) for w in words3 if any(w))
    same("distances of the two ternary cyclic (4,2) codes", joined(dist.values()), "2 2")
    golay = 0b101011100011
    rev = reciprocal(golay)
    same("(x + 1) times both factors of degree 11", poly(clmul(0b11, clmul(golay, rev))), "1" + "0" * 22 + "1")
    same("the second factor", poly(rev), "110001110101")
    require("neither has a factor of degree 5 or less", is_irreducible(golay) and is_irreducible(rev))
    words = multiples(golay, 23)
    same("words of the length-23 code", len(words), 4096)
    same("their weights", weight_counts(words, 23), "0:1 7:253 8:506 11:1288 12:1288 15:506 16:253 23:1")


def main() -> None:
    print('Chapter 47, "Cyclic Codes and Generator Polynomials": computed value, then the value in the chapter')
    check_opening()
    check_shift()
    check_ideals()
    check_generator()
    check_matrix()
    check_parity()
    check_systematic()
    check_hamming()
    check_worked()
    check_exercises()
    print("\nAll chapter 47 numbers reproduced.")


if __name__ == "__main__":
    main()
