"""Recompute the numbers of chapter 64 of Error Correction Coding, "Reed-Solomon Codes".

The script encodes the chapter's messages in all four ways, lists every word of three
small codes to check their distances and weight counts, checks on two of them that any
k symbols fix a codeword, checks the zeros that belong to an evaluation set, tries every
alignment of a burst of bits, compares a Reed-Solomon code with two binary BCH codes of
the same length in bits, and encodes one packet with the shortened code of digital
television. Field elements of GF(16) are printed as exponents of alpha, with "zero" for
the element 0, and polynomials and words are listed with the constant term first.

Needs Python 3.10 or later and nothing beyond the standard library. Run it from the
repository root:

    python3 python/ch64_reed_solomon_codes.py
"""

from itertools import combinations, product
from math import comb

from ch59_bch_codes import EXP, mul
from ch60_syndromes_and_the_key_equation import inverse, listed, names, require, same, section
from ch63_chien_search_forney_and_erasures import decode, sequence, value

BETA = [EXP[3 * i] for i in range(5)]  # the five powers of beta = alpha^3
MESSAGE = [EXP[1], EXP[0], EXP[2]]
SMALL_G = [EXP[9], EXP[2], EXP[0]]


def times(a, b) -> list:
    """The product of two polynomials over GF(16)."""
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] ^= mul(x, y)
    return out


def generator(zeros) -> list:
    """The product of (x - z) over the given zeros, over GF(16)."""
    g = [1]
    for z in zeros:
        g = times(g, [z, 1])
    return g


def divide(p, g) -> tuple:
    """Quotient and remainder on division by a monic g over GF(16)."""
    p, d = list(p), len(g) - 1
    quotient = [0] * (len(p) - d)
    for top in range(len(p) - 1, d - 1, -1):
        c = quotient[top - d] = p[top]
        for i, y in enumerate(g):
            p[top - d + i] ^= mul(c, y)
    return quotient, p[:d]


def interpolate(points, values) -> list:
    """The polynomial of least degree with the given values, over GF(16)."""
    out = [0] * len(points)
    for a, v in zip(points, values):
        others = [b for b in points if b != a]
        basis = generator(others)
        c = mul(v, inverse(value(basis, a)))
        out = [x ^ mul(c, y) for x, y in zip(out, basis)]
    return out


def at7(poly, x: int) -> int:
    """The polynomial at x in the integers modulo 7."""
    return sum(c * x**i for i, c in enumerate(poly)) % 7


def weights(words) -> list:
    """The number of words of each weight, from weight 0 to the length."""
    count = [0] * (len(words[0]) + 1)
    for w in words:
        count[sum(1 for s in w if s)] += 1
    return count


def formula(n: int, k: int, q: int) -> list:
    """The weight count of an MDS code by the chapter's theorem."""
    d = n - k + 1
    return [1] + [0] * (d - 1) + [
        comb(n, w) * sum((-1) ** j * comb(w, j) * (q ** (w - d + 1 - j) - 1) for j in range(w - d + 1))
        for w in range(d, n + 1)]


def any_k_fix(words, k: int) -> bool:
    """Whether every choice of k positions tells all the words apart."""
    return all(len({tuple(w[i] for i in places) for w in words}) == len(words)
               for places in combinations(range(len(words[0])), k))


def opening() -> None:
    section("Three numbers and six values, modulo 7")
    word = [at7([2, 3, 1], x) for x in range(1, 7)]
    same("values of 2 + 3x + x^2 at 1, 2, ..., 6", listed(word), "6 5 6 2 0 0")
    fits = [p for p in product(range(7), repeat=3) if (at7(p, 1), at7(p, 5), at7(p, 6)) == (6, 0, 0)]
    same("polynomials of degree below 3 with values 6, 0, 0 at 1, 5, 6", len(fits), 1)
    same("that polynomial", listed(fits[0]), "2 3 1")
    words = [[at7(p, x) for x in range(1, 7)] for p in product(range(7), repeat=3)]
    same("number of words of each weight, 0 to 6", listed(weights(words)), "1 0 0 0 90 108 144")
    same("the same from the formula", listed(formula(6, 3, 7)), "1 0 0 0 90 108 144")
    require("any three values fix the word", any_k_fix(words, 3))
    order = [pow(3, i, 7) for i in range(6)]
    same("powers of 3 modulo 7", listed(order), "1 3 2 6 4 5")
    turned = [at7([2, 3, 1], x) for x in order]
    same("the values in that order", listed(turned), "6 6 5 0 2 0")
    same("that word as a polynomial at 1, 3, 3^2, ..., 3^5",
         listed(at7(turned, x) for x in order), "5 0 0 0 6 4")
    same("six times the coefficients 2, 0, 0, 0, 1, 3 modulo 7",
         listed(6 * c % 7 for c in (2, 0, 0, 0, 1, 3)), "5 0 0 0 6 4")


def encoders() -> None:
    section("One message and four encoders, length 5 over GF(16)")
    same("generator polynomial with zeros beta and beta^2", names(generator(BETA[1:3])), names(SMALL_G))
    same("evaluation encoder", names(value(MESSAGE, x) for x in BETA), "10 12 10 11 4")
    same("multiplication by g(x)", names(times(MESSAGE, SMALL_G)), "10 1 3 1 2")
    quotient, rest = divide([0, 0] + MESSAGE, SMALL_G)
    same("quotient of x^2 m(x) by g(x)", names(quotient), "2 1 2")
    same("remainder", names(rest), "11 2")
    same("systematic word by division", names(rest + MESSAGE), "11 2 1 0 2")
    through = interpolate(BETA[2:], MESSAGE)
    same("polynomial through the message at beta^2, beta^3, beta^4", names(through), "13 9 14")
    same("systematic word by evaluation", names(value(through, x) for x in BETA), "11 2 1 0 2")
    messages = [list(m) for m in product(range(16), repeat=3)]
    by_value = {tuple(value(m, x) for x in BETA) for m in messages}
    by_product = {tuple(times(m, SMALL_G)) for m in messages}
    by_division = {tuple(divide([0, 0] + m, SMALL_G)[1] + m) for m in messages}
    by_points = {tuple(value(interpolate(BETA[2:], m), x) for x in BETA) for m in messages}
    same("number of codewords", len(by_value), 4096)
    require("the four encoders give the same set of words", by_value == by_product == by_division == by_points)
    require("the two systematic encoders agree on every message", all(
        divide([0, 0] + m, SMALL_G)[1] == [value(interpolate(BETA[2:], m), x) for x in BETA[:2]]
        for m in messages))
    same("messages on which evaluation and multiplication agree", sum(
        [value(m, x) for x in BETA] == times(m, SMALL_G) for m in messages), 1)


def zeros() -> None:
    section("Which zeros go with which points")
    word = [value(MESSAGE, x) for x in BETA]
    same("evaluation word at beta^0, beta^1, ..., beta^4", names(value(word, x) for x in BETA), "1 zero zero 2 0")
    f = [EXP[i] for i in range(9)]
    turned = [mul(EXP[2 * i % 15], value(f, EXP[i])) for i in range(15)]
    held = [j for j in range(-7, 8) if value(turned, EXP[j % 15]) == 0]
    same("length 15, k = 9, multipliers alpha^(2i): zeros at exponents", listed(held), "-1 0 1 2 3 4")
    good = True
    for b in range(15):
        for k in range(1, 15):
            f = [EXP[(5 * i + b) % 15] for i in range(k)]
            word = [mul(EXP[i * (1 - b) % 15], value(f, EXP[i])) for i in range(15)]
            held = {j % 15 for j in range(15) if value(word, EXP[j]) == 0}
            good = good and held == {(b + j) % 15 for j in range(15 - k)}
    require("length 15: multipliers alpha^(i(1-b)) give the zeros from b on", good)
    same("generator polynomial with zeros alpha to alpha^4", names(generator(EXP[1:5])), "10 3 6 13 0")


def mds() -> None:
    section("Any k symbols, the dual and the weights")
    words = [[value(m, x) for x in BETA] for m in product(range(16), repeat=3)]
    require("any three of the five symbols fix the codeword", any_k_fix(words, 3))
    same("number of words of each weight, 0 to 5", listed(weights(words)), "1 0 0 150 975 2970")
    same("the same from the formula", listed(formula(5, 3, 16)), "1 0 0 150 975 2970")
    dual = [[mul(BETA[i], value(m, BETA[i])) for i in range(5)] for m in product(range(16), repeat=2)]
    rows = [[value(m, x) for x in BETA] for m in ([1, 0, 0], [0, 1, 0], [0, 0, 1])]
    good = True
    for u in dual:
        for w in rows:
            total = 0
            for x, y in zip(u, w):
                total ^= mul(x, y)
            good = good and total == 0
    require("the 256 words with multipliers beta^i are orthogonal to the code", good)
    require("their zeros are 1, beta and beta^2", all(value(u, x) == 0 for u in dual for x in BETA[:3]))
    same("weights of the dual, 0 to 5", listed(weights(dual)), "1 0 0 0 75 180")
    same("codewords of weight 5 in the (15,11) code, by the formula", formula(15, 11, 16)[5], 45045)
    require("the formula adds up to 16^11", sum(formula(15, 11, 16)) == 16**11)
    longer = [[at7(p, x) for x in range(7)] + [p[2]] for p in product(range(7), repeat=3)]
    same("length 8 modulo 7, weights 0 to 8", listed(weights(longer)), listed(formula(8, 3, 7)))
    same("smallest nonzero weight there", min(w for w in range(1, 9) if weights(longer)[w]), 6)


def touched(start: int, length: int, m: int) -> int:
    """How many m-bit symbols hold a bit of the burst."""
    return len({i // m for i in range(start, start + length)})


def bursts() -> None:
    section("Bursts of bits in m-bit symbols")
    for length in (4, 5, 6):
        same(f"4-bit symbols touched by {length} bits, by starting bit 0 to 3",
             listed(touched(s, length, 4) for s in range(4)),
             {4: "1 2 2 2", 5: "2 2 2 2", 6: "2 2 2 3"}[length])
    require("worst case is 1 + ceiling((B-1)/m), for m to 10 and B to 100", all(
        max(touched(s, b, m) for s in range(m)) == 1 + (b - 1 + m - 1) // m
        for m in range(1, 11) for b in range(1, 101)))
    sure = lambda t, m: max(b for b in range(1, t * m + 1) if max(touched(s, b, m) for s in range(m)) <= t)
    same("longest burst always inside t = 2 symbols of 4 bits", sure(2, 4), 5)
    same("longest burst always inside t = 8 symbols of 8 bits", sure(8, 8), 57)
    same("longest burst always inside t = 16 symbols of 8 bits", sure(16, 8), 121)
    same("longest burst always inside 80 symbols of 8 bits", sure(80, 8), 633)
    f = [1, 0, 0, EXP[1]]
    word = [value(f, EXP[i]) for i in range(15)]
    same("values of 1 + alpha x^3 at the 15 powers of alpha", names(word), "4 1 9 5 6 4 1 9 5 6 4 1 9 5 6")
    errors = [(7, EXP[0]), (8, EXP[12])]
    received = list(word)
    for i, y in errors:
        received[i] ^= y
    same("received symbols at positions 7 and 8", names(received[7:9]), "7 14")
    syndromes = [value(received, EXP[j]) for j in range(1, 5)]
    same("syndromes S_1 to S_4", names(syndromes), "13 2 zero 2")
    require("the same syndromes from the errors alone", syndromes == sequence(errors, 4))
    found = decode(syndromes, [], 1)[1]
    same("positions found by the decoder", listed(sorted(found)), "7 8")
    same("values found by the decoder", names(found[i] for i in sorted(found)), "0 12")


def coset_checks(t: int) -> int:
    """Check bits of the length-63 BCH code with zeros alpha to alpha^(2t)."""
    return len({j * 2**i % 63 for j in range(1, 2 * t + 1) for i in range(6)})


def beyond(n: int, t: int, p: float) -> float:
    """The probability of more than t failures in n independent trials."""
    return sum(comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(t + 1, n + 1))


def scattered() -> None:
    section("Scattered bits: 60 bits as 15 symbols or as one binary word")
    same("check bits of the length-63 BCH codes for t = 2 and t = 3",
         listed(coset_checks(t) for t in (2, 3)), "12 18")
    same("patterns of one or two symbol errors", 15 * 15 + comb(15, 2) * 15**2, 23850)
    same("patterns of one or two bit errors in 60 bits", 60 + comb(60, 2), 1830)
    spread = sum(len({i // 4 for i in places}) == 3 for places in combinations(range(60), 3))
    same("patterns of three wrong bits", comb(60, 3), 34220)
    same("of these, patterns that touch three symbols", spread, 29120)
    same("percentage that touch at most two symbols", f"{100 * (34220 - spread) / 34220:.1f}", "14.9")
    word = [1, 0, 0, 0, 1, 0, 1, 1, 1] + [0] * 6
    require("the word 100010111 has the zeros alpha to alpha^4", all(value(word, EXP[j]) == 0 for j in range(1, 5)))
    for p, stated in ((0.01, "1.95e-02 2.24e-02 3.12e-03"), (0.001, "2.80e-05 3.28e-05 4.66e-07")):
        row = [beyond(15, 2, 1 - (1 - p) ** 4), beyond(60, 2, p), beyond(60, 3, p)]
        same(f"more errors than allowed at p = {p}: RS, BCH t = 2, BCH t = 3",
             " ".join(f"{v:.2e}" for v in row), stated)


def field256() -> tuple:
    """Powers and logarithms in GF(256) with x^8 + x^4 + x^3 + x^2 + 1."""
    power, x = [], 1
    for _ in range(255):
        power.append(x)
        x = (x << 1) ^ (0x11D if x & 0x80 else 0)
    return power, {v: i for i, v in enumerate(power)}


def shortened() -> None:
    section("Shortened codes")
    words = [[value(m, x) for x in BETA] for m in product(range(16), repeat=3)]
    short = [w[:4] for w in words if w[4] == 0]
    same("words of the length-5 code with last symbol zero", len(short), 256)
    same("weights of the (4,2) code, 0 to 4", listed(weights(short)), "1 0 0 60 195")
    same("the same from the formula", listed(formula(4, 2, 16)), "1 0 0 60 195")
    scaled = {tuple(mul(BETA[i] ^ BETA[4], value(h, BETA[i])) for i in range(4))
              for h in product(range(16), repeat=2)}
    require("they are values of degree below 2 with multipliers", scaled == {tuple(w) for w in short})
    same("the rotated word 1, 0, alpha^9, alpha^2 at beta",
         names([value([1, 0, EXP[9], EXP[2]], BETA[1])]), "11")
    power, log = field256()
    times256 = lambda a, b: power[(log[a] + log[b]) % 255] if a and b else 0

    def checks(data, g) -> list:
        register = [0] * 16
        for d in data:  # the first data byte is the highest coefficient
            c = d ^ register[-1]
            register = [times256(c, g[0])] + [register[i - 1] ^ times256(c, g[i]) for i in range(1, 16)]
        return register[::-1]

    g = [1]
    for j in range(16):
        g = [(g[i - 1] if i else 0) ^ (times256(g[i], power[j]) if i < len(g) else 0) for i in range(len(g) + 1)]
    data = [0x47] + [(37 * i + 11) % 256 for i in range(1, 188)]
    word = data + checks(data, g)
    same("bytes in the shortened word", len(word), 204)
    same("check bytes of 188 bytes, and of 51 zero bytes and the 188",
         str(checks(data, g) == checks([0] * 51 + data, g)), "True")

    def at256(j: int) -> int:
        s = 0
        for c in word:
            s = times256(s, power[j]) ^ c
        return s

    same("nonzero syndromes at exponents 0 to 15", sum(1 for j in range(16) if at256(j)), 0)
    same("check bytes as a percentage of 255 and of 204", f"{1600 / 255:.1f} {1600 / 204:.1f}", "6.3 7.8")


def exercises() -> None:
    section("Exercises")
    fits = [p for p in product(range(7), repeat=3) if [at7(p, x) for x in (1, 2, 3)] == [3, 2, 5]]
    same("values 3, 2, 5 at 1, 2, 3 modulo 7", " / ".join(listed(p) for p in fits), "1 0 2")
    same("the other three values", listed(at7([1, 0, 2], x) for x in (4, 5, 6)), "5 2 3")
    same("remainder of x^4 by g(x)", names(divide([0, 0, 0, 0, 1], SMALL_G)[1]), "8 6")
    same("check bytes as a percentage of 255 and of 132", f"{3200 / 255:.1f} {3200 / 132:.1f}", "12.5 24.2")
    same("weights of the (4,2) code over 7 elements", listed(formula(4, 2, 7)), "1 0 0 24 24")


def main() -> None:
    print(f"  {'quantity':<66} {'computed':<16} chapter")
    for run in (opening, encoders, zeros, mds, bursts, scattered, shortened, exercises):
        run()
    print("\nAll chapter 64 numbers reproduced.")


if __name__ == "__main__":
    main()
