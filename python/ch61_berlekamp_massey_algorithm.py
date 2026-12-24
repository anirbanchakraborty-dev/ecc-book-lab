"""Reproduce every number in chapter 61 of Error Correction Coding,
"The Berlekamp-Massey Algorithm".

Needs Python 3.10 or later and nothing beyond the standard library. Run it from
the repository root:

    python3 python/ch61_berlekamp_massey_algorithm.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees. The
field is GF(16) with alpha^4 = alpha + 1, and field elements are printed as
exponents of alpha, with "zero" for the element 0.
"""

from itertools import combinations, product

from ch59_bch_codes import EXP, mul, power
from ch60_syndromes_and_the_key_equation import (ONE, SYMBOL_ERRORS, THREE, TWO, binary, elimination_cost, inverse,
                                                 listed, locator, names, newton, places, require, same, section,
                                                 spectrum, times_mod)


class Step:
    """One step: the symbol read, the discrepancy, and the state after it."""

    def __init__(self, number, symbol, d, changed, length, poly, saved, saved_length, m):
        self.number, self.symbol, self.d, self.changed = number, symbol, d, changed
        self.length, self.poly, self.saved, self.saved_length, self.m = length, poly, saved, saved_length, m


def synthesize(s, stride: int = 1, tally=None) -> list:
    """The Berlekamp-Massey algorithm over GF(16), one Step for each symbol read.

    A polynomial is a list of length L + 1, so zero taps at the end are kept. With
    stride 2 only S_1, S_3, S_5, ... are examined, which is the form for binary
    codes. tally, when given, is a list [multiplications, inversions].
    """
    tally = [0, 0] if tally is None else tally
    c, length = [1], 0
    b, saved_length, b_inverse, m = [1], 0, 1, -1
    steps = []
    for n in range(0, len(s), stride):
        d = 0
        for i in range(length + 1):
            d ^= mul(c[i], s[n - i])
        tally[0] += length
        changed = False
        if d:
            factor = mul(d, b_inverse)
            tally[0] += 1 + saved_length
            changed = 2 * length <= n
            new_length = n + 1 - length if changed else length
            new = c + [0] * (new_length - length)
            for i, v in enumerate(b):
                new[n - m + i] ^= mul(factor, v)
            if changed:
                b, saved_length, b_inverse, m = c, length, inverse(d), n
                tally[1] += 1
            c, length = new, new_length
        steps.append(Step(n + 1, s[n], d, changed, length, c, b, saved_length, m))
    return steps


def degree(poly) -> int:
    return max(i for i, v in enumerate(poly) if v)


def lengths(steps) -> list:
    return [x.length for x in steps]


def cost(s, stride: int = 1) -> tuple:
    tally = [0, 0]
    synthesize(s, stride, tally)
    return tuple(tally)


def verdict(s, stride: int = 1) -> tuple:
    """Final length, degree and number of roots among the 15 nonzero elements."""
    last = synthesize(s, stride)[-1]
    return last.length, degree(last.poly), len(places(last.poly))


def to(a: int, e: int) -> int:
    return power(a, e) if a else 0


def binary_word_syndromes() -> list:
    """All 1024 values of S_1 to S_6 for the (15,5) code. S_5 is 0 or a cube root of 1."""
    return [[a, to(a, 2), b, to(a, 4), c, to(b, 2)]
            for a, b, c in product(range(16), range(16), [0, 1, EXP[5], EXP[10]])]


def tabulate_binary() -> dict:
    out = {}
    for s in binary_word_syndromes():
        k = verdict(s, 2)
        out[k] = out.get(k, 0) + 1
    return out


def tabulate_symbols() -> dict:
    """All 16^4 values of S_1 to S_4. Scaling them by a constant changes neither the
    length nor the outcome of the test, so one sequence of each 15 is run."""
    out = {(0, 0, 0): 1}
    for s in product(range(16), repeat=4):
        first = next((v for v in s if v), 0)
        if first == 1:
            k = verdict(s)
            out[k] = out.get(k, 0) + 15
    return out


def regular(count: int, stride: int = 1) -> list:
    """A sequence in which every discrepancy that is examined equals 1."""
    s = []
    for j in range(1, count + 1):
        if stride == 2 and j % 2 == 0:
            s.append(to(s[j // 2 - 1], 2))
            continue
        if not s:
            s.append(1)
            continue
        last = synthesize(s)[-1]
        v = 1
        for i in range(1, last.length + 1):
            v ^= mul(last.poly[i], s[j - 1 - i])
        s.append(v)
    return s


def generates(taps, s) -> bool:
    """Does the binary register with these taps produce s from its first symbols?"""
    k = len(taps)
    return all(s[j] == sum(taps[i] & s[j - 1 - i] for i in range(k)) % 2 for j in range(k, len(s)))


def brute(s) -> tuple:
    """Smallest length of a binary register for s and the number of registers of that length."""
    for k in range(len(s) + 1):
        found = sum(generates(taps, s) for taps in product((0, 1), repeat=k))
        if found:
            return k, found
    raise AssertionError


def rows(s, stated, stride: int = 1) -> None:
    """Print each step as 'discrepancy / length / polynomial' against the chapter's table."""
    for x, text in zip(synthesize(s, stride), stated, strict=True):
        same(f"step {x.number}: discrepancy, length, register", f"{names([x.d])} | {x.length} | {names(x.poly)}", text)


def opening() -> None:
    section("Which register makes these syndromes?")
    s = binary(THREE, 6)
    same("exponents of S1 to S6 for errors at 1, 6 and 13", names(s), "4 8 9 1 0 3")
    c = mul(s[1], inverse(s[0]))
    same("one stage: the tap that turns S1 into S2", names([c]), "4")
    same("one stage: the value predicted for S3", names([mul(c, s[1])]), "12")
    a, b = EXP[4], EXP[4]
    require("two stages with taps 4 and 4 produce S3 and S4",
            mul(a, s[1]) ^ mul(b, s[0]) == s[2] and mul(a, s[2]) ^ mul(b, s[1]) == s[3])
    fit = [(x, y) for x, y in product(range(16), repeat=2)
           if mul(x, s[1]) ^ mul(y, s[0]) == s[2] and mul(x, s[2]) ^ mul(y, s[1]) == s[3]]
    same("two stages: number of tap pairs that produce S3 and S4", len(fit), 1)
    same("two stages: the value predicted for S5", names([mul(a, s[3]) ^ mul(b, s[2])]), "7")
    t = [EXP[4], 1, EXP[5]]
    same("three stages with taps 4, 0, 5: S4, S5 and S6",
         names([mul(t[0], s[j - 1]) ^ mul(t[1], s[j - 2]) ^ mul(t[2], s[j - 3]) for j in (3, 4, 5)]), "1 0 3")


def by_hand() -> None:
    section("The run on three errors")
    s = binary(THREE, 6)
    rows(s, ["4 | 1 | 0 4", "zero | 1 | 0 4", "8 | 2 | 0 4 4", "zero | 2 | 0 4 4", "9 | 3 | 0 4 0 5",
             "zero | 3 | 0 4 0 5"])
    steps = synthesize(s)
    same("factor at step 3", names([mul(steps[2].d, inverse(steps[0].d))]), "4")
    same("factor at step 5", names([mul(steps[4].d, inverse(steps[2].d))]), "1")
    same("m after each step", listed(x.m for x in steps), "0 0 2 2 4 4")
    same("error positions from the final register", listed(places(steps[-1].poly)), "1 6 13")
    section("The run on two errors")
    s = binary(TWO, 6)
    rows(s, ["2 | 1 | 0 2", "zero | 1 | 0 2", "1 | 2 | 0 2 14", "zero | 2 | 0 2 14", "zero | 2 | 0 2 14",
             "zero | 2 | 0 2 14"])
    same("error positions from the final register", listed(places(synthesize(s)[-1].poly)), "4 10")


def shortest() -> None:
    section("Shortest and unique, by exhaustion over binary sequences")
    wrong = ambiguous = total = 0
    for n in range(1, 9):
        for s in product((0, 1), repeat=n):
            total += 1
            got = synthesize(s)[-1].length
            least, found = brute(s)
            wrong += got != least
            ambiguous += (found == 1) != (2 * least <= n)
    same("binary sequences of 1 to 8 symbols", total, 510)
    same("sequences whose length is not the smallest", wrong, 0)
    same("sequences that break the uniqueness rule", ambiguous, 0)
    s = (1, 0, 1, 0, 0)
    same("sequence 1 0 1 0 0: lengths", listed(lengths(synthesize(s))), "1 1 2 2 3")
    same("sequence 1 0 1 0 0: final register", listed(synthesize(s)[-1].poly), "1 0 0 0")
    same("sequence 1 0 1 0 0: registers of length 3",
         " ".join("".join(map(str, t)) for t in product((0, 1), repeat=3) if generates(t, s)), "000 101")


def key_equation() -> None:
    section("The locator polynomial from the syndromes")
    good = total = 0
    for w in range(4):
        for p in combinations(range(15), w):
            s = binary(p, 6)
            total += 1
            good += synthesize(s)[-1].poly == locator(p) == synthesize(s, 2)[-1].poly
    same("binary patterns of at most 3 errors", total, 576)
    same("patterns for which both forms return the locator polynomial", good, 576)
    good = total = 0
    for i in range(15):
        total += 1
        good += synthesize(spectrum([(i, 1)], 4))[-1].poly == locator([i])
    for p in combinations(range(15), 2):
        for y in range(1, 16):
            total += 1
            good += synthesize(spectrum(list(zip(p, (1, y))), 4))[-1].poly == locator(p)
    same("symbol patterns of 1 or 2 errors, first value 1", total, 1590)
    same("the same with all 15 first values", 15 * total, 23850)
    same("of the 1590, patterns that return the locator polynomial", good, 1590)
    s = binary(THREE, 6)
    same("product of the final register and S(x), modulo x^6", names(times_mod(synthesize(s)[-1].poly, s, 6)),
         "4 zero 5 zero zero zero")


def binary_form() -> None:
    section("The form for binary codes")
    every = zero = identities = agree = 0
    for s in binary_word_syndromes():
        steps = synthesize(s)
        every += 1
        zero += all(x.d == 0 for x in steps[1::2])
        identities += all(newton(x.poly, s, k) == 0 for x in steps for k in range(1, x.number + 1))
        agree += synthesize(s, 2)[-1].poly == steps[-1].poly
    same("values of S1, S3 and S5", every, 1024)
    same("values with zero discrepancies at steps 2, 4 and 6", zero, 1024)
    same("values with every Newton identity satisfied at every step", identities, 1024)
    same("values for which the two forms end in the same register", agree, 1024)
    rows(binary(THREE, 6), ["4 | 1 | 0 4", "8 | 2 | 0 4 4", "9 | 3 | 0 4 0 5"], 2)


def too_many() -> None:
    section("More errors than the code corrects")
    s = binary((0, 1, 2, 3), 6)
    same("errors at 0, 1, 2 and 3: exponents of S1 to S6", names(s), "12 9 12 3 0 9")
    rows(s, ["12 | 1 | 0 12", "4 | 2 | 0 12 7", "4 | 3 | 0 12 9 12"], 2)
    same("length, degree, roots", verdict(s), (3, 3, 0))
    s = binary((0, 1, 2, 4), 6)
    same("errors at 0, 1, 2 and 4: length, degree, roots", verdict(s), (3, 3, 3))
    same("positions of the roots", listed(places(synthesize(s)[-1].poly)), "5 8 10")
    table = tabulate_binary()
    same("syndromes by (length, degree, roots)",
         " ".join(f"{''.join(map(str, k))}:{table[k]}" for k in sorted(table)),
         "000:1 111:15 222:105 330:400 333:455 441:30 444:15 555:3")
    same("syndromes with length at most 3 and as many roots", sum(table[k] for k in table if k[0] == k[2] <= 3), 576)
    same("syndromes that fail by the number of roots alone", table[(3, 3, 0)], 400)
    same("syndromes that fail by the length", sum(table[k] for k in table if k[0] > 3), 48)
    same("patterns behind the failures, 32 for each syndrome", 32 * (400 + 48), 14336)
    table = tabulate_symbols()
    same("symbol code, syndromes by (length, degree, roots)",
         " ".join(f"{''.join(map(str, k))}:{table[k]}" for k in sorted(table)),
         "000:1 100:15 111:225 200:240 211:3375 220:30600 221:3600 222:23625 330:1320 331:1980 333:540 441:15")
    same("symbol code, syndromes that decode", sum(table[k] for k in table if k[0] == k[2] <= 2), 23851)
    same("symbol code, length above 2", sum(table[k] for k in table if k[0] > 2), 3855)
    same("symbol code, length at most 2, degree below the length",
         sum(table[k] for k in table if k[1] < k[0] <= 2), 3630)
    same("symbol code, length and degree agree but roots are missing",
         sum(table[k] for k in table if k[2] < k[1] == k[0] <= 2), 34200)
    same("symbol code, failures in all", 16 ** 4 - 23851, 41685)


def operations() -> None:
    section("Counting operations")
    same("three errors: multiplications and inversions", cost(binary(THREE, 6)), (13, 3))
    same("three errors, form for binary codes", cost(binary(THREE, 6), 2), (7, 3))
    same("two errors, form for binary codes", cost(binary(TWO, 6), 2), (5, 2))
    for t in range(1, 17):
        s, z = regular(2 * t), regular(2 * t, 2)
        if lengths(synthesize(s)) != [(n + 1) // 2 for n in range(1, 2 * t + 1)]:
            raise SystemExit("the regular sequence is not regular")
        if cost(s) != (2 * t * t + 1, t) or cost(z, 2) != (t * t - t + 1, t):
            raise SystemExit(f"the count for the regular case fails at t = {t}")
    require("regular case for t = 1 to 16: 2t^2 + 1 and t^2 - t + 1", True)
    for t, stated in ((2, "9 10 3 4 6"), (3, "19 21 7 9 17"), (4, "33 36 13 16 36"), (8, "129 136 57 64 232"),
                      (16, "513 528 241 256 1616")):
        same(f"t = {t}: regular, bound, binary regular, binary bound, elimination",
             f"{2 * t * t + 1} {t * (2 * t + 1)} {t * t - t + 1} {t * t} {elimination_cost(t)}", stated)
    most = max(cost(s)[0] for s in binary_word_syndromes())
    same("largest count over the 1024 values, general form", most, 13)
    same("largest count over the 1024 values, binary form", max(cost(s, 2)[0] for s in binary_word_syndromes()), 7)
    most = max(cost(s)[0] for s in product(range(16), repeat=4) if next((v for v in s if v), 0) == 1)
    same("largest count over all symbol sequences with t = 2", most, 9)


def examples() -> None:
    section("Worked examples")
    s = spectrum(SYMBOL_ERRORS, 4)
    same("two symbol errors: exponents of S1 to S4", names(s), "5 10 4 10")
    rows(s, ["5 | 1 | 0 5", "zero | 1 | 0 5", "1 | 2 | 0 5 11", "0 | 2 | 0 12 13"])
    same("factor at step 4", names([mul(1, inverse(EXP[1]))]), "14")
    same("positions", listed(places(synthesize(s)[-1].poly)), "3 10")
    s = spectrum([(6, EXP[2])], 4)
    same("one symbol error: exponents of S1 to S4", names(s), "8 14 5 11")
    rows(s, ["8 | 1 | 0 8", "7 | 1 | 0 6", "zero | 1 | 0 6", "zero | 1 | 0 6"])
    s = binary((0, 5, 10), 6)
    same("errors at 0, 5 and 10: exponents of S1 to S6", names(s), "zero zero 0 zero zero 0")
    same("lengths", listed(lengths(synthesize(s))), "0 0 3 3 3 3")
    same("final register", names(synthesize(s)[-1].poly), "0 zero zero 0")
    s = spectrum(((0, 1), (1, EXP[2]), (2, EXP[1])), 4)
    same("three symbol errors: exponents of S1 to S4", names(s), "0 2 6 10")
    rows(s, ["0 | 1 | 0 0", "8 | 1 | 0 2", "12 | 2 | 0 2 12", "7 | 2 | 0 4 zero"])
    same("factors at steps 2, 3 and 4", names([EXP[8], EXP[12], mul(EXP[7], inverse(EXP[12]))]), "8 12 10")
    same("length, degree, roots", verdict(s), (2, 1, 1))
    same("position of the root", listed(places(synthesize(s)[-1].poly)), "4")
    same("multiplications and inversions", cost(s), (9, 2))


def exercises() -> None:
    section("Exercises")
    rows(binary(ONE, 6), ["5 | 1 | 0 5"] + ["zero | 1 | 0 5"] * 5)
    same("one error at 5: exponents of S1 to S6", names(binary(ONE, 6)), "5 10 0 5 10 0")
    s = (1, 1, 0, 1)
    same("sequence 1 1 0 1: lengths", listed(lengths(synthesize(s))), "1 1 2 2")
    same("sequence 1 1 0 1: discrepancies", listed(x.d for x in synthesize(s)), "1 0 1 0")
    same("sequence 1 1 0 1: register", listed(synthesize(s)[-1].poly), "1 1 1")
    same("sequence 0 0 0 1: length and number of registers", brute((0, 0, 0, 1)), (4, 16))
    s = binary((3, 8, 10), 6)
    same("errors at 3, 8 and 10: exponents of S1, S3 and S5", names(s[::2]), "9 0 zero")
    rows(s, ["9 | 1 | 0 9", "11 | 2 | 0 9 2", "8 | 3 | 0 9 7 6"], 2)
    same("factors", names([mul(EXP[11], inverse(EXP[9])), mul(EXP[8], inverse(EXP[11]))]), "2 12")
    s = [0, 0, 0, 0, 1, 0]
    same("S1 = S3 = 0 and S5 = 1: length, degree, roots", verdict(s), (5, 5, 5))
    same("positions of the five roots", listed(places(synthesize(s)[-1].poly)), "0 3 6 9 12")
    same("syndromes of errors at 0, 3, 6, 9 and 12", names(binary((0, 3, 6, 9, 12), 6)),
         "zero zero zero zero 0 zero")
    s = binary((0, 1, 2, 4), 6)
    rows(s, ["2 | 1 | 0 2", "5 | 2 | 0 2 3", "11 | 3 | 0 2 2 8"], 2)


def main() -> None:
    print(f"  {'quantity':<66} {'computed':<16} chapter")
    opening()
    by_hand()
    shortest()
    key_equation()
    binary_form()
    too_many()
    operations()
    examples()
    exercises()
    print("\nAll chapter 61 numbers reproduced.")


if __name__ == "__main__":
    main()
