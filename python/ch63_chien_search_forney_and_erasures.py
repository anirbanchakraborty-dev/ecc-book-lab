"""Recompute the numbers of chapter 63 of Error Correction Coding,
"The Chien Search, Forney's Formula and Erasures".

Needs Python 3.10 or later and nothing beyond the standard library. Run it from
the repository root:

    python3 python/ch63_chien_search_forney_and_erasures.py

Field elements are integers whose bits are the coefficients over GF(2), and a
polynomial is a list with the constant term first, as in the earlier chapters.
Every line prints a number beside the value the chapter states, and the program
stops with a nonzero exit status at the first one that does not agree.
"""

from collections import Counter
from itertools import combinations

from ch59_bch_codes import EXP, mul
from ch60_syndromes_and_the_key_equation import (CODEWORD, SYMBOL_ERRORS, THREE, binary, inverse, listed, locator,
                                                 names, places, require, same, section)
from ch61_berlekamp_massey_algorithm import synthesize
from ch62_euclidean_algorithm_decoding import deg, euclid, scaled, symbol_sequences, times, trim

THREE_LOCATOR = [1, EXP[4], 1, EXP[5]]
SYMBOL_THREE = SYMBOL_ERRORS + ((6, EXP[2]),)
ERASED = (6, 10)


def value(poly, x: int) -> int:
    """The polynomial at x, by Horner's rule."""
    out = 0
    for c in reversed(poly):
        out = mul(out, x) ^ c
    return out


def derivative(poly) -> list:
    """The formal derivative in characteristic 2, where only the odd powers survive."""
    return trim([poly[i] if i % 2 else 0 for i in range(1, len(poly))])


def chien(poly, count: int = 15) -> list:
    """One (registers, sum) pair for each position 0 to count - 1."""
    registers, out = list(poly), []
    for _ in range(count):
        total = 0
        for v in registers:
            total ^= v
        out.append((list(registers), total))
        registers = [mul(v, EXP[-k % 15]) for k, v in enumerate(registers)]
    return out


def constant_xors(c: int) -> int:
    """Two-input XOR gates of the multiplier by c in GF(16), one sum per output bit and no sharing."""
    return sum(mul(c, 1 << j).bit_count() for j in range(4)) - 4


def sequence(errors, count: int, b: int = 1) -> list:
    """The power sums of values Y at positions i, with exponents b, b + 1, ..., b + count - 1."""
    out = []
    for j in range(b, b + count):
        s = 0
        for i, y in errors:
            s ^= mul(y, EXP[i * j % 15])
        out.append(s)
    return out


def forney(evaluator, full, i: int, b: int = 1) -> int:
    """The value at position i, where full is the product of all (1 + X x)."""
    x = EXP[-i % 15]
    y = mul(value(evaluator, x), inverse(value(derivative(full), x)))
    return mul(y, EXP[i * (1 - b) % 15])


def modified(s, erased) -> list:
    """The first len(s) coefficients of the erasure locator times S(x)."""
    out = times(locator(erased), trim(s))[:len(s)]
    return out + [0] * (len(s) - len(out))


def decode(s, erased=(), b: int = 1, limit=None) -> tuple:
    """(outcome, values by position, rows). The outcome names the first test that fails, or is 'found'."""
    count, f = len(s), len(erased)
    most = (count - f) // 2
    rows = euclid(modified(s, erased), None, count - most if limit is None else limit)
    u, r = rows[-1].u, rows[-1].r
    if u[0] == 0:
        return "constant", None, rows
    if deg(r) >= deg(u) + f:
        return "degree", None, rows
    c = inverse(u[0])
    small, evaluator = scaled(u, c), scaled(r, c)
    found = [i for i in places(small) if i not in erased]
    if len(found) != deg(small):
        return "roots", None, rows
    full = times(small, locator(erased))
    return "found", {i: forney(evaluator, full, i, b) for i in sorted(found + list(erased))}, rows


def pairs(values) -> str:
    """Position and exponent of the value, as 3:5 10:9."""
    return " ".join(f"{i}:{names([v])}" for i, v in values.items())


def tally(erased) -> Counter:
    """Outcomes of all 65536 sequences of four syndromes with these positions erased."""
    out = Counter()
    for s, weight in symbol_sequences():
        out[decode(list(s), erased)[0]] += weight
    return out


def beyond(erased, errors: int) -> Counter:
    """Outcomes for every pattern of that many errors outside the erased positions, the first value scaled to 1."""
    out = Counter()
    rest = [i for i in range(15) if i not in erased]
    for places_ in combinations(rest, errors):
        for code in range(15 ** (errors - 1)):
            values = [1] + [EXP[code // 15 ** k % 15] for k in range(errors - 1)]
            out[decode(sequence(tuple(zip(places_, values)), 4), erased)[0]] += 15
    return out


def patterns(f: int) -> int:
    """How many patterns with f erased positions satisfy 2e + f <= 4 in the code over GF(16) of length 15."""
    total, ways = 0, 1
    for e in range((4 - f) // 2 + 1):
        total += ways * 15 ** e
        ways = ways * (15 - f - e) // (e + 1)
    return 16 ** f * total


def searching() -> None:
    section("The search for the roots of the running example")
    rows = chien(THREE_LOCATOR)
    stated = ("0 4 0 5|8", "0 3 13 2|zero", "0 2 11 14|1", "0 1 9 11|10", "0 0 7 8|11", "0 14 5 5|3", "0 13 3 2|zero",
              "0 12 1 14|8", "0 11 14 11|3", "0 10 12 8|6", "0 9 10 5|9", "0 8 8 2|8", "0 7 6 14|12",
              "0 6 4 11|zero", "0 5 2 8|5")
    for i, (registers, total) in enumerate(rows):
        same(f"registers and sum at position {i}", names(registers) + "|" + names([total]), stated[i])
    same("positions with sum zero", listed(i for i, row in enumerate(rows) if row[1] == 0), "1 6 13")
    require("each sum is the locator at alpha^(-i)",
            all(total == value(THREE_LOCATOR, EXP[-i % 15]) for i, (_, total) in enumerate(rows)))
    same("odd registers at position 1, added", names([rows[1][0][1] ^ rows[1][0][3]]), "6")
    last = [max(p) + 1 for p in combinations(range(15), 3)]
    same("positions tried up to the last error, all three-error patterns", f"{sum(last)}/{len(last)}", "5460/455")
    same("their mean", sum(last) // len(last), 12)

    section("Operations of the search")
    v, n = 3, 15
    same("power by power, Horner and search, n = 15, v = 3",
         ((n - 1) * (2 * v - 1), (n - 1) * v, (n - 1) * v), (70, 42, 42))
    v, n = 8, 255
    same("the same for n = 255, v = 8", ((n - 1) * (2 * v - 1), (n - 1) * v, (n - 1) * v), (3810, 2032, 2032))
    same("XOR gates of the multipliers by alpha^(-1) to alpha^(-8)",
         listed(constant_xors(EXP[-k % 15]) for k in range(1, 9)), "1 3 6 8 9 8 6 6")
    same("XOR gates for the three registers", sum(constant_xors(EXP[-k % 15]) for k in range(1, 4)), 10)


def values_of_errors() -> None:
    section("Forney's formula on the two symbol errors")
    s = sequence(SYMBOL_ERRORS, 4)
    same("syndromes", names(s), "5 10 4 10")
    full = locator([3, 10])
    evaluator = times(full, s)[:4]
    same("locator", names(full), "0 12 13")
    same("evaluator", names(trim(evaluator)), "5 4")
    same("derivative of the locator", names(derivative(full)), "12")
    same("evaluator at the two roots", names([value(evaluator, EXP[12]), value(evaluator, EXP[5])]), "2 6")
    same("values at positions 3 and 10", names([forney(evaluator, full, i) for i in (3, 10)]), "5 9")

    section("The same errors in a code whose first zero is 1")
    s = sequence(SYMBOL_ERRORS, 4, 0)
    same("syndromes", names(s), "6 5 10 4")
    evaluator = times(full, s)[:4]
    same("evaluator", names(trim(evaluator)), "6 11")
    same("evaluator at the two roots", names([value(evaluator, EXP[12]), value(evaluator, EXP[5])]), "14 11")
    same("quotients without the factor", names([forney(evaluator, full, i) for i in (3, 10)]), "2 14")
    same("values with the factor", names([forney(evaluator, full, i, 0) for i in (3, 10)]), "5 9")

    section("Binary codes")
    s = binary(THREE, 6)
    evaluator = trim(times(THREE_LOCATOR, s)[:6])
    same("evaluator of the running example", names(evaluator), "4 zero 5")
    same("derivative of its locator", names(derivative(THREE_LOCATOR)), "4 zero 5")
    same("value for syndromes 1 and alpha", names([forney([1], [1, EXP[1]], 1)]), "14")


def erasures() -> None:
    section("One error and two erasures")
    gamma = locator(ERASED)
    same("erasure locator", names(gamma), "0 7 1")
    s = sequence(SYMBOL_THREE, 4)
    same("syndromes", names(s), "4 11 8 14")
    same("modified syndromes", names(modified(s, ERASED)), "4 zero 7 10")
    outcome, values, rows = decode(s, ERASED)
    same("quotient", names(rows[-1].q), "2 5")
    same("remainder", names(rows[-1].r), "6 9 9")
    c = inverse(rows[-1].u[0])
    small, evaluator = scaled(rows[-1].u, c), scaled(rows[-1].r, c)
    same("error locator", names(small), "0 3")
    same("evaluator", names(evaluator), "4 7 7")
    full = times(small, gamma)
    same("product of the two locators", names(full), "0 4 8 4")
    same("its derivative", names(derivative(full)), "4 zero 4")
    roots = [EXP[-i % 15] for i in (3, 6, 10)]
    same("evaluator at positions 3, 6 and 10", names(value(evaluator, x) for x in roots), "1 5 3")
    same("derivative at positions 3, 6 and 10", names(value(derivative(full), x) for x in roots), "11 3 9")
    same("values", pairs(values), "3:5 6:2 10:9")
    same("outcome without the erasure information", decode(s)[0], "roots")
    register = synthesize(modified(s, ERASED)[2:])[-1]
    same("register for the last two modified syndromes", names(trim(register.poly)), "0 3")

    section("Every allowed number of errors and erasures, six syndromes")
    seed, cases, both, trimmed = 63, 0, True, True
    for f in range(7):
        for e in range((6 - f) // 2 + 1):
            for _ in range(10):
                order, draw = list(range(15)), []
                for k in range(14, 0, -1):
                    seed = seed * 16807 % 2147483647
                    j = seed % (k + 1)
                    order[k], order[j] = order[j], order[k]
                for k in range(e + f):
                    seed = seed * 16807 % 2147483647
                    draw.append(EXP[seed % 15] if k < e or seed % 16 else 0)
                seed = seed * 16807 % 2147483647
                b = seed % 15
                sent = dict(sorted(zip(order, draw)))
                erased = tuple(order[e:e + f])
                s = sequence(tuple(sent.items()), 6, b)
                for limit in (6 - (6 - f) // 2, (6 - f) // 2 + f):
                    both = both and decode(s, erased, b, limit)[1] == sent
                rest = modified(s, erased)[f:]
                last = synthesize(rest)[-1] if rest else None
                small = trim(last.poly) if last else [1]
                trimmed = trimmed and small == locator(sorted(order[:e])) and (last.length if last else 0) == e
                cases += 1
    same("patterns tried", cases, 160)
    require("the run returns each of them, with either stopping degree", both)
    require("the shortest register of the trimmed sequence is the error locator", trimmed)


def failures() -> None:
    section("All 65536 syndrome sequences, by the number of erasures")
    stated = {1: (3376, 3840, 58080, 240), 2: (50176, 3840, 3840, 7680), 3: (4096, 0, 61440, 0), 4: (65536, 0, 0, 0)}
    for f in range(1, 5):
        out = tally(tuple(range(f)))
        same(f"f = {f}: found, constant term, degree, roots",
             tuple(out[k] for k in ("found", "constant", "degree", "roots")), stated[f])
        same(f"f = {f}: patterns within the bound", patterns(f), stated[f][0])
    same("f = 0: patterns within the bound", patterns(0), 23851)
    same("percent accepted for f = 0 to 4", listed(f"{100 * patterns(f) / 65536:.2f}" for f in range(5)),
         "36.39 5.15 76.56 6.25 100.00")

    section("Patterns beyond the bound")
    for erased, e, total, wrong in ((ERASED, 2, 17550, 12870), ((10,), 2, 20475, 0), ((3, 6, 10), 1, 180, 0),
                                    ((3, 6, 10), 2, 14850, 990)):
        out = beyond(erased, e)
        same(f"f = {len(erased)}, e = {e}: patterns and wrong results", (sum(out.values()), out["found"]),
             (total, wrong))
    same("two errors with two needless erasures at 0 and 6", pairs(decode(sequence(SYMBOL_ERRORS, 4), (0, 6))[1]),
         "0:3 6:14 12:6")


def worked() -> None:
    section("Worked examples")
    four = [1, EXP[12], EXP[9], EXP[12]]
    same("four errors, sums of the search", names(t for _, t in chien(four)), "7 11 6 7 10 6 3 6 12 2 14 13 13 13 4")
    same("four errors, positions found", listed(places(four)), "none")

    s = sequence(SYMBOL_ERRORS, 4)
    same("an erased symbol that was right, modified syndromes", names(modified(s, ERASED)), "5 3 7 10")
    outcome, values, rows = decode(s, ERASED)
    same("its remainder and multiplier", names(rows[-1].r) + "|" + names(rows[-1].u), "7 0 12|2 5")
    same("its values", pairs(values), "3:5 6:zero 10:9")

    gone, error = (2, 5, 8, 11), 6
    received = CODEWORD
    for i in gone:
        received &= ~(1 << i)
    received ^= 1 << error
    same("the binary word sent", format(CODEWORD, "015b"), "101100100011110")
    same("with four erased bits set to 0 and one error", format(received, "015b"), "101000001011010")
    wrong = [i for i in range(15) if (received ^ CODEWORD) >> i & 1]
    same("positions that differ", listed(wrong), "2 6 8 11")
    s = binary(wrong, 6)
    same("syndromes", names(s), "4 8 5 1 5 10")
    same("erasure locator", names(locator(gone)), "0 14 13 12 11")
    same("modified syndromes", names(modified(s, gone)), "4 13 14 12 3 9")
    outcome, values, rows = decode(s, gone)
    same("remainder and multiplier", names(rows[-1].r) + "|" + names(rows[-1].u), "4 9 9 14|0 6")
    same("values", pairs(values), "2:0 5:zero 6:0 8:0 11:0")
    filled = received
    for i in gone:
        filled ^= 1 << i
    other = [i for i in range(15) if (filled ^ CODEWORD) >> i & 1]
    same("with the erased bits set to 1, positions that differ", listed(other), "5 6")

    s = sequence(SYMBOL_ERRORS, 4)
    same("one erasure at 0, two errors: modified syndromes", names(modified(s, (0,))), "5 0 2 2")
    outcome, _, rows = decode(s, (0,))
    same("remainder and multiplier", names(rows[-1].r) + "|" + names(rows[-1].u), "3 8 6|13 13")
    same("outcome", outcome, "degree")


def exercises() -> None:
    section("Exercises")
    same("search on 1 + a^7 x + a x^2", listed(places([1, EXP[7], EXP[1]])), "6 10")
    same("last position from the product", names([mul(EXP[5], inverse(mul(EXP[1], EXP[6])))]), "13")
    s = [EXP[8], EXP[14], EXP[5], EXP[11]]
    one = locator([6])
    same("value of the single error", names([forney(trim(times(one, s)[:4]), one, 6)]), "2")
    s = sequence(((0, 1), (1, EXP[2]), (2, EXP[1])), 4)
    same("three erasures: syndromes", names(s), "0 2 6 10")
    same("three erasures: locator", names(locator((0, 1, 2))), "0 10 11 3")
    same("three erasures: modified syndromes", names(modified(s, (0, 1, 2))), "0 4 13 zero")
    same("three erasures: values", pairs(decode(s, (0, 1, 2))[1]), "0:0 1:2 2:1")
    same("one erasure at 10, one error: modified syndromes",
         names(modified(sequence(SYMBOL_ERRORS, 4), (10,))), "5 5 8 11")
    outcome, values, rows = decode(sequence(SYMBOL_ERRORS, 4), (10,))
    same("remainder and multiplier", names(rows[-1].r) + "|" + names(rows[-1].u), "6 5|1 4")
    same("values", pairs(values), "3:5 10:9")
    same("chance that a random sequence passes, 2t = 4, f = 3", f"{patterns(3)}/{16 ** 4}", "4096/65536")


def main() -> None:
    print(f"  {'quantity':<66} {'computed':<16} chapter")
    searching()
    values_of_errors()
    erasures()
    failures()
    worked()
    exercises()
    print("\nAll chapter 63 numbers reproduced.")


if __name__ == "__main__":
    main()
