"""Reproduce the main numbers in chapter 62 of Error Correction Coding,
"Decoding with the Euclidean Algorithm".

Needs Python 3.10 or later and nothing beyond the standard library. Run it from
the repository root:

    python3 python/ch62_euclidean_algorithm_decoding.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees. The
field is GF(16) with alpha^4 = alpha + 1, and field elements are printed as
exponents of alpha, with "zero" for the element 0. A polynomial is a list of
coefficients with the constant term first.
"""

from itertools import product

from ch59_bch_codes import EXP, mul
from ch60_syndromes_and_the_key_equation import (ONE, SYMBOL_ERRORS, THREE, TWO, binary, elimination_cost, inverse,
                                                 listed, locator, names, places, require, same, section, spectrum,
                                                 times_mod)
from ch61_berlekamp_massey_algorithm import binary_word_syndromes, synthesize


def trim(poly) -> list:
    """The polynomial without its leading zeros. The zero polynomial is []."""
    out = list(poly)
    while out and out[-1] == 0:
        out.pop()
    return out


def deg(poly) -> int:
    """The degree, with -1 for the zero polynomial."""
    return len(trim(poly)) - 1


def plus(a, b) -> list:
    n = max(len(a), len(b))
    return trim([(a[i] if i < len(a) else 0) ^ (b[i] if i < len(b) else 0) for i in range(n)])


def times(a, b) -> list:
    return trim(times_mod(a, b, len(a) + len(b))) if a and b else []


def scaled(poly, c: int) -> list:
    return [mul(c, v) for v in poly]


def divide(f, g, tally) -> tuple:
    """Quotient and remainder. tally is [multiplications, inversions]."""
    rest, g = list(f), trim(g)
    b = len(g) - 1
    e = len(rest) - 1 - b
    lead = inverse(g[-1])
    tally[1] += 1
    q = [0] * (e + 1)
    for k in range(e, -1, -1):
        q[k] = mul(rest[k + b], lead)
        tally[0] += 1 + b
        for j in range(b + 1):
            rest[k + j] ^= mul(q[k], g[j])
    return q, trim(rest)


class Row:
    """One row of the run: quotient, remainder and the two multipliers."""

    def __init__(self, q, r, u, w):
        self.q, self.r, self.u, self.w = q, r, u, w


def euclid(s, tally=None, limit=None) -> list:
    """Rows -1, 0, 1, ... for x^(2t) and S(x), up to the first remainder of degree below t.

    A different limit on the degree may be given, to look past the stopping step.
    """
    tally = [0, 0] if tally is None else tally
    top = [0] * len(s) + [1]
    limit = len(s) // 2 if limit is None else limit
    rows = [Row([], top, [], [1]), Row([], trim(s), [1], [])]
    while deg(rows[-1].r) >= limit:
        before, last = rows[-2], rows[-1]
        q, r = divide(before.r, last.r, tally)
        if len(rows) == 2:
            tally[0] -= 1                               # x^(2t) has leading coefficient 1
        else:
            tally[0] += len(q) * len(last.u)            # u_0 = 1 costs nothing
        rows.append(Row(q, r, plus(before.u, times(q, last.u)), plus(before.w, times(q, last.w))))
    return rows


def solve(s, tally=None) -> tuple:
    """The scaled pair u/u(0), r/u(0) at the stopping step, or None when u(0) = 0."""
    tally = [0, 0] if tally is None else tally
    last = euclid(s, tally)[-1]
    if last.u[0] == 0:
        return None
    if deg(last.u) == 0:
        return last.u, last.r
    c = inverse(last.u[0])
    tally[1] += 1
    tally[0] += deg(last.u) + len(last.r)
    return scaled(last.u, c), scaled(last.r, c)


def cost(s) -> tuple:
    tally = [0, 0]
    solve(s, tally)
    return tuple(tally)


def outcome(s) -> str:
    """The first test that fails, in the order the chapter gives them, or 'pass'."""
    last = euclid(s)[-1]
    if last.u[0] == 0:
        return "constant"
    if deg(last.r) >= deg(last.u):
        return "degree"
    return "pass" if len(places(last.u)) == deg(last.u) else "roots"


def register(s) -> tuple:
    """Length and trimmed register of the Berlekamp-Massey algorithm after all of s."""
    if not s:
        return 0, [1]
    last = synthesize(s)[-1]
    return last.length, trim(last.poly)


def symbol_sequences() -> list:
    """One of each 15 scaled sequences of four symbols, with its weight, and the zero sequence."""
    out = [((0, 0, 0, 0), 1)]
    for s in product(range(16), repeat=4):
        if next((v for v in s if v), 0) == 1:
            out.append((s, 15))
    return out


def regular(t: int) -> list:
    """2t symbols for which t divisions in a row have quotients of degree 1."""
    for k in range(1, 2000):
        state, s = k, []
        for _ in range(2 * t):
            state = (1103 * state + 377) % 65537
            s.append(state % 16)
        rows = euclid(s)
        if len(rows) == t + 2 and all(len(x.q) == 2 for x in rows[2:]) and rows[-1].u[0] and len(rows[-1].r) == t:
            return s
    raise SystemExit("no regular sequence found")


def show(s, stated) -> None:
    """Print each row as 'quotient / remainder / multiplier' against the chapter's table."""
    for i, (row, text) in enumerate(zip(euclid(s)[1:], stated, strict=True)):
        same(f"row {i}: quotient | remainder | multiplier",
             f"{names(row.q) or '-'} | {names(row.r) or '0'} | {names(row.u)}", text)


def check(s) -> None:
    """The invariant, the degree relation, the cross product and the single stopping step."""
    t = len(s) // 2
    rows = euclid(s, limit=0)
    top = rows[0].r
    stops = 0
    for i, row in enumerate(rows):
        if plus(times(row.u, trim(s)), times(row.w, top)) != trim(row.r):
            raise SystemExit("the invariant fails")
        if i:
            before = rows[i - 1]
            if deg(row.u) + deg(before.r) != 2 * t:
                raise SystemExit("the degree relation fails")
            if plus(times(row.u, before.w), times(before.u, row.w)) != [1]:
                raise SystemExit("the cross product fails")
            stops += deg(row.u) <= t and deg(row.r) < t
    if stops != 1:
        raise SystemExit("the stopping step is not single")


def backward(s) -> int:
    """Compare each multiplier before the stop with the register of the reversed syndromes."""
    t, seen = len(s) // 2, 0
    rows = euclid(s)
    turned = list(reversed(s))
    for row, after in zip(rows[1:], rows[2:]):
        d, n = deg(row.u), deg(row.u) + deg(after.u) - 1
        flipped = trim(scaled(list(reversed(row.u)), inverse(row.u[-1])))
        if deg(row.r) < t or register(turned[:n]) != (d, flipped):
            raise SystemExit("a multiplier is not the register of the reversed syndromes")
        seen += 1
    return seen


def agree(s) -> None:
    """The scaled result against the register of the Berlekamp-Massey algorithm."""
    length, poly = register(s)
    pair = solve(s)
    if (pair is not None) != (length <= len(s) // 2):
        raise SystemExit("the constant term and the length disagree")
    if pair and (trim(pair[0]) != poly or max(deg(pair[0]), deg(pair[1]) + 1) != length):
        raise SystemExit("the two algorithms disagree")


def opening() -> None:
    section("Dividing x^6 by the syndrome polynomial, errors at 1, 6 and 13")
    s = binary(THREE, 6)
    same("S_1 to S_6", names(s), "4 8 9 1 0 3")
    same("inverse of the leading coefficient", names([inverse(s[5])]), "12")
    first = [mul(EXP[12], v) for v in s]
    same("alpha^12 x times S(x), from x to x^6", names(first), "1 5 6 13 12 0")
    second = [mul(EXP[9], v) for v in s]
    same("alpha^9 times S(x)", names(second), "13 2 3 10 9 12")
    show(s, ("- | 4 8 9 1 0 3 | 0", "9 12 | 13 5 11 7 10 | 9 12", "zero 8 | 4 14 10 0 | 0 2 5",
             "13 10 | 14 zero 0 | 10 14 10 0"))
    rows = euclid(s)
    same("degrees of the remainders, from x^6", listed(deg(x.r) for x in rows), "6 5 4 3 2")
    same("degrees of the multipliers, from u_0", listed(deg(x.u) for x in rows[1:]), "0 1 2 3")
    same("inverse of the constant term", names([inverse(rows[-1].u[0])]), "5")
    pair = solve(s)
    same("scaled multiplier, the locator polynomial", names(pair[0]), "0 4 0 5")
    same("scaled remainder, the evaluator polynomial", names(pair[1]), "4 zero 5")
    require("the multiplier is the product over the three errors", pair[0] == locator(THREE))
    same("positions of the roots", listed(places(pair[0])), "1 6 13")
    same("the other multiplier w_3", names(rows[-1].w), "0 6 3")


def beyond() -> None:
    section("One division too many")
    rows = euclid(binary(THREE, 6), limit=0)
    same("u_4", names(rows[5].u), "10 14 14 zero 0")
    same("r_4", names(rows[5].r), "14")
    same("degrees of u_4 and u_5", listed(deg(x.u) for x in rows[5:]), "4 6")
    same("r_5", names(rows[6].r) or "0", "0")


def proofs(words, symbols) -> None:
    section("The identities behind the method, over every syndrome")
    for s in words + [s for s, _ in symbols]:
        check(s)
        agree(s)
    same("sequences for the (15,5) code", len(words), 1024)
    same("sequences for the symbol code", sum(k for _, k in symbols), 65536)
    require("invariant, degree relation, cross product, one stopping step", True)
    require("scaled result equals the Berlekamp-Massey register, or both exceed t", True)
    same("multipliers before the stop, (15,5) code", sum(backward(s) for s in words), 2808)
    same("multipliers before the stop, symbol code", sum(k * backward(s) for s, k in symbols), 122880)
    require("each is the register of the syndromes read backwards", True)


def outcomes(words, symbols) -> None:
    section("The outcome of the three tests")
    kinds = ("pass", "constant", "degree", "roots")
    found = [outcome(s) for s in words]
    same("(15,5) code: pass, constant, degree, roots", listed(found.count(k) for k in kinds), "576 48 0 400")
    table = dict.fromkeys(kinds, 0)
    for s, k in symbols:
        table[outcome(s)] += k
    same("symbol code: pass, constant, degree, roots", listed(table[k] for k in kinds), "23851 3855 3630 34200")
    same("symbol code: failures in all", 65536 - table["pass"], 41685)
    same("symbol code: patterns of at most two errors", 1 + 15 * 15 + 105 * 225, 23851)
    same("binary code: patterns of at most three errors", 1 + 15 + 105 + 455, 576)
    runs = [len(euclid(s)) - 2 for s in words]
    same("(15,5) code: runs with 0, 1, 2 and 3 divisions", listed(runs.count(k) for k in range(4)), "1 48 165 810")


def together() -> None:
    section("Beside the Berlekamp-Massey algorithm")
    s = binary(THREE, 6)
    steps = synthesize(s)
    same("register after S_1, S_2", names(trim(steps[1].poly)), "0 4")
    same("register after S_1 to S_4", names(trim(steps[3].poly)), "0 4 4")
    same("register after S_1 to S_6", names(trim(steps[5].poly)), "0 4 0 5")
    rows = euclid(s)
    same("u_1 with constant term 1", names(scaled(rows[2].u, inverse(rows[2].u[0]))), "0 3")
    same("u_2 with constant term 1", names(scaled(rows[3].u, inverse(rows[3].u[0]))), "0 2 5")
    turned = list(reversed(s))
    same("the syndromes backwards", names(turned), "3 0 1 9 8 4")
    steps = synthesize(turned)
    for n, i, text in ((2, 2, "0 12"), (4, 3, "0 12 10"), (6, 4, "0 10 14 10")):
        u = rows[i].u
        same(f"backwards, register after {n} symbols", names(trim(steps[n - 1].poly)), text)
        same(f"u_{i - 1} read backwards over its leading coefficient",
             names(scaled(list(reversed(u)), inverse(u[-1]))), text)


def several_bits() -> None:
    section("A run over symbols of four bits, alpha^5 at 3 and alpha^9 at 10")
    s = spectrum(SYMBOL_ERRORS, 4)
    show(s, ("- | 5 10 4 10 | 0", "14 5 | 4 13 14 | 14 5", "0 11 | 8 7 | 3 0 1"))
    pair = solve(s)
    same("inverse of the constant term", names([inverse(EXP[3])]), "12")
    same("locator polynomial", names(pair[0]), "0 12 13")
    same("evaluator polynomial", names(pair[1]), "5 4")
    same("positions of the roots", listed(places(pair[0])), "3 10")
    same("multiplications and inversions", cost(s), (21, 3))


def operations(words, symbols) -> None:
    section("Counting operations")
    same("three errors: multiplications and inversions", cost(binary(THREE, 6)), (45, 4))
    for t in range(1, 17):
        if cost(regular(t)) != (4 * t * t + 4 * t - 3, t + 1):
            raise SystemExit(f"the count for the regular case fails at t = {t}")
    require("regular case for t = 1 to 16: 4t^2 + 4t - 3 and t + 1", True)
    for t, stated in ((2, "21 9 10 7"), (3, "45 19 22 20"), (4, "77 33 39 42"), (8, "285 129 157 260"),
                      (9, "357 163 199 357"), (16, "1085 513 633 1736")):
        omega = t * (t - 1) // 2
        same(f"t = {t}: Euclid, BM, BM with evaluator, elimination with it",
             f"{4 * t * t + 4 * t - 3} {2 * t * t + 1} {2 * t * t + 1 + omega} {elimination_cost(t) + omega}", stated)
    same("largest count over the 1024 values", max(cost(s) for s in words), (45, 4))
    same("largest count over the symbol sequences", max(cost(s) for s, _ in symbols), (21, 3))


def examples() -> None:
    section("Worked examples")
    s = binary((0, 5, 10), 6)
    same("errors at 0, 5 and 10", names(s), "zero zero 0 zero zero 0")
    show(s, ("- | zero zero 0 zero zero 0 | 0", "zero 0 | zero zero zero 0 | zero 0",
             "zero zero 0 | zero zero 0 | 0 zero zero 0"))
    s = spectrum(((6, EXP[2]),), 4)
    same("one error of value alpha^2 at 6", names(s), "8 14 5 11")
    show(s, ("- | 8 14 5 11 | 0", "13 4 | 6 | 13 4"))
    same("locator and evaluator", " | ".join(names(p) for p in solve(s)), "0 6 | 8")
    s = binary((0, 1, 2, 3), 6)
    same("errors at 0, 1, 2 and 3", names(s), "12 9 12 3 0 9")
    last = euclid(s)[-1]
    same("last multiplier and remainder", f"{names(last.u)} | {names(last.r)}", "5 2 14 2 | 2 zero 2")
    same("scaled multiplier", names(solve(s)[0]), "0 12 9 12")
    same("roots", listed(places(last.u)), "none")
    s = [0, 0, 0, 0, 1, 0]
    show(s, ("- | zero zero zero zero 0 | 0", "zero zero 0 | 0 | zero zero 0"))
    same("outcome", outcome(s), "constant")
    s = spectrum(((0, 1), (1, EXP[2]), (2, EXP[1])), 4)
    same("three errors in the symbol code", names(s), "0 2 6 10")
    show(s, ("- | 0 2 6 10 | 0", "1 5 | 1 11 | 1 5"))
    same("outcome", outcome(s), "degree")
    same("position of the root", listed(places(euclid(s)[-1].u)), "4")


def exercises() -> None:
    section("Exercises")
    s = binary(TWO, 6)
    same("errors at 4 and 10", names(s), "2 4 11 8 zero 7")
    show(s, ("- | 2 4 11 8 zero 7 | 0", "zero 8 | zero 10 12 4 1 | zero 8", "9 6 | 2 | 0 2 14"))
    s = binary(ONE, 6)
    same("one error at 5", names(s), "5 10 0 5 10 0")
    show(s, ("- | 5 10 0 5 10 0 | 0", "10 0 | 0 | 10 0"))
    same("locator and evaluator", " | ".join(names(p) for p in solve(s)), "0 5 | 5")
    s = binary((3, 8, 10), 6)
    same("errors at 3, 8 and 10", names(s), "9 3 0 6 zero 0")
    show(s, ("- | 9 3 0 6 zero 0 | 0", "zero 0 | zero 9 3 0 6 | zero 0", "3 9 | 9 10 8 7 | 0 3 9",
             "2 14 | 11 zero 8 | 2 11 9 8"))
    same("locator and evaluator", " | ".join(names(p) for p in solve(s)), "0 9 7 6 | 9 zero 6")
    same("syndromes 0, 1, 0, 0", outcome([0, 1, 0, 0]), "degree")
    same("syndromes 0, 0, 1, 0", outcome([0, 0, 1, 0]), "constant")
    s = binary((0, 1, 2, 4), 6)
    same("errors at 0, 1, 2 and 4", names(s), "2 4 9 8 5 3")
    same("last multiplier", names(euclid(s)[-1].u), "3 5 5 11")
    same("scaled multiplier", names(solve(s)[0]), "0 2 2 8")
    same("positions of the roots", listed(places(solve(s)[0])), "5 8 10")
    same("t = 4: Euclid, BM with evaluator", f"{4 * 16 + 16 - 3} {2 * 16 + 1 + 6}", "77 39")


def main() -> None:
    print(f"  {'quantity':<66} {'computed':<16} chapter")
    words, symbols = binary_word_syndromes(), symbol_sequences()
    opening()
    beyond()
    proofs(words, symbols)
    outcomes(words, symbols)
    together()
    several_bits()
    operations(words, symbols)
    examples()
    exercises()
    print("\nAll chapter 62 numbers reproduced.")


if __name__ == "__main__":
    main()
