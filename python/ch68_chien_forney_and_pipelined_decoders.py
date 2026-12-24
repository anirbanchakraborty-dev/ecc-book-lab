"""Reproduce the numbers in chapter 68 of Error Correction Coding,
"Chien, Forney, and Pipelined Decoders".

Run it from the repository root:

    python3 python/ch68_chien_forney_and_pipelined_decoders.py

It needs only the standard library of Python 3.10 or later. Elements of a field are
printed as exponents of alpha, with "zero" for the element 0. A polynomial is a list
with the constant term first. The decoder is a cycle model: every register is a
variable that changes once per clock, and nothing passes between two stages except
through a register.

The rules of the gate counts are the ones of chapter 66. A constant multiplier costs
w - 1 two-input XOR gates for every row of its matrix with w ones, and shares nothing.
The constant 1 costs nothing. An adder of two symbols costs m XOR gates. Registers,
switches, AND gates, the test for zero and control are not counted. General
multipliers and inverters are outside the XOR count and are counted as units.
"""

from __future__ import annotations

from itertools import combinations
from itertools import product as every

from ch60_syndromes_and_the_key_equation import require, same, section
from ch66_rs_encoder_and_syndrome_architectures import F16, F1024, Field, levels, names

F256 = Field(8, 0b100011101)
CLOCK = 664.0625


def degree(p: list) -> int:
    return max((i for i, c in enumerate(p) if c), default=-1)


def syndromes(f: Field, pattern: dict, t: int, b: int) -> list:
    out = []
    for j in range(2 * t):
        total = 0
        for i, y in pattern.items():
            total ^= f.mul(y, f.a(i * (b + j)))
        out.append(total)
    return out


# ------------------------------------------------------------------ the solver


def array_step(f: Field, d: list, th: list, g: int, k: int, z: int | None) -> tuple:
    """One clock of the row of cells. With z it multiplies the register by 1 + zx."""
    down = d[1:] + [0]
    if z is not None:
        new = [a ^ f.mul(z, c) for a, c in zip(down, d)]
        return new, new[:], 1, 0
    d0 = d[0]
    new = [f.mul(g, a) ^ f.mul(d0, c) for a, c in zip(down, th)]
    if d0 and k >= 0:
        return new, down, d0, -k - 1
    return new, th, g, k + 1


def start(s: list, wide: bool) -> list:
    """The first contents: 3t + 1 cells, or 4t + 1 for erasures."""
    r = len(s)
    return s + [0] * (r if wide else r // 2) + [1]


def solve(f: Field, s: list, places=(), wide: bool = False, trace=None) -> tuple:
    """Returns the locator, the high part and k."""
    d = start(s, wide)
    split = len(s) if wide else len(s) // 2
    th, g, k = d[:], 1, 0
    if trace is not None:
        trace.append(d)
    for c in range(len(s)):
        z = f.a(places[c]) if c < len(places) else None
        d, th, g, k = array_step(f, d, th, g, k, z)
        if trace is not None:
            trace.append(d)
    return d[split:], d[:split], k


# ------------------------------------------------------------------ the search


class Search:
    """p lanes over the positions n - 1 down to 0, with the values beside them."""

    def __init__(self, f: Field, n: int, p: int, t: int, b: int, lam: list, high: list):
        self.f, self.p = f, p
        self.steps = list(range(len(lam)))
        self.shifts = [k + b + 2 * t for k in range(len(high))]
        self.r = [f.mul(c, f.a(-k * n)) for k, c in zip(self.steps, lam)]
        self.w = [f.mul(c, f.a(-e * n)) for e, c in zip(self.shifts, high)]

    def lanes(self) -> list:
        """The odd sum, the whole sum and the sum of the high part in every lane."""
        f, out = self.f, []
        for j in range(1, self.p + 1):
            odd = even = top = 0
            for k, c in zip(self.steps, self.r):
                v = f.mul(c, f.a(k * j))
                if k & 1:
                    odd ^= v
                else:
                    even ^= v
            for e, c in zip(self.shifts, self.w):
                top ^= f.mul(c, f.a(e * j))
            out.append((odd, odd ^ even, top))
        return out

    def step(self) -> None:
        f, p = self.f, self.p
        self.r = [f.mul(c, f.a(k * p)) for k, c in zip(self.steps, self.r)]
        self.w = [f.mul(c, f.a(e * p)) for e, c in zip(self.shifts, self.w)]


def find(f: Field, n: int, p: int, t: int, b: int, lam: list, high: list) -> tuple:
    """Run a search. Returns {position: value} and the clock of every zero."""
    unit = Search(f, n, p, t, b, lam, high)
    found, clocks = {}, []
    for c in range(-(-n // p)):
        for j, (odd, total, top) in enumerate(unit.lanes(), 1):
            i = n - c * p - j
            if i >= 0 and total == 0:
                found[i] = f.mul(top, f.inv(odd)) if odd else 0
                clocks.append(c)
        unit.step()
    return found, clocks


def zeros(f: Field, n: int, lam: list) -> int:
    """The number of zeros among the inverses of the n locators."""
    logs = [(i, f.log[c]) for i, c in enumerate(lam) if c]
    count = 0
    for i in range(n):
        total = 0
        for k, e in logs:
            total ^= f.exp[(e - k * i) % f.n]
        count += total == 0
    return count


# ---------------------------------------------------------------- the decoder


def decoder(f: Field, n: int, t: int, b: int, p: int, words: list, units: int,
            d: int, hold: bool, fold: int = 1, erased=None) -> tuple:
    """Clock a whole decoder. Words follow each other without a gap, p divides n.

    The search is read d clocks late, which stands for d registers in the path of
    the values. A step of the solver takes fold clocks. erased lists the erased
    positions of every word and selects the longer array. Returns the groups that
    leave, as (clock, word, symbols), the verdicts with their clocks, and the largest
    number of groups in the memory."""
    width, solving, wide = n // p, 2 * t * fold, erased is not None
    syn, arrays, search = [0] * (2 * t), [None] * units, None
    pipe, memory, out, most = [], [], [], 0
    early, final, wanted, counts, pairs = {}, {}, {}, {}, {}
    delay = width + solving + d + (width if hold else 0)
    c = 0
    while len(out) < width * len(words):
        w, group = divmod(c, width)
        arriving = None
        if w < len(words):
            arriving = [words[w][n - 1 - group * p - j] for j in range(p)]
        # the lanes of the search, d clocks old
        pipe.append(None if search is None else (search[0], search[1], search[2].lanes()))
        late = pipe.pop(0) if len(pipe) > d else None
        if late is not None:
            word, clock, lanes = late
            for j, (odd, total, top) in enumerate(lanes, 1):
                if total == 0:
                    counts[word] = counts.get(word, 0) + 1
                    value = f.mul(top, f.inv(odd)) if odd else 0
                    pairs[word, n - clock * p - j] = value
        # the memory is read before the new group is written
        if c >= delay:
            word, g = divmod(c - delay, width)
            if word < len(words):
                good = final[word][1] if hold else early[word]
                out.append((c, word, [v ^ (pairs.get((word, n - 1 - g * p - j), 0) if good else 0)
                                      for j, v in enumerate(memory.pop(0))]))
        if late is not None and late[1] == width - 1:
            word = late[0]
            final[word] = (c, early[word] and counts.get(word, 0) == wanted[word])
        # the closing edge
        if arriving is not None:
            memory.append(arriving)
            most = max(most, len(memory))
        if search is not None:
            search[2].step()
            search = (search[0], search[1] + 1, search[2]) if search[1] < width - 1 else None
        for u in range(units):
            if arrays[u] is None:
                continue
            word, cells, th, g, k, done = arrays[u]
            done += 1
            if done % fold == 0:
                places, step = erased[word] if wide else [], done // fold - 1
                z = f.a(places[step]) if step < len(places) else None
                cells, th, g, k = array_step(f, cells, th, g, k, z)
            arrays[u] = (word, cells, th, g, k, done)
            if done == solving:
                assert search is None, "the search is still busy"
                split, marks = (2 * t, len(erased[word])) if wide else (t, 0)
                lam = cells[split:2 * split + 1]
                wanted[word] = (2 * t + marks - k) // 2
                early[word] = marks <= 2 * t and k >= 0 and degree(cells[split:]) == wanted[word]
                search = (word, 0, Search(f, n, p, t, b, lam, cells[:split]))
                arrays[u] = None
        if arriving is not None:
            fresh = []
            for j in range(2 * t):
                v = f.mul(syn[j] if group else 0, f.a((b + j) * p))
                for lane, y in enumerate(arriving):
                    v ^= f.mul(y, f.a((b + j) * (p - 1 - lane)))
                fresh.append(v)
            syn = fresh
            if group == width - 1:
                assert arrays[w % units] is None, "the array is still busy"
                cells = start(syn, wide)
                arrays[w % units] = (w, cells, cells[:], 1, 0, 0)
        c += 1
    return out, final, most


def received(pattern: dict, n: int) -> list:
    """The zero codeword with these errors added."""
    return [pattern.get(i, 0) for i in range(n)]


def altered(out: list, word: int, other: list, n: int) -> list:
    """The positions where one word leaves the decoder different from other."""
    left = [v for _, w, group in out if w == word for v in group]
    return sorted(i for i in range(n) if left[n - 1 - i] != other[i])


# ------------------------------------------------------------------ the counts


def search_gates(f: Field, n: int, p: int, terms: list, adders: int) -> tuple:
    """Constant multipliers other than by 1, their XOR gates, the gates that load a
    shortened code, and the gates of the adders, with so many adders in every lane."""
    lanes = [e * j % f.n for e in terms for j in range(1, p + 1)]
    load = [-e * n % f.n for e in terms]
    return (sum(1 for e in lanes if e), sum(f.cost(f.a(e)) for e in lanes),
            sum(f.cost(f.a(e)) for e in load), p * adders * f.m)


def exponents(t: int, b: int, erasures: bool = False) -> list:
    top = 2 * t if erasures else t
    return list(range(1, top + 1)) + [k + b + 2 * t for k in range(top)]


def whole(f: Field, n: int, t: int, b: int, p: int) -> tuple:
    return search_gates(f, n, p, exponents(t, b), 2 * t - 1)


def rows(field: Field, terms: list) -> int:
    """XOR levels of the slowest of these constant multipliers."""
    return max(levels(max(field.ones(field.a(e)))) for e in terms)


def least_cells(t: int, clocks: int) -> int:
    """The smallest number of physical cells with 2t ceil((3t+1)/P) <= clocks."""
    for cells in range(1, 3 * t + 2):
        if 2 * t * -(-(3 * t + 1) // cells) <= clocks:
            return cells
    return 0


def longest_wait(words: list, width: int) -> int:
    """One inverter takes one zero per clock in order. words lists, for every word,
    the clocks of its zeros within the word."""
    free = worst = 0
    for w, clocks in enumerate(words):
        for c in sorted(clocks):
            at = w * width + c
            free = max(free, at)
            worst = max(worst, free - at)
            free += 1
    return worst


class Draw:
    """x -> 16807 x mod 2^31 - 1, a generator that every language can repeat."""

    def __init__(self):
        self.x = 1

    def below(self, m: int) -> int:
        self.x = 16807 * self.x % 2147483647
        return self.x % m

    def pattern(self, f: Field, n: int, count: int) -> dict:
        out: dict = {}
        while len(out) < count:
            i = self.below(n)
            v = 1 + self.below(f.n)
            if i not in out:
                out[i] = v
        return out


# ------------------------------------------------------------------ the checks

TWO = {3: F16.a(5), 10: F16.a(9)}


def spaced(values) -> str:
    return " ".join(str(v) for v in values)


def by_hand() -> None:
    section("The word with two errors, searched clock by clock")
    f = F16
    s = syndromes(f, TWO, 2, 1)
    same("syndromes", names(f, s), "5 10 4 10")
    lam, high, k = solve(f, s)
    same("cells 0 and 1, the high part", names(f, high), "13 9")
    same("cells 2, 3 and 4, the locator", names(f, lam[:3]), "1 13 14")
    same("the counter", k, 0)
    stated = ["1 14 1 | 3 0 | 14 14", "1 0 3 | 8 6 | 7 14", "1 1 5 | 13 12 | 5 1",
              "1 2 7 | 3 3 | 13 zero", "1 3 9 | 8 9 | zero 12", "1 4 11 | 13 0 | 12 6",
              "1 5 13 | 3 6 | 14 2", "1 6 0 | 8 12 | 12 9", "1 7 2 | 13 3 | 13 8",
              "1 8 4 | 3 9 | 2 1", "1 9 6 | 8 0 | 2 2", "1 10 8 | 13 6 | zero 0",
              "1 11 10 | 3 12 | 7 10", "1 12 12 | 8 3 | 1 13", "1 13 14 | 13 9 | 5 10"]
    unit = Search(f, 15, 1, 2, 1, lam[:3], high)
    for c in range(15):
        odd, total, top = unit.lanes()[0]
        terms = [f.mul(x, f.a(e)) for e, x in zip(unit.steps, unit.r)]
        tops = [f.mul(x, f.a(e)) for e, x in zip(unit.shifts, unit.w)]
        same(f"clock {c + 1}, position {14 - c}: terms, high terms, sums",
             f"{names(f, terms)} | {names(f, tops)} | {names(f, [total, top])}", stated[c])
        unit.step()
    found, clocks = find(f, 15, 1, 2, 1, lam, high)
    same("positions found", spaced(found), "10 3")
    same("their values", names(f, list(found.values())), "9 5")
    found, clocks = find(f, 15, 3, 2, 1, lam, high)
    same("three lanes: clocks of the zeros", spaced(c + 1 for c in clocks), "2 4")
    same("load constants for n = 10, exponents 1, 2, 5, 6", names(f, [f.a(-e * 10) for e in (1, 2, 5, 6)]), "5 10 10 0")


def small_cases() -> None:
    section("Every pattern of at most two errors over GF(16)")
    f = F16
    for n, p, b, stated in ((15, 1, 1, 23851), (15, 3, 0, 23851), (10, 4, 7, 10276)):
        tried, good = 0, True
        for size in range(3):
            for where in combinations(range(n), size):
                for vals in every(range(1, 16), repeat=size):
                    pattern = dict(zip(where, vals))
                    lam, high, k = solve(f, syndromes(f, pattern, 2, b))
                    found, _ = find(f, n, p, 2, b, lam[:3], high)
                    good = good and found == pattern and k == 4 - 2 * size
                    tried += 1
        same(f"patterns tried with n = {n}, p = {p}, b = {b}", tried, stated)
        require("the search returns every pattern, and k = 2t - 2v", good)
    lam, high, k = solve(f, syndromes(f, {4: f.a(2)}, 2, 1))
    same("one error: locator, high part, k", f"{names(f, lam[:3])} | {names(f, high)} | {k}", "3 7 zero | 10 zero | 2")
    found, clocks = find(f, 15, 1, 2, 1, lam, high)
    same("one error: position, value, clock", f"{spaced(found)} {names(f, list(found.values()))} {clocks[0] + 1}", "4 2 11")
    lam, high, k = solve(f, syndromes(f, {0: f.a(6), 14: f.a(3)}, 2, 1))
    found, clocks = find(f, 15, 1, 2, 1, lam, high)
    same("errors at both ends: clocks", spaced(c + 1 for c in clocks), "1 15")
    lam, high, k = solve(f, syndromes(f, {0: 1, 1: f.a(2), 2: f.a(1)}, 2, 1))
    same("a locator that lost its top coefficient, and k", f"{names(f, lam[:3])} | {k}", "12 1 zero | 0")


def gate_counts() -> None:
    section("XOR gates of the search with the high part beside it")
    f = F16
    for e, stated in ((1, 1), (2, 2), (5, 5), (6, 5)):
        same(f"GF(16): gates of the constant alpha^{e}", f.cost(f.a(e)), stated)
    for p, stated in ((1, "4 13 0 12"), (2, "8 35 0 24"), (3, "11 46 0 36")):
        same(f"t = 2, n = 15, p = {p}: multipliers, gates, load, adders", spaced(whole(f, 15, 2, 1, p)), stated)
    same("t = 2, n = 10, p = 1", spaced(whole(f, 10, 2, 1, 1)), "4 13 23 12")
    same("n = 12: load constants and their gates",
         f"{names(f, [f.a(-e * 12) for e in (1, 2, 5, 6)])} | {whole(f, 12, 2, 1, 1)[2]}", "3 6 0 3 | 11")
    same("GF(16): gates of the constant alpha^4", f.cost(f.a(4)), 5)
    same("b = 0, n = 15, p = 1", spaced(whole(f, 15, 2, 0, 1)), "4 13 0 12")
    table = ((1, "16 276 120 396"), (3, "48 947 360 1307"), (5, "80 1720 600 2320"),
             (15, "239 5443 1800 7243"), (17, "271 6181 2040 8221"), (51, "811 19365 6120 25485"))
    for p, stated in table:
        mults, gates, load, adders = whole(F256, 255, 8, 0, p)
        same(f"RS(255,239), p = {p}: multipliers, gates, adders, total", f"{mults} {gates} {adders} {gates + load + adders}", stated)
    mults, gates, load, adders = whole(F1024, 544, 15, 0, 32)
    same("RS(544,514), p = 32: multipliers, gates, load, adders", f"{mults} {gates} {load} {adders}", "959 35182 1215 9280")
    same("their sum", gates + load + adders, 45677)
    terms = exponents(15, 0)
    chain = sum(31 * F1024.cost(F1024.a(e)) + F1024.cost(F1024.a(32 * e)) for e in terms)
    same("the multipliers as a chain", chain, 17200)
    same("XOR levels: feedback constants, all constants",
         f"{rows(F1024, [32 * e for e in terms])} {rows(F1024, [j * e for e in terms for j in range(1, 33)])}", "3 4")
    same("XOR levels of the adders for 16 terms", levels(16), 4)
    for p, stated in ((1, "32 573 248"), (15, "479 11321 3720")):
        mults, gates, load, adders = search_gates(F256, 255, p, exponents(8, 0, True), 31)
        same(f"RS(255,239) with erasures, p = {p}: multipliers, gates, adders", f"{mults} {gates} {adders}", stated)


def inverters() -> None:
    section("One inverter behind the search")
    placements = [()] + [(a,) for a in range(3)] + [(a, b) for a in range(3) for b in range(a, 3)]
    worst = max(longest_wait(list(three), 3) for three in every(placements, repeat=3))
    same("t = 2, three clocks a word, all 1000 cases of three words", worst, 2)
    same("fifteen zeros at the end of a word, fifteen at the next start", longest_wait([[16] * 15, [0] * 15], 17), 28)
    lam, high, _ = solve(F16, syndromes(F16, {9: 1, 10: 1}, 2, 1))
    same("errors at 9 and 10 over GF(16), p = 3: clocks", spaced(c + 1 for c in find(F16, 15, 3, 2, 1, lam, high)[1]), "2 2")


def balance() -> None:
    section("Matching the stages")
    for p, stated in ((1, "255 1 2 208"), (3, "85 1 5 80"), (5, "51 1 9 48"),
                      (15, "17 1 25 16"), (17, "15 2 25 16"), (51, "5 4 25 16")):
        width = 255 // p
        units = -(-16 // width)
        cells = least_cells(8, width * units)
        same(f"RS(255,239), p = {p}: clocks a word, arrays, cells, solver",
             f"{width} {units} {cells} {16 * -(-25 // cells)}", stated)
    same("RS(544,514), p = 32: clocks a word, arrays", f"{544 // 32} {-(-30 // 17)}", "17 2")


def whole_decoder() -> None:
    section("The clocked decoder")
    f = F16
    bad = {0: 1, 1: f.a(2), 2: f.a(1)}
    patterns = [{}, {4: f.a(2)}, TWO, {0: f.a(6), 14: f.a(3)}, bad, {0: f.a(10)}]
    words, sent = [received(q, 15) for q in patterns], received({}, 15)
    for p, units, clocks in ((1, 1, ("20 34", "35 49")), (3, 1, ("10 14", "15 19")), (5, 2, ("8 10", "11 13"))):
        for hold in (False, True):
            out, final, most = decoder(f, 15, 2, 1, p, words, units, 1, hold)
            same(f"p = {p}, arrays {units}, {'waits' if hold else 'releases'}: first and last group of a word",
                 f"{out[0][0]} {out[15 // p - 1][0]}", clocks[hold])
            same("  groups in the memory", most, out[0][0])
            require("  every group leaves one clock after the last",
                    [c for c, _, _ in out] == list(range(out[0][0], out[0][0] + len(out))))
            require("  five words are corrected, the bad one leaves as it came",
                    all(altered(out, w, sent, 15) == ([0, 1, 2] if w == 4 else []) for w in range(6)))
    three = {0: 1, 1: f.a(10), 2: f.a(13)}
    s = syndromes(f, three, 2, 1)
    lam, high, k = solve(f, s)
    same("three errors, n = 10: syndromes", names(f, s), "11 9 12 2")
    same("  locator, k", f"{names(f, lam[:3])} | {k}", "5 7 9 | 0")
    found, clocks = find(f, 10, 1, 2, 1, lam, high)
    same("  found within the word: position, value, clock",
         f"{spaced(found)} {names(f, list(found.values()))} {clocks[0] + 1}", "7 3 3")
    same("  zeros over all fifteen positions", spaced(find(f, 15, 1, 2, 1, lam, high)[0]), "12 7")
    word = received(three, 10)
    for hold, stated in ((False, "7"), (True, "none")):
        out, final, _ = decoder(f, 10, 2, 1, 1, [word], 1, 1, hold)
        same(f"  symbols altered by a decoder that {'waits' if hold else 'releases'}",
             spaced(altered(out, 0, word, 10)) or "none", stated)
        require("  the verdict is a failure", not final[0][1])


def two_codes() -> None:
    section("RS(255,239) and RS(544,514) in the clocked decoder")
    draw = Draw()
    f = F256
    words = [received(draw.pattern(f, 255, c), 255) for c in (8, 0, 3, 8)]
    for fold, p, hold, stated in ((13, 1, False, "466 720"), (13, 1, True, "721 975"), (1, 1, False, "274 528"),
                                  (1, 15, False, "36 52"), (1, 15, True, "53 69")):
        out, final, most = decoder(f, 255, 8, 0, p, words, 1, 3, hold, fold)
        same(f"RS(255,239), p = {p}, solver {16 * fold}, {'waits' if hold else 'releases'}: first, last",
             f"{out[0][0]} {out[255 // p - 1][0]}", stated)
        require("  memory equals the first clock, and all words are corrected",
                most == out[0][0] and not any(any(g) for _, _, g in out))
    f = F1024
    words = [received(draw.pattern(f, 544, c), 544) for c in (15, 0, 7, 15, 1)]
    for hold, stated in ((False, "50 66"), (True, "67 83")):
        out, final, most = decoder(f, 544, 15, 0, 32, words, 2, 3, hold)
        same(f"RS(544,514), p = 32, two arrays, {'waits' if hold else 'releases'}: first, last",
             f"{out[0][0]} {out[16][0]}", stated)
        require("  memory equals the first clock, and all words are corrected",
                most == out[0][0] and not any(any(g) for _, _, g in out))
    for clocks, stated in ((50, "75.3"), (67, "100.9")):
        same(f"{clocks} clocks of 664.0625 MHz in nanoseconds", f"{clocks * 1000 / CLOCK:.1f}", stated)
    same("bits of 50 and of 67 groups of 32 symbols", f"{50 * 320} {67 * 320}", "16000 21440")
    same("bits of 466 and of 721 bytes", f"{466 * 8} {721 * 8}", "3728 5768")


def failures() -> None:
    section("When the zeros are counted")
    f = F16
    tally = {"accepted": 0, "refused at the start": 0, "no zero": 0, "one zero": 0}
    for s in every(range(16), repeat=4):
        lam, _, k = solve(f, list(s))
        if k < 0 or degree(lam) != 2 - k // 2:
            tally["refused at the start"] += 1
            continue
        count = zeros(f, 10, lam)
        tally["accepted" if count == degree(lam) else "one zero" if count else "no zero"] += 1
    for key, stated in (("accepted", 10276), ("refused at the start", 7485), ("no zero", 34125), ("one zero", 13650)):
        same(f"t = 2, n = 10, all syndromes: {key}", tally[key], stated)
    draw = Draw()
    f, begin, none, some, good, total, spoiled = F256, 0, 0, 0, 0, 0, 0
    for _ in range(300):
        pattern = draw.pattern(f, 255, 12)
        lam, high, k = solve(f, syndromes(f, pattern, 8, 0))
        if k < 0 or degree(lam) != 8 - k // 2:
            begin += 1
            continue
        if zeros(f, 255, lam) == 0:
            none += 1
            continue
        found, _ = find(f, 255, 1, 8, 0, lam[:9], high)
        if len(found) == degree(lam):
            good += 1
            continue
        some += 1
        total += len(found)
        spoiled += sum(1 for i, v in found.items() if v and i not in pattern)
    same("300 words with 12 errors: refused at the start", begin, 3)
    same("  no zero, some zeros but too few, accepted", f"{none} {some} {good}", "113 184 0")
    same("  zeros found in the 184 words", total, 302)
    same("  right symbols that an early release would alter", spoiled, 286)


def erasures() -> None:
    section("Erasures")
    f = F16
    pattern = {3: f.a(5), 6: f.a(2), 10: f.a(9)}
    trace: list = []
    lam, high, k = solve(f, syndromes(f, pattern, 2, 1), (6, 10), True, trace)
    stated = ["4 11 8 14 zero zero zero zero 0", "14 0 zero 5 zero zero zero 0 6",
              "7 10 5 0 zero zero 0 7 1", "11 1 11 7 zero 0 zero 7 8", "14 9 10 zero 7 11 0 11 zero"]
    for c, (cells, line) in enumerate(zip(trace, stated)):
        same(f"cells after clock {c}", names(f, cells), line)
    same("k at the end", k, 0)
    found, clocks = find(f, 15, 1, 2, 1, lam, high)
    same("positions", spaced(found), "10 6 3")
    same("values", names(f, list(found.values())), "9 2 5")
    marks = (6, 10, 0, 14)
    memo: dict = {}
    for e, stated in enumerate((23851, 3376, 50176, 4096, 65536)):
        accepted, right = 0, True
        for s in every(range(16), repeat=4):
            lam, high, k = solve(f, list(s), marks[:e], True)
            need = (4 + e - k) // 2
            if k < 0 or degree(lam) != need:
                continue
            key = tuple(lam)
            if key not in memo:
                memo[key] = zeros(f, 15, lam)
            if memo[key] != need:
                continue
            accepted += 1
            if e in (1, 3):
                found, _ = find(f, 15, 1, 2, 1, lam, high)
                right = right and syndromes(f, found, 2, 1) == list(s) and set(marks[:e]) <= set(found)
        same(f"{e} erasures: syndrome sets accepted", accepted, stated)
        if e in (1, 3):
            require("  the values reproduce the syndromes, erased places included", right)
    lists = [[6, 10], [], [0, 14, 7, 2], [5], [1, 2, 3, 4, 5], [8]]
    patterns = [pattern, TWO, {0: 1, 7: f.a(4), 2: f.a(8)}, {5: 1, 12: f.a(7)}, {1: 1}, {}]
    words, sent = [received(q, 15) for q in patterns], received({}, 15)
    for hold, stated in ((False, "20 34"), (True, "35 49")):
        out, final, _ = decoder(f, 15, 2, 1, 1, words, 1, 1, hold, 1, lists)
        same(f"with erasures, {'waits' if hold else 'releases'}: first and last group", f"{out[0][0]} {out[14][0]}", stated)
        require("  five words are corrected, five erasures are refused",
                all(altered(out, w, sent, 15) == ([1] if w == 4 else []) for w in range(6)))
    same("t = 8: cells and multipliers without and with erasures",
         f"{3 * 8 + 1} {6 * 8 + 2} {4 * 8 + 1} {8 * 8 + 2}", "25 50 33 66")


def main() -> None:
    by_hand()
    small_cases()
    gate_counts()
    inverters()
    balance()
    whole_decoder()
    two_codes()
    failures()
    erasures()
    print("\nAll chapter 68 numbers reproduced.")


if __name__ == "__main__":
    main()
