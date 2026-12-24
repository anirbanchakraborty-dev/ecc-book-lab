"""Reproduce the numbers in chapter 67 of Error Correction Coding,
"Key-Equation Solver Architectures".

Elements of a field are printed as exponents of alpha, with "zero" for the element 0.
A polynomial is printed with its constant term first. The program runs clock-by-clock
models of the circuits, which hold one list entry for each register.

The hardware counts follow these rules. A multiplier has two variable inputs. An adder
adds two symbols. A register holds one symbol. Every cell of an array is counted whole,
even where one of its inputs is always 0. Multiplexers, counters, tests for zero and
other control are left out. A tree that adds s symbols has ceil(log2 s) adders on its
longest path. The gates of the byte multiplier are the ones of chapter 41.

Usage, from the repository root:

    python3 python/ch67_key_equation_solver_architectures.py
"""

from itertools import combinations

from ch60_syndromes_and_the_key_equation import require, same, section
from ch66_rs_encoder_and_syndrome_architectures import F16, F1024, Field, levels, names

F256 = Field(8, 0b100011101)


def coef(p: list, i: int) -> int:
    return p[i] if 0 <= i < len(p) else 0


def product(f: Field, p: list, q: list) -> list:
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q):
                out[i + j] ^= f.mul(x, y)
    return out


def value(f: Field, p: list, z: int) -> int:
    total = 0
    for c in reversed(p):
        total = f.mul(total, z) ^ c
    return total


def slope(f: Field, p: list, z: int) -> int:
    return value(f, [c if i % 2 == 0 else 0 for i, c in enumerate(p[1:])], z)


def syndromes(f: Field, places: list, values: list, t: int, b: int = 1) -> list:
    out = []
    for j in range(2 * t):
        total = 0
        for p, y in zip(places, values):
            total ^= f.mul(y, f.a(p * (b + j)))
        out.append(total)
    return out


def with_inverse(f: Field, s: list) -> tuple:
    """Chapter 61: the register, its length."""
    n2 = len(s)
    c, b, binv, length = [1] + [0] * n2, [1] + [0] * n2, 1, 0
    for n in range(n2):
        d = 0
        for i in range(n + 1):
            d ^= f.mul(c[i], s[n - i])
        q = f.mul(d, binv)
        old, xb = c, [0] + b[:-1]
        c = [x ^ f.mul(q, y) for x, y in zip(c, xb)]
        if d and 2 * length <= n:
            length, b, binv = n + 1 - length, old, f.inv(d)
        else:
            b = xb
    return c, length


def ibm(f: Field, s: list, width: int, trace: list = None) -> tuple:
    """Inversionless update: register, length, product of the multipliers gamma, discrepancies."""
    c, b, g, length, kappa, seen = [1] + [0] * (width - 1), [1] + [0] * (width - 1), 1, 0, 1, []
    for n in range(len(s)):
        d = 0
        for i in range(min(n + 1, width)):
            d ^= f.mul(c[i], s[n - i])
        seen.append(d)
        used, kappa = g, f.mul(kappa, g)
        old, xb = c, [0] + b[:-1]
        c = [f.mul(g, x) ^ f.mul(d, y) for x, y in zip(c, xb)]
        if d and 2 * length <= n:
            length, b, g = n + 1 - length, old, d
        else:
            b = xb
        if trace is not None:
            trace.append((d, used, list(c), list(b), g, length))
    return c, length, kappa, seen


def array(f: Field, start: list, theta: list, clocks: int, trace: list = None) -> tuple:
    """The row of equal cells. Returns the upper registers, the counter k and the entries of cell 0."""
    d, th, g, k, seen = list(start), list(theta), 1, 0, []
    for _ in range(clocks):
        if trace is not None:
            trace.append((list(d), list(th), g, k))
        d0, down = d[0], d[1:] + [0]
        seen.append(d0)
        d = [f.mul(g, x) ^ f.mul(d0, y) for x, y in zip(down, th)]
        if d0 and k >= 0:
            th, g, k = down, d0, -k - 1
        else:
            k += 1
    if trace is not None:
        trace.append((list(d), list(th), g, k))
    return d, k, seen


def ribm(f: Field, s: list, trace: list = None) -> tuple:
    t = len(s) // 2
    start = list(s) + [0] * t + [1]
    return array(f, start, start, 2 * t, trace)


def euclid_array(f: Field, s: list, trace: list = None) -> tuple:
    t = len(s) // 2
    start = list(reversed(s)) + [0] * t + [1]
    return array(f, start, [0] * (3 * t + 1), 2 * t, trace)


def tree_design(f: Field, s: list) -> tuple:
    """The discrepancy as a tree, the syndromes in a ring of 2t registers.

    The same tree forms the evaluator in t further clocks. Returns the locator, the
    evaluator, the number of registers and the number of clocks."""
    t = len(s) // 2
    ring, c, b, g, length, omega, clocks = list(s), [1] + [0] * t, [1] + [0] * t, 1, 0, [0] * t, 0
    for n in range(3 * t):
        # c[i] meets S_(n + 1 - i), which stands i places behind the front of the ring
        reach = t if n < 2 * t else n - 2 * t
        d = 0
        for i in range(reach + 1):
            d ^= f.mul(c[i], ring[-i])
        clocks += 1
        ring = ring[1:] + ring[:1]
        if n >= 2 * t:
            omega[n - 2 * t] = d
            continue
        old, xb = c, [0] + b[:-1]
        c = [f.mul(g, x) ^ f.mul(d, y) for x, y in zip(c, xb)]
        if d and 2 * length <= n:
            length, b, g = n + 1 - length, old, d
        else:
            b = xb
    return c, omega, len(ring) + len(c) + len(b) + len(omega) + 1, clocks


def split_array(f: Field, s: list) -> list:
    """2t cells for the discrepancies beside t + 1 cells for the register."""
    t = len(s) // 2
    d, th, c, b, g, k = list(s), list(s), [1] + [0] * t, [1] + [0] * t, 1, 0
    for _ in range(2 * t):
        d0, down, xb = d[0], d[1:] + [0], [0] + b[:-1]
        new = [f.mul(g, x) ^ f.mul(d0, y) for x, y in zip(c, xb)]
        d = [f.mul(g, x) ^ f.mul(d0, y) for x, y in zip(down, th)]
        if d0 and k >= 0:
            b, th, g, k = c, down, d0, -k - 1
        else:
            b, k = xb, k + 1
        c = new
    return d[:t] + c


class Cell:
    """One cell of the symbol-serial Euclidean array: ten symbol registers and the control."""

    def __init__(self, f: Field, t: int) -> None:
        self.f, self.t = f, t
        self.one, self.two, self.a, self.b = [0] * 4, [0] * 4, 0, 0
        self.mode, self.swap, self.flags, self.degrees = "pass", False, [False, False], [(0, 0), (0, 0)]

    def out(self) -> tuple:
        return self.flags[1], list(self.two), self.degrees[1]

    def clock(self, start: bool, row: list, deg: tuple) -> None:
        f, t = self.f, self.t
        dr, dq = deg
        if start:
            self.swap = dr >= t and dq >= t and dr < dq
        if self.swap:
            row = [row[1], row[0], row[3], row[2]]
        rest = [0] * 4 if start else row
        # the step chosen for the word that is passing; its last place is filled with 0
        two = list(self.one)
        if self.mode == "cross":
            two[0] = f.mul(self.b, rest[0]) ^ f.mul(self.a, rest[1])
            two[2] = f.mul(self.b, rest[2]) ^ f.mul(self.a, rest[3])
        elif self.mode == "shift":
            two[1], two[3] = rest[1], rest[3]
        self.two, self.one = two, list(row)
        self.flags = [start, self.flags[0]]
        if start:
            if self.swap:
                dr, dq = dq, dr
            self.a, self.b = row[0], row[1]
            if dr < t or dq < t:
                self.mode = "pass"
            elif self.b == 0:
                self.mode, dq = "shift", dq - 1
            else:
                self.mode, dr = "cross", dr - 1
        self.degrees = [(dr, dq) if start else self.degrees[0], self.degrees[0]]


def stream(f: Field, words: list, t: int) -> tuple:
    """Words of syndromes, one after the other, through 2t cells.

    Returns the pairs (evaluator, locator), the clock in which each last locator symbol
    stands at the output, and the number of symbol registers in one cell."""
    cells = [Cell(f, t) for _ in range(2 * t)]
    frame, results, times, now, place = 2 * t + 1, [], [], None, 0
    for clock in range(1, frame * len(words) + 5 * t + 2):
        start, row, deg = cells[-1].out()
        if start:
            now, place = ([], []), 0
            pick = 1 if deg[1] < t else 0
        if now is not None and place <= t:
            if place < t:
                now[0].append(row[pick])
            now[1].append(row[pick + 2])
            if place == t:
                results.append((now[0][::-1], now[1][::-1]))
                times.append(clock)
            place += 1
        w, i = divmod(clock - 1, frame)
        s = words[w] if w < len(words) else [0] * (2 * t)
        feed = (i == 0, [int(i == 0), 0 if i == 2 * t else s[2 * t - 1 - i], 0, int(i == 2 * t)], (2 * t, 2 * t - 1))
        outs = [feed] + [c.out() for c in cells[:-1]]
        for c, o in zip(cells, outs):
            c.clock(*o)
    return results[:len(words)], times[:len(words)], len(cells[0].one) + len(cells[0].two) + 2


def partial_steps(f: Field, s: list, trace: list = None) -> tuple:
    """Division steps without inversion, both rows kept with the leading place at x^(2t).

    Returns evaluator, locator and the number of cells that did work."""
    t = len(s) // 2
    w = 2 * t + 2
    r, q = [0] * (2 * t) + [1, 0], [0] + list(s) + [0]
    lam, mu = [0] * w, [0, 1] + [0] * (w - 2)
    dr, dq, used = 2 * t, 2 * t - 1, 0
    for _ in range(2 * t):
        if dr < t or dq < t:
            break
        used += 1
        if dr < dq:
            r, q, lam, mu, dr, dq = q, r, mu, lam, dq, dr
        a, b = r[2 * t], q[2 * t]
        if b == 0:
            q, mu, dq = [0] + q[:-1], [0] + mu[:-1], dq - 1
            what = "shift"
        else:
            r = [0] + [f.mul(b, x) ^ f.mul(a, y) for x, y in zip(r, q)][:-1]
            lam = [0] + [f.mul(b, x) ^ f.mul(a, y) for x, y in zip(lam, mu)][:-1]
            dr -= 1
            what = "cross"
        if trace is not None:
            trace.append((what, a, b, dr, dq))
    if dq < t:
        r, lam = q, mu
    return r[t + 1:2 * t + 1], lam[t + 1:2 * t + 2], used


def folded(f: Field, s: list, cells: int) -> tuple:
    """The regular array with fewer processors than cells, on one memory."""
    t = len(s) // 2
    d = list(s) + [0] * t + [1]
    th, g, k, clocks, size = list(d), 1, 0, 0, 3 * t + 1
    for _ in range(2 * t):
        d0, swap = d[0], d[0] != 0 and k >= 0
        for first in range(0, size, cells):
            group = range(first, min(first + cells, size))
            old = [coef(d, i + 1) for i in group]
            for i, x in zip(group, old):
                d[i] = f.mul(g, x) ^ f.mul(d0, th[i])
                if swap:
                    th[i] = x
            clocks += 1
        g, k = (d0, -k - 1) if swap else (g, k + 1)
    return d, clocks


def forney(f: Field, s: list, lam: list, om: list, power: int, b: int, count: int) -> bool:
    """Values from the locator lam and the evaluator om. True when they give the syndromes again."""
    places, values = [], []
    n = len(f.exp) if count == 0 else count
    for p in range(n):
        z = f.a(-p)
        if value(f, lam, z) == 0:
            y = f.mul(value(f, om, z), f.inv(slope(f, lam, z)))
            places.append(p)
            values.append(f.mul(y, f.a(p * (1 - b - power))))
    return syndromes(f, places, values, len(s) // 2, b) == list(s)


def multiple(f: Field, p: list, q: list) -> bool:
    """Is p a nonzero multiple of q, which is not 0?"""
    i = next(j for j, x in enumerate(q) if x)
    if coef(p, i) == 0:
        return False
    c = f.mul(p[i], f.inv(q[i]))
    return all(coef(p, j) == f.mul(c, coef(q, j)) for j in range(max(len(p), len(q))))


def main() -> None:
    f = F16
    s = syndromes(f, [3, 10], [f.a(5), f.a(9)], 2)

    section("Two symbol errors, the update without inversion")
    same("syndromes", names(f, s), "5 10 4 10")
    tr = []
    c, length, kappa, seen = ibm(f, s, 3, tr)
    stated = [("5", "0", "0 5 zero", "0 zero zero", "5", 1), ("zero", "5", "5 10 zero", "zero 0 zero", "5", 1),
              ("6", "5", "10 0 6", "5 10 zero", "6", 2), ("10", "6", "1 13 14", "zero 5 10", "6", 2)]
    for n, (row, want) in enumerate(zip(tr, stated), 1):
        d, used, reg, b, g, ln = row
        same(f"clock {n}: discrepancy", names(f, [d]), want[0])
        same(f"clock {n}: multiplier gamma in use", names(f, [used]), want[1])
        same(f"clock {n}: register", names(f, reg), want[2])
        same(f"clock {n}: helper", names(f, b), want[3])
        same(f"clock {n}: gamma and length after the clock", names(f, [g]) + f" {ln}", f"{want[4]} {want[5]}")
    same("product of the four gammas", names(f, [kappa]), "1")
    same("register divided by its constant term", names(f, [f.mul(x, f.inv(c[0])) for x in c]), "0 12 13")
    same("register of chapter 61", names(f, with_inverse(f, s)[0][:3]), "0 12 13")

    section("The discrepancy row and the regular array for the same word")
    lam = [f.a(0), f.a(12), f.a(13)]
    full = product(f, lam, s)
    same("locator times syndromes", names(f, full), "5 4 zero zero 12 8")
    same("low part and high part at the root 12", names(f, [value(f, full[:2], f.a(12)), value(f, full[4:], f.a(12))]), "2 14")
    same("low part and high part at the root 5", names(f, [value(f, full[:2], f.a(5)), value(f, full[4:], f.a(5))]), "6 1")
    tr = []
    d, k, _ = ribm(f, s, tr)
    rows = ["5 10 4 10 zero zero 0", "zero 1 13 0 zero 0 5", "6 3 5 zero 5 10 zero", "10 zero 1 10 0 6 zero",
            "13 9 1 13 14 zero zero"]
    for n, (row, want) in enumerate(zip(tr, rows)):
        same(f"after clock {n}: upper registers", names(f, row[0]), want)
    lows = ["5 10 4 10 zero zero 0", "10 4 10 zero zero 0 zero", "10 4 10 zero zero 0 zero", "3 5 zero 5 10 zero zero",
            "3 5 zero 5 10 zero zero"]
    for n, (row, want) in enumerate(zip(tr, lows)):
        same(f"after clock {n}: lower registers", names(f, row[1]), want)
    same("gamma before each clock and at the end", names(f, [row[2] for row in tr]), "0 5 5 6 6")
    same("counter k", " ".join(str(row[3]) for row in tr), "0 -1 0 -1 0")
    y = f.mul(f.mul(value(f, d[:2], f.a(12)), f.inv(slope(f, d[2:5], f.a(12)))), f.a(-12))
    same("value at position 3 from the high part", names(f, [y]), "5")
    y = f.mul(f.mul(value(f, d[:2], f.a(5)), f.inv(slope(f, d[2:5], f.a(5)))), f.a(-40))
    same("value at position 10 from the high part", names(f, [y]), "9")

    section("The Euclidean forms for the same word")
    tr = []
    om, la, used = partial_steps(f, s, tr)
    want = [("cross", "0", "10", 3, 3), ("cross", "4", "10", 2, 3), ("cross", "10", "4", 2, 2), ("cross", "3", "4", 1, 2)]
    for n, (row, w) in enumerate(zip(tr, want), 1):
        same(f"cell {n}: leading coefficients and degrees", f"{names(f, row[1:3])} {row[3]} {row[4]}", f"{w[1]} {w[2]} {w[3]} {w[4]}")
    same("evaluator and locator", names(f, om + la), "1 0 11 8 9")
    tr = []
    d, k, _ = euclid_array(f, s, tr)
    rows = ["10 4 10 5 zero zero 0", "4 10 5 zero zero 0 zero", "4 3 9 zero 10 4 zero", "3 9 9 5 14 4 zero",
            "0 1 9 8 11 zero zero"]
    for n, (row, w) in enumerate(zip(tr, rows)):
        same(f"array after clock {n}: upper registers", names(f, row[0]), w)
    same("counter k", " ".join(str(row[3]) for row in tr), "0 -1 0 -1 0")

    section("All 65536 sets of four syndromes over GF(16)")
    ok, both = [True] * 9, 0
    kinds, signs = [0, 0, 0, 0], [0, 0, 0]
    values_ok = [True] * 4
    for word in range(65536):
        s = [word >> (4 * i) & 15 for i in range(4)]
        c61, ln = with_inverse(f, s)
        c, l2, kappa, seen = ibm(f, s, 5)
        ok[0] &= l2 == ln and c == [f.mul(kappa, x) for x in c61] and kappa != 0
        short, l3, _, _ = ibm(f, s, 3)
        ok[1] &= (l3 <= 2) == (ln <= 2) and (ln > 2 or short == c[:3])
        big = product(f, c, s + [0, 0, 1])
        d, k, zeros = ribm(f, s)
        ok[2] &= d == [coef(big, 4 + i) for i in range(7)]
        ok[3] &= zeros == seen and k == 4 - 2 * ln
        if ln <= 2:
            ct, ot, regs, clocks = tree_design(f, s)
            ok[6] &= ct == c[:3] and ot == product(f, c, s)[:2] and regs == 13 and clocks == 6
            ok[7] &= split_array(f, s) == d[:5]
        roots = sum(value(f, c, z) == 0 for z in range(1, 16))
        kind = 1 if ln > 2 else 2 if c[ln] == 0 else 0 if roots == ln else 3
        kinds[kind] += 1
        e, ke, _ = euclid_array(f, s)
        up = [e[4], e[3], e[2]]
        both += ke < 0 and ln > 2
        hits = sum(value(f, up, z) == 0 for z in range(1, 16))
        ok[8] &= (ke >= 0 and any(up) and hits == 2 - ke // 2) == (kind == 0)
        if ke < 0:
            signs[1] += 1
        elif kind == 0:
            signs[0] += 1
        else:
            signs[2] += 1
        if kind == 0:
            omega = product(f, c, s)[:2]
            ok[4] &= ke >= 0 and multiple(f, up + [e[1], e[0]], [0] * (2 - ln) + c[:ln + 1] + ([0] * (2 - ln) + omega)[:2])
            o2, l2p, used = partial_steps(f, s)
            ok[5] &= multiple(f, l2p + o2, c[:3] + omega) and used <= 4
            values_ok[0] &= all(forney(f, s, c, omega, 0, b, 15) for b in (0, 1, 7))
            values_ok[1] &= all(forney(f, s, d[2:5], d[:2], 4, b, 15) for b in (0, 1, 7))
            values_ok[2] &= all(forney(f, s, up, [e[1], e[0]], 0, b, 15) for b in (0, 1, 7))
            values_ok[3] &= all(forney(f, s, l2p, o2, 0, b, 15) for b in (0, 1, 7))
    require("the register is the product of the gammas times the one of chapter 61", ok[0])
    require("t + 1 places are enough while the length is at most t", ok[1])
    require("the array holds the coefficients of C(S + x^(3t)) from x^(2t) up", ok[2])
    require("cell 0 shows each discrepancy and k ends at 2t - 2L", ok[3])
    require("L at most t: the tree design has locator and evaluator after 3t clocks", ok[6])
    require("L at most t: 2t discrepancy cells and t + 1 register cells agree", ok[7])
    same("accepted, too long, short degree, zeros missing", " ".join(map(str, kinds)), "23851 3855 3630 34200")
    require("Euclidean array: multiples of locator and evaluator, accepted words", ok[4])
    require("partial steps: the same in at most 2t cells, accepted words", ok[5])
    same("Euclidean array: accepted, k below 0, others", " ".join(map(str, signs)), "23851 3855 37830")
    same("words with k below 0 that also have L above t", both, 225)
    require("accepted exactly when k is at least 0 and t - k/2 zeros are found", ok[8])
    require("Forney with the low part returns every accepted word, b = 0, 1, 7", values_ok[0])
    require("Forney with the high part of the array does too", values_ok[1])
    require("Forney with the Euclidean array does too", values_ok[2])
    require("Forney with the partial steps does too", values_ok[3])

    section("Three errors, and a long code")
    good, count, words, pairs = True, 0, [], []
    for v in range(4):
        for places in combinations(range(15), v):
            s = syndromes(f, places, [f.a(2 * i + places[0]) for i in range(v)], 3)
            d, k, _ = ribm(f, s)
            e, ke, _ = euclid_array(f, s)
            o2, l2p, used = partial_steps(f, s)
            good &= k == 6 - 2 * v and ke >= 0 and used <= 6
            good &= forney(f, s, d[3:7], d[:3], 6, 1, 15) and forney(f, s, e[6:2:-1], e[2::-1], 0, 1, 15)
            good &= forney(f, s, l2p, o2, 0, 1, 15)
            count += 1
            words.append(s)
            pairs.append((o2, l2p))
    same("sets of at most three positions out of 15", count, 576)
    require("the three circuits return one word for each set, t = 3", good)
    results, times, regs = stream(f, words, 3)
    require("serial Euclidean array: the same pairs, one word after the other", results == pairs)
    same("clock of the last locator symbol, first and second word", f"{times[0]} {times[1]}", "16 23")
    same("symbol registers in one serial cell", regs, 10)
    places = [36 * i + 5 for i in range(15)]
    s = syndromes(F1024, places, [F1024.a(7 * i + 1) for i in range(15)], 15, 0)
    tr = []
    d, k, zeros = ribm(F1024, s, tr)
    require("RS(544,514), 15 errors: the array returns the word", k == 0 and forney(F1024, s, d[15:31], d[:15], 30, 0, 544))
    same("clocks used", len(zeros), 30)
    s = syndromes(F1024, places + [543], [F1024.a(7 * i + 1) for i in range(16)], 15, 0)
    d, k, _ = ribm(F1024, s)
    same("16 errors: k at the end, and zeros of the locator among 544", f"{k} {sum(value(F1024, d[15:31], F1024.a(-p)) == 0 for p in range(544))}", "0 1")

    section("The scalar and the inverse")
    x = F256.a(77)
    a2 = F256.mul(F256.mul(x, x), x)
    a3 = F256.mul(F256.mul(a2, a2), x)
    cube = F256.mul(a3, a3)
    a6 = F256.mul(cube, cube)
    a6 = F256.mul(F256.mul(a6, a6), a3)
    last = F256.mul(F256.mul(a6, a6), x)
    require("four products in series give the inverse of a byte", F256.mul(last, last) == F256.inv(x))

    section("Hardware for t = 2, 4, 8 and 15")
    for t, want in ((2, "9 5 13 6 14 7 15 4"), (4, "15 9 23 12 26 13 27 8"), (8, "27 17 43 24 50 25 51 16"), (15, "48 31 78 45 92 46 93 30")):
        tree = [3 * t + 3, 2 * t + 1, 5 * t + 3, 3 * t]
        regular = [2 * (3 * t + 1), 3 * t + 1, 2 * (3 * t + 1) + 1, 2 * t]
        same(f"t = {t}: multipliers, adders, registers, clocks", " ".join(map(str, tree + regular)), want)
    same("with an inverter, t = 8: multipliers, adders, registers, clocks", f"{2 * 8 + 3} {2 * 8 + 1} {5 * 8 + 3} {3 * 8}", "19 17 43 24")
    same("adders in the tree path for t = 2, 8, 15", f"{levels(3)} {levels(9)} {levels(16)}", "2 4 4")
    same("serial Euclidean array, t = 8: multipliers, adders, registers", f"{4 * 16} {2 * 16} {regs * 16}", "64 32 160")
    same("its latency and the clocks between two words", f"{5 * 8 + 1} {2 * 8 + 1}", "41 17")
    gates = 64 + 77
    same("gates of one byte multiplier", gates, 141)
    small, large = 27 * gates + 17 * 8, 50 * gates + 25 * 8
    same("gates for t = 8: tree design, regular array", f"{small} {large}", "3943 7250")
    same("ratio of the gates", f"{large / small:.2f}", "1.84")
    path = [2 * 1, 2 * 6 + 1 + levels(9), 1, 6 + 1]
    same("path for t = 8: AND and XOR delays, tree then array", " ".join(map(str, path)), "2 17 1 7")
    same("clocks times path", f"{24 * path[0]} {24 * path[1]} {16 * path[2]} {16 * path[3]}", "48 408 16 112")
    same("ratio with equal gate delays", f"{(48 + 408) / (16 + 112):.2f}", "3.56")

    section("Budgets")
    same("one RS(544,514) word at 32 symbols a clock", 544 // 32, 17)
    same("arrays for one stream, and for two streams that share", f"{-(-30 // 17)} {-(-60 // 17)}", "2 4")
    same("cells and multipliers of the four arrays", f"{4 * 46} {4 * 92}", "184 368")
    same("30 clocks at 664.0625 MHz in ns", f"{30 / 0.6640625:.1f}", "45.2")
    s = syndromes(F256, [11 * i + 2 for i in range(8)], [F256.a(5 * i + 3) for i in range(8)], 8)
    d, k, _ = ribm(F256, s)
    for cells, want in ((25, 16), (5, 80), (2, 208)):
        e, clocks = folded(F256, s, cells)
        same(f"t = 8 on {cells} cells: clocks", clocks, want)
        require("the same registers at the end", d == e)
    same("share of 255 clocks used by one full array", f"{100 * 16 / 255:.1f}", "6.3")
    same("clocks with one cell", 25 * 16, 400)
    same("t = 16: cells, clocks on 7 and on 6 of them", f"{3 * 16 + 1} {32 * -(-49 // 7)} {32 * -(-49 // 6)}", "49 224 288")
    same("serial Euclidean cells for (15,9), (31,15), (255,223)", " ".join(str(-(-r * r // n)) for n, r in ((15, 6), (31, 16), (255, 32))), "3 9 5")

    section("Exercises")
    s = syndromes(f, [4], [f.a(2)], 2)
    same("one error: syndromes", names(f, s), "6 10 14 3")
    tr = []
    c, length, _, seen = ibm(f, s, 3, tr)
    same("one error: discrepancies", names(f, seen), "6 3 zero zero")
    same("one error: register and length", names(f, c) + f" {length}", "3 7 zero 1")
    d, k, _ = ribm(f, s)
    same("one error: array and k", names(f, d) + f" {k}", "10 zero 3 7 zero zero zero 2")
    s = [1, f.a(2), f.a(6), f.a(10)]
    d, k, _ = ribm(f, s)
    same("three errors: array and k", names(f, d) + f" {k}", "11 zero 12 1 zero zero zero 0")

    s = syndromes(f, [3, 10], [f.a(5), f.a(9)], 2)
    c = ibm(f, s, 3)[0]
    om = product(f, [f.a(0), f.a(12), f.a(13)], s)[:2]
    wrong = [f.mul(value(f, om, z), f.inv(slope(f, c, z))) for z in (f.a(12), f.a(5))]
    same("values when only the locator carries the factor", names(f, wrong), "4 8")

    print("\nAll chapter 67 numbers reproduced.")


if __name__ == "__main__":
    main()
