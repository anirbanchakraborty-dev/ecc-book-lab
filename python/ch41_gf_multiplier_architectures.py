"""Reproduce every number in chapter 41 of Error Correction Coding, GF Multiplier Architectures.

    python3 python/ch41_gf_multiplier_architectures.py

The chapter counts the AND gates, the XOR gates and the gate delays of multipliers for GF(2^m) in
the polynomial basis: the schoolbook product and its reduction, the Mastrovito matrix, the
bit-serial multipliers that take the most or the least significant bit of b first, the
digit-serial multiplier, Karatsuba-Ofman splitting, the pipelined array, constant multipliers and
squarers. Every circuit is built here as a netlist of two-input gates exactly as the chapter
draws it, with no gate shared unless the chapter shares it. A sum of several bits is built as a
tree that combines the two earliest arrivals first, and every combinational netlist is checked
against field multiplication
on all pairs of operands before a count is printed. The sequential designs are clocked cycle by
cycle on all pairs. A delay is written with TA, the delay of one AND gate, and TX, the delay of
one XOR gate, and a delay that depends on which of the two is slower is written as max(...). Each
line prints a quantity, the value computed here and the value the chapter states, and the script
stops at the first disagreement. Python 3.10 or later, standard library only.
"""

import math
import sys

P4 = 0b10011          # x^4 + x + 1
P8 = 0x11D            # x^8 + x^4 + x^3 + x^2 + 1
P8_AES = 0x11B        # x^8 + x^4 + x^3 + x + 1


def same(label: str, computed, stated) -> None:
    print(f"  {label:<62} {str(computed):<16} {stated}")
    if computed != stated:
        print(f"MISMATCH in '{label}': computed {computed!r}, the chapter states {stated!r}")
        sys.exit(1)


def require(label: str, condition: bool) -> None:
    print(f"  {label:<62} {'holds' if condition else 'FAILS'}")
    if not condition:
        print(f"MISMATCH: '{label}' does not hold")
        sys.exit(1)


def section(title: str) -> None:
    print(f"\n{title}")


# Polynomials over GF(2) as integers: bit k is the coefficient of x^k ---------------------------------

def deg(p: int) -> int:
    return p.bit_length() - 1


def clmul(a: int, b: int) -> int:
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def polymod(a: int, p: int) -> int:
    d = deg(p)
    while a and deg(a) >= d:
        a ^= p << (deg(a) - d)
    return a


def mulmod(a: int, b: int, p: int) -> int:
    return polymod(clmul(a, b), p)


def weight(v: int) -> int:
    return bin(v).count("1")


def word(v: int, m: int) -> str:
    return format(v, f"0{m}b")


def irreducible(p: int) -> bool:
    d = deg(p)
    for q in range(2, 1 << (d // 2 + 1)):
        if deg(q) <= d // 2 and polymod(p, q) == 0:
            return False
    return True


def power(k: int, p: int) -> int:
    v = 1
    for _ in range(k):
        v = mulmod(v, 2, p)
    return v


def form(mask: int, letter: str) -> str:
    """A linear form such as a0+a3 from the set of variables in its mask."""
    return "+".join(f"{letter}{k}" for k in range(mask.bit_length()) if mask >> k & 1) or "0"


# Netlists of two-input gates --------------------------------------------------------------------------

def pareto(pairs: list) -> list:
    """The pairs (AND gates, XOR gates) on paths that no other path matches or exceeds in both."""
    pairs = sorted(set(pairs))
    return [p for p in pairs if not any(q != p and q[0] >= p[0] and q[1] >= p[1] for q in pairs)]


class Net:
    """Inputs, AND gates and XOR gates. For each node, key is the arrival used to order a sum, the
    number of XOR gates and then of AND gates on its latest path, and paths lists the pairs (AND
    gates, XOR gates) of the paths that can be critical."""

    def __init__(self) -> None:
        self.kind: list = []
        self.a: list = []
        self.b: list = []
        self.key: list = []
        self.paths: list = []
        self.name: list = []

    def inp(self, name: str) -> int:
        self.kind.append("in")
        self.a.append(-1)
        self.b.append(-1)
        self.key.append((0, 0))
        self.paths.append([(0, 0)])
        self.name.append(name)
        return len(self.kind) - 1

    def gate(self, kind: str, i: int, j: int) -> int:
        if i == j:
            raise SystemExit("a gate with both inputs on one node")
        top = max(self.key[i], self.key[j])
        both = self.paths[i] + self.paths[j]
        if kind == "xor":
            key, paths = (top[0] + 1, top[1]), pareto([(n, x + 1) for n, x in both])
        else:
            key, paths = (top[0], top[1] + 1), pareto([(n + 1, x) for n, x in both])
        self.kind.append(kind)
        self.a.append(i)
        self.b.append(j)
        self.key.append(key)
        self.paths.append(paths)
        self.name.append("")
        return len(self.kind) - 1

    def AND(self, i: int, j: int) -> int:
        return self.gate("and", i, j)

    def XOR(self, i: int, j: int) -> int:
        return self.gate("xor", i, j)

    def total(self, ids: list):
        """The sum of the nodes in ids, combining the two earliest arrivals first. None is zero."""
        items = [(self.key[n], s, n) for s, n in enumerate(n for n in ids if n is not None)]
        if not items:
            return None
        seq = len(items)
        while len(items) > 1:
            items.sort()
            g = self.XOR(items[0][2], items[1][2])
            items = items[2:] + [(self.key[g], seq, g)]
            seq += 1
        return items[0][2]

    def count(self, outs: list) -> tuple:
        """AND gates and XOR gates that some output depends on."""
        stack, seen = [n for n in outs if n is not None], set()
        while stack:
            n = stack.pop()
            if n in seen:
                continue
            seen.add(n)
            if self.kind[n] != "in":
                stack += [self.a[n], self.b[n]]
        return (sum(self.kind[n] == "and" for n in seen), sum(self.kind[n] == "xor" for n in seen))

    def delay(self, outs: list) -> str:
        pairs = pareto([p for n in outs if n is not None for p in self.paths[n]])
        return delay_text(pairs)

    def evaluate(self, values: dict) -> list:
        v = [0] * len(self.kind)
        for n, kind in enumerate(self.kind):
            if kind == "in":
                v[n] = values[self.name[n]]
            elif kind == "and":
                v[n] = v[self.a[n]] & v[self.b[n]]
            else:
                v[n] = v[self.a[n]] ^ v[self.b[n]]
        return v


def delay_text(pairs: list) -> str:
    def term(n: int, x: int) -> str:
        parts = ([("TA" if n == 1 else f"{n}TA")] if n else []) + ([("TX" if x == 1 else f"{x}TX")] if x else [])
        return "+".join(parts) or "0"
    terms = [term(n, x) for n, x in sorted(pairs, reverse=True)]
    return terms[0] if len(terms) == 1 else "max(" + ",".join(terms) + ")"


def inputs(net: Net, letter: str, m: int) -> list:
    return [net.inp(f"{letter}{k}") for k in range(m)]


def tick(net: Net, c: list, p: int) -> list:
    """One step of the Galois register: c times x, reduced by p."""
    m, top = deg(p), c[-1]
    out = [top]
    for k in range(1, m):
        out.append(net.XOR(c[k - 1], top) if p >> k & 1 else c[k - 1])
    return out


def schoolbook(net: Net, a: list, b: list) -> list:
    return [net.total([net.AND(a[i], b[k - i]) for i in range(len(a)) if 0 <= k - i < len(b)])
            for k in range(len(a) + len(b) - 1)]


def reduction(net: Net, d: list, p: int) -> list:
    m = deg(p)
    terms = [[] for _ in range(m)]
    for k, dk in enumerate(d):
        fold = polymod(1 << k, p)
        for pos in range(m):
            if fold >> pos & 1:
                terms[pos].append(dk)
    return [net.total(t) for t in terms]


def mastrovito(net: Net, a: list, b: list, p: int) -> tuple:
    cols = [a]
    for _ in range(1, deg(p)):
        cols.append(tick(net, cols[-1], p))
    rows = [net.total([net.AND(cols[j][i], b[j]) for j in range(len(b))]) for i in range(deg(p))]
    return rows, cols


def karatsuba(net: Net, a: list, b: list, cutoff: int, share: bool = False) -> list:
    """Split a and b into low and high halves of n bits, multiply the lows, the highs and the sums
    of the halves, and put the three products back together. With share, the sum of the high half
    of the low product and the low half of the high product, needed at two places, is made once."""
    if len(a) <= cutoff:
        return schoolbook(net, a, b)
    n = len(a) // 2
    p0 = karatsuba(net, a[:n], b[:n], cutoff, share)
    p2 = karatsuba(net, a[n:], b[n:], cutoff, share)
    sa = [net.XOR(a[i], a[n + i]) for i in range(n)]
    sb = [net.XOR(b[i], b[n + i]) for i in range(n)]
    p1 = karatsuba(net, sa, sb, cutoff, share)
    terms = [[] for _ in range(2 * len(a) - 1)]
    for k, v in enumerate(p0):
        terms[k].append(v)
    for k, v in enumerate(p2):
        terms[2 * n + k].append(v)
    for k in range(2 * n - 1):
        terms[n + k].append(p1[k])
    for k in range(2 * n - 1):
        if share and k <= n - 2:
            pair = net.XOR(p0[n + k], p2[k])
            terms[n + k] = [t for t in terms[n + k] if t != p0[n + k]] + [p0[k], pair]
            terms[2 * n + k] = [t for t in terms[2 * n + k] if t != p2[k]] + [p2[n + k], pair]
        elif not (share and n <= k):
            terms[n + k] += [p0[k], p2[k]]
    return [net.total(t) for t in terms]


# Bit-sliced operands: lane t of a pattern holds the pair a = t >> m, b = t mod 2^m ----------------------

_PATTERNS: dict = {}


def patterns(m: int, p: int) -> tuple:
    if (m, p) not in _PATTERNS:
        a_bits, b_bits, prod, poly = [0] * m, [0] * m, [0] * m, [0] * (2 * m - 1)
        for t in range(1 << (2 * m)):
            a, b = t >> m, t & ((1 << m) - 1)
            c, d = mulmod(a, b, p), clmul(a, b)
            for k in range(m):
                a_bits[k] |= (a >> k & 1) << t
                b_bits[k] |= (b >> k & 1) << t
                prod[k] |= (c >> k & 1) << t
            for k in range(2 * m - 1):
                poly[k] |= (d >> k & 1) << t
        _PATTERNS[(m, p)] = (a_bits, b_bits, prod, poly)
    return _PATTERNS[(m, p)]


def operand_values(m: int, p: int) -> dict:
    a_bits, b_bits, _, _ = patterns(m, p)
    values = {f"a{k}": a_bits[k] for k in range(m)}
    values.update({f"b{k}": b_bits[k] for k in range(m)})
    return values


def outputs_correct(net: Net, outs: list, m: int, p: int, unreduced: bool = False) -> bool:
    _, _, prod, poly = patterns(m, p)
    want = poly if unreduced else prod
    v = net.evaluate(operand_values(m, p))
    return all((v[o] if o is not None else 0) == want[k] for k, o in enumerate(outs))


# Sequential designs, as the logic of one clock cycle ------------------------------------------------------

def msb_cell(p: int, first: bool = False) -> tuple:
    """c <- c x mod p + bit a. The first row of the array has c = 0 and keeps only the AND gates."""
    m, net = deg(p), Net()
    c, a, bit = inputs(net, "c", m), inputs(net, "a", m), net.inp("bit")
    if first:
        return net, [net.AND(bit, a[k]) for k in range(m)]
    s = tick(net, c, p)
    return net, [net.XOR(s[k], net.AND(bit, a[k])) for k in range(m)]


def lsb_cell(p: int) -> tuple:
    """c <- c + bit A and A <- A x mod p, with the new c first and the new A after it."""
    m, net = deg(p), Net()
    c, big_a, bit = inputs(net, "c", m), inputs(net, "A", m), net.inp("bit")
    return net, [net.XOR(c[k], net.AND(bit, big_a[k])) for k in range(m)] + tick(net, big_a, p)


def digit_cell(p: int, d: int) -> tuple:
    """c <- c x^d mod p + (sum over t of bit_t a x^t) mod p."""
    m, net = deg(p), Net()
    c, a = inputs(net, "c", m), inputs(net, "a", m)
    bits = [net.inp(f"bit{t}") for t in range(d)]
    s = c
    for _ in range(d):
        s = tick(net, s, p)
    ax = [a]
    for _ in range(1, d):
        ax.append(tick(net, ax[-1], p))
    return net, [net.total([s[k]] + [net.AND(bits[t], ax[t][k]) for t in range(d)]) for k in range(m)]


def run_msb(p: int, a, b_bits: list, m: int):
    net, outs = msb_cell(p)
    c = [0] * m
    trace = []
    for i in range(m - 1, -1, -1):
        values = {f"c{k}": c[k] for k in range(m)}
        values.update({f"a{k}": a[k] for k in range(m)})
        values["bit"] = b_bits[i]
        v = net.evaluate(values)
        c = [v[o] for o in outs]
        trace.append(c)
    return trace


def run_lsb(p: int, a, b_bits: list, m: int):
    net, outs = lsb_cell(p)
    c, big_a = [0] * m, list(a)
    trace = []
    for i in range(m):
        values = {f"c{k}": c[k] for k in range(m)}
        values.update({f"A{k}": big_a[k] for k in range(m)})
        values["bit"] = b_bits[i]
        v = net.evaluate(values)
        c, big_a = [v[o] for o in outs[:m]], [v[o] for o in outs[m:]]
        trace.append((c, big_a))
    return trace


def run_digit(p: int, d: int, a, b_bits: list, m: int):
    net, outs = digit_cell(p, d)
    c = [0] * m
    for r in range(m // d - 1, -1, -1):
        values = {f"c{k}": c[k] for k in range(m)}
        values.update({f"a{k}": a[k] for k in range(m)})
        values.update({f"bit{t}": b_bits[r * d + t] for t in range(d)})
        v = net.evaluate(values)
        c = [v[o] for o in outs]
    return c


def bits_of(v: int, m: int) -> list:
    return [v >> k & 1 for k in range(m)]


def value_of(bits: list) -> int:
    return sum(bit << k for k, bit in enumerate(bits))


# Constant multipliers -------------------------------------------------------------------------------------

def constant_rows(beta: int, p: int) -> list:
    """Row i of the matrix of multiplication by beta, as a mask over b0 .. b(m-1)."""
    m = deg(p)
    cols = [mulmod(beta, 1 << j, p) for j in range(m)]
    return [sum((cols[j] >> i & 1) << j for j in range(m)) for i in range(m)]


def square_rows(p: int) -> list:
    m = deg(p)
    cols = [polymod(1 << (2 * j), p) for j in range(m)]
    return [sum((cols[j] >> i & 1) << j for j in range(m)) for i in range(m)]


def naive_cost(rows: list) -> int:
    return sum(max(weight(r) - 1, 0) for r in rows)


def minimum_cost(rows: list, m: int) -> int:
    """Fewest two-input XOR gates that produce every row, by breadth-first search over the sets of
    linear forms computed so far."""
    goal = 0
    for r in rows:
        if r:
            goal |= 1 << r
    state = sum(1 << (1 << k) for k in range(m))
    level, seen, steps = [state], {state}, 0
    while True:
        for s in level:
            if s & goal == goal:
                return steps
        nxt = []
        for s in level:
            have = [f for f in range(1, 1 << m) if s >> f & 1]
            for f in range(1, 1 << m):
                if s >> f & 1:
                    continue
                if any(s >> (f ^ g) & 1 for g in have):
                    t = s | 1 << f
                    if t not in seen:
                        seen.add(t)
                        nxt.append(t)
        level, steps = nxt, steps + 1


def greedy_cost(rows: list, m: int) -> int:
    """Repeatedly compute the pair of signals that appears together in the most rows, and replace
    the pair by its sum in those rows. Ties go to the pair whose first and then second signal was
    made earliest. The rows left at the end are summed without further sharing."""
    sets = [[k for k in range(m) if r >> k & 1] for r in rows]
    signals, made = m, 0
    while True:
        best, pair = 1, None
        for s in range(signals):
            for t in range(s + 1, signals):
                n = sum(1 for row in sets if s in row and t in row)
                if n > best:
                    best, pair = n, (s, t)
        if pair is None:
            break
        s, t = pair
        for row in sets:
            if s in row and t in row:
                row.remove(s)
                row.remove(t)
                row.append(signals)
        signals += 1
        made += 1
    return made + sum(max(len(row) - 1, 0) for row in sets)


def mean_text(numerator: int, denominator: int) -> str:
    """numerator / denominator to two decimal places, halves rounded up."""
    hundredths = (200 * numerator + denominator) // (2 * denominator)
    return f"{hundredths // 100}.{hundredths % 100:02d}"


# Karatsuba counts -----------------------------------------------------------------------------------------

def karatsuba_counts(m: int, cutoff: int, share: bool = False) -> tuple:
    net = Net()
    out = karatsuba(net, inputs(net, "a", m), inputs(net, "b", m), cutoff, share)
    return net.count(out)


def xor_split(m: int, block: int, share: bool) -> int:
    """XOR gates of Karatsuba-Ofman on m bits that stops at schoolbook blocks of the given size."""
    if m == block:
        return (m - 1) * (m - 1)
    return 3 * xor_split(m // 2, block, share) + (7 * m // 2 - 3 if share else 4 * m - 4)


def chart_karatsuba() -> list:
    """For m = 2, 4, ..., 64: total gates of the schoolbook product, of Karatsuba-Ofman with the
    shared pair all the way down to one bit, and of the best such split that stops at a schoolbook
    block, with the block size of that best split."""
    rows = []
    for k in range(1, 7):
        m = 1 << k
        sb = m * m + (m - 1) * (m - 1)
        full = 3 ** k + xor_split(m, 1, True)
        best, block = min((3 ** j * (m >> j) ** 2 + xor_split(m, m >> j, True), m >> j) for j in range(0, k + 1))
        rows.append((m, sb, full, best, block))
    return rows


# The GF(256) comparison -------------------------------------------------------------------------------------

def gf256_designs() -> list:
    """(name, AND, XOR, cycles, delay) for each design over 0x11D."""
    m, p = 8, P8
    rows = []
    net = Net()
    out = reduction(net, schoolbook(net, inputs(net, "a", m), inputs(net, "b", m)), p)
    rows.append(("schoolbook and reduction", *net.count(out), 1, net.delay(out)))
    net = Net()
    out, _ = mastrovito(net, inputs(net, "a", m), inputs(net, "b", m), p)
    rows.append(("Mastrovito", *net.count(out), 1, net.delay(out)))
    net = Net()
    out = reduction(net, karatsuba(net, inputs(net, "a", m), inputs(net, "b", m), 4, True), p)
    rows.append(("Karatsuba over 4-bit blocks", *net.count(out), 1, net.delay(out)))
    for d in (4, 2):
        net, out = digit_cell(p, d)
        rows.append((f"digit-serial, D = {d}", *net.count(out), m // d, net.delay(out)))
    net, out = msb_cell(p)
    rows.append(("bit-serial, MSB first", *net.count(out), m, net.delay(out)))
    net, out = lsb_cell(p)
    rows.append(("bit-serial, LSB first", *net.count(out), m, net.delay(out)))
    return rows


def chart_gf256() -> list:
    return [(name, n_and, n_xor) for name, n_and, n_xor, _, _ in gf256_designs()]


def chart_traces() -> tuple:
    """The MSB-first and LSB-first traces of 1101 times 1011 in GF(16), as words."""
    a, b = bits_of(0b1101, 4), bits_of(0b1011, 4)
    msb = [word(value_of(c), 4) for c in run_msb(P4, a, b, 4)]
    lsb = [(word(value_of(c), 4), word(value_of(x), 4)) for c, x in run_lsb(P4, a, b, 4)]
    return msb, lsb


def chart_constants() -> list:
    """(exponent, naive XOR, fewest XOR) for multiplication by alpha^k in GF(16)."""
    return [(k, naive_cost(constant_rows(power(k, P4), P4)), minimum_cost(constant_rows(power(k, P4), P4), 4))
            for k in range(15)]


# The checks -----------------------------------------------------------------------------------------------

def check_opening() -> None:
    section("The opening product in GF(16), p(x) = x^4 + x + 1")
    a, b = power(13, P4), power(7, P4)
    same("a = alpha^13", word(a, 4), "1101")
    same("b = alpha^7", word(b, 4), "1011")
    same("product before reduction", word(clmul(a, b), 7), "1111111")
    same("copies of x^3 before they cancel", sum(1 for i in range(4) for j in range(4)
                                                if i + j == 3 and a >> i & 1 and b >> j & 1), 3)
    same("x^4 mod p", word(polymod(1 << 4, P4), 4), "0011")
    same("x^5 mod p", word(polymod(1 << 5, P4), 4), "0110")
    same("x^6 mod p", word(polymod(1 << 6, P4), 4), "1100")
    same("reduced product", word(mulmod(a, b, P4), 4), "0110")
    same("reduced product as a power of alpha", next(k for k in range(15) if power(k, P4) == mulmod(a, b, P4)), 5)


def check_counting() -> None:
    section("Counting gates and gate delays")
    ok = True
    for n in range(1, 65):
        net = Net()
        out = net.total([net.inp(f"x{k}") for k in range(n)])
        ok &= net.count([out]) == (0, n - 1) and net.paths[out] == [(0, (n - 1).bit_length())]
    require("a sum of n bits: n - 1 XOR, depth ceil(log2 n), n = 1 .. 64", ok)
    net = Net()
    out = net.total([net.inp(f"x{k}") for k in range(7)])
    same("XOR gates for a sum of 7 bits", net.count([out])[1], 6)
    same("its depth as a tree", net.delay([out]), "3TX")
    chain = net.inp("y0")
    for k in range(1, 7):
        chain = net.XOR(chain, net.inp(f"y{k}"))
    same("its depth as a chain", net.delay([chain]), "6TX")


def check_schoolbook() -> None:
    section("The schoolbook product and its reduction")
    terms = [sum(1 for i in range(4) for j in range(4) if i + j == k) for k in range(7)]
    same("terms in d0 .. d6 for m = 4", " ".join(map(str, terms)), "1 2 3 4 3 2 1")
    ok = True
    for m in range(2, 9):
        net = Net()
        d = schoolbook(net, inputs(net, "a", m), inputs(net, "b", m))
        ok &= net.count(d) == (m * m, (m - 1) * (m - 1))
    require("schoolbook product: m^2 AND and (m-1)^2 XOR, m = 2 .. 8", ok)
    for m, n_and, n_xor, dl in ((4, 16, 9, "TA+2TX"), (8, 64, 49, "TA+3TX")):
        net = Net()
        d = schoolbook(net, inputs(net, "a", m), inputs(net, "b", m))
        same(f"product for m = {m}: AND gates", net.count(d)[0], n_and)
        same(f"product for m = {m}: XOR gates", net.count(d)[1], n_xor)
        same(f"product for m = {m}: delay", net.delay(d), dl)
        require(f"product for m = {m} is right on all {1 << 2 * m} pairs",
                outputs_correct(net, d, m, P4 if m == 4 else P8, True))
    net = Net()
    d = [net.inp(f"d{k}") for k in range(7)]
    c = reduction(net, d, P4)
    rows = []
    for pos in range(4):
        rows.append("+".join(f"d{k}" for k in range(7) if polymod(1 << k, P4) >> pos & 1))
    same("reduction, c0", rows[0], "d0+d4")
    same("reduction, c1", rows[1], "d1+d4+d5")
    same("reduction, c2", rows[2], "d2+d5+d6")
    same("reduction, c3", rows[3], "d3+d6")
    same("XOR gates of the reduction for x^4 + x + 1", net.count(c)[1], 6)
    net = Net()
    c = reduction(net, schoolbook(net, inputs(net, "a", 4), inputs(net, "b", 4)), P4)
    same("schoolbook and reduction, GF(16): AND gates", net.count(c)[0], 16)
    same("schoolbook and reduction, GF(16): XOR gates", net.count(c)[1], 15)
    same("schoolbook and reduction, GF(16): delay", net.delay(c), "TA+3TX")
    require("schoolbook and reduction is right on all 256 pairs", outputs_correct(net, c, 4, P4))
    ok = True
    for m in (2, 3, 4, 6, 7):
        p = (1 << m) | 0b11
        net = Net()
        c = reduction(net, schoolbook(net, inputs(net, "a", m), inputs(net, "b", m)), p)
        ok &= irreducible(p) and net.count(c) == (m * m, m * m - 1) and outputs_correct(net, c, m, p)
    require("x^m + x + 1, m = 2, 3, 4, 6, 7: m^2 AND and m^2 - 1 XOR", ok)


def check_mastrovito() -> None:
    section("The Mastrovito matrix")
    net = Net()
    a, b = inputs(net, "a", 4), inputs(net, "b", 4)
    rows, cols = mastrovito(net, a, b, P4)
    forms = net.evaluate({**{f"a{k}": 1 << k for k in range(4)}, **{f"b{k}": 0 for k in range(4)}})
    text = [" ".join(form(forms[cols[j][i]], "a") for j in range(4)) for i in range(4)]
    same("row 0 of M(a)", text[0], "a0 a3 a2 a1")
    same("row 1 of M(a)", text[1], "a1 a0+a3 a2+a3 a1+a2")
    same("row 2 of M(a)", text[2], "a2 a1 a0+a3 a2+a3")
    same("row 3 of M(a)", text[3], "a3 a2 a1 a0+a3")
    beta = power(13, P4)
    same("columns of M(alpha^13), as words", " ".join(word(mulmod(beta, 1 << j, P4), 4) for j in range(4)),
         "1101 1001 0001 0010")
    c = 0
    for j in range(4):
        if 0b1011 >> j & 1:
            c ^= mulmod(beta, 1 << j, P4)
    same("M(1101) times 1011", word(c, 4), "0110")
    pre = sum(1 for n, kind in enumerate(net.kind) if kind == "xor" and all(net.kind[x] != "and" for x in (net.a[n], net.b[n]))
              and net.key[n][1] == 0)
    same("XOR gates that build M(a)", pre, 3)
    same("Mastrovito, GF(16): AND gates", net.count(rows)[0], 16)
    same("Mastrovito, GF(16): XOR gates", net.count(rows)[1], 15)
    same("Mastrovito, GF(16): delay", net.delay(rows), "TA+3TX")
    require("Mastrovito is right on all 256 pairs", outputs_correct(net, rows, 4, P4))
    ok = True
    for m in (2, 3, 4, 6, 7):
        p = (1 << m) | 0b11
        net = Net()
        rows, _ = mastrovito(net, inputs(net, "a", m), inputs(net, "b", m), p)
        ok &= net.count(rows) == (m * m, m * m - 1) and outputs_correct(net, rows, m, p)
    require("Mastrovito for x^m + x + 1, m = 2, 3, 4, 6, 7: m^2 - 1 XOR", ok)


def check_bit_serial() -> None:
    section("Bit-serial multipliers")
    net, out = msb_cell(P4)
    same("MSB first, GF(16): AND gates per cycle", net.count(out)[0], 4)
    same("MSB first, GF(16): XOR gates per cycle", net.count(out)[1], 5)
    same("MSB first, GF(16): delay of one cycle", net.delay(out), "max(TA+TX,2TX)")
    net, out = lsb_cell(P4)
    same("LSB first, GF(16): AND gates per cycle", net.count(out)[0], 4)
    same("LSB first, GF(16): XOR gates per cycle", net.count(out)[1], 5)
    same("LSB first, GF(16): delay of one cycle", net.delay(out), "TA+TX")
    msb, lsb = chart_traces()
    same("MSB-first trace of 1101 times 1011", " ".join(msb), "1101 1001 1100 0110")
    same("LSB-first trace, c", " ".join(c for c, _ in lsb), "1101 0100 0100 0110")
    same("LSB-first trace, A", " ".join(x for _, x in lsb), "1001 0001 0010 0100")
    for m, p in ((4, P4), (8, P8)):
        a_bits, b_bits, prod, _ = patterns(m, p)
        require(f"MSB first is right on all {1 << 2 * m} pairs, m = {m}", run_msb(p, a_bits, b_bits, m)[-1] == prod)
        require(f"LSB first is right on all {1 << 2 * m} pairs, m = {m}", run_lsb(p, a_bits, b_bits, m)[-1][0] == prod)
    net, out = msb_cell(P8)
    same("MSB first, GF(256): AND, XOR per cycle", net.count(out), (8, 11))
    net, out = lsb_cell(P8)
    same("LSB first, GF(256): AND, XOR per cycle", net.count(out), (8, 11))
    ok = all(msb_cell(p)[0].count(msb_cell(p)[1]) == (deg(p), deg(p) + weight(p) - 2) for p in (P4, P8, P8_AES, 0b1011))
    require("one cycle costs m AND and m + w - 2 XOR", ok)


def check_digit_serial() -> None:
    section("Digit-serial multipliers")
    net, out = digit_cell(P4, 2)
    same("D = 2, GF(16): AND gates per cycle", net.count(out)[0], 8)
    same("D = 2, GF(16): XOR gates per cycle", net.count(out)[1], 11)
    same("D = 2, GF(16): delay of one cycle", net.delay(out), "max(TA+2TX,3TX)")
    a_bits, b_bits, prod, _ = patterns(4, P4)
    require("D = 2 is right on all 256 pairs in two cycles", run_digit(P4, 2, a_bits, b_bits, 4) == prod)
    ok = True
    for d in range(1, 7):
        net, out = digit_cell(0b10000011, d)
        ok &= net.count(out) == (7 * d, 7 * d + 2 * d - 1)
    require("x^7 + x + 1, D = 1 .. 6: Dm AND and Dm + 2D - 1 XOR", ok)
    ok = all(digit_cell(P8, d)[0].count(digit_cell(P8, d)[1]) == (8 * d, 8 * d + 3 * (2 * d - 1)) for d in range(1, 8))
    require("0x11d, D = 1 .. 7: Dm AND and Dm + (w - 2)(2D - 1) XOR", ok)
    a_bits, b_bits, prod, _ = patterns(8, P8)
    for d in (2, 4):
        require(f"D = {d} is right on all 65536 pairs of GF(256)", run_digit(P8, d, a_bits, b_bits, 8) == prod)


def check_karatsuba() -> None:
    section("Karatsuba-Ofman splitting")
    net = Net()
    out = karatsuba(net, inputs(net, "a", 2), inputs(net, "b", 2), 1)
    same("two bits: AND gates", net.count(out)[0], 3)
    same("two bits: XOR gates", net.count(out)[1], 4)
    same("two bits: delay", net.delay(out), "TA+2TX")
    for m, n_and, n_xor in ((4, 9, 24), (8, 27, 100)):
        same(f"all the way down, m = {m}: AND, XOR", karatsuba_counts(m, 1), (n_and, n_xor))
    ok = all(karatsuba_counts(1 << k, 1) == (3 ** k, 6 * 3 ** k - 8 * 2 ** k + 2) for k in range(1, 7))
    require("netlists give 3^k AND and 6 3^k - 8 2^k + 2 XOR, k = 1 .. 6", ok)
    ok = True
    x = 0
    for k in range(1, 7):
        x = 3 * x + 4 * (1 << k) - 4
        ok &= x == 6 * 3 ** k - 8 * 2 ** k + 2
    require("4m - 4 per level matches the closed form, k = 1 .. 6", ok)
    for m, n_and, n_xor in ((4, 9, 23), (8, 27, 94)):
        same(f"with the shared pair, m = {m}: AND, XOR", karatsuba_counts(m, 1, True), (n_and, n_xor))
    ok = all(2 * karatsuba_counts(1 << k, 1, True)[1] == 11 * 3 ** k - 14 * 2 ** k + 3 for k in range(1, 7))
    require("netlists give (11 3^k - 14 2^k + 3)/2 XOR, k = 1 .. 6", ok)
    ok = True
    x = 0
    for k in range(1, 7):
        x = 3 * x + 7 * (1 << k) // 2 - 3
        ok &= 2 * x == 11 * 3 ** k - 14 * 2 ** k + 3
    require("7m/2 - 3 per level matches the closed form, k = 1 .. 6", ok)
    same("shared, one level over 2-bit schoolbook, m = 4", karatsuba_counts(4, 2, True), (12, 14))
    same("shared, one level over 4-bit schoolbook, m = 8", karatsuba_counts(8, 4, True), (48, 52))
    same("shared, two levels over 2-bit schoolbook, m = 8", karatsuba_counts(8, 2, True), (36, 67))
    ok = all(karatsuba_counts(m, b, sh) == (3 ** (m.bit_length() - b.bit_length()) * b * b, xor_split(m, b, sh))
             for m in (4, 8, 16, 32) for b in (1, 2, 4, 8) for sh in (False, True) if b <= m)
    require("the split counts match the netlists for m up to 32", ok)
    for m in (4, 8):
        for sh in (False, True):
            net = Net()
            out = karatsuba(net, inputs(net, "a", m), inputs(net, "b", m), 1, sh)
            require(f"Karatsuba-Ofman{' with the shared pair' if sh else ''} is right on all {1 << 2 * m} pairs, m = {m}",
                    outputs_correct(net, out, m, P4 if m == 4 else P8, True))
    rows = chart_karatsuba()
    same("total gates, schoolbook, m = 2 .. 64", " ".join(str(r[1]) for r in rows), "5 25 113 481 1985 8065")
    same("total gates, shared pair all the way down", " ".join(str(r[2]) for r in rows), "7 32 121 416 1357 4292")
    same("total gates, best split", " ".join(str(r[3]) for r in rows), "5 25 100 353 1168 3725")
    same("block size of the best split", " ".join(str(r[4]) for r in rows), "2 4 4 4 4 4")


def check_array() -> None:
    section("Systolic arrays")
    for m, p in ((4, P4), (8, P8)):
        net = Net()
        a, b = inputs(net, "a", m), inputs(net, "b", m)
        c = [net.AND(b[m - 1], a[k]) for k in range(m)]
        for i in range(m - 2, -1, -1):
            s = tick(net, c, p)
            c = [net.XOR(s[k], net.AND(b[i], a[k])) for k in range(m)]
        n_and, n_xor = net.count(c)
        if m == 4:
            same("unrolled array, GF(16): AND, XOR", (n_and, n_xor), (16, 15))
            same("unrolled array, GF(16): delay", net.delay(c), "TA+4TX")
            same("unrolled array with uniform rows, GF(16): XOR", m * (m + weight(p) - 2), 20)
        else:
            same("unrolled array, GF(256): AND, XOR", (n_and, n_xor), (64, 77))
            same("unrolled array, GF(256): delay", net.delay(c), "TA+11TX")
        require(f"the unrolled array is right on all {1 << 2 * m} pairs, m = {m}", outputs_correct(net, c, m, p))
    for m, stated in ((4, 34), (8, 148)):
        same(f"flip-flops of the pipelined array, m = {m}", m * m + m * (m - 1) + m * (m - 1) // 2, stated)
    net, out = msb_cell(P4)
    first, first_out = msb_cell(P4, first=True)
    same("delay of one stage", net.delay(out), "max(TA+TX,2TX)")
    stream = [(13, 7), (1, 1), (14, 14), (5, 10)]
    stages = [None] * 4
    produced = []
    for t in range(len(stream) + 4):
        new = [None] * 4
        if t < len(stream):
            a, b = power(stream[t][0], P4), power(stream[t][1], P4)
            v = first.evaluate({**{f"a{k}": a >> k & 1 for k in range(4)}, "bit": b >> 3 & 1,
                                **{f"c{k}": 0 for k in range(4)}})
            new[0] = ([v[o] for o in first_out], a, b)
        for r in range(1, 4):
            if stages[r - 1] is not None:
                c, a, b = stages[r - 1]
                v = net.evaluate({**{f"c{k}": c[k] for k in range(4)}, **{f"a{k}": a >> k & 1 for k in range(4)},
                                  "bit": b >> (3 - r) & 1})
                new[r] = ([v[o] for o in out], a, b)
        stages = new
        if stages[3] is not None:
            produced.append(word(value_of(stages[3][0]), 4))
    same("products leaving the pipeline after clocks 4 .. 7", " ".join(produced), "0110 0100 1101 0001")


def check_constants() -> None:
    section("Constant multipliers and squarers")
    rows = constant_rows(power(14, P4), P4)
    same("alpha^14 times b, rows", " ".join(form(r, "b") for r in rows), "b0+b1 b2 b3 b0")
    same("alpha^14: XOR gates", naive_cost(rows), 1)
    rows = constant_rows(power(13, P4), P4)
    same("alpha^13 times b, rows", " ".join(form(r, "b") for r in rows), "b0+b1+b2 b3 b0 b0+b1")
    same("alpha^13: XOR gates, each row alone", naive_cost(rows), 3)
    same("alpha^13: fewest XOR gates", minimum_cost(rows, 4), 2)
    table = chart_constants()
    same("GF(16), alpha^0 .. alpha^14: XOR, each row alone", " ".join(str(n) for _, n, _ in table),
         "0 1 2 3 5 5 5 6 6 8 9 8 6 3 1")
    same("GF(16), alpha^0 .. alpha^14: fewest XOR", " ".join(str(n) for _, _, n in table),
         "0 1 2 3 4 5 4 4 4 4 5 4 3 2 1")
    same("constants where the greedy pass finds the fewest",
         sum(1 for k in range(15) if greedy_cost(constant_rows(power(k, P4), P4), 4) == table[k][2]), 12)
    rows = square_rows(P4)
    same("squarer for x^4 + x + 1, rows", " ".join(form(r, "b") for r in rows), "b0+b2 b2 b1+b3 b3")
    same("squarer for x^4 + x + 1: XOR gates", naive_cost(rows), 2)
    same("(alpha^13)^2", word(mulmod(power(13, P4), power(13, P4), P4), 4), "1110")
    for p, ones, naive, greedy in ((P8, 20, 12, 10), (P8_AES, 21, 13, 10)):
        rows = square_rows(p)
        same(f"squarer for {p:#x}: ones in the matrix", sum(weight(r) for r in rows), ones)
        same(f"squarer for {p:#x}: XOR, each row alone", naive_cost(rows), naive)
        same(f"squarer for {p:#x}: XOR after the greedy pass", greedy_cost(rows, 8), greedy)
    same("GF(256): XOR gates to multiply by alpha", naive_cost(constant_rows(2, P8)), 3)
    naive = [naive_cost(constant_rows(beta, P8)) for beta in range(2, 256)]
    greedy = [greedy_cost(constant_rows(beta, P8), 8) for beta in range(2, 256)]
    same("GF(256), the 254 constants: fewest XOR, each row alone", min(naive), 3)
    same("GF(256), the 254 constants: most XOR, each row alone", max(naive), 39)
    same("GF(256), the 254 constants: mean XOR, each row alone", mean_text(sum(naive), 254), "24.22")
    same("GF(256), the 254 constants: most XOR after the greedy pass", max(greedy), 20)
    same("GF(256), the 254 constants: mean XOR after the greedy pass", mean_text(sum(greedy), 254), "14.95")


def check_gf256() -> None:
    section("Sizes in GF(2^8)")
    require("x^8 + x^k + 1 is reducible for k = 1 .. 7", all(not irreducible((1 << 8) | (1 << k) | 1) for k in range(1, 8)))
    require("0x11d and 0x11b are irreducible", irreducible(P8) and irreducible(P8_AES))
    for p, stated, total in ((P8, "4 4 4 4 5 4 3", 28), (P8_AES, "4 4 4 4 5 4 4", 29)):
        weights = [weight(polymod(1 << k, p)) for k in range(8, 15)]
        same(f"ones in x^8 .. x^14 mod {p:#x}", " ".join(map(str, weights)), stated)
        same(f"XOR gates of the reduction by {p:#x}", sum(weights), total)
        net = Net()
        d = [net.inp(f"d{k}") for k in range(15)]
        same(f"the same count from the netlist, {p:#x}", net.count(reduction(net, d, p))[1], total)
    same("x^12 mod 0x11d", form(polymod(1 << 12, P8), "x"), "x0+x2+x3+x6+x7")
    stated = [("schoolbook and reduction", 64, 77, 1, "TA+6TX"),
              ("Mastrovito", 64, 77, 1, "TA+6TX"),
              ("Karatsuba over 4-bit blocks", 48, 80, 1, "TA+7TX"),
              ("digit-serial, D = 4", 32, 53, 2, "TA+5TX"),
              ("digit-serial, D = 2", 16, 25, 4, "TA+3TX"),
              ("bit-serial, MSB first", 8, 11, 8, "max(TA+TX,2TX)"),
              ("bit-serial, LSB first", 8, 11, 8, "TA+TX")]
    for (name, n_and, n_xor, cycles, dl), want in zip(gf256_designs(), stated):
        same(f"{name}: AND, XOR, cycles, delay", f"{n_and} {n_xor} {cycles} {dl}",
             f"{want[1]} {want[2]} {want[3]} {want[4]}")
    m, p = 8, P8
    for label, build in (("schoolbook and reduction", lambda n, a, b: reduction(n, schoolbook(n, a, b), p)),
                         ("Mastrovito", lambda n, a, b: mastrovito(n, a, b, p)[0]),
                         ("Karatsuba over 4-bit blocks", lambda n, a, b: reduction(n, karatsuba(n, a, b, 4, True), p))):
        net = Net()
        out = build(net, inputs(net, "a", m), inputs(net, "b", m))
        require(f"{label} is right on all 65536 pairs", outputs_correct(net, out, m, p))


def check_delays() -> None:
    section("Where the delays come from")
    net = Net()
    a, b = inputs(net, "a", 4), inputs(net, "b", 4)
    c = [net.AND(b[3], a[k]) for k in range(4)]
    after = [net.delay(c)]
    for i in (2, 1, 0):
        s = tick(net, c, P4)
        c = [net.XOR(s[k], net.AND(b[i], a[k])) for k in range(4)]
        after.append(net.delay(c))
    same("unrolled array, GF(16): latest arrival after each row", " ".join(after), "TA TA+2TX TA+3TX TA+4TX")
    reach = [k for k in range(15) if polymod(1 << k, P8) >> 4 & 1]
    same("0x11d: the d_k that reach c4", " ".join(f"d{k}" for k in reach), "d4 d8 d9 d10 d14")
    terms = [sum(1 for i in range(8) if 0 <= k - i < 8) for k in reach]
    same("terms in d4 d8 d9 d10 d14, m = 8", " ".join(map(str, terms)), "5 7 6 5 1")
    same("AND outputs that reach c4, and levels of one tree over them",
         f"{sum(terms)} {(sum(terms) - 1).bit_length()}", "24 5")
    same("c4: total weight 2^t of d4 d8 d9 d10 d14", sum(1 << (t - 1).bit_length() for t in terms), 33)
    net = Net()
    c = reduction(net, schoolbook(net, inputs(net, "a", 8), inputs(net, "b", 8)), P8)
    same("schoolbook and reduction, 0x11d: delay of c4", net.delay([c[4]]), "TA+6TX")
    net = Net()
    _, cols = mastrovito(net, inputs(net, "a", 8), inputs(net, "b", 8), P8)
    same("Mastrovito, 0x11d: most XOR gates in front of an entry of M(a)",
         max(net.key[n][0] for col in cols for n in col), 4)
    net = Net()
    ax, s = inputs(net, "a", 8), inputs(net, "c", 8)
    depth = []
    for _ in range(4):
        depth.append(net.key[ax[4]][0])
        ax, s = tick(net, ax, P8), tick(net, s, P8)
    depth.append(net.key[s[4]][0])
    same("D = 4, 0x11d: XOR gates in front of bit 4 of a, ax, ax^2, ax^3, x^4 c", " ".join(map(str, depth)),
         "0 1 2 3 3")
    net = Net()
    d = karatsuba(net, inputs(net, "a", 8), inputs(net, "b", 8), 4, True)
    same("Karatsuba over 4-bit blocks, before reduction: delay", net.delay(d), "TA+5TX")
    same("log2 3, the exponent of the recursion", f"{math.log2(3):.3f}", "1.585")
    same("GF(256) designs, AND plus XOR", " ".join(str(n + x) for _, n, x, _, _ in gf256_designs()),
         "141 141 128 85 41 19 19")


def check_examples() -> None:
    section("Worked examples and exercises")
    a6, a9 = power(6, P4), power(9, P4)
    same("alpha^6 and alpha^9 as words", f"{word(a6, 4)} {word(a9, 4)}", "1100 1010")
    trace = run_msb(P4, bits_of(a6, 4), bits_of(a9, 4), 4)
    same("MSB-first trace of 1100 times 1010", " ".join(word(value_of(c), 4) for c in trace), "1100 1011 1001 0001")
    a, b = 0b1101, 0b1011
    p0, p2, p1 = clmul(a & 3, b & 3), clmul(a >> 2, b >> 2), clmul((a & 3) ^ (a >> 2), (b & 3) ^ (b >> 2))
    middle = p1 ^ p0 ^ p2
    same("split of 1101 times 1011: P0, P1, P2", f"{word(p0, 3)} {word(p1, 3)} {word(p2, 3)}", "011 010 110")
    same("split of 1101 times 1011: P1 + P0 + P2", word(middle, 3), "111")
    same("split of 1101 times 1011: P0 + x^2 middle + x^4 P2", word(p0 ^ middle << 2 ^ p2 << 4, 7), "1111111")
    rows = constant_rows(power(5, P4), P4)
    same("alpha^5 times b, rows", " ".join(form(r, "b") for r in rows), "b2+b3 b0+b2 b0+b1+b3 b1+b2")
    same("alpha^5: XOR each row alone, fewest, greedy",
         f"{naive_cost(rows)} {minimum_cost(rows, 4)} {greedy_cost(rows, 4)}", "5 5 5")
    rows = square_rows(P8)
    same("squarer for 0x11d, rows", " ".join(form(r, "b") for r in rows),
         "b0+b4+b6+b7 b7 b1+b4+b5+b6 b4+b6 b2+b4+b5+b7 b5 b3+b5+b6 b6")
    same("squarer for 0x11d: rows holding both b4 and b6",
         " ".join(str(i) for i, r in enumerate(rows) if r & 0x50 == 0x50), "0 2 3")
    blocks = [karatsuba_counts(16, s, True) for s in (1, 2, 4, 8, 16)]
    same("m = 16, AND and XOR for blocks 1 2 4 8 16", " ".join(f"({n}, {x})" for n, x in blocks),
         "(81, 335) (108, 254) (144, 209) (192, 200) (256, 225)")
    same("m = 16, total gates for blocks 1 2 4 8 16", " ".join(str(n + x) for n, x in blocks), "416 362 353 392 481")
    trace = run_lsb(P4, bits_of(a6, 4), bits_of(a9, 4), 4)
    same("LSB-first trace of 1100 times 1010, c", " ".join(word(value_of(c), 4) for c, _ in trace),
         "0000 1011 1011 0001")
    same("LSB-first trace of 1100 times 1010, A", " ".join(word(value_of(x), 4) for _, x in trace),
         "1011 0101 1010 0111")
    net = Net()
    rows, cols = mastrovito(net, inputs(net, "a", 3), inputs(net, "b", 3), 0b1011)
    forms = net.evaluate({**{f"a{k}": 1 << k for k in range(3)}, **{f"b{k}": 0 for k in range(3)}})
    same("x^3 + x + 1: rows of M(a)", " | ".join(" ".join(form(forms[cols[j][i]], "a") for j in range(3))
                                                for i in range(3)), "a0 a2 a1 | a1 a0+a2 a1+a2 | a2 a1 a0+a2")
    same("x^3 + x + 1: AND, XOR", net.count(rows), (9, 8))
    same("x^3 + x + 1: delay", net.delay(rows), "TA+3TX")
    c, steps = 0, []
    for r in (1, 0):
        c = mulmod(c, 0b100, P4) ^ (b >> 2 * r & 1) * a ^ (b >> 2 * r + 1 & 1) * mulmod(a, 2, P4)
        steps.append(word(c, 4))
    require("D = 2: the digit cell gives the same product", value_of(run_digit(P4, 2, bits_of(a, 4), bits_of(b, 4), 4)) == c)
    same("D = 2 trace of 1101 times 1011", " ".join(steps), "1001 0110")
    same("m = 32, all the way down: AND, XOR", karatsuba_counts(32, 1), (243, 1204))
    same("m = 32, with the shared pair: AND, XOR", karatsuba_counts(32, 1, True), (243, 1114))
    rows = constant_rows(power(10, P4), P4)
    same("alpha^10 times b, rows", " ".join(form(r, "b") for r in rows), "b0+b2+b3 b0+b1+b2 b0+b1+b2+b3 b1+b2+b3")
    same("alpha^10: XOR each row alone, fewest", f"{naive_cost(rows)} {minimum_cost(rows, 4)}", "9 5")
    same("flip-flops of the pipelined array, m = 16", 16 * 16 + 16 * 15 + 16 * 15 // 2, 616)
    net, out = msb_cell(P8_AES)
    same("MSB first, 0x11b: AND, XOR per cycle", net.count(out), (8, 11))


def main() -> None:
    check_opening()
    check_counting()
    check_schoolbook()
    check_mastrovito()
    check_bit_serial()
    check_digit_serial()
    check_karatsuba()
    check_array()
    check_constants()
    check_gf256()
    check_delays()
    check_examples()
    print("\nAll chapter 41 numbers reproduced.")


if __name__ == "__main__":
    main()
