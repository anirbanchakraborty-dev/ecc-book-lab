"""Reproduce the numbers in chapter 84 of Error Correction Coding, "Puncturing and Tail-Biting".

    python3 python/ch84_puncturing_and_tail_biting.py

It needs Python 3.10 or later and the standard library. Each line prints a computed value beside the
value stated in the chapter, which stands under the same label in data/ch84/stated.txt. The script stops
with a non-zero exit status at the first disagreement, and it fails if a stated value is never computed.

A state is a number of m bits, newest message bit first, as in chapters 81 to 83. A pattern is written
as its two rows with a slash between them, a 1 for a bit that is sent and a 0 for a deleted bit, and
column t of the pattern applies to the ticks t, t + p, t + 2p and so on. A node of the extended trellis
is a pair of a state and a phase. The searches cover the cases that their lines name, and a passing line
is no proof. The simulated rates are computed from the counts in data/ch84/, which ch84_simulation.py
repeats.
"""

import heapq
import math
import sys
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import head, tick
from ch82_distance_and_catastrophic_encoders import q_function
from ch83_the_viterbi_algorithm import decode, digits, encode, messages, paired, pulses, viterbi

DATA = Path(__file__).resolve().parent.parent / "data" / "ch84"
SMALL, SEVEN = (0o5, 0o7, 2), (0o171, 0o133, 6)
NAMES = {SMALL: "5,7", SEVEN: "171,133"}
FULL = ((1,), (1,))
SENT = (1, 0, 1, 1)
LISTS = {SMALL: ("1/1", "10/11", "101/110", "1011/1100", "10111/11000", "101111/110000",
                 "1011111/1100000"),
         SEVEN: ("1/1", "10/11", "101/110", "1000/1111", "10101/11010", "100101/111010",
                 "1000101/1111010")}
FAMILIES = {SMALL: ("1111/1111", "0111/1111", "0011/1111", "0001/1111"),
            SEVEN: ("1111/1111", "0111/1111", "0101/1111", "0001/1111")}
BAD_WORD = "0101011011"
LIMIT = 4


def read_stated():
    rows = (DATA / "stated.txt").read_text(encoding="utf-8").splitlines()
    return dict(row.rsplit(": ", 1) for row in rows if row and not row.startswith("#"))


STATED = {}
USED = set()


def show(label, value):
    stated = STATED.get(label, "nothing")
    USED.add(label)
    print(f"{label}: {value} (chapter: {stated}) {'ok' if value == stated else 'DIFFERS'}")
    if value != stated:
        sys.exit(1)


def pattern(text):
    return tuple(tuple(int(c) for c in row) for row in text.split("/"))


def written(rows):
    return "/".join("".join(str(c) for c in row) for row in rows)


def patterns(p, kept):
    """Every pattern of period p that keeps the given number of bits."""
    for places in combinations(range(2 * p), kept):
        flat = [int(i in places) for i in range(2 * p)]
        yield tuple(flat[:p]), tuple(flat[p:])


# ---------------------------------------------------------------- the extended trellis

@lru_cache(maxsize=None)
def branches(code):
    """For every state the two branches (first output, second output, next state)."""
    g1, g2, m = code
    return [tuple(tick(s, bit, g1, g2, m) for bit in (0, 1)) for s in range(1 << m)]


def on_free_loops(rows, code):
    """The nodes from which a walk of zero sent weight never ends without the branch 0 to 0."""
    p, table = len(rows[0]), branches(code)
    after = {}
    for s, t in product(range(len(table)), range(p)):
        after[s, t] = [(n, (t + 1) % p) for a, b, n in table[s]
                       if a * rows[0][t] + b * rows[1][t] == 0 and (s or n)]
    live = set(after)
    while True:
        dead = {node for node in live if not any(n in live for n in after[node])}
        if not dead:
            return live
        live -= dead


def free_distance(rows, code):
    """The least sent weight of a path that leaves state 0, and whether a free loop exists.

    The search starts at every phase and stops at state 0 or at a node with an endless free walk.
    """
    p, table, stops = len(rows[0]), branches(code), on_free_loops(rows, code)
    heap, done = [], set()
    for t in range(p):
        a, b, n = table[0][1]
        heapq.heappush(heap, (a * rows[0][t] + b * rows[1][t], n, (t + 1) % p))
    while True:
        w, s, t = heapq.heappop(heap)
        if (s, t) in done:
            continue
        done.add((s, t))
        if s == 0 or (s, t) in stops:
            return w, bool(stops)
        for a, b, n in table[s]:
            heapq.heappush(heap, (w + a * rows[0][t] + b * rows[1][t], n, (t + 1) % p))


def detours(rows, code, top):
    """Numbers of detours and their message ones by weight, added over the p start phases."""
    p, table = len(rows[0]), branches(code)
    count, ones = [0] * (top + 1), [0] * (top + 1)
    now = {}
    for t in range(p):
        a, b, n = table[0][1]
        now[n, (t + 1) % p, a * rows[0][t] + b * rows[1][t]] = (1, 1)
    while now:
        new = {}
        for (s, t, w), (c, o) in now.items():
            for bit, (a, b, n) in enumerate(table[s]):
                v = w + a * rows[0][t] + b * rows[1][t]
                if v > top:
                    continue
                if n == 0:
                    count[v] += c
                    ones[v] += o + bit * c
                    continue
                x = new.get((n, (t + 1) % p, v), (0, 0))
                new[n, (t + 1) % p, v] = (x[0] + c, x[1] + o + bit * c)
        now = new
    return count, ones


def lightest(rows, code):
    d, _ = free_distance(rows, code)
    count, ones = detours(rows, code, d)
    return d, count[d], ones[d]


def survey(p, kept, code):
    """Number of patterns, number of catastrophic ones, best distance and the patterns with it."""
    found = [(rows, *free_distance(rows, code)) for rows in patterns(p, kept)]
    good = [(d, rows) for rows, d, bad in found if not bad]
    best = max(d for d, _ in good)
    return len(found), len(found) - len(good), best, [rows for d, rows in good if d == best]


def inside(small, large):
    return all(x <= y for a, b in zip(small, large) for x, y in zip(a, b))


# ---------------------------------------------------------------- polynomials as integers

def multiply(a, b):
    out = 0
    while b:
        out ^= a * (b & 1)
        a, b = a << 1, b >> 1
    return out


def common(a, b):
    while b:
        while a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length() - b.bit_length())
        a, b = b, a
    return a


def poly(a):
    terms = ["1" if i == 0 else "X" if i == 1 else f"X^{i}" for i in range(a.bit_length()) if a >> i & 1]
    return "+".join(terms)


def minors(rows):
    """The 2 x 2 minors of the merged encoder of the generators 5 and 7 for a pattern of period 2.

    With u(D) = u0(X) + D u1(X) and X = D^2, each kept output is a column of two polynomials in X.
    """
    columns = []
    for g, row in ((0b101, rows[0]), (0b111, rows[1])):
        even, odd = (g & 1) | (g >> 2 & 1) << 1, g >> 1 & 1     # g(D) = even(X) + D odd(X)
        for t in range(2):
            if row[t]:
                columns.append((even, odd << 1) if t == 0 else (odd, even))
    return [multiply(a[0], b[1]) ^ multiply(a[1], b[0]) for a, b in combinations(columns, 2)]


# ---------------------------------------------------------------- ends of a block

def by_position(code, k, tail):
    """For each message place the least weight of a path from state 0 with a one there."""
    table, m, out = branches(code), code[2], []
    for place in range(k):
        now = {0: 0}
        for t in range(k + (m if tail else 0)):
            new = {}
            for s, w in now.items():
                for bit in (1,) if t == place else (0,) if t >= k else (0, 1):
                    a, b, n = table[s][bit]
                    new[n] = min(new.get(n, math.inf), w + a + b)
            now = new
        out.append(now[0] if tail else min(now.values()))
    return out


def circular(message, m):
    """The state made of the last m message bits, newest first."""
    return sum(bit << i for i, bit in enumerate(message[-m:]))


def bitten(message, code):
    s, out = circular(message, code[2]), []
    for bit in message:
        a, b, s = branches(code)[s][bit]
        out += [a, b]
    return out


WIDTH = 64


@lru_cache(maxsize=None)
def enumerator(code, k, tail):
    """Numbers of nonzero words and of their message ones by weight, packed 64 bits to a weight."""
    table, m = branches(code), code[2]
    count = ones = 0
    for start in range(1 if tail else 1 << m):
        now = {start: (1, 0)}
        for t in range(k + (m if tail else 0)):
            new = {}
            for s, (c, o) in now.items():
                for bit in (0,) if t >= k else (0, 1):
                    a, b, n = table[s][bit]
                    x = new.get(n, (0, 0))
                    new[n] = (x[0] + (c << WIDTH * (a + b)), x[1] + (o + bit * c << WIDTH * (a + b)))
            now = new
        c, o = now.get(start, (0, 0))
        count, ones = count + c, ones + o
    count -= 1
    mask, top = (1 << WIDTH) - 1, 2 * (k + m) + 1
    return ([count >> WIDTH * w & mask for w in range(top)], [ones >> WIDTH * w & mask for w in range(top)])


def least(code, k):
    count, ones = enumerator(code, k, False)
    d = next((w for w, c in enumerate(count) if c), None)
    return d, count[d], ones[d]


def least_closed(code, top):
    """The least weight of a closed path with a message that is not zero, for 1 to top message bits."""
    size = 1 << code[2]
    table = branches(code)
    into = [[] for _ in range(size)]
    for s in range(size):
        for a, b, after in table[s]:
            into[after].append((s, a + b))
    far = 4 * top
    best = [far] * (top + 1)
    for start in range(size):
        now = [far] * size
        if start:
            now[start] = 0
        for t in range(1, top + 1):
            now = [min(now[s] + w for s, w in into[n]) for n in range(size)]
            if start == 0:
                # a path that has stayed in state 0 so far leaves it at this tick
                a, b, after = table[0][1]
                now[after] = min(now[after], a + b)
            best[t] = min(best[t], now[start])
    return best


def bound(code, k, tail, decibels):
    """Union bounds on the message error rate and the bit error rate over all words of the block."""
    count, ones = enumerator(code, k, tail)
    rate = Fraction(k, 2 * (k + (code[2] if tail else 0)))
    snr = 10 ** (decibels / 10)
    each = [q_function(math.sqrt(2 * w * float(rate) * snr)) for w in range(len(count))]
    return (sum(c * p for c, p in zip(count, each)), sum(o * p for o, p in zip(ones, each)) / k)


# ---------------------------------------------------------------- circular states with feedback

def register_after(feedback, m, state, message):
    """The state of the recursive encoder, whose register takes u plus the taps of the feedback."""
    taps = feedback & (1 << m) - 1
    for bit in message:
        entering = bit ^ (state & taps).bit_count() & 1
        state = entering << (m - 1) | state >> 1
    return state


def circular_states(feedback, m, message):
    return [s for s in range(1 << m) if register_after(feedback, m, s, message) == s]


# ---------------------------------------------------------------- decoders of tail-biting words

def one_pass(values, code, now):
    """One pass of the recursion of chapter 83 from the given metrics, over all states."""
    m = code[2]
    table, kept = branches(code), []
    for t in range(0, len(values), 2):
        y1, y2 = values[t], values[t + 1]
        new, drops = [], []
        for s in range(1 << m):
            costs = []
            for x in (0, 1):
                before = (s << 1 | x) & (1 << m) - 1
                a, b, _ = table[before][s >> (m - 1)]
                costs.append(now[before] + abs(y1) * ((y1 < 0) != a) + abs(y2) * ((y2 < 0) != b))
            drops.append(int(costs[1] < costs[0]))
            new.append(min(costs))
        now = new
        kept.append(drops)
    return now, kept


def follow(kept, state, m):
    bits = []
    for drops in reversed(kept):
        bits.append(state >> (m - 1))
        state = (state << 1 | drops[state]) & (1 << m) - 1
    return state, bits[::-1]


def exact(values, code):
    """One run for each start state, and the cheapest of the paths that close."""
    size, best = 1 << code[2], None
    for start in range(size):
        now, kept = one_pass(values, code, [0 if s == start else math.inf for s in range(size)])
        if best is None or now[start] < best[0]:
            best = now[start], follow(kept, start, code[2])[1]
    return best


def cost(values, word):
    return sum(abs(y) for y, bit in zip(values, word) if (y < 0) != bit)


def wrap(values, code, limit=LIMIT):
    """The wrap-around decoder: message, pass of the stop (0 for none), whether a closed path came."""
    size, m = 1 << code[2], code[2]
    now, held, log = [0] * size, None, []
    for number in range(1, limit + 1):
        now, kept = one_pass(values, code, now)
        end = now.index(min(now))
        start, bits = follow(kept, end, m)
        log.append((list(now), start, end, bits))
        if start == end:
            return bits, number, True, log
        for s in range(size):
            begin, other = follow(kept, s, m)
            if begin == s:
                price = cost(values, bitten(other, code))
                if held is None or price < held[0]:
                    held = price, other
    return (held[1] if held else bits), 0, held is not None, log


# ---------------------------------------------------------------- the lines

def part_example():
    head("One bit in four deleted")
    word = encode(SENT, SMALL)
    show("ended word of 1011", paired(word))
    rows = pattern("10/11")
    sent = [digits([v for v, keep in zip(word[2 * t:2 * t + 2], (rows[0][t % 2], rows[1][t % 2])) if keep])
            for t in range(6)]
    show("sent under 10/11", " ".join(sent))
    show("bits sent and bits made", f"{len(''.join(sent))} {len(word)}")
    for name in ("11/10", "10/11"):
        rows, s, weight = pattern(name), 0, 0
        for t in range(40):
            a, b, s = branches(SMALL)[s][1 - t % 2]
            weight += a * rows[0][t % 2] + b * rows[1][t % 2]
        show(f"weight sent in 40 ticks of 101010... under {name}", str(weight))


def part_distances():
    head("Free distances of published patterns")
    for code, names in LISTS.items():
        for name in names:
            rows = pattern(name)
            p, kept = len(rows[0]), sum(map(sum, rows))
            d, a, c = lightest(rows, code)
            gain = 10 * math.log10(p / kept * d)
            show(f"{NAMES[code]} rate {p}/{kept} pattern {name}, distance, detours, ones, gain",
                 f"{d} {a} {c} {gain:.2f}")
    head("All patterns that send one bit more than the period")
    for code, top in ((SMALL, 7), (SEVEN, 6)):
        for p in range(2, top + 1):
            total, bad, best, _ = survey(p, p + 1, code)
            show(f"{NAMES[code]} period {p}, patterns, catastrophic, best distance", f"{total} {bad} {best}")
    _, bad, best, good = survey(4, 6, SMALL)
    few = min(lightest(rows, SMALL)[1] for rows in good)
    show("5,7 period 4 with six bits kept, catastrophic, best distance, fewest detours", f"{bad} {best} {few}")
    head("The minors of two patterns")
    for name in ("10/11", "11/10"):
        found = minors(pattern(name))
        divisor = 0
        for x in found:
            divisor = common(divisor, x)
        show(f"minors under {name}", ", ".join(map(poly, found)))
        show(f"their common divisor under {name}", poly(divisor))


def part_decoding():
    head("Decoding with deleted positions")
    rows = pattern("10/11")
    keep = [rows[i % 2][i // 2 % 2] for i in range(12)]

    def values(word):
        return [v * one for v, one in zip(pulses(word), keep)]

    received = values(encode(SENT, SMALL))
    received[0] = -received[0]
    table = viterbi(received, SMALL, 4)[0]
    for t, now in enumerate(table):
        show(f"metrics of 00 01 10 11 at time {t}", " ".join("-" if v is None else f"{v:g}" for v in now))
    show("decoded message", digits(decode(received, SMALL, 4)[0]))
    places = [i for i in range(12) if keep[i]]
    book = {tuple(u): encode(u, SMALL) for u in messages(4)}
    right = same = 0
    for u, word in book.items():
        for i in places:
            y = values(word)
            y[i] = -y[i]
            right += tuple(decode(y, SMALL, 4)[0]) == tuple(u)
    show("single errors corrected", f"{right} of {16 * len(places)}")
    for signs in product((1, -1), repeat=len(places)):
        y = [0] * 12
        for i, sign in zip(places, signs):
            y[i] = sign
        answer = tuple(decode(y, SMALL, 4)[0])
        same += cost(y, book[answer]) == min(cost(y, word) for word in book.values())
    show("received words decoded to a nearest word", f"{same} of {2 ** len(places)}")
    head("Work for each message bit with 64 states")
    for p in range(2, 8):
        arrivals = [0] * 64
        for s in range(64):
            for block in product((0, 1), repeat=p):
                n = s
                for bit in block:
                    n = branches(SEVEN)[n][bit][2]
                arrivals[n] += 1
        merged, choices = sum(arrivals), sum(n - 1 for n in arrivals)
        show(f"rate {p}/{p + 1}, merged branches, comparisons, punctured branches, comparisons",
             f"{merged / p:.1f} {choices / p:.1f} 128 64")


def part_families():
    head("Rate-compatible patterns")
    for code, names in FAMILIES.items():
        for name in names:
            rows = pattern(name)
            kept = sum(map(sum, rows))
            d, a, _ = lightest(rows, code)
            best, few = d, a
            if kept < 8:
                _, _, best, good = survey(4, kept, code)
                few = min(lightest(r, code)[1] for r in good)
            show(f"{NAMES[code]} family with {kept} of 8, distance, detours, best of all patterns",
                 f"{d} {a} {best} {few}")
        nested = all(inside(pattern(b), pattern(a)) for a, b in zip(names, names[1:]))
        show(f"{NAMES[code]} family is nested", "yes" if nested else "no")
    alive, line, free = [pattern("11111/11111")], [], []
    for kept in range(9, 5, -1):
        marks = [((lightest(rows, SEVEN)[0], -lightest(rows, SEVEN)[1]), rows)
                 for rows in patterns(5, kept) if not free_distance(rows, SEVEN)[1]]
        reach = [(mark, rows) for mark, rows in marks if any(inside(rows, big) for big in alive)]
        best, nested = max(mark for mark, _ in marks), max(mark for mark, _ in reach)
        line.append(f"{best[0]}:{-best[1]}")
        free.append(f"{nested[0]}:{-nested[1]}")
        alive = [rows for mark, rows in reach if mark == nested]
    show("171,133 period 5 with 9 to 6 bits kept, best patterns", " ".join(line))
    show("171,133 period 5 with 9 to 6 bits kept, nested in the best", " ".join(free))
    family = [pattern(name) for name in ("11111/11101", "11111/01101", "11011/01101", "11010/01101")]
    assert all(inside(small, large) for large, small in zip(family, family[1:]))
    show("171,133 period 5 with 9 to 6 bits kept, a nested family without loss",
         " ".join("{}:{}".format(*lightest(rows, SEVEN)) for rows in family))


def part_ends():
    head("Three ways to end a block")
    for code, k in ((SMALL, 9), (SEVEN, 32)):
        m = code[2]
        name = f"{NAMES[code]} with {k} message bits"
        show(f"{name}, rate with the tail and its price in dB",
             f"{k / (2 * (k + m)):.4f} {10 * math.log10(1 + m / k):.3f}")
        show(f"{name}, least weight by place, truncated", " ".join(map(str, by_position(code, k, False))))
        show(f"{name}, least weight by place, with the tail",
             " ".join(map(str, sorted(set(by_position(code, k, True))))))
    head("Tail-biting words")
    for i in range(4):
        row = [int(j == i) for j in range(4)]
        show(f"word of {digits(row)}", paired(bitten(row, SMALL)))
    show("start state and word of 1011", f"{circular(SENT, 2):02b} {paired(bitten(SENT, SMALL))}")
    agree = 0
    for code, lengths in ((SMALL, range(2, 13)), (SEVEN, range(6, 13))):
        for k in lengths:
            weights = [sum(bitten(u, code)) for u in product((0, 1), repeat=k) if any(u)]
            d, a, _ = least(code, k)
            agree += (min(weights), weights.count(d)) == (d, a)
    show("lengths at which the enumeration agrees with the closed paths", f"{agree} of 18")
    for code, low, high in ((SMALL, 2, 20), (SEVEN, 6, 40)):
        show(f"{NAMES[code]} least distance for {low} to {high} message bits",
             " ".join(str(least(code, k)[0]) for k in range(low, high + 1)))
    long = least_closed(SEVEN, 640)
    show("171,133 least distance for 27 to 640 message bits, smallest and largest",
         f"{min(long[27:])} {max(long[27:])}")
    show("171,133 lengths from 6 to 40 at which the two searches agree",
         str(sum(long[k] == least(SEVEN, k)[0] for k in range(6, 41))))
    for code, k in ((SMALL, 9), (SMALL, 20), (SEVEN, 24), (SEVEN, 25), (SEVEN, 26), (SEVEN, 32)):
        show(f"{NAMES[code]} with {k} message bits, distance, words, ones", " ".join(map(str, least(code, k))))
    for code, k in ((SMALL, 9), (SEVEN, 32)):
        count, ones = enumerator(code, k, True)
        d = next(w for w, c in enumerate(count) if c)
        show(f"{NAMES[code]} with {k} message bits and the tail, distance, words, ones",
             f"{d} {count[d]} {ones[d]}")


def part_circular():
    head("Circular states of recursive encoders")
    for feedback, m in ((0o5, 2), (0o7, 2), (0o133, 6), (0o171, 6)):
        fails = [k for k in range(1, 201) if len(circular_states(feedback, m, (0,) * k)) > 1]
        show(f"feedback {feedback:o}, lengths up to 200 that fail and the first", f"{len(fails)} {fails[0]}")
    for feedback, k in ((0o5, 4), (0o7, 3), (0o7, 4)):
        found = [len(circular_states(feedback, 2, u)) for u in messages(k)]
        have = [n for n in found if n]
        show(f"feedback {feedback:o}, {k} message bits, messages with a circular state, states each",
             f"{len(have)} of {len(found)}, {min(have)}")
    end = register_after(0o7, 2, 0, SENT)
    show("feedback 7, message 1011, state reached from 00, circular state",
         f"{end:02b} {circular_states(0o7, 2, SENT)[0]:02b}")


def part_wrap():
    head("Decoding tail-biting words")
    book = [(u, bitten(u, SMALL)) for u in messages(5)]
    good, table = 0, {}
    for bits in product((0, 1), repeat=10):
        y = pulses(bits)
        nearest = min(cost(y, word) for _, word in book)
        good += exact(y, SMALL)[0] == nearest
        answer, stop, closed, _ = wrap(y, SMALL)
        what = "none" if not closed else "nearest" if cost(y, bitten(answer, SMALL)) == nearest else "farther"
        table[stop, what] = table.get((stop, what), 0) + 1
    show("exact decoder finds a nearest word, 5 message bits", f"{good} of 1024")
    for stop in (1, 2, 3, 4, 0):
        name = f"wrap-around stops after pass {stop}" if stop else "wrap-around does not stop"
        show(f"{name}, nearest, farther, no closed path",
             " ".join(str(table.get((stop, what), 0)) for what in ("nearest", "farther", "none")))
    y = pulses([int(c) for c in BAD_WORD])
    best, bits = exact(y, SMALL)
    show("exact answer to the bad word", f"{digits(bits)} {best} {paired(bitten(bits, SMALL))}")
    show("words as near as that", str(sum(cost(y, word) == best for _, word in book)))
    answer, stop, _, log = wrap(y, SMALL)
    for number, (now, start, end, bits) in enumerate(log, 1):
        show(f"pass {number}, metrics, start and end of the best path, its bits",
             f"{' '.join(map(str, now))}, {start:02b} {end:02b}, {digits(bits)}")
    show("wrap-around answer to the bad word",
         f"{digits(answer)} {cost(y, bitten(answer, SMALL))} {paired(bitten(answer, SMALL))}")
    right = stops = total = 0
    for u in messages(9):
        word = bitten(u, SMALL)
        for i, j in combinations(range(18), 2):
            y = pulses(word)
            y[i], y[j] = -y[i], -y[j]
            answer, stop, _, _ = wrap(y, SMALL)
            right += tuple(answer) == tuple(u)
            stops += stop > 0
            total += 1
    show("9 message bits and two errors, right, stopped", f"{right} {stops} of {total}")


def rate_text(count, words):
    return f"{count / words:.2e}"


def part_simulation():
    head("Simulated links")
    for name, code, k in (("small", SMALL, 9), ("seven", SEVEN, 32)):
        rows = [row.split() for row in (DATA / f"{name}.txt").read_text(encoding="utf-8").splitlines()
                if not row.startswith("#")]
        for row in rows:
            db, words, *c = map(int, row)
            label = f"{NAMES[code]} at {db} dB"
            wrong = [c[3 * i] for i in range(4)]
            show(f"{label}, message errors, cut, tail, exact, wrap", " ".join(rate_text(x, words) for x in wrong))
            spread = [1.96 * math.sqrt(x / words * (1 - x / words) / words) for x in wrong[1:3]]
            show(f"{label}, half intervals of tail and exact", " ".join(f"{x:.1e}" for x in spread))
            show(f"{label}, bit errors, cut, tail, exact, wrap",
                 " ".join(rate_text(c[3 * i + 1], words * k) for i in range(4)))
            show(f"{label}, message bounds of tail and tail-biting",
                 " ".join(f"{bound(code, k, tail, db)[0]:.2e}" for tail in (True, False)))
            show(f"{label}, bit bounds of tail and tail-biting",
                 " ".join(f"{bound(code, k, tail, db)[1]:.2e}" for tail in (True, False)))
            passes = sum((i + 1) * n for i, n in enumerate(c[12:16])) + LIMIT * c[16]
            show(f"{label}, percent stopped after pass 1, not stopped, mean passes",
                 f"{100 * c[12] / words:.1f} {100 * c[16] / words:.1f} {passes / words:.2f}")
            show(f"{label}, wrap answers unlike the exact one per million, after pass 1",
                 f"{1e6 * c[17] / words:.0f} {c[18]}")


def main():
    STATED.update(read_stated())
    part_example()
    part_distances()
    part_decoding()
    part_families()
    part_ends()
    part_circular()
    part_wrap()
    part_simulation()
    unused = sorted(set(STATED) - USED)
    if unused:
        print("stated but never computed: " + ", ".join(unused))
        sys.exit(1)
    print("All chapter 84 numbers reproduced.")


if __name__ == "__main__":
    main()
