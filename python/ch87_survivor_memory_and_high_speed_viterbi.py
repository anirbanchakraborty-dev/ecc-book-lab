"""Reproduce the numbers in chapter 87 of Error Correction Coding, "Survivor Memory and High-Speed Viterbi".

    python3 python/ch87_survivor_memory_and_high_speed_viterbi.py

It needs Python 3.10 or later and the standard library. Each line prints a computed value beside the
value stated in the chapter, which stands under the same label in data/ch87/stated.txt. The script stops
with a non-zero exit status at the first disagreement, and it fails if a stated value is never computed.

A code of rate 1/2 is a triple (g1, g2, m) of two generators, newest message bit first, and a memory. The
decision of state s is the bit that its survivor drops, so the state before s is (2 s + bit) mod 2^m, and
the message bit of a tick is the top bit of the state after it. A decision depth h means that the bit of
tick t - h is decided after tick t. The searches cover the cases that their lines name, and a passing line
is no proof. The error rates come from the counts in data/ch87/, which ch87_simulation.py repeats, and the
gate counts and the bench totals from the records there, which synth/synth_survivor.py and
tb/viterbi/run_survivor.py repeat.
"""

import itertools
import json
import math
import random
import sys
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import head
from ch83_the_viterbi_algorithm import crossing
from ch86_viterbi_decoder_architecture import (SEVEN, SMALL, branches, costs, free_distance, least_weights,
                                               listed, noisy, output, tick)

DATA = Path(__file__).resolve().parent.parent / "data" / "ch87"
STATED, USED = {}, set()
MESSAGE = [1, 0, 1, 1, 0, 0]
RECEIVED = ["10", "01", "00", "10", "00", "11"]
PATTERNS = [("1/2", "1", "1"), ("2/3", "10", "11"), ("3/4", "101", "110"), ("4/5", "1000", "1111"),
            ("5/6", "10101", "11010"), ("6/7", "100101", "111010"), ("7/8", "1000101", "1111010")]


def read_stated():
    rows = (DATA / "stated.txt").read_text().splitlines()
    STATED.update(row.rsplit(": ", 1) for row in rows if row and not row.startswith("#"))


def show(label, value):
    stated = STATED.get(label, "nothing")
    USED.add(label)
    print(f"{label}: {value} (chapter: {stated}) {'ok' if value == stated else 'DIFFERS'}")
    if value != stated:
        sys.exit(1)


def decisions(code, values, start=None):
    """The decisions and the best state of every tick, and the last metrics, of a list of received pairs."""
    into, size = branches(code), 1 << code[2]
    metrics = [0] * size if start is None else [0 if s == start else math.inf for s in range(size)]
    words, best = [], []
    for y1, y2 in values:
        metrics, dropped, _ = tick(into, metrics, costs(y1, y2))
        words.append(dropped)
        best.append(metrics.index(min(metrics)))
    return words, best, metrics


def trace(words, t, state, m, steps):
    """The states after ticks t, t - 1, ..., t - steps on the survivor of a state at tick t."""
    states = [state]
    for i in range(t, t - steps, -1):
        state = (2 * state + words[i][state]) % (1 << m)
        states.append(state)
    return states


def hard(pairs):
    return [(1 - 2 * int(p[0]), 1 - 2 * int(p[1])) for p in pairs]


def exchange(words, m):
    """The survivor registers after each tick, bit i of a number being the message bit of i ticks ago."""
    size, registers, track = 1 << m, [0] * (1 << m), []
    for dropped in words:
        registers = [registers[(2 * s + dropped[s]) % size] << 1 | s >> (m - 1) for s in range(size)]
        track.append(registers)
    return track


def part_run():
    head("one run of the code 5/7")
    state, sent = 0, []
    for bit in MESSAGE:
        sent.append(format(output(SMALL, 4 * bit + state), "02b"))
        state = (4 * bit + state) >> 1
    show("sent pairs of 1011 and two zeros", " ".join(sent))
    words, _, _ = decisions(SMALL, hard(RECEIVED), start=0)
    metrics, into = [0] + [math.inf] * 3, branches(SMALL)
    for t, registers in enumerate(exchange(words, 2)):
        metrics, dropped, _ = tick(into, metrics, costs(*hard(RECEIVED)[t]))
        row = ["-" if math.isinf(metrics[s]) else f"{metrics[s]}/{dropped[s]}/{registers[s]:0{t + 1}b}"
               for s in range(4)]
        show(f"tick {t + 1}: metric/dropped bit/register of states 00 01 10 11", " ".join(row))
    states = trace(words, 5, 0, 2, 6)
    show("states met by the traceback from 00", listed("02b", states))
    show("bits read by the traceback, last tick first", listed("d", [s >> 1 for s in states[:6]]))


def merge(words, t, m, deepest):
    """The least h for which the survivors of all states at tick t pass through one state at tick t - h."""
    alive = set(range(1 << m))
    for h in range(deepest + 1):
        if len(alive) == 1:
            return h
        alive = {(2 * s + words[t - h][s]) % (1 << m) for s in alive}
    return deepest + 1


def flipped(ticks):
    """Received pairs of a random message of the code 5/7 with every bit wrong with probability 0.06."""
    rng, state, sent = random.Random(8700), 0, []
    for bit in [rng.getrandbits(1) for _ in range(ticks)]:
        pair = output(SMALL, 4 * bit + state)
        sent += [pair >> 1, pair & 1]
        state = (4 * bit + state) >> 1
    got = [1 - 2 * (v ^ (rng.random() < 0.06)) for v in sent]
    return list(zip(got[::2], got[1::2]))


def part_merge():
    head("where the survivors meet")
    for name, m, values in (("5/7, bits wrong at 0.06", 2, flipped(1200)), ("171/133 at 3 dB", 6, noisy(1200))):
        words, _, _ = decisions(SMALL if m == 2 else SEVEN, values)
        found = sorted(merge(words, t, m, 150) for t in range(200, 1200))
        show(f"{name}: depth of the common state in 1000 ticks, smallest, median, largest",
             f"{found[0]} {found[499]} {found[-1]}")
        show(f"{name}: ticks of 1000 with a common state within 5 m ticks", str(sum(h <= 5 * m for h in found)))


def part_count():
    head("storage, activity and latency")
    m, depth = 6, 64
    size = 1 << m
    show("register exchange, 64 states, depth 64: flip-flops, multiplexers", f"{size * (depth - m)} {size * (depth - m - 1)}")
    show("register exchange, 4 states, depth 5: flip-flops, multiplexers", f"{4 * 3} {4 * 2}")
    show("traceback, 64 states, depth 64: bits of three banks, bits of the buffer", f"{3 * depth * size} {depth}")
    show("traceback, 64 states, depth 64: bits written and read in a tick", f"{size} {2 * size}")
    show("traceback, 64 states, depth 64: latency in ticks", str(4 * depth))
    show("traceback bits over register exchange flip-flops", f"{(3 * depth * size + depth) / (size * (depth - m)):.2f}")
    words, _, _ = decisions(SEVEN, noisy(1200))
    keep = (1 << depth) - (1 << m)
    track = [[v & keep for v in row] for row in exchange(words, m)]
    changed = sum((a ^ b).bit_count() for t in range(200, 1200) for a, b in zip(track[t], track[t - 1]))
    show("register exchange at 3 dB: flip-flops that change in a tick, mean over 1000 ticks", f"{changed / 1000:.0f}")
    show("the same as a share of all in percent", f"{changed / 10 / (size * (depth - m)):.0f}")
    show("K = 15, L = 170: bits of three banks, bytes, 4 L + K", f"{3 * 170 * 2 ** 14} {3 * 170 * 2 ** 11} {4 * 170 + 15}")


def three_banks(words, best, m, depth):
    """A clocked model of the three banks. It returns the bits by the clock they leave at, and the accesses."""
    size = 1 << m
    banks = [[None] * depth for _ in range(3)]
    buffer, out, reads, writes = [None] * depth, {}, 0, 0
    follow = decode = None
    for t, word in enumerate(words):
        block, place = divmod(t, depth)

        def address(k, time):
            return time if k // 3 % 2 == 0 else depth - 1 - time

        late = depth - 1 - place
        if place == 0:
            decode, follow = follow, best[t - 1] if t else None
        if block >= 1:
            follow = (2 * follow + banks[(block - 1) % 3][address(block - 1, late)][follow]) % size
            reads += 1
        spot = place if block % 2 == 0 else late
        if block >= 4:
            out[t] = buffer[spot]
        if block >= 3:
            old = banks[block % 3][address(block - 3, late)]
            assert address(block - 3, late) == address(block, place)
            buffer[spot] = decode >> (m - 1)
            decode = (2 * decode + old[decode]) % size
            reads += 1
        banks[block % 3][address(block, place)] = word
        writes += 1
    return out, reads, writes


def part_banks():
    head("three banks")
    for name, code, values, depth in (("5/7, depth 5", SMALL, flipped(1200), 5), ("171/133, depth 64", SEVEN, noisy(1200), 64)):
        m = code[2]
        words, best, _ = decisions(code, values)
        out, reads, writes = three_banks(words, best, m, depth)
        good = 0
        for t, bit in out.items():
            old = t - 4 * depth
            end = (old // depth + 2) * depth - 1
            good += bit == trace(words, end, best[end], m, end - old)[-1] >> (m - 1)
        show(f"{name}: bits out of the three banks, equal to a trace of their own, 4 depths late", f"{len(out)} {good}")
        show(f"{name}: words read and written in 1200 ticks", f"{reads} {writes}")
    show("depth 64: least and largest decision depth", listed("d", [64, 127]))


def open_weights(code, ticks, pattern=("1", "1")):
    """a(1), ..., a(ticks), the least weight of a path that leaves the zero state and stays away from it.

    Only the bits that the pattern keeps are counted, and the least is taken over all starting columns.
    """
    size, period, least = 1 << code[2], len(pattern[0]), [math.inf] * ticks
    into = branches(code)
    for first in range(period):
        weights = [0] + [math.inf] * (size - 1)
        for n in range(ticks):
            column = (first + n) % period
            keep = 2 * int(pattern[0][column]) + int(pattern[1][column])
            weights = [min(weights[a] + (v & keep).bit_count() for a, v in pair) for pair in into]
            weights[0] = math.inf
            least[n] = min(least[n], min(weights))
    return least


def kept_distance(code, pattern):
    """The free distance of a punctured code, over all starting columns."""
    size, period, least = 1 << code[2], len(pattern[0]), math.inf
    into = branches(code)
    for first in range(period):
        weights = [0] + [math.inf] * (size - 1)
        for n in range(300):
            column = (first + n) % period
            keep = 2 * int(pattern[0][column]) + int(pattern[1][column])
            weights = [min(weights[a] + (v & keep).bit_count() for a, v in pair) if s or n else math.inf
                       for s, pair in enumerate(into)]
            least = min(least, weights[0])
            weights[0] = math.inf
    return least


def fails(ticks, wrong, deepest):
    """Streams of the code 5/7 with a wrong decision, by depth, for the best state and for state 0.

    All patterns of at most `wrong` errors are added to eight messages, and the first state is known.
    """
    rng, size = random.Random(8701), 4
    into, bad, streams = branches(SMALL), [[0, 0] for _ in range(deepest + 1)], 0
    patterns = [c for k in range(wrong + 1) for c in itertools.combinations(range(2 * ticks), k)]
    for _ in range(8):
        message, state, sent = [rng.getrandbits(1) for _ in range(ticks)], 0, []
        for bit in message:
            pair = output(SMALL, 4 * bit + state)
            sent += [pair >> 1, pair & 1]
            state = (4 * bit + state) >> 1
        for places in patterns:
            got = [1 - 2 * (v ^ (i in places)) for i, v in enumerate(sent)]
            metrics, registers = [0] + [math.inf] * 3, [0] * size
            seen = [[False, False] for _ in range(deepest + 1)]
            for t in range(ticks):
                metrics, dropped, _ = tick(into, metrics, costs(got[2 * t], got[2 * t + 1]))
                registers = [registers[(2 * s + dropped[s]) % 4] << 1 | s >> 1 for s in range(4)]
                best = metrics.index(min(metrics))
                for h in range(min(t, deepest) + 1):
                    seen[h][0] |= registers[best] >> h & 1 != message[t - h]
                    seen[h][1] |= registers[0] >> h & 1 != message[t - h]
            streams += 1
            for h in range(deepest + 1):
                bad[h][0] += seen[h][0]
                bad[h][1] += seen[h][1]
    return streams, bad


def first_depth(weights, least):
    """The least depth h with a(h + 1) of at least the given weight."""
    return next(n for n, w in enumerate(weights) if w >= least)


def ticks_needed(code):
    """The number of ticks within which every least weight into a state is reached."""
    into, weights, goal = branches(code), [0] + [math.inf] * ((1 << code[2]) - 1), least_weights(code)
    count = 0
    while weights != goal:
        weights = [min(weights[a] + v.bit_count() for a, v in pair) for pair in into]
        count += 1
    return count


def part_guarantee():
    head("a depth that is proved")
    show("5/7: a(1) to a(14)", listed("d", open_weights(SMALL, 14)))
    show("171/133: a(1) to a(40)", listed("d", open_weights(SEVEN, 40)))
    for name, code in (("5/7", SMALL), ("171/133", SEVEN)):
        weights, free, far = open_weights(code, 80), free_distance(code), max(least_weights(code))
        show(f"{name}: free distance, largest least weight, ticks to reach all least weights",
             f"{free} {far} {ticks_needed(code)}")
        show(f"{name}: depth proved for the best state and for a fixed state",
             f"{first_depth(weights, free)} {first_depth(weights, free + far)}")
    streams, bad = fails(16, 2, 13)
    show("5/7, 16 ticks, up to 2 errors: streams", str(streams))
    show("5/7: streams with a wrong bit at depths 0 to 13, best state", listed("d", [b[0] for b in bad]))
    show("5/7: streams with a wrong bit at depths 0 to 13, state 0", listed("d", [b[1] for b in bad]))
    for rate, top, bottom in PATTERNS:
        weights, free = open_weights(SEVEN, 250, (top, bottom)), kept_distance(SEVEN, (top, bottom))
        k = len(top)
        show(f"rate {rate}: free distance, depth proved, depth with a(h+1) above it, 2.5 m / (1 - R)",
             f"{free} {first_depth(weights, free)} {first_depth(weights, free + 1)} {15 * (k + 1)}")


def read_counts(name):
    return [[float(x) if "." in x else int(x) for x in row.split()]
            for row in (DATA / name).read_text().splitlines() if not row.startswith("#")]


def groups(row):
    return row[2] // 1000


def losses(rows, depth, i, level):
    """The loss in dB at an error rate against the whole decoder, and the half of its 95 percent interval."""
    whole = {r[0]: r for r in rows if r[1] == 0}
    short = {r[0]: r for r in rows if r[1] == depth}
    points = sorted(whole)
    plain = [(x, whole[x][3] / whole[x][2]) for x in points]
    cut = [(x, short[x][3 + 3 * i] / short[x][2]) for x in points]
    at, later = crossing(plain, level), crossing(cut, level)
    if math.isnan(later):
        return None
    j = max(n for n, (x, _) in enumerate(plain) if x <= at)
    slope = math.log(plain[j][1] / plain[j + 1][1]) / (plain[j + 1][0] - plain[j][0])
    errors = []
    for x in points[j:j + 2]:
        a, b, n = short[x], whole[x], groups(whole[x])
        wrong, squares, apart = a[3 + 3 * i:6 + 3 * i]
        ma, mb = wrong / n, b[3] / n
        cross = (squares + b[4] - apart) / 2 / n
        spread = ((squares / n - ma * ma) / (ma * ma) + (b[4] / n - mb * mb) / (mb * mb)
                  - 2 * (cross - ma * mb) / (ma * mb))
        errors.append(1.96 * math.sqrt(max(0, spread) / n))
    return later - at, max(errors) / slope


def part_depth():
    head("error rate against depth")
    for name, file, point, depths in (("rate 1/2", "depth.txt", 3.0, (20, 30, 40, 50, 60, 64)),
                                      ("rate 7/8", "seventh.txt", 5.0, (60, 90, 120, 150, 180, 240))):
        rows = read_counts(file)
        whole = next(r for r in rows if r[0] == point and r[1] == 0)
        show(f"{name}: bits at each point", str(whole[2]))
        n = groups(whole)
        half = 1.96 * math.sqrt((whole[4] / n - (whole[3] / n) ** 2) / n) / 1000
        show(f"{name}, {point} dB, whole decoder: wrong bits, error rate, half interval",
             f"{whole[3]} {whole[3] / whole[2]:.2e} {half:.1e}")
        plain = [(r[0], r[3] / r[2]) for r in rows if r[1] == 0]
        show(f"{name}, whole decoder: dB at 1e-03", f"{crossing(plain, 1e-3):.2f}")
        for depth in depths:
            r = next(r for r in rows if r[0] == point and r[1] == depth)
            show(f"{name}, {point} dB, depth {depth}: error rates from the best state and from state 0",
                 f"{r[3] / r[2]:.2e} {r[6] / r[2]:.2e}")
            parts = []
            for i in (0, 1):
                found = losses(rows, depth, i, 1e-3)
                parts.append("-" if found is None else f"{found[0]:.3f} {found[1]:.3f}")
            show(f"{name}, depth {depth}: loss in dB at 1e-03 and half interval, best state, state 0", " ".join(parts))
        tried = sorted({r[1] for r in rows if r[1]})
        for i, start in enumerate(("best state", "state 0")):
            small = [next((d for d in tried if (f := losses(rows, d, i, 1e-3)) and f[0] < limit), "-")
                     for limit in (0.05, 0.01)]
            show(f"{name}, {start}: least depth tried with a loss below 0.05 and 0.01 dB", listed("", small))
        apart = [next(r for r in rows if r[0] == point and r[1] == d)[9] for d in (depths[1], depths[4])]
        show(f"{name}, {point} dB: ticks in a million without a common state at depths {depths[1]} and {depths[4]}",
             listed(".0f", [1e6 * v / whole[2] for v in apart]))


def part_window():
    head("blocks decoded side by side")
    rows = {tuple(r[:2]): r for r in read_counts("window.txt")}
    whole = rows[(-1, -1)]
    show("3 dB, whole decoder: bits, wrong bits", f"{whole[2]} {whole[3]}")

    def extra(pair):
        """Wrong bits beyond the whole decoder in percent of its own, and the half interval."""
        r, n = rows[pair], groups(whole)
        mean = (r[3] - whole[3]) / n
        half = 1.96 * math.sqrt((r[5] / n - mean * mean) * n)
        return f"{100 * (r[3] - whole[3]) / whole[3]:.1f} {100 * half / whole[3]:.1f}"

    for size in (12, 18, 24, 30, 36, 42, 48):
        show(f"{size} ticks before and after: extra wrong bits in percent, half interval", extra((size, size)))
    for size in (18, 24, 30, 36):
        show(f"{size} ticks before, 60 after: extra percent, half interval", extra((size, 60)))
        show(f"60 ticks before, {size + 6} after: extra percent, half interval", extra((60, size + 6)))
    one, two = rows[(24, 60)][3] - whole[3], rows[(60, 24)][3] - whole[3]
    show("24 ticks: extra wrong bits from the front alone, the back alone, both",
         f"{one} {two} {rows[(24, 24)][3] - whole[3]}")
    show("efficiency in percent with 36 before and 42 after, blocks of 64, 256, 1024",
         listed(".0f", [100 * b / (b + 78) for b in (64, 256, 1024)]))
    show("decoders for one bit a clock with 36 before and 42 after, blocks of 64 and 256",
         listed(".2f", [(b + 78) / b for b in (64, 256)]))


def times(a, b):
    """The product of two square matrices with the sum for the product and the minimum for the sum."""
    size = range(len(a))
    return [[min(a[i][k] + b[k][j] for k in size) for j in size] for i in size]


def applied(rows, metrics):
    """The metrics after the ticks of a matrix."""
    return [min(c + v for c, v in zip(row, metrics)) for row in rows]


def matrix(code, cost):
    """The matrix of one tick, row the state after it and column the state before it."""
    size = 1 << code[2]
    rows = [[math.inf] * size for _ in range(size)]
    for s, pair in enumerate(branches(code)):
        for a, v in pair:
            rows[s][a] = cost[v]
    return rows


def word(rows):
    return " / ".join(" ".join("inf" if math.isinf(v) else str(v) for v in row) for row in rows)


def ahead(m, k):
    """Additions and comparisons outside the loop and in it for k ticks at once with 2^m states."""
    size, paths, outside, chosen = 1 << m, 2, 0, 0
    for _ in range(k - 1):
        outside += size * 2 * paths
        if 2 * paths > size:
            chosen += size * paths
        paths = min(2 * paths, size)
    return outside, chosen, size * paths, size * (paths - 1)


def part_ahead():
    head("several ticks in one loop")
    rng = random.Random(8702)
    same = 0
    for _ in range(200):
        a, b, c = ([[rng.choice((0, 1, 2, 3, 4, math.inf)) for _ in range(4)] for _ in range(4)] for _ in range(3))
        same += times(times(a, b), c) == times(a, times(b, c))
    show("random triples of 4 by 4 matrices of 200 with equal products", str(same))
    first, second = (matrix(SMALL, costs(*pair)) for pair in hard(["10", "01"]))
    show("5/7: matrix of the pair 10, rows after, columns before", word(first))
    show("5/7: matrix of the pair 01", word(second))
    show("5/7: product, second tick on the left", word(times(second, first)))
    values = flipped(240)
    good = 0
    metrics = [0] * 4
    for t in range(0, 240, 6):
        product = matrix(SMALL, costs(*values[t]))
        for pair in values[t + 1:t + 6]:
            product = times(matrix(SMALL, costs(*pair)), product)
        metrics = applied(product, metrics)
        good += metrics == decisions(SMALL, values[:t + 6])[2]
    show("5/7: steps of six ticks of 40 with the metrics of six single ticks", str(good))
    for k in (1, 2, 3, 6, 12):
        outside, chosen, loop, compared = ahead(6, k)
        show(f"64 states, {k} ticks at once: additions and comparisons outside, in the loop, additions a tick, levels",
             f"{outside} {chosen} {loop} {compared} {(outside + loop) / k:.0f} {min(k, 6)}")
    show("64 states, 6 ticks at once: additions a tick over those of one tick at a time",
         f"{sum(ahead(6, 6)[::2]) / 6 / 128:.1f}")


def step(flag, a, b):
    """The next flag, from -2 to 2, after one more digit of each of two numbers."""
    return max(-2, min(2, 2 * flag + a - b))


def smaller(a, b):
    """The digits of the smaller number, the flags, and 1 if the second number is the smaller one."""
    flag, digits, flags = 0, [], []
    for x, y in zip(a, b):
        digits.append(x if flag < 0 else y if flag > 0 else min(x, y))
        flag = step(flag, x, y)
        flags.append(flag)
    return digits, flags, int(flag > 0)


def value(digits):
    total = 0
    for d in digits:
        total = 2 * total + d
    return total


def plus(digits, cost):
    """The digits of a number and a binary number, each from two places alone, and the carry off the top."""
    sums = [d + (cost >> (len(digits) - 1 - i) & 1) for i, d in enumerate(digits)] + [0]
    return [sums[i] % 2 + sums[i + 1] // 2 for i in range(len(digits))], sums[0] // 2


def pipelined(code, values, w):
    """The path metrics of a run by digits, each computed at its own clock from digits of earlier clocks.

    Place p counts from the first digit. The digit p of a metric after tick n leaves at clock 2 n + p, with
    ticks and places from 0, and uses digits p and p + 1 of the tick before and the flag of place p - 1.
    It returns the metrics and the decisions per tick, the last clock, and the largest number of clocks that
    an input is older than the clock before.
    """
    into, size = branches(code), 1 << code[2]
    done, flags = {}, {}
    cells = sorted((2 * n + p, n, p) for n in range(len(values)) for p in range(w))
    for clock, n, p in cells:
        cost = costs(*values[n])

        def digit(s, place, price):
            if place == w:
                return 0
            if n:
                made, old = done[s, n - 1, place]
                assert made < clock
            else:
                old = 0
            return old + (price >> (w - 1 - place) & 1)

        for s, ((a, va), (b, vb)) in enumerate(into):
            pair = [digit(q, p, cost[v]) % 2 + digit(q, p + 1, cost[v]) // 2 for q, v in ((a, va), (b, vb))]
            assert p or max(digit(a, 0, cost[va]), digit(b, 0, cost[vb])) < 2
            flag = 0
            if p:
                made, flag = flags[s, n, p - 1]
                assert made < clock
            done[s, n, p] = clock, pair[0] if flag < 0 else pair[1] if flag > 0 else min(pair)
            flags[s, n, p] = clock, step(flag, *pair)
    found = [[value([done[s, n, p][1] for p in range(w)]) for s in range(size)] for n in range(len(values))]
    chosen = [[int(flags[s, n, w - 1][1] > 0) for s in range(size)] for n in range(len(values))]
    return found, chosen, cells[-1][0]


def part_digits():
    head("registers inside the addition and the comparison")
    a, b = (1, 0, 2, 1), (0, 2, 2, 2)
    digits, flags, second = smaller(a, b)
    show("values of the digits 1021 and 0222", f"{value(a)} {value(b)}")
    show("digits of the smaller one, its value, flags, second one taken",
         f"{''.join(map(str, digits))} {value(digits)} {listed('d', flags)} {second}")
    made, _ = plus((0, 1, 2, 1), 3)
    show("0121 and the binary number 0011: digits, value", f"{''.join(map(str, made))} {value(made)}")
    numbers = list(itertools.product((0, 1, 2), repeat=4))
    good = narrow = 0
    for a in numbers:
        for b in numbers:
            digits, _, second = smaller(a, b)
            good += value(digits) == min(value(a), value(b)) and second == (value(b) < value(a))
            narrow += all(value(digits[:n]) == min(value(a[:n]), value(b[:n])) for n in range(5))
    show("pairs of numbers of 4 digits, right selections, right after every digit", f"{len(numbers) ** 2} {good} {narrow}")
    good = sum(value(plus(a, c)[0]) + 16 * plus(a, c)[1] == value(a) + c for a in numbers for c in range(16))
    show("sums of a number of 4 digits and one of 4 bits, right sums", f"{16 * len(numbers)} {good}")
    values, w = flipped(40), 8
    found, chosen, last = pipelined(SMALL, values, w)
    metrics, same = [0] * 4, 0
    for n, pair in enumerate(values):
        metrics, dropped, _ = tick(branches(SMALL), metrics, costs(*pair))
        same += found[n] == metrics and chosen[n] == dropped
    show("5/7, 40 ticks with 8 digits: ticks with equal metrics and decisions, clocks", f"{same} {last + 1}")


def part_exercises():
    head("examples and exercises")
    words, _, _ = decisions(SMALL, hard(RECEIVED), start=0)
    states = trace(words, 5, 2, 2, 6)
    show("states met by the traceback from 10", listed("02b", states))
    show("bits read by it, last tick first", listed("d", [s >> 1 for s in states[:6]]))
    show("256 states, depth 80: register exchange flip-flops, bits of three banks",
         f"{256 * (80 - 8)} {3 * 80 * 256}")
    show("64 states, depth 120: bits of three banks, latency in ticks", f"{3 * 120 * 64} {4 * 120}")
    first, second = (matrix(SMALL, costs(*pair)) for pair in hard(["10", "01"]))
    start = [0, 4, 3, 1]
    show("metrics 0 4 3 1 after the pairs 10 and 01 by the product, tick by tick",
         f"{listed('d', applied(times(second, first), start))} / {listed('d', applied(second, applied(first, start)))}")
    digits, flags, second = smaller((0, 2, 0, 2), (0, 1, 2, 1))
    show("0202 and 0121: digits of the smaller one, its value, flags, second one taken",
         f"{''.join(map(str, digits))} {value(digits)} {listed('d', flags)} {second}")
    weights = open_weights(SEVEN, 250, ("101", "110"))
    show("rate 3/4: a(38), a(39), 2 m", f"{weights[37]} {weights[38]} 12")


def part_circuits():
    head("circuits")
    record = json.loads((DATA / "survivor_gates.json").read_text())
    designs = record["designs"]
    for name, d in designs.items():
        show(f"{name}: two-input gates, inverters, flip-flops, memory bits, levels",
             listed("d", [d["two_input"], d["not"], d["flip_flops"], d["memory_bits"], d["depth"]]))
    one, two = designs["survivor_exchange M=6 DEPTH=64"], designs["survivor_traceback M=6 DEPTH=64 BANKS=memory"]
    show("depth 64: gates of register exchange over those of traceback", f"{one['two_input'] / two['two_input']:.1f}")
    bench = json.loads((DATA / "bench.json").read_text())
    show("bench: clocks of the small, large and chain runs", listed("d", bench["vectors"].values()))
    show("bench: wrong outputs, faults planted, faults reported",
         f"{sum(bench['totals'].values())} {len(bench['faults'])} {sum(f['count'] > 0 for f in bench['faults'])}")


def main():
    read_stated()
    part_run()
    part_merge()
    part_count()
    part_banks()
    part_guarantee()
    part_depth()
    part_window()
    part_ahead()
    part_digits()
    part_exercises()
    part_circuits()
    missing = [label for label in STATED if label not in USED]
    if missing:
        print("stated but never computed:", *missing, sep="\n")
        sys.exit(1)
    print("All chapter 87 numbers reproduced.")


if __name__ == "__main__":
    main()
