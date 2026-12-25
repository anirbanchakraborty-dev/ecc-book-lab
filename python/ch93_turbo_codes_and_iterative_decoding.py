"""Reproduce the numbers in chapter 93 of Error Correction Coding, "Turbo Codes and Iterative Decoding".

It prints every number beside the one the chapter states and exits with an error at the first
difference. The simulated error rates are read from the records in data/ch93/, which
ch93_simulation.py repeats. It needs Python 3.10 or later and its standard library only.

A code is a pair of tuples: the feedback coefficients of D and D^2, and the parity coefficients of
1, D and D^2. A state is twice the newer register bit plus the older one. Reliabilities are
logarithms of P(0)/P(1), so a positive value favors the bit 0.
"""

import itertools
import math
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import head, show

DATA = Path(__file__).resolve().parent.parent / "data" / "ch93"
CODE = ((1, 1), (1, 0, 1))   # feedback 1 + D + D^2, parity 1 + D^2, the code of the chapter
OTHER = ((0, 1), (1, 1, 1))  # feedback 1 + D^2, parity 1 + D + D^2, the code of chapters 91 and 92

MESSAGE = (1, 0, 1, 1)
ORDER = (2, 0, 3, 1)         # position read by the second encoder at each tick, counted from 0
# Fixed received values, chosen and not drawn from a noise source. The variance is 1.
SYSTEMATIC = (-1, 1.5, 1.5, 1.5)
TAIL_1, PARITY_1 = (1.5, -1.5), (0.5, -1.5, -0.5, 1, -1, -1.5)
TAIL_2, PARITY_2 = (1, 0.5), (-1.5, 1.5, -1, 1.5, 0.5, 0.5)


def step(state, bit, code=CODE):
    """The next state and the parity bit."""
    (f1, f2), (p0, p1, p2) = code
    newer, older = state >> 1, state & 1
    w = bit ^ f1 & newer ^ f2 & older
    return 2 * w + newer, p0 & w ^ p1 & newer ^ p2 & older


def closing(state, code=CODE):
    """The tail input that makes the register input 0."""
    f1, f2 = code[0]
    return f1 & (state >> 1) ^ f2 & state & 1


def encode(bits, code=CODE):
    """Parity bits with those of the tail, tail inputs, and states from the first to the last."""
    states, parity, tail = [0], [], []
    for bit in (*bits, None, None):
        if bit is None:
            bit = closing(states[-1], code)
            tail.append(bit)
        state, p = step(states[-1], bit, code)
        states.append(state)
        parity.append(p)
    return parity, tail, states


def star(a, b):
    """The logarithm of the sum of two numbers whose logarithms are a and b."""
    if -math.inf in (a, b):
        return max(a, b)
    return max(a, b) + math.log1p(math.exp(-abs(a - b)))


def constituent(known, parity, join):
    """Outputs for the message bits. known holds prior plus systematic value, then the two tail values."""
    k, low = len(known) - 2, -math.inf
    branches = [[(s, *step(s, u), u) for s in range(4) for u in (0, 1) if t < k or u == closing(s)]
                for t in range(k + 2)]
    weight = [[((1 - 2 * u) * known[t] + (1 - 2 * p) * parity[t]) / 2 for _, _, p, u in branches[t]]
              for t in range(k + 2)]
    ahead = [[0, low, low, low]]
    for t in range(k + 2):
        row = [low] * 4
        for (s, to, _, _), g in zip(branches[t], weight[t]):
            row[to] = join(row[to], ahead[t][s] + g)
        ahead.append(row)
    back, out = [0, low, low, low], [0.0] * k
    for t in reversed(range(k + 2)):
        row, top = [low] * 4, [low, low]
        for (s, to, _, u), g in zip(branches[t], weight[t]):
            row[s] = join(row[s], g + back[to])
            top[u] = join(top[u], ahead[t][s] + g + back[to])
        if t < k:
            out[t] = top[0] - top[1]
        back = row
    return out


def direct(known, parity, join):
    """The same outputs as constituent(), from a list of all messages."""
    k = len(known) - 2
    top = [[-math.inf, -math.inf] for _ in range(k)]
    for bits in itertools.product((0, 1), repeat=k):
        own, tail, _ = encode(bits)
        total = sum((1 - 2 * b) * v for b, v in zip((*bits, *tail, *own), (*known, *parity))) / 2
        for t in range(k):
            top[t][bits[t]] = join(top[t][bits[t]], total)
    return [a - b for a, b in top]


def loop(values, order, join, rounds, full=False):
    """Every half iteration as a dictionary. values holds the five received parts times 2 over the variance."""
    system, tail1, parity1, tail2, parity2 = values
    k, prior, history = len(system), [0.0] * len(system), []
    for _ in range(rounds):
        out1 = constituent([a + b for a, b in zip(prior, system)] + tail1, parity1, join)
        ext1 = [o - a - b for o, a, b in zip(out1, prior, system)]
        given = [(out1 if full else ext1)[j] for j in order]
        out2 = constituent([given[t] + system[order[t]] for t in range(k)] + tail2, parity2, join)
        ext2 = [out2[t] - given[t] - system[order[t]] for t in range(k)]
        prior, final = [0.0] * k, [0.0] * k
        for t, j in enumerate(order):
            prior[j], final[j] = (out2 if full else ext2)[t], out2[t]
        history.append({"out1": out1, "ext1": ext1, "given": given, "out2": out2, "ext2": ext2,
                        "prior": prior, "final": final})
    return history


def joint(values, order, join):
    """Outputs from all messages with every received value used once, and the messages, best first."""
    system, tail1, parity1, tail2, parity2 = values
    k, listed_words = len(system), []
    top = [[-math.inf, -math.inf] for _ in range(k)]
    for bits in itertools.product((0, 1), repeat=k):
        p1, t1, _ = encode(bits)
        p2, t2, _ = encode([bits[j] for j in order])
        total = sum((1 - 2 * b) * v for b, v in zip((*bits, *t1, *p1, *t2, *p2),
                                                    (*system, *tail1, *parity1, *tail2, *parity2))) / 2
        listed_words.append((total, bits))
        for t in range(k):
            top[t][bits[t]] = join(top[t][bits[t]], total)
    return [a - b for a, b in top], sorted(listed_words, reverse=True)


def returns(code, most):
    """Distances of two ones up to most after which the state is 0 again, and the parity weights."""
    found = []
    for distance in range(1, most + 1):
        state, weight = 0, 0
        for t in range(distance + 1):
            state, p = step(state, int(t in (0, distance)), code)
            weight += p
        if state == 0:
            found.append((distance, weight))
    return found


def tail_q(x):
    return math.erfc(x / math.sqrt(2)) / 2


def rate_of(k):
    return k / (3 * k + 8)


def nearer(k, db, first=None):
    """Expected number of weight-2 messages, returning in both encoders, whose word is nearer to the
    received values than the all-zero word. first limits both distances to 3 * first."""
    most = first or (k - 1) // 3
    ratio = 10 ** (db / 10)
    total = 0.0
    for a in range(1, most + 1):
        for b in range(1, most + 1):
            if a + b <= 60:
                total += (k - 3 * a) * (k - 3 * b) * tail_q(math.sqrt(2 * (6 + 2 * (a + b)) * rate_of(k) * ratio))
    return total / math.comb(k, 2)


def capacity(variance, parts=2000):
    """Bits for each value sent as +1 or -1 over Gaussian noise, by Simpson's rule."""
    sigma = math.sqrt(variance)
    width = 24 * sigma / parts
    total = 0.0
    for i in range(parts + 1):
        y = 1 - 12 * sigma + i * width
        x = -2 * y / variance
        loss = (x if x > 700 else math.log1p(math.exp(x))) / math.log(2)
        total += (1 if i in (0, parts) else 4 if i % 2 else 2) * loss * math.exp(-(y - 1) ** 2 / (2 * variance))
    return 1 - total * width / 3 / math.sqrt(2 * math.pi * variance)


def limit(rate):
    """The Eb/N0 in dB at which the capacity equals the rate."""
    low, high = -1.59, 10.0
    for _ in range(40):
        middle = (low + high) / 2
        if capacity(1 / (2 * rate * 10 ** (middle / 10))) < rate:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def records(name):
    lines = (DATA / f"{name}.txt").read_text(encoding="utf-8").splitlines()[1:]
    return [[float(v) for v in line.split()] for line in lines]


def point(k, db, decoder, iteration):
    """Messages, wrong bits, wrong blocks, sum of squares, blocks with two wrong bits, nearer blocks."""
    for row in records("block"):
        if row[:4] == [k, db, decoder, iteration]:
            return row[4:]
    raise KeyError((k, db, decoder, iteration))


def bit_rate(k, db, decoder, iteration):
    """The bit error rate and its 95% half-width from whole messages."""
    n, bits, _, squares, _, _ = point(k, db, decoder, iteration)
    spread = (squares - bits * bits / n) / (n - 1)
    return bits / (n * k), 1.96 * math.sqrt(spread / n) / k


def block_rate(k, db, decoder, iteration):
    n, _, blocks, _, _, _ = point(k, db, decoder, iteration)
    return blocks / n


def text(bits):
    return "".join(str(b) for b in bits)


def listed(values, form="{:.0f}"):
    return " ".join(form.format(v + 0.0) for v in values)


def doubled(values):
    return [2.0 * v for v in values]


def example():
    return [doubled(v) for v in (SYSTEMATIC, TAIL_1, PARITY_1, TAIL_2, PARITY_2)]


def pattern(count, shift):
    """Fixed test values between -2.5 and 2.5, used to compare two ways of decoding."""
    return [((7 * i * i + 3 * i + shift) % 11 - 5) / 2 for i in range(count)]


def largest_gap(join):
    """The largest difference between constituent() and direct() over 20 fixed patterns of 6 bits."""
    gap = 0.0
    for shift in range(20):
        known, parity = pattern(8, shift), pattern(8, 3 * shift + 1)
        gap = max(gap, *(abs(a - b) for a, b in zip(constituent(known, parity, join), direct(known, parity, join))))
    return gap


def encoding():
    head("The example message")
    order_bits = [MESSAGE[j] for j in ORDER]
    for name, bits, stated in (("first", MESSAGE, ("110011", "01", "00 10 11 11 11 01 00")),
                               ("second", order_bits, ("101000", "00", "00 10 01 00 00 00 00"))):
        parity, tail, states = encode(bits)
        show(f"{name} encoder, input", text(bits), "1011" if name == "first" else "1110")
        show(f"{name} encoder, parity", text(parity), stated[0])
        show(f"{name} encoder, tail inputs", text(tail), stated[1])
        show(f"{name} encoder, states", " ".join(f"{s:02b}" for s in states), stated[2])
    show("values sent and rate", f"{3 * 4 + 8} {rate_of(4):.2f}", "20 0.20")
    show("Eb/N0 in dB at variance 1", f"{10 * math.log10(1 / (2 * rate_of(4))):.2f}", "3.98")
    show("values kept with half of the parity", f"{2 * 4 + 8} {4 / 16:.2f}", "16 0.25")


def iteration():
    head("One iteration on fixed values")
    values = example()
    show("systematic values", listed(values[0]), "-2 3 3 3")
    first, second = loop(values, ORDER, max, 2)
    show("decoder 1, output", listed(first["out1"]), "-2 2 2 2")
    show("decoder 1, extrinsic", listed(first["ext1"]), "0 -1 -1 -1")
    show("prior of decoder 2", listed(first["given"]), "-1 0 -1 -1")
    show("decoder 2, output", listed(first["out2"]), "-3 -3 -3 5")
    show("decoder 2, extrinsic", listed(first["ext2"]), "-5 -1 -5 3")
    show("prior for iteration 2", listed(first["prior"]), "-1 3 -5 -5")
    show("output in message order", listed(first["final"]), "-3 5 -3 -3")
    show("second iteration, decoder 1", listed(second["out1"]), "-8 9 -8 -8")
    show("second iteration, decoder 2", listed(second["final"]), "-17 13 -15 -11")
    exact, words = joint(values, ORDER, max)
    show("all 16 messages, output", listed(exact), "-6 6 -6 -9")
    show("best three messages", " ".join(f"{text(b)}:{m:.1f}" for m, b in words[:3]),
         "1011:14.5 0101:8.5 0010:5.5")
    known = values[0] + values[1]
    sums = []
    for bits in itertools.product((0, 1), repeat=4):
        own, tail, _ = encode(bits)
        sums.append((sum((1 - 2 * b) * v for b, v in zip((*bits, *tail, *own), (*known, *values[2]))) / 2, bits))
    for t, stated in ((0, "0101:6.5 1000:8.5"), (2, "1000:8.5 1011:6.5")):
        best = [max(s for s in sums if s[1][t] == b) for b in (0, 1)]
        show(f"decoder 1, best sums for bit {t + 1}", " ".join(f"{text(b)}:{m:.1f}" for m, b in best), stated)
    soft = loop(values, ORDER, star, 1)[0]
    show("log-MAP, decoder 1", listed(soft["out1"], "{:.2f}"), "-2.01 2.01 2.01 1.34")
    show("log-MAP, decoder 2", listed(soft["final"], "{:.2f}"), "-3.62 5.42 -3.62 -3.45")
    twice = loop(values, ORDER, max, 10, full=True)
    show("full output passed, prior of decoder 2", listed(twice[0]["given"]), "2 -2 2 2")
    show("full output passed, output", listed(twice[0]["final"]), "1 5 1 1")
    show("full output passed, signs after 10", text(int(v < 0) for v in twice[9]["final"]), "1000")
    for name, join in (("max", max), ("max*", star)):
        show(f"passes with {name} agree with the list", str(largest_gap(join) < 1e-9), "True")


def distances():
    head("Two ones and the period")
    for name, code, period, stated in (("5/7", CODE, 3, "4 6 8 10"), ("7/5", OTHER, 2, "3 4 5 6")):
        found = returns(code, 60)
        show(f"{name}, returns only at multiples of {period}",
             str([d for d, _ in found] == list(range(period, 61, period))), "True")
        show(f"{name}, first parity weights", listed(w for _, w in found[:4]), stated)
        rule = all(w == (2 * d // 3 + 2 if period == 3 else d // 2 + 2) for d, w in found)
        show(f"{name}, weight rule up to distance 60", str(rule), "True")
    parity, tail, _ = encode((1, 0, 0, 0, 0, 0, 0, 0))
    show("one 1 in eight bits, parity and tail", f"{text(parity)} {text(tail)}", "1110110111 01")
    pairs = [(i, j) for i in range(8) for j in range(i + 1, 8) if (j - i) % 3 == 0]
    total = 0
    for order in itertools.permutations(range(8)):
        total += sum((order[i] - order[j]) % 3 == 0 for i, j in pairs)
    show("pairs that return twice, all orders of 8", f"{total} {total / 40320:.2f}", "70560 1.75")
    formula = sum((8 - 3 * a) * (8 - 3 * b) for a in (1, 2) for b in (1, 2)) / math.comb(8, 2)
    show("the same from the formula", f"{formula:.2f}", "1.75")
    show("of these with both distances 3", f"{5 * 5 / math.comb(8, 2):.3f}", "0.893")
    last = [sum(sum(part) for part in encode(bits)[:2]) for bits in ((0, 0, 0, 0, 0, 0, 1, 1), (0, 0, 0, 0, 0, 1, 1, 0))]
    show("two ones at the end, ones of one encoder", listed(last), "3 4")
    lightest = [(k - 3) ** 2 / math.comb(k, 2) for k in (100, 1000, 10000)]
    show("expected words of weight 10", listed(lightest, "{:.3f}"), "1.901 1.990 1.999")
    first = [2 / k * m * tail_q(math.sqrt(20 * rate_of(k) * 10 ** 0.2)) for k, m in zip((100, 1000, 10000), lightest)]
    show("their part of the bit error rate at 2 dB", listed(first, "{:.2e}"), "2.54e-05 2.33e-06 2.31e-07")
    show("chance that one of them is nearer at 2 dB", f"{tail_q(math.sqrt(20 * rate_of(1000) * 10 ** 0.2)):.2e}",
         "5.85e-04")
    show("expected nearer words, k = 1000 and 10000", listed((nearer(1000, 2.0), nearer(10000, 2.0)), "{:.2e}"),
         "2.54e-03 2.52e-03")
    for k, i, stated in ((1000, 10, "2.73e-03 2.5e-03 3.0e-03"), (10000, 20, "2.72e-03 2.2e-03 3.2e-03")):
        n, two = point(k, 2.0, 0, i)[0], point(k, 2.0, 0, i)[4]
        half = 1.96 * math.sqrt(two * (1 - two / n)) / n
        show(f"k = {k}, share of blocks with two wrong bits",
             f"{two / n:.2e} {two / n - half:.1e} {two / n + half:.1e}", stated)


def limits():
    head("The limit for the rate")
    show("rates 1/3 and 1/2", listed((limit(1 / 3), limit(1 / 2)), "{:.2f}"), "-0.50 0.19")
    show("k = 100, 1000, 10000, 65536", listed((limit(rate_of(k)) for k in (100, 1000, 10000, 65536)), "{:.2f}"),
         "-0.53 -0.50 -0.50 -0.50")
    show("rate 1000/2008", f"{limit(1000 / 2008):.2f}", "0.18")


POINTS = (0.0, 0.5, 1.0, 1.5, 2.0)


def measured():
    head("The records")
    for i, stated in ((1, "1.3e-01 9.3e-02 6.0e-02 3.4e-02 1.7e-02"), (2, "9.2e-02 4.8e-02 1.6e-02 3.1e-03 3.9e-04"),
                      (3, "7.8e-02 2.8e-02 4.1e-03 3.0e-04 2.6e-05"), (5, "6.5e-02 1.3e-02 6.6e-04 4.8e-05 1.2e-05"),
                      (10, "5.7e-02 6.7e-03 2.1e-04 2.5e-05 8.2e-06")):
        show(f"k = 1000, bit error rate, iteration {i}",
             listed((bit_rate(1000, db, 0, i)[0] for db in POINTS), "{:.1e}"), stated)
    show("k = 1000, half-widths, iteration 10", listed((bit_rate(1000, db, 0, 10)[1] for db in POINTS), "{:.1e}"),
         "1.4e-03 3.5e-04 2.0e-05 2.2e-06 7.5e-07")
    show("k = 1000, block error rate, iteration 10",
         listed((block_rate(1000, db, 0, 10) for db in POINTS), "{:.1e}"), "8.4e-01 2.4e-01 2.9e-02 8.6e-03 3.3e-03")
    for decoder, name, stated, halves in (
            (1, "max-log-MAP", "1.4e-01 3.4e-02 9.6e-04 3.3e-05 8.7e-06", "1.6e-03 9.4e-04 7.1e-05 3.2e-06 8.2e-07"),
            (2, "factor 0.75", "8.2e-02 1.1e-02 3.0e-04 2.8e-05 8.4e-06", "1.6e-03 4.9e-04 2.6e-05 2.0e-06 6.7e-07"),
            (3, "full output", "1.3e-01 9.2e-02 4.9e-02 1.7e-02 3.1e-03", "7.7e-04 5.2e-04 2.3e-04 9.7e-05 2.7e-05")):
        show(f"{name}, iteration 10", listed((bit_rate(1000, db, decoder, 10)[0] for db in POINTS), "{:.1e}"), stated)
        show(f"{name}, half-widths", listed((bit_rate(1000, db, decoder, 10)[1] for db in POINTS), "{:.1e}"), halves)
    show("ratio max-log-MAP to log-MAP", listed((bit_rate(1000, db, 1, 10)[0] / bit_rate(1000, db, 0, 10)[0]
                                                 for db in POINTS), "{:.2f}"), "2.43 5.09 4.54 1.30 1.05")
    n, _, blocks, _, two, near = point(1000, 2.0, 0, 10)
    show("2 dB: wrong blocks, two wrong bits, nearer", listed((blocks, two, near)), "669 546 588")
    show("at 1 dB", listed(point(1000, 1.0, 0, 10)[i] for i in (2, 4, 5)), "1156 483 477")
    stop = {(row[0], row[1]): row for row in records("stop")}
    show("average iterations with the stopping rule", listed((stop[1000, db][3] / stop[1000, db][2] for db in POINTS),
                                                             "{:.2f}"), "9.62 6.95 4.29 3.20 2.60")
    show("wrong blocks at 1 dB with and without it", listed((stop[1000, 1.0][4], point(1000, 1.0, 0, 10)[2])), "1304 1156")
    for k, i, stated in ((100, 10, "1.14e-03 6.3e-05 2.02e-02"), (1000, 10, "8.22e-06 7.5e-07 3.34e-03"),
                         (10000, 20, "5.67e-07 1.1e-07 2.78e-03")):
        rate, half = bit_rate(k, 2.0, 0, i)
        show(f"k = {k} at 2 dB", f"{rate:.2e} {half:.1e} {block_rate(k, 2.0, 0, i):.2e}", stated)
    show("bit error rate ratios", listed((bit_rate(100, 2.0, 0, 10)[0] / bit_rate(1000, 2.0, 0, 10)[0],
                                          bit_rate(1000, 2.0, 0, 10)[0] / bit_rate(10000, 2.0, 0, 20)[0]), "{:.0f}"),
         "138 14")
    for db, stated in ((0.0, "4.6e-02 2.4e-03 100 of 100"), (0.1, "6.0e-03 1.8e-03 75 of 100"),
                       (0.2, "2.8e-06 2.0e-06 11 of 200"), (0.3, "2.2e-06 1.0e-06 40 of 1000"),
                       (0.4, "1.2e-06 4.4e-07 34 of 1000"), (0.5, "1.4e-06 6.0e-07 35 of 1000")):
        rate, half = bit_rate(65536, db, 0, 20)
        n, _, blocks = point(65536, db, 0, 20)[:3]
        show(f"k = 65536 at {db} dB", f"{rate:.1e} {half:.1e} {blocks:.0f} of {n:.0f}", stated)
    show("distance to the limit at 0.3 dB", f"{0.3 - limit(rate_of(65536)):.2f}", "0.80")
    show("k = 1000, distance to the limit at 2 dB", f"{2 - limit(rate_of(1000)):.1f}", "2.5")
    n, bits, blocks = point(65536, 0.1, 0, 20)[:3]
    show("wrong bits in a wrong block at 0.1 dB", f"{bits / blocks:.0f}", "522")
    for row, stated in zip(records("small"), ("93760 13421 9016 19102 13654 12265", "98029 2372 1047 3528 2099 1998")):
        show(f"k = 8 at {row[1]:.0f} dB", listed(row[i] for i in (3, 5, 6, 7, 8, 9)), stated)


def examples():
    head("Worked examples and exercises")
    message = [0, 1, 0, 0, 1, 0, 0, 0]
    for order, stated in (((4, 2, 7, 1, 5, 8, 3, 6), "0111100000 00, 0111100000 00, weight 10"),
                          ((2, 7, 5, 1, 8, 3, 6, 4), "0111100000 00, 1101011001 11, weight 14")):
        parts = [encode(bits) for bits in (message, [message[j - 1] for j in order])]
        words = [f"{text(p)} {text(t)}" for p, t, _ in parts]
        weight = 2 + sum(sum(p) + sum(t) for p, t, _ in parts)
        show("order " + text(order), f"{words[0]}, {words[1]}, weight {weight}", stated)
    show("variance at 1 dB, k = 1000", f"{1 / (2 * rate_of(1000) * 10 ** 0.1):.3f}", "1.195")
    show("distance to the limit at 1 dB, k = 1000", f"{1 - limit(rate_of(1000)):.2f}", "1.50")
    parity, tail, _ = encode((0, 1, 1, 0))
    other = encode([(0, 1, 1, 0)[j] for j in ORDER])
    show("message 0110", f"{text(parity)} {text(tail)}, {text(other[0])} {text(other[1])}", "010001 11, 111100 00")
    show("expected words of weight 10, k = 40", f"{37 * 37 / math.comb(40, 2):.3f}", "1.755")
    show("k = 40, cost of the tails in dB", f"{10 * math.log10(128 / 120):.2f}", "0.28")
    show("k = 1000, cost of the tails in dB", f"{10 * math.log10(3008 / 3000):.3f}", "0.012")


def main():
    encoding()
    iteration()
    distances()
    limits()
    measured()
    examples()
    print("All chapter 93 numbers reproduced.")


if __name__ == "__main__":
    main()
