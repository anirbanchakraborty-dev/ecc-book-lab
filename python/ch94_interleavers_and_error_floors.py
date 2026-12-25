"""Reproduce the numbers in chapter 94 of Error Correction Coding, "Interleavers and Error Floors".

It prints every number beside the one the chapter states and exits with an error at the first
difference. The permutations found by a search, the numbers of light code words and the simulated
error rates are read from the records in data/ch94/, which ch94_simulation.py repeats. It needs
Python 3.10 or later and its standard library only.

The encoder is the one of chapter 93, with feedback 1 + D + D^2 and parity 1 + D^2. A permutation is
a list: order[t] is the message bit that the second encoder reads at place t, both counted from 0.
"""

import itertools
import math
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import head, show
from ch93_turbo_codes_and_iterative_decoding import encode

DATA = Path(__file__).resolve().parent.parent / "data" / "ch94"
K = 1024
RATE = K / (3 * K + 8)
NAMES = ("new", "random", "spread", "QPP")
SMALL_QPP = (0, 7, 10, 9, 4, 11, 14, 13, 8, 15, 2, 1, 12, 3, 6, 5)     # x + 6x^2 modulo 16
SMALL_RANDOM = (14, 3, 8, 10, 13, 5, 7, 0, 4, 15, 6, 2, 9, 1, 11, 12)  # ch94_simulation order 16 random:1


def text(bits):
    return "".join(map(str, bits))


def listed(values, form="{}"):
    return " ".join(form.format(v) for v in values)


def records(name):
    lines = (DATA / f"{name}.txt").read_text(encoding="utf-8").splitlines()
    return [[int(v) for v in line.split()] for line in lines if not line.startswith("#")]


def places(order):
    """Where the second encoder reads each message bit."""
    out = [0] * len(order)
    for t, j in enumerate(order):
        out[j] = t
    return out


def message(k, ones):
    return [int(t in ones) for t in range(k)]


def added(bits):
    """The ones that one encoder adds to a block: parity bits and tail inputs."""
    parity, tail, _ = encode(bits)
    return sum(parity) + sum(tail)


def weight(bits, order):
    return sum(bits) + added(bits) + added([bits[j] for j in order])


def pair_ones(d, r):
    """The ones added for a pair at distance d with r places after the second one."""
    a, q, rest = d // 3, r // 3, r % 3
    if d % 3 == 0:
        return 2 * a + 2
    if d % 3 == 1:
        return 2 * a + 2 * q + 3 + rest
    return 2 * a + 2 * q + 5 + int(rest == 2)


def one_ones(r):
    """The ones added for a single 1 with r places after it."""
    return 2 * (r // 3) + 4 + int(r % 3 > 0)


def pairs_sum(k, c):
    """The expected number of pairs with a + b = c that return in both encoders."""
    return sum((k - 3 * a) * (k - 3 * (c - a)) for a in range(1, c)) / math.comb(k, 2)


def crossed(k):
    """The expected number of messages with two pairs at distance 3 that form two new pairs at distance 3."""
    disjoint = math.comb(k - 3, 2) - (k - 6)
    return 16 * disjoint * disjoint / (k * (k - 1) * (k - 2) * (k - 3))


def count_crossed(order):
    k, place, found = len(order), places(order), set()
    for i in range(k - 3):
        for j in range(i + 1, k - 3):
            if j - i != 3:
                for x, y in ((j, j + 3), (j + 3, j)):
                    if abs(place[i] - place[x]) == 3 and abs(place[i + 3] - place[y]) == 3:
                        found.add((i, j))
    return len(found)


def returning_sums(order, most):
    """a + b of every pair of places that returns in both encoders, for a up to most."""
    k, place = len(order), places(order)
    return [a + abs(place[i + 3 * a] - place[i]) // 3 for a in range(1, most + 1) for i in range(k - 3 * a)
            if (place[i + 3 * a] - place[i]) % 3 == 0]


def qpp(k, f1, f2):
    return [(f1 * t + f2 * t * t) % k for t in range(k)]


def primes(k):
    return [p for p in range(2, k + 1) if k % p == 0 and all(p % q for q in range(2, p))]


def qpp_rule(k, f1, f2):
    """The conditions of the chapter on the coefficients."""
    good = True
    for p in primes(k):
        if p == 2 and k % 4 == 2:
            good = good and (f1 + f2) % 2 == 1
        else:
            good = good and f1 % p != 0 and f2 % p == 0
    return good


def arp(k, period, p, shifts):
    return [(p * t + shifts[t % period]) % k for t in range(k)]


def is_permutation(order):
    return len(set(order)) == len(order)


def clashes(order, w):
    """The ticks at which two of the k/w windows of length w need the same memory."""
    m = len(order) // w
    return sum(len({order[j + t * w] // w for t in range(m)}) < m for j in range(w))


def opening():
    head("Two orders for one message")
    bits = message(8, (0, 3))
    show("message", text(bits), "10010000")
    for name, order, stated in (("A", (5, 2, 1, 7, 3, 4, 8, 6), "00100100 1111000000 00, 0011110000 00, weight 10"),
                                ("B", (5, 2, 1, 7, 3, 8, 4, 6), "00100010 1111000000 00, 0011100001 11, weight 12")):
        order = [j - 1 for j in order]
        read = [bits[j] for j in order]
        own, second = encode(bits), encode(read)
        value = f"{text(read)} {text(own[0])} {text(own[1])}, {text(second[0])} {text(second[1])}, weight {weight(bits, order)}"
        show(f"order {name}", value, stated)


def returning():
    head("The ones that one encoder adds")
    tested = right = singles = 0
    for k in range(2, 21):
        for i in range(k):
            singles += added(message(k, (i,))) == one_ones(k - 1 - i)
            for j in range(i + 1, k):
                tested += 1
                right += added(message(k, (i, j))) == pair_ones(j - i, k - 1 - j)
    show("pairs in blocks of 2 to 20 bits, tested and right", listed((tested, right)), "1330 1330")
    show("single ones in the same blocks, right", singles, 209)
    for r, stated in ((0, "3 5 4 5 7 6 7 9 8"), (1, "4 5 4 6 7 6 8 9 8"), (2, "5 6 4 7 8 6 9 10 8"), (6, "7 9 4 9 11 6 11 13 8")):
        show(f"distances 1 to 9, {r} places after the last one", listed(pair_ones(d, r) for d in range(1, 10)), stated)


def random_orders():
    head("Random permutations")
    for k, expected, mean, none in ((64, "1.846 3.510 4.997", "1.840 3.511 4.998", "0.1538"),
                                    (256, "1.961 3.876 5.744", "1.964 3.876 5.748", "0.1407"),
                                    (1024, "1.990 3.969 5.936", "1.993 3.968 5.928", "0.1354"),
                                    (4096, "1.998 3.992 5.984", "1.993 3.994 5.988", "0.1354")):
        rows = [r for r in records("pairs") if r[0] == k]
        show(f"k = {k}, a + b = 2 to 4, expected", listed((pairs_sum(k, c) for c in (2, 3, 4)), "{:.3f}"), expected)
        show(f"k = {k}, a + b = 2 to 4, mean of {rows[0][1]} permutations", listed((r[3] / r[1] for r in rows[:3]), "{:.3f}"), mean)
        show(f"k = {k}, share with none for a + b = 2", f"{rows[0][4] / rows[0][1]:.4f}", none)
    show("exp(-expected) at k = 1024", f"{math.exp(-pairs_sum(K, 2)):.4f}", "0.1367")
    rows = records("lightest")
    show("100 permutations, lowest weight and how many have it",
         ", ".join(f"{w}: {sum(r[1] == w for r in rows)}" for w in sorted({r[1] for r in rows})), "9: 7, 10: 76, 11: 2, 12: 15")


def spread_orders():
    head("S-random permutations")
    for (s, starts, done), stated in zip(records("search"), ("566 of 1000", "141 of 1000", "557 of 100000", "37 of 100000",
                                                             "12 of 1000000", "0 of 1000000")):
        show(f"S = {s}, searches that finish", f"{done} of {starts}", stated)
    show("square root of 512", f"{math.sqrt(K / 2):.1f}", "22.6")
    order = records("orders")[1][2:]
    show("searches started for S = 20", records("orders")[1][1], 12083)
    show("permutation", is_permutation(order), True)
    show("smallest difference between numbers at most 20 places apart",
         min(abs(order[t] - order[u]) for t in range(K) for u in range(t + 1, min(K, t + 21))), 21)
    show("lowest weight of a pair that returns twice, S = 20", 6 + 2 * (1 + math.ceil(21 / 3)), 22)
    sums = returning_sums(order, 12)
    show("pairs that return twice with the smallest a + b", f"a + b = {min(sums)}, {sums.count(min(sums))} pairs", "a + b = 8, 11 pairs")
    show("smallest a + b for the random permutation", min(returning_sums(records("orders")[0][2:], 12)), 3)
    for i, stated in ((1, "2 11 1, 2 12 3, 2 14 4, 2 16 6, 3 17 1, 2 18 13, 3 19 3, 5 19 1, 2 20 13, 3 20 1, 4 20 7"),
                      (2, "4 20 9, 2 22 11, 4 22 17")):
        rows = [r for r in records("spectrum") if r[0] == i and r[2] == 64]
        show(f"{NAMES[i]}, complete up to {rows[0][1]}, ones, weight, number", ", ".join(listed(r[3:]) for r in rows), stated)


def crossing():
    head("Two crossed pairs")
    every = [count_crossed(p) for p in itertools.permutations(range(8))]
    show("k = 8, mean over all 40320 orders and formula", f"{sum(every) / len(every):.6f} {crossed(8):.6f}", "0.609524 0.609524")
    show("formula at k = 64, 1024 and 16384", listed((crossed(k) for k in (64, 1024, 16384)), "{:.3f}"), "3.295 3.953 3.997")
    show("messages with two crossed pairs, random, spread and QPP",
         listed(count_crossed(order) for order in (records("orders")[0][2:], records("orders")[1][2:], qpp(K, 31, 64))), "4 9 0")
    order = records("orders")[1][2:]
    place, ones = places(order), (12, 15, 780, 783)
    show("one word, places of its ones in the second encoder", listed(place[i] + 1 for i in ones), "668 635 638 665")
    show("its weight", weight(message(K, ones), order), 20)


def quadratic():
    head("Quadratic permutation polynomials")
    tested = found = right = 0
    for k in range(2, 65):
        for f1, f2 in itertools.product(range(k), repeat=2):
            is_one = is_permutation(qpp(k, f1, f2))
            tested, found, right = tested + 1, found + is_one, right + (is_one == qpp_rule(k, f1, f2))
    show("coefficient pairs for k = 2 to 64, permutations, rule right", listed((tested, found, right)), "89439 4254 89439")
    show("x + 6x^2 on 16 bits", qpp(16, 1, 6) == list(SMALL_QPP), True)
    order = qpp(K, 31, 64)
    show("31x + 64x^2, first places", listed(order[:6]), "0 95 318 669 124 731")
    show("permutation", is_permutation(order), True)
    show("f(x + 8) - f(x)", listed(sorted({(order[(t + 8) % K] - order[t]) % K for t in range(K)})), "248")
    least = min(returning_sums(order, 40))
    show("smallest a + b of a pair that returns twice, and the weight", listed((least, 6 + 2 * least)), "32 70")
    show("the same as an ARP with Q = 8", arp(K, 8, 31, [64 * j * j % K for j in range(8)]) == order, True)
    show("its shifts", listed(64 * j * j % K for j in range(8)), "0 64 256 576 0 576 256 64")
    place, ones = places(order), (1, 4, 859, 868)
    show("a word with four ones, places in the second encoder and weight",
         f"{listed(place[i] + 1 for i in ones)}, {weight(message(K, ones), order)}", "32 893 902 29, 28")
    same = [weight(message(K, [(i + 8 * t) % K for i in ones]), order) for t in range(128)]
    show("of its 128 shifts by multiples of 8, weight 28", same.count(28), 126)
    rows = [r for r in records("spectrum") if r[0] == 3]
    show("QPP, complete up to 24, words found", len([r for r in rows if r[2] == 64]), 0)
    for i, stated, four in ((1, "0 1 3 0 4 0 6 1 13 3 21 4 27 5 65 9 119 22 223 43 342", "7 1 17 3 46 7 104 12 199 32 306"),
                            (2, "0 0 0 0 0 0 0 0 0 0 9 0 28 1 44 3 106 3 170 6 247", "9 0 17 1 31 3 80 3 152 5 214"),
                            (3, "0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 500 3 2", "0 0 0 0 0 0 0 0 500 0 0")):
        rows = [r for r in records("spectrum") if r[0] == i and r[2] == 4]
        show(f"{NAMES[i]}, at most four ones, words of weight 10 to 30",
             listed(sum(r[5] for r in rows if r[4] == w) for w in range(10, 31)), stated)
        show(f"{NAMES[i]}, the four-one words of weight 20 to 30",
             listed(sum(r[5] for r in rows if r[4] == w and r[3] == 4) for w in range(20, 31)), four)
    show("QPP, ones, weight, number", ", ".join(listed(r[3:]) for r in rows), "3 26 1, 4 28 500, 1 29 1, 2 29 2, 2 30 2")


def almost_regular():
    head("Almost regular permutations")
    show("k = 12, Q = 3, P = 5, shifts 0 3 9", listed(arp(12, 3, 5, (0, 3, 9))), "0 8 7 3 11 10 6 2 1 9 5 4")
    show("shifts 0 1 0", listed(arp(12, 3, 5, (0, 1, 0))), "0 6 10 3 9 1 6 0 4 9 3 7")
    tested = found = right = 0
    for k, period in ((8, 4), (12, 3), (16, 2)):
        for p in (p for p in range(k) if math.gcd(p, k) == 1):
            for shifts in itertools.product(range(k), repeat=period):
                is_one = is_permutation(arp(k, period, p, shifts))
                rule = is_permutation([(p * j + shifts[j]) % period for j in range(period)])
                tested, found, right = tested + 1, found + is_one, right + (is_one == rule)
    show("cases, permutations, rule right", listed((tested, found, right)), "25344 4096 25344")


def contention():
    head("Parallel reads")
    for name, order, stated, total in (
            ("QPP", SMALL_QPP, ("0 4 8 12, 0 1 2 3", "7 11 15 3, 1 2 3 0", "10 14 2 6, 2 3 0 1", "9 13 1 5, 2 3 0 1"), 0),
            ("random", SMALL_RANDOM, ("14 13 4 9, 3 3 1 2", "3 5 15 1, 0 1 3 0", "8 7 6 11, 2 1 1 2", "10 0 2 12, 2 0 0 3"), 4)):
        for j in range(4):
            read = [order[j + 4 * t] for t in range(4)]
            show(f"16 bits, {name}, tick {j}, bits and memories", f"{listed(read)}, {listed(v // 4 for v in read)}", stated[j])
        show(f"16 bits, {name}, ticks that collide", clashes(order, 4), total)
    tested = right = 0
    for k in range(2, 65):
        for f1, f2 in itertools.product(range(k), repeat=2):
            if qpp_rule(k, f1, f2):
                order = qpp(k, f1, f2)
                for w in range(1, k + 1):
                    if k % w == 0:
                        tested += 1
                        right += clashes(order, w) == 0 and clashes(places(order), w) == 0
    show("QPP and window lengths for k = 2 to 64, free of collisions in both directions", listed((tested, right)), "23992 23992")
    orders = [r[2:] for r in records("orders")] + [qpp(K, 31, 64)]
    for name, order, stated in zip(NAMES[1:], orders, ("244 234 128 64", "258 231 127 64", "0 0 0 0")):
        show(f"{name}, k = 1024, windows of 512, 256, 128 and 64, ticks that collide",
             listed(clashes(order, w) for w in (512, 256, 128, 64)), stated)
    show("expected share without a collision for independent memories, M = 2, 4, 8",
         listed((math.factorial(m) / pow(m, m) for m in (2, 4, 8)), "{:.4f}"), "0.5000 0.0938 0.0024")


def tail_q(x):
    return math.erfc(x / math.sqrt(2)) / 2


def error(w, db):
    """The probability that noise makes a word of weight w more likely than the word sent."""
    return tail_q(math.sqrt(2 * w * RATE * pow(10, db / 10)))


def light(i):
    """Message weight, code weight and number of the words found: up to four ones to weight 30, all to the other limit."""
    rows = [r for r in records("spectrum") if r[0] == i]
    return [r[3:] for r in rows if r[2] == 4 or r[3] > 4]


def estimates(i, db):
    """Block and bit error rates from the light words found, or from the expected pairs for new permutations."""
    if i == 0:
        found = [(2, 6 + 2 * c, pairs_sum(K, c)) for c in range(2, 13)]
    else:
        found = light(i)
    return (sum(n * error(w, db) for _, w, n in found), sum(n * v / K * error(w, db) for v, w, n in found))


def measured(row):
    """Block and bit error rates with half the width of their 95% intervals."""
    _, _, n, bits, blocks, squares = row[:6]
    p = blocks / n
    spread = (squares - bits * bits / n) / (n - 1)
    return p, 1.96 * math.sqrt(p * (1 - p) / n), bits / n / K, 1.96 * math.sqrt(spread / n) / K


# Wrong blocks, wrong bits, blocks with two wrong bits, nearer and nearer within 30, then the block
# and the bit error rate, each with half the width of its interval and its estimate.
FLOORS = (
    ("2402 64915 231 188 164", "2.40e-01 8.37e-03 2.02e-02", "6.34e-03 3.32e-04 3.94e-05"),
    ("2903 19360 1206 1238 1182", "2.90e-02 1.04e-03 1.06e-02", "1.89e-04 1.14e-05 2.08e-05"),
    ("3223 9836 2278 2394 2363", "8.06e-03 2.77e-04 5.35e-03", "2.40e-05 1.14e-06 1.04e-05"),
    ("3189 7760 2618 2735 2724", "3.19e-03 1.11e-04 2.54e-03", "7.58e-06 3.26e-07 4.96e-06"),
    ("2178 60896 195 133 113", "2.18e-01 8.09e-03 1.71e-02", "5.95e-03 3.27e-04 4.03e-05"),
    ("2178 16450 806 818 754", "2.18e-02 9.05e-04 7.87e-03", "1.61e-04 1.09e-05 1.76e-05"),
    ("2108 6771 1389 1452 1413", "5.27e-03 2.24e-04 3.50e-03", "1.65e-05 9.50e-07 7.46e-06"),
    ("1808 4643 1482 1501 1494", "1.81e-03 8.33e-05 1.49e-03", "4.53e-06 2.80e-07 3.06e-06"),
    ("1587 53777 58 25 13", "1.59e-01 7.16e-03 3.04e-03", "5.25e-03 3.19e-04 1.06e-05"),
    ("651 8250 81 116 88", "6.51e-03 4.98e-04 9.62e-04", "8.06e-05 9.01e-06 3.36e-06"),
    ("237 1085 61 131 116", "5.93e-04 7.54e-05 2.72e-04", "2.65e-06 4.50e-07 9.50e-07"),
    ("98 398 27 68 60", "9.80e-05 1.94e-05 6.82e-05", "3.89e-07 9.27e-08 2.39e-07"),
    ("1640 56568 50 37 2", "1.64e-01 7.26e-03 1.23e-03", "5.52e-03 3.28e-04 4.78e-06"),
    ("702 9338 50 133 31", "7.02e-03 5.17e-04 3.26e-04", "9.12e-05 9.42e-06 1.27e-06"),
    ("196 1289 23 80 19", "4.90e-04 6.86e-05 7.39e-05", "3.15e-06 5.71e-07 2.87e-07"),
    ("51 291 5 27 9", "5.10e-05 1.40e-05 1.41e-05", "2.84e-07 8.42e-08 5.47e-08"),
)


def floors():
    head("Measured and estimated floors")
    show("rate and tail loss in dB", f"{RATE:.5f} {10 * math.log10((3 * K + 8) / (3 * K)):.4f}", "0.33247 0.0113")
    for row, (counts, blocks, bits) in zip(records("block"), FLOORS):
        i, db = row[0], row[1] / 10
        block, near, bit, close = measured(row)
        show(f"{NAMES[i]}, {db:.1f} dB, wrong blocks, wrong bits, with two, nearer, nearer within 30",
             listed((row[4], row[3], *row[6:9])), counts)
        show("  block rate, half interval, estimate", listed((block, near, estimates(i, db)[0]), "{:.2e}"), blocks)
        show("  bit rate, half interval, estimate", listed((bit, close, estimates(i, db)[1]), "{:.2e}"), bits)
    show("2 dB, wrong blocks that the estimates expect in a million", listed((1e6 * estimates(i, 2)[0] for i in range(4)), "{:.0f}"),
         "2540 1486 68 14")
    show("2 dB, one word of weight 10, 11, 20, 22 and 28", listed((error(w, 2) for w in (10, 11, 20, 22, 28)), "{:.2e}"),
         "5.85e-04 3.31e-04 2.21e-06 7.36e-07 2.78e-08")
    for i, weights, stated in ((1, (11, 12, 14), "0.223 0.380 0.165"), (2, (20, 22, 24, 26), "0.291 0.302 0.159 0.129"), (3, (28,), "0.989")):
        whole = estimates(i, 2)[0]
        show(f"{NAMES[i]}, 2 dB, share of the estimate from weight {listed(weights)}",
             listed((sum(n * error(w, 2) for _, w, n in light(i) if w == one) / whole for one in weights), "{:.3f}"), stated)


def examples():
    head("Worked examples and exercises")
    show("pair at places 2 and 9 of 12 bits", f"{pair_ones(7, 3)} {added(message(12, (1, 8)))}", "9 9")
    show("nine words of weight 20 at 2 dB", f"{9 * error(20, 2):.2e}", "1.99e-05")
    show("argument of Q", f"{math.sqrt(40 * RATE * pow(10, 0.2)):.3f}", "4.591")
    show("k = 40, 3x + 10x^2", listed(qpp(40, 3, 10)[:6]), "0 13 6 19 12 25")
    show("permutation", is_permutation(qpp(40, 3, 10)), True)
    show("k = 40, 3x + 5x^2, permutation, f(0) to f(8)", f"{is_permutation(qpp(40, 3, 5))} {listed(qpp(40, 3, 5)[:9])}",
         "False 0 8 26 14 12 20 38 26 24")
    show("a single 1 in the last place of both orders, k = 8", weight(message(8, (7,)), range(8)), 9)
    show("lowest weight for S = 5 and S = 8", listed(6 + 2 * (1 + math.ceil((s + 1) / 3)) for s in (5, 8)), "12 14")
    show("k = 6, 2x + 3x^2", listed(qpp(6, 2, 3)), "0 5 4 3 2 1")
    rules = [(a, b) for a in range(12) for b in range(12) if qpp_rule(12, a, b)]
    show("k = 12, coefficient pairs", ", ".join(f"{a} {b}" for a, b in rules), "1 0, 1 6, 5 0, 5 6, 7 0, 7 6, 11 0, 11 6")
    show("k = 12, 5x + 6x^2 against 11x", qpp(12, 5, 6) == qpp(12, 11, 0), True)
    show("k = 12, different orders among them", len({tuple(qpp(12, a, b)) for a, b in rules}), 4)
    step, value, found = 95, 0, [0]
    for _ in range(4):
        value, step = (value + step) % K, (step + 128) % K
        found.append(value)
    show("addresses by two additions", f"{listed(found)} {found == qpp(K, 31, 64)[:5]}", "0 95 318 669 124 True")
    order = arp(12, 3, 5, (0, 3, 9))
    show("ARP, k = 12, ticks that collide for windows of 1, 2, 3, 4 and 6", listed(clashes(order, w) for w in (1, 2, 3, 4, 6)), "0 2 0 4 0")
    show("tick 0 with windows of 4, bits and memories", f"{listed(order[4 * t] for t in range(3))}, {listed(order[4 * t] // 4 for t in range(3))}",
         "0 11 1, 0 2 0")
    show("weight 20 against weight 28 at 2 dB", f"{error(20, 2) / error(28, 2):.1f}", "79.2")


def main():
    opening()
    returning()
    random_orders()
    spread_orders()
    crossing()
    quadratic()
    almost_regular()
    contention()
    floors()
    examples()
    print("All chapter 94 numbers reproduced.")


if __name__ == "__main__":
    main()
