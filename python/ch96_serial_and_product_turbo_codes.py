"""Reproduce the numbers in chapter 96 of Error Correction Coding, "Serial and Product Turbo Codes".

It prints every number beside the one the chapter states and exits with an error at the first
difference. The simulated error rates and curves are read from the records in data/ch96/, which
ch96_simulation.py repeats. It needs Python 3.10 or later and its standard library only.

The four-state encoder is the one of chapters 93 to 95, with feedback 1 + D + D^2 and parity
1 + D^2. The accumulator has the output c[t] = u[t] + c[t - 1] and starts at 0.
"""

import math
from itertools import permutations, product
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import head, show
from ch93_turbo_codes_and_iterative_decoding import encode
from ch95_exit_charts import j_of, listed, sigma_of, tail_of

DATA = Path(__file__).resolve().parent.parent / "data" / "ch96"
K = 1000
ORDER = (0, 3, 6, 1, 4, 7, 2, 5, 8)     # written by rows and read by columns, three by three


def records(name):
    lines = (DATA / f"{name}.txt").read_text(encoding="utf-8").splitlines()
    return [[float(v) for v in line.split()] for line in lines if not line.startswith("#")]


def accumulate(bits):
    out, c = [], 0
    for u in bits:
        c ^= u
        out.append(c)
    return out


def plain(bits):
    """The encoder 1 + D, which has no feedback."""
    return [u ^ p for u, p in zip(bits, (0, *bits))]


def repeat_encode(message, q, order, loop=accumulate):
    repeated = [bit for bit in message for _ in range(q)]
    return loop([repeated[i] for i in order])


def words(n, a, h):
    """Inputs of length n and weight a that give the accumulator an output of weight h."""
    if a == 0:
        return int(h == 0)
    if h == 0:
        return 0
    return math.comb(n - h, a // 2) * math.comb(h - 1, (a + 1) // 2 - 1)


def expected(k, q, j, h):
    """Mean number of code words of weight h from messages of weight j, over all permutations."""
    return math.comb(k, j) * words(q * k, q * j, h) / math.comb(q * k, q * j)


def light(k, q, j, top):
    return sum(expected(k, q, j, h) for h in range(1, top + 1))


def union_bound(k, q, db):
    """The union bound on the block error probability, averaged over all permutations."""
    n, power = q * k, 10 ** (db / 10)
    log = [math.lgamma(i + 1) for i in range(n + 1)]

    def choose(a, b):
        return log[a] - log[b] - log[a - b]

    total = 0.0
    for h in range(1, n + 1):
        ways = 0.0
        for j in range(1, k + 1):
            low, high = q * j // 2, (q * j + 1) // 2
            if low <= n - h and high <= h:
                ways += math.exp(choose(k, j) - choose(n, q * j) + choose(n - h, low) + choose(h - 1, high - 1))
        total += ways * tail_of(math.sqrt(2 * h * power / q))
    return total


def errors(name, *label):
    """The rows of one run as (iteration, bit error rate, its standard error, block error rate, wrong blocks)."""
    size = 121 if name == "product" else label[1] if name == "repeat" else K
    out = []
    for row in records(name):
        if tuple(row[: len(label)]) == label:
            step, bits, blocks, squares, count = row[len(label):]
            mean = bits / count
            out.append((int(step), mean / size, math.sqrt((squares / count - mean * mean) / count) / size,
                        blocks / count, int(blocks)))
    return out


def curve(kind):
    """Prior information, score and standard error at the measured points of one curve."""
    return [(j_of(row[2]), row[3], row[4], row[1]) for row in records("curves") if row[0] == kind]


def repetition(x):
    """What the repetition code of length 3 returns when each prior value carries x bits."""
    return j_of(math.sqrt(2) * sigma_of(x))


def soft_word(values, members, beta):
    """Decision, extrinsic values and rivals of the list decoder for one row."""
    scored = sorted(((sum(v * (1 - 2 * b) for v, b in zip(values, word)), word) for word in members), reverse=True)
    top, best = scored[0]
    out = []
    for i, bit in enumerate(best):
        rival = next((score for score, word in scored if word[i] != bit), None)
        sign = 1 - 2 * bit
        out.append(beta * sign if rival is None else sign * (top - rival) / 2 - values[i])
    return best, out


def smallest(values):
    """Sign product times the smallest size of the other values, for every place."""
    out = []
    for i in range(len(values)):
        rest = values[:i] + values[i + 1:]
        out.append(math.prod(1 if v > 0 else -1 for v in rest) * min(abs(v) for v in rest))
    return out


def two_taps(bits):
    """The noiseless samples in units of 1/sqrt(2), with a known +1 before the first symbol."""
    symbols = [1 - 2 * b for b in (0, *bits)]
    return [a + b for a, b in zip(symbols[1:], symbols)]


def counted(n):
    """Whether the formula counts the inputs of length n right, for every pair of weights."""
    found = {}
    for bits in product((0, 1), repeat=n):
        key = sum(bits), sum(accumulate(bits))
        found[key] = found.get(key, 0) + 1
    return all(found.get((a, h), 0) == words(n, a, h) for a in range(n + 1) for h in range(n + 1))


def averaged(k, q):
    """Whether the mean over every permutation of the qk places agrees, for every pair of weights."""
    n, found, orders = q * k, {}, list(permutations(range(q * k)))
    for message in product((0, 1), repeat=k):
        for order in orders:
            key = sum(message), sum(repeat_encode(message, q, order))
            found[key] = found.get(key, 0) + 1
    return all(abs(found.get((j, h), 0) / len(orders) - expected(k, q, j, h)) < 1e-9
               for j in range(k + 1) for h in range(n + 1))


def heaviest(k, q):
    """Largest weight that 1 + D gives to a message with a single 1, over every permutation."""
    singles = [[int(i == j) for i in range(k)] for j in range(k)]
    return max(sum(repeat_encode(m, q, order, plain)) for m in singles for order in permutations(range(q * k)))


def rates(name, labels, step, form="{:.2e}", column=3):
    """One column of the records at one iteration, for several runs."""
    return listed([next(row[column] for row in errors(name, *label) if row[0] == step) for label in labels], form)


def returned(values):
    """What the repetition code sends back for each copy, the sum of the other values."""
    return [sum(values) - v for v in values]


def endings(kind):
    """Wrong message bits of each block that one run left wrong, and whether the decided word is likelier."""
    return [(int(row[2]), int(row[3])) for row in records("endings") if row[0] == kind]


def bits_of(values):
    return " ".join(str(v) for v in values)


def main():
    head("One encoder behind the other")
    show("permuted bits of 1 0 1", bits_of([b for b in (1, 0, 1) for _ in range(3)][i] for i in ORDER), "1 0 1 1 0 1 1 0 1")
    show("sent word", bits_of(repeat_encode((1, 0, 1), 3, ORDER)), "1 1 0 1 1 0 1 1 0")
    show("word of 1 0 0", bits_of(repeat_encode((1, 0, 0), 3, ORDER)), "1 1 1 0 0 0 1 1 1")
    show("word of 1 0 0 without the permutation", bits_of(repeat_encode((1, 0, 0), 3, range(9))), "1 0 1 1 1 1 1 1 1")
    messages = list(product((0, 1), repeat=3))
    show("weights of the eight words", bits_of(sum(repeat_encode(m, 3, ORDER)) for m in messages), "0 4 5 3 6 6 3 5")
    outer = [len(encode([0] * k)[0]) for k in (100, 1000)]
    show("encoder steps with the tail", bits_of(outer), "102 1002")
    show("bits sent", bits_of(3 * k + 10 for k in (100, 1000)), "310 3010")
    show("rates", listed([k / (3 * k + 10) for k in (100, 1000)], "{:.4f}"), "0.3226 0.3322")

    head("What the interleaver gains")
    show("lengths up to 12 whose counts are right", str(sum(counted(n) for n in range(1, 13))), "12")
    show("three ones in nine places, output weights 1 to 9", bits_of(words(9, 3, h) for h in range(1, 10)), "0 7 12 15 16 15 12 7 0")
    show("their sum", str(sum(words(9, 3, h) for h in range(1, 10))), "84")
    show("codes of six places whose means are right", str(averaged(2, 3) + averaged(3, 2)), "2")
    show("words of weight 2 from one message bit", listed([expected(k, 3, 1, 2) for k in (100, 1000)], "{:.6f}"), "0.006689 0.000667")
    show("their ratio", f"{expected(100, 3, 1, 2) / expected(1000, 3, 1, 2):.2f}", "10.03")
    for q, j, stated in ((2, 1, "9.7739 9.9775"), (2, 2, "63.5909 67.1065"), (3, 1, "0.2956 0.0300"), (3, 2, "2.5275 0.2653"),
                         (3, 3, "0.2476 0.0026"), (3, 4, "0.7362 0.0079"), (4, 1, "0.3293 0.0337"), (4, 2, "0.0659 0.0007")):
        show(f"words up to weight 10, {q} copies, message weight {j}", listed([light(k, q, j, 10) for k in (100, 1000)], "{:.4f}"), stated)
    show("ratios for five copies", listed([light(100, 5, j, 10) / light(1000, 5, j, 10) for j in (1, 2)], "{:.1f}"), "98.6 971.2")
    show("heaviest word of a single 1 without feedback", bits_of([heaviest(2, 3), heaviest(3, 2)]), "6 4")
    sizes = (100, 200, 400, 800)
    show("measured block error rates at 3 dB", rates("repeat", [(1, k, 3.0) for k in sizes], 30), "1.35e-02 5.06e-03 2.24e-03 9.86e-04")
    bound = [union_bound(k, 3, 3.0) for k in sizes]
    show("union bounds at 3 dB", listed(bound, "{:.2e}"), "5.43e-03 2.48e-03 1.20e-03 5.89e-04")
    measured = [errors("repeat", 1, k, 3.0)[-1][3] for k in (100, 800)]
    show("falls from 100 to 800", listed([measured[0] / measured[1], bound[0] / bound[-1]], "{:.1f}"), "13.7 9.2")

    head("What the two decoders exchange")
    show("repetition curve", listed([repetition(x) for x in (0.1, 0.3, 0.5, 0.7, 0.9)], "{:.3f}"), "0.187 0.499 0.736 0.900 0.988")
    show("inner starts, accumulator, 1 + D, serial", listed([curve(i)[0][1] for i in (0, 1, 2)], "{:.4f}"), "0.1994 0.0002 0.4549")
    show("inner ends, accumulator, 1 + D, serial", listed([curve(i)[-1][1] for i in (0, 1, 2)], "{:.4f}"), "0.9996 0.6632 0.9996")
    sigma = math.sqrt(1.5 / 10 ** 0.1)
    show("end of 1 + D", f"{j_of(2 * math.sqrt(2) / sigma):.4f}", "0.6620")
    show("one channel value of the serial code", f"{j_of(2 / math.sqrt(3.01 / 2 / 10 ** 0.1)):.4f}", "0.4297")
    gaps = [repetition(y) - x for x, y, _, _ in curve(0)]
    show("round trips of the accumulator ahead", str(sum(g > 0 for g in gaps)), "12")
    show("smallest lead below 0.95", f"{min(g for g, row in zip(gaps, curve(0)) if row[0] < 0.95):.3f}", "0.032")
    lag = [x for x, y, _, _ in curve(1) if x > 0.5 and repetition(y) < x]
    show("first point where 1 + D falls behind", f"{lag[0]:.3f}", "0.851")
    show("outer curve", listed([row[1] for row in curve(3)][3:7], "{:.4f}"), "0.1010 0.4636 0.8330 0.9695")
    show("at the inputs", listed([row[0] for row in curve(3)][3:7], "{:.3f}"), "0.319 0.486 0.637 0.760")

    head("Repeat-accumulate codes")
    places = [(1, 1000, db) for db in (0.5, 1.0, 1.5, 2.0)]
    show("block error rate, iteration 10", rates("repeat", places, 10, "{:.4f}"), "0.9951 0.8063 0.2338 0.0213")
    show("block error rate, iteration 30", rates("repeat", places, 30, "{:.4f}"), "0.7247 0.1314 0.0097 0.0025")
    show("bit error rate, iteration 30", rates("repeat", places, 30, column=1), "4.73e-02 4.94e-03 1.12e-04 5.79e-05")
    show("wrong blocks, iteration 30", rates("repeat", places, 30, "{}", 4), "10146 1839 136 70")
    places = [(0, 1000, db) for db in (1.0, 2.0, 3.0)]
    show("bit error rate without feedback", rates("repeat", places, 30, "{:.3f}", 1), "0.235 0.221 0.194")
    show("its first iteration", rates("repeat", places, 1, "{:.3f}", 1), "0.499 0.498 0.499")
    show("bit error rate at 2 dB, iteration 25", rates("repeat", [(1, 1000, 2.0)], 25, column=1), "1.42e-05")
    show("wrong blocks at 2 dB, iteration 25", rates("repeat", [(1, 1000, 2.0)], 25, "{}", 4), "82")
    left = endings(1)
    show("wrong blocks and wrong bits at 2 dB", bits_of((len(left), sum(w for w, _ in left))), "70 1620")
    many = [w for w, _ in left if w > 50]
    show("those with more than 50 wrong bits", bits_of((len(many), sum(many))), "13 1394")
    likelier = [w for w, flag in left if flag]
    show("those whose decided word is likelier, their bits, the most in one", bits_of((len(likelier), sum(likelier), max(likelier))), "29 50 2")
    near = [w for w, _ in endings(0) if w < 500]
    far = [1000 - w for w, _ in endings(0) if w >= 500]
    show("1 + D at 1 dB, blocks near the message and near its complement", bits_of((len(near), len(far))), "1085 315")
    show("average distance", listed([sum(near) / len(near), sum(far) / len(far)], "{:.1f}"), "18.0 18.5")
    show("largest distance", bits_of((max(near), max(far))), "41 37")
    show("words of 1 1 1 without feedback", bits_of(repeat_encode((1, 1, 1), 3, ORDER, plain)), "1 0 0 0 0 0 0 0 0")
    show("least block error rate without feedback at 2 dB", f"{tail_of(math.sqrt(2 * 10 ** 0.2 / 3)):.3f}", "0.152")

    head("Serial against parallel")
    for code, blocks, bits, wrong in ((0, "4.32e-01 1.11e-01 1.59e-02 1.09e-03 8.21e-05", "4.64e-02 9.66e-03 1.24e-03 7.34e-05 4.52e-06", "3025 1555 892 304 69"),
                                      (1, "2.34e-01 7.95e-02 2.80e-02 1.36e-02 8.02e-03", "6.36e-03 1.10e-03 2.02e-04 5.43e-05 2.42e-05", "1641 1113 1569 759 449")):
        places = [(code, db) for db in (0.5, 0.75, 1.0, 1.25, 1.5)]
        show(f"block error rates, code {code}", rates("concatenated", places, 10), blocks)
        show(f"bit error rates, code {code}", rates("concatenated", places, 10, column=1), bits)
        show(f"wrong blocks, code {code}", rates("concatenated", places, 10, "{}", 4), wrong)
    show("trellis steps in ten iterations", bits_of((10 * (1002 + 2006), 10 * 2 * 1002)), "30080 20040")
    show("trellis steps in seven serial iterations", str(7 * (1002 + 2006)), "21056")
    show("serial block error rates, iteration 7", rates("concatenated", [(0, db) for db in (1.0, 1.25, 1.5)], 7), "4.22e-02 3.61e-03 1.90e-04")
    show("their wrong blocks", rates("concatenated", [(0, db) for db in (1.0, 1.25, 1.5)], 7, "{}", 4), "2362 1012 160")

    head("Turbo product codes")
    row, even = (0.9, 0.2, -0.3), [w for w in product((0, 1), repeat=3) if sum(w) % 2 == 0]
    best, back = soft_word(row, even, 0.5)
    show("best word", bits_of(best), "0 1 1")
    show("extrinsic values", listed(back, "{:.1f}"), "-0.2 -0.3 0.2")
    show("smallest other value", listed(smallest(row), "{:.1f}"), "-0.2 -0.3 0.2")
    show("two words on the list", listed(soft_word(row, [(0, 0, 0), (0, 1, 1)], 0.5)[1], "{:.1f}"), "0.5 -0.3 0.2")
    show("rate", f"{121 / 256:.3f}", "0.473")
    for kind, stated in ((0, "9.41e-01 8.50e-01 6.95e-01 4.97e-01"), (1, "4.02e-02 8.00e-03 1.42e-03 2.11e-04"), (2, "1.40e-01 3.18e-02 4.32e-03 3.92e-04")):
        show(f"block error rates, decoder {kind}", rates("product", [(kind, db) for db in (2.0, 2.5, 3.0, 3.5)], 4), stated)
    show("wrong blocks at 3.5 dB", bits_of(errors("product", kind, 3.5)[-1][4] for kind in (1, 2)), "177 329")

    head("Turbo equalization")
    show("samples of 0 1 1", bits_of(two_taps((0, 1, 1))), "2 0 -2")
    show("samples of 0 0 1", bits_of(two_taps((0, 0, 1))), "2 2 0")
    places = [(0, db) for db in (3.0, 4.0, 5.0, 6.0)]
    show("two taps, iteration 1", rates("channel", places, 1, "{:.3f}"), "1.000 0.973 0.629 0.166")
    show("two taps, iteration 10", rates("channel", places, 10, "{:.3f}"), "0.816 0.304 0.053 0.006")
    show("wrong blocks", rates("channel", places, 10, "{}", 4), "11423 8506 1475 355")
    show("no memory", rates("channel", [(2, db) for _, db in places], 1, "{:.3f}"), "0.793 0.293 0.053 0.006")
    show("its wrong blocks", rates("channel", [(2, db) for _, db in places], 1, "{}", 4), "11101 8202 1477 344")
    show("precoder, wrong blocks", rates("channel", [(1, db) for db in (2.5, 3.0, 3.5, 4.0)], 10, "{}", 4), "185 5 2 2")
    show("curve without precoder, start and end", listed([curve(4)[i][1] for i in (0, -1)], "{:.4f}"), "0.6665 0.7935")
    show("curve with precoder, start and end", listed([curve(5)[i][1] for i in (0, -1)], "{:.4f}"), "0.5783 0.9996")
    show("no memory at 4 dB", f"{j_of(2 / math.sqrt(1.002 / 10 ** 0.4)):.4f}", "0.7937")

    head("Worked examples and exercises")
    show("repetition returns", listed(returned([1.2, -0.4, 0.7]), "{:.1f}"), "0.3 1.9 0.8")
    root = math.sqrt(2)
    near, far = math.exp(-((1 - root) ** 2)), math.exp(-((1 + root) ** 2))
    show("two-tap values", listed([2 * root - 2, 2 * root + 2, math.log((near + math.exp(-1)) / (math.exp(-1) + far))], "{:.3f}"), "0.828 4.828 1.183")
    show("word of 1 1 0", bits_of(repeat_encode((1, 1, 0), 3, ORDER)), "1 0 0 1 0 0 1 0 0")
    show("four ones giving weight 2", f"{words(9, 4, 2)} of {math.comb(9, 4)}", "21 of 126")
    show("four copies", listed(returned([0.5, -1.1, 0.3, 0.9]), "{:.1f}"), "0.1 1.7 0.3 -0.3")
    best, back = soft_word((-0.6, 0.1, 0.4), even, 0.5)
    show("list decoding", f"{bits_of(best)} with {listed(back, '{:.1f}')}", "1 1 0 with 0.1 -0.4 -0.1")
    show("samples of 1 0 1", bits_of(two_taps((1, 0, 1))), "0 0 0")

    print("All chapter 96 numbers reproduced.")


if __name__ == "__main__":
    main()
