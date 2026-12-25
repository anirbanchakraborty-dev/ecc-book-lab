"""Check every number that chapter 91 of Error Correction Coding, "BCJR and MAP Decoding", states.

Python 3.10 or later and its standard library are enough. Each line shows a recomputed value beside
the value printed in the chapter, and the script stops at the first pair that disagrees. The
simulated rates come from the records in data/ch91/, which ch91_simulation.py writes and repeats.
"""

import math
import struct
from fractions import Fraction
from itertools import product
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import head, show, tick
from ch83_the_viterbi_algorithm import NAMES, SMALL, encode, digits, paired, pulses, trace, viterbi

RECORDS = Path(__file__).resolve().parent.parent / "data" / "ch91"
CHANCES = (Fraction(1, 4), Fraction(1, 5), Fraction(1, 5))      # flip chances of the opening example
EVEN = ("000", "011", "101", "110")
READ = (1, 0, 0)
RECEIVED = (0, 1, 0, 1, 0, 1, 0, 0, 0, 0)                       # the word read in the chapter's tables
WEIGHT = (1, 9, 81)                                             # 100 times the channel weight, p = 0.1


def recursive(k):
    """The trellis of the recursive systematic encoder, for k message bits and two tail bits.

    One list per tick, each branch as (from, to, input bit, first output, second output). The state
    is the last two register values, the newest first, read as a number.
    """
    trellis, alive = [], {0}
    for t in range(k + 2):
        rows = []
        for s in sorted(alive):
            newer, older = s >> 1, s & 1
            for u in ((0, 1) if t < k else (older,)):
                w = u ^ older
                rows.append((s, w << 1 | newer, u, u, w ^ newer ^ older))
        trellis.append(rows)
        alive = {b[1] for b in rows}
    return trellis


def shift_register(k, code=SMALL):
    """The same kind of trellis for the encoder without feedback of chapter 83."""
    g1, g2, m = code
    trellis, alive = [], {0}
    for t in range(k + m):
        rows = []
        for s in sorted(alive):
            for u in ((0, 1) if t < k else (0,)):
                a, b, after = tick(s, u, g1, g2, m)
                rows.append((s, after, u, a, b))
        trellis.append(rows)
        alive = {b[1] for b in rows}
    return trellis


def words(trellis):
    """Every path from state 0, as (input bits, output bits), in the order of the input bits."""
    paths = [(0, (), ())]
    for rows in trellis:
        paths = [(b, bits + (u,), out + (x, y)) for s, bits, out in paths for a, b, u, x, y in rows if a == s]
    return sorted((bits, out) for _, bits, out in paths)


def flips(received, p):
    """The function that gives the probability of the received pair of tick t, on a channel that
    flips each bit with probability p, for a branch with outputs x and y."""
    def weight(t, _, x, y):
        wrong = (x != received[2 * t]) + (y != received[2 * t + 1])
        return p ** wrong * (1 - p) ** (2 - wrong)
    return weight


def bcjr(trellis, k, weigh, ones=None, last=None, scale=None, count=None):
    """The BCJR algorithm: the forward numbers, the backward numbers and, for each of the k message
    bits, the pair of sums for 0 and for 1.

    weigh(t, u, x, y) is the channel's probability of the values of tick t, ones[t] the prior
    probability of a 1, one half if not given, last the backward numbers at the end, 1 for state 0
    if not given. scale(t) multiplies every branch number of tick t. count collects the operations.
    """
    tally = count if count is not None else {}
    for name in ("multiply", "add", "divide", "kept"):
        tally.setdefault(name, 0)

    def branch(t, u, x, y):
        prior = 1
        if t < k:
            one = ones[t] if ones else Fraction(1, 2)
            prior = one if u else 1 - one
        return prior * weigh(t, u, x, y) * (scale(t) if scale else 1)

    def collect(place, key, value):
        if key in place:
            place[key] += value
            tally["add"] += 1
        else:
            place[key] = value

    n = len(trellis)
    gammas = [[branch(t, u, x, y) for _, _, u, x, y in rows] for t, rows in enumerate(trellis)]
    forward = [{0: 1}]
    for t, rows in enumerate(trellis):
        now = {}
        for (a, b, *_), g in zip(rows, gammas[t]):
            collect(now, b, forward[t][a] * g)
            tally["multiply"] += 1
        forward.append(now)
    backward = [None] * n + [last or {0: 1}]
    sums = [None] * k
    for t in reversed(range(n)):
        now, pair = {}, {}
        for (a, b, u, _, _), g in zip(trellis[t], gammas[t]):
            behind = g * backward[t + 1][b]
            tally["multiply"] += 1
            collect(now, a, behind)
            if t < k:
                collect(pair, u, forward[t][a] * behind)
                tally["multiply"] += 1
        backward[t] = now
        if t < k:
            sums[t] = (pair[0], pair[1])
            tally["divide"] += 1
            tally["kept"] += len(forward[t])
    return forward, backward, sums


def share(pair):
    """The probability of a 1 from the pair of sums."""
    return pair[1] / (pair[0] + pair[1])


def ratio(pair):
    """The log-likelihood ratio of a pair of sums, positive when 0 is the likelier value."""
    return math.log(pair[0] / pair[1])


def row(numbers, form="{}"):
    """Numbers in one string."""
    return " ".join(form.format(float(x) if "f" in form or "e" in form else x) for x in numbers)


def states(place):
    """The numbers of one tick as state:number, in the order of the states."""
    return " ".join(f"{NAMES[s]}:{place[s]}" for s in sorted(place))


def opening():
    """The four words of three bits with an even number of ones."""
    head("One word, three bits")
    chance = [math.prod(q if int(c) != r else 1 - q for c, r, q in zip(w, READ, CHANCES)) for w in EVEN]
    total = sum(chance)
    show("probability of reading 100 from each word", row(chance), "4/25 1/100 3/25 3/25")
    show("probability of each word given 100", row(c / total for c in chance), "16/41 1/41 12/41 12/41")
    ones = [sum(c for c, w in zip(chance, EVEN) if w[i] == "1") / total for i in range(3)]
    show("probability of a 1 in each bit", row(ones), "24/41 13/41 13/41")
    show("the same as decimals", row(ones, "{:.3f}"), "0.585 0.317 0.317")
    wrong = {a: sum(o if a[i] == "0" else 1 - o for i, o in enumerate(ones)) for a in ("000", "100")}
    show("wrong bits on average, 000 and 100", row(wrong.values()), "50/41 43/41")
    show("the same as decimals", row(wrong.values(), "{:.3f}"), "1.220 1.049")
    held = True
    for read in product((0, 1), repeat=3):
        chance = [math.prod(q if int(c) != r else 1 - q for c, r, q in zip(w, read, CHANCES)) for w in EVEN]
        cost = [sum(c for c, w in zip(chance, EVEN) for i in range(3) if int(w[i]) != a[i])
                for a in product((0, 1), repeat=3)]
        ones = [sum(c for c, w in zip(chance, EVEN) if w[i] == "1") for i in range(3)]
        held &= min(cost) == sum(min(o, sum(chance) - o) for o in ones)
    show("no answer has fewer wrong bits on average, all 8 readings", held, True)
    show("decimal digits of 2 to the power 1,000", len(str(2 ** 1000)), 302)


def small_trellis():
    """The hand example: three message bits, two tail bits, a channel that flips one bit in ten."""
    head("The small trellis")
    trellis = recursive(3)
    book = words(trellis)
    show("the eight words", " ".join(f"{digits(b[:3])}:{digits(w)}" for b, w in book),
         "000:0000000000 001:0000110111 010:0011011100 011:0011101011 "
         "100:1101000111 101:1101110000 110:1110011011 111:1110101100")
    longer = {w for _, w in words(recursive(4))}
    show("four message bits give the words of chapter 83",
         longer == {tuple(encode(m, SMALL)) for m in product((0, 1), repeat=4)}, True)
    show("branches at each tick", row(len(rows) for rows in trellis), "2 4 8 4 2")
    whole = lambda t, _, x, y: WEIGHT[(x == RECEIVED[2 * t]) + (y == RECEIVED[2 * t + 1])]
    plain = (Fraction(1, 2),) * 3
    forward, backward, sums = bcjr(trellis, 3, whole, plain, scale=lambda t: 2 if t < 3 else 1)
    stated = ("00:1", "00:9 10:9", "00:81 01:729 10:81 11:9", "00:7290 01:6570 10:7290 11:810",
              "00:597060 01:72900", "00:48434760")
    for t, place in enumerate(forward):
        show(f"forward, tick {t}", states(place), stated[t])
    stated = ("00:48434760", "00:591300 10:4790340", "00:59130 01:59130 10:6570 11:810",
              "00:6561 01:81 10:9 11:9", "00:81 01:1", "00:1")
    for t, place in enumerate(backward):
        show(f"backward, tick {t}", states(place), stated[t])
    show("sum of the products of each tick",
         row(sum(a * b[s] for s, a in f.items()) for f, b in zip(forward, backward)),
         "48434760 48434760 48434760 48434760 48434760 48434760")
    show("sums for 0 and 1", "  ".join(f"{a} {b}" for a, b in sums),
         "5321700 43113060  47895300 539460  5380020 43054740")
    show("probability of a 1", row(map(share, sums), "{:.4f}"), "0.8901 0.0111 0.8889")
    direct = []
    for i in range(3):
        parts = [0, 0]
        for bits, word in book:
            parts[bits[i]] += math.prod(whole(t, 0, word[2 * t], word[2 * t + 1]) for t in range(5))
        direct.append(tuple(parts))
    show("the same sums over the eight words", direct == sums, True)
    prices = [sum(x != y for x, y in zip(w, RECEIVED)) for _, w in book]
    show("differences of the eight words", row(prices), "3 6 4 7 5 2 6 7")
    exact = sum(Fraction(9) ** (10 - d) for d in prices) / 10 ** 10 / 8
    show("probability of the received word", f"{float(exact):.6f}", "0.000605")
    show("the probability of 101 itself", f"{float(Fraction(9) ** 8 / sum(Fraction(9) ** (10 - d) for d in prices)):.4f}",
         "0.8888")
    return trellis, sums


def theorems(trellis):
    """The product formula, the scaling and the split, on every received word of the small trellis."""
    head("The theorems on all 1,024 received words")
    p, prior = Fraction(1, 10), (Fraction(1, 2), Fraction(3, 10), Fraction(4, 5))
    book = words(trellis)
    joined, scaled, split = True, True, True
    for received in product((0, 1), repeat=10):
        weigh = flips(received, p)
        _, _, sums = bcjr(trellis, 3, weigh, prior)
        mass = [math.prod([o if u else 1 - o for u, o in zip(bits, prior)]
                          + [weigh(t, 0, w[2 * t], w[2 * t + 1]) for t in range(5)]) for bits, w in book]
        joined &= all(sums[i] == (sum(m for m, (b, _) in zip(mass, book) if not b[i]),
                                  sum(m for m, (b, _) in zip(mass, book) if b[i])) for i in range(3))
        _, _, other = bcjr(trellis, 3, weigh, prior, scale=lambda t: Fraction(t + 2, 7))
        scaled &= all(share(a) == share(b) for a, b in zip(sums, other))
        for i in range(3):
            changed = list(received)
            changed[2 * i] ^= 1
            fresh = list(prior)
            fresh[i] = Fraction(1, 3)
            _, _, moved = bcjr(trellis, 3, flips(changed, p), fresh)
            split &= rest(sums[i], prior[i], received[2 * i], p) == rest(moved[i], fresh[i], changed[2 * i], p)
    show("the two passes equal the sum over the words", joined, True)
    show("scaling a tick leaves every probability", scaled, True)
    show("the third part ignores the bit's own prior and value", split, True)


def rest(pair, one, value, p):
    """The ratio of the two sums after the prior and the systematic value have been divided out."""
    systematic = (1 - p) / p if value == 0 else p / (1 - p)
    return Fraction(pair[0]) / pair[1] / ((1 - one) / one) / systematic


def splitting(sums):
    """The three parts of the output ratio in the hand example."""
    head("Three parts of the output")
    total = [ratio(s) for s in sums]
    channel = [math.log(9) * (1 if RECEIVED[2 * i] == 0 else -1) for i in range(3)]
    show("output ratios", row(total, "{:.3f}"), "-2.092 4.486 -2.080")
    show("the ratio of one received bit", f"{math.log(9):.3f}", "2.197")
    show("channel parts", row(channel, "{:.3f}"), "2.197 2.197 2.197")
    show("extrinsic parts", row((a - b for a, b in zip(total, channel)), "{:.3f}"), "-4.289 2.289 -4.277")


def single(x):
    """The nearest number of IEEE single precision."""
    return struct.unpack("f", struct.pack("f", x))[0]


def long_run(rounded, normal, k=1000):
    """The forward numbers of k message bits and the tail, on the zero word with every tenth bit
    flipped and p = 0.1, each result passed through rounded.

    It returns the first tick at which every number is 0, None if there is none, and with normal
    set the power of ten of the sum at each tick, added up from the sums that were divided out.
    """
    now, end, logs = [1.0, 0.0, 0.0, 0.0], None, [0.0]
    for t, rows in enumerate(shift_register(k)):
        pair = [int((2 * t + i) % 10 == 9) for i in range(2)]
        new = [0.0] * 4
        for a, b, _, x, y in rows:
            wrong = (x != pair[0]) + (y != pair[1])
            g = rounded((0.5 if t < k else 1) * (0.81, 0.09, 0.01)[wrong])
            new[b] = rounded(new[b] + rounded(now[a] * g))
        if normal:
            size = sum(new)
            logs.append(logs[-1] + math.log10(size))
            new = [rounded(x / size) for x in new]
        now = new
        if not any(now) and end is None:
            end = t + 1
    return end, logs


def fading():
    """A long block without normalization and with it, in double and in single precision."""
    head("Without normalization")
    show("first tick with every number 0, double and single",
         f"{long_run(float, False)[0]} {long_run(single, False)[0]}", "557 79")
    show("the same with normalization", f"{long_run(float, True)[0]} {long_run(single, True)[0]}", "None None")
    show("power of ten of the sum at the end", f"{long_run(float, True)[1][-1]:.1f}", "-582.3")
    show("smallest positive numbers, as powers of ten",
         f"{math.log10(2.0 ** -1074):.1f} {math.log10(2.0 ** -149):.1f}", "-323.3 -44.9")


def exact_rates():
    """Both decoders with four message bits, the tail and p = 0.1, over all 4,096 received words."""
    head("Exact error rates")
    p, trellis = 0.1, shift_register(4)
    rates = both(trellis, p)
    show("wrong messages, Viterbi and BCJR", row(rates[:2], "{:.4f}"), "0.0561 0.0652")
    show("wrong bits, Viterbi and BCJR", row(rates[2:], "{:.4f}"), "0.0234 0.0223")
    (decibels, sent, *counts), = records("short")
    p = 0.5 * math.erfc(math.sqrt(10 ** (decibels / 10) / 3))
    rates = both(trellis, p)
    show("flip probability of the short run", f"{p:.4f}", "0.0999")
    show("exact there, messages then bits", row(rates, "{:.5f}"), "0.05591 0.06504 0.02331 0.02228")
    found = [counts[0] / sent, counts[3] / sent, counts[1] / sent / 4, counts[4] / sent / 4]
    show("simulated there, messages then bits", row(found, "{:.5f}"), "0.05587 0.06488 0.02329 0.02222")
    gaps = [abs(counts[0] / sent - rates[0]) / math.sqrt(rates[0] * (1 - rates[0]) / sent),
            abs(counts[3] / sent - rates[1]) / math.sqrt(rates[1] * (1 - rates[1]) / sent)]
    for i, d in ((1, 2), (4, 3)):
        spread = math.sqrt((counts[i + 1] / sent - (counts[i] / sent) ** 2) / sent) / 4
        gaps.append(abs(found[d] - rates[d]) / spread)
    show("gaps in standard deviations, messages then bits", row(gaps, "{:.1f}"), "0.3 1.3 0.4 1.3")


def both(trellis, p):
    """Exact shares of wrong messages and wrong bits, for the Viterbi and then the BCJR decoder."""
    book = [(m, encode(m, SMALL)) for m in product((0, 1), repeat=4)]
    lost, bits = [0.0, 0.0], [0.0, 0.0]
    for received in product((0, 1), repeat=12):
        _, _, sums = bcjr(trellis, 4, flips(received, p), (0.5,) * 4)
        table, kept, _, _ = viterbi(pulses(received), SMALL, 4)
        path, _ = trace(kept, 0, 2)
        answers = (tuple(path[:4]), tuple(int(b > a * (1 + 1e-9)) for a, b in sums))
        whole = sum(sums[0])
        for d, answer in enumerate(answers):
            wrong = sum(x != y for x, y in zip(encode(answer, SMALL), received))
            lost[d] += whole - p ** wrong * (1 - p) ** (12 - wrong) / 16
            bits[d] += sum(s[1 - a] for s, a in zip(sums, answer)) / 4
    return lost + bits


def records(name):
    """The lines of one record as lists of numbers."""
    lines = (RECORDS / f"{name}.txt").read_text(encoding="utf-8").splitlines()
    return [[float(x) if "." in x else int(x) for x in line.split()] for line in lines if line[0] != "#"]


def rates(record, k=1000):
    """The rates of one point: messages and bits of both decoders, each bit rate and the
    difference of the two with the half width of an interval of 95 percent from whole messages."""
    _, sent, vw, vb, vs, bw, bb, bs, _, _, apart = record
    half = lambda total, squares: 1.96 * math.sqrt((squares / sent - (total / sent) ** 2) / sent) / k
    return {"messages": (vw / sent, bw / sent), "bits": (vb / sent / k, bb / sent / k),
            "halves": (half(vb, vs), half(bb, bs)), "less": (vb - bb) / sent / k,
            "less_half": half(vb - bb, apart), "saved": 1 - bb / vb}


def shift(lines, i):
    """How far the Viterbi curve lies to the right of the BCJR point i, in decibels, on the
    straight line through the logarithms of the Viterbi rates of points i and i + 1."""
    here, there = rates(lines[i])["bits"], rates(lines[i + 1])["bits"]
    return (math.log(here[0] / here[1])) / math.log(here[0] / there[0]) * (lines[i + 1][0] - lines[i][0])


def simulated():
    """The rates of the simulated points."""
    for name, title, stated in (("small", "Generators 5 and 7", SMALL_POINTS),
                                ("seven", "Generators 171 and 133", SEVEN_POINTS)):
        head(title)
        lines = records(name)
        for line, words_ in zip(lines, stated):
            r = rates(line)
            show(f"{line[0]} dB, wrong bits, half widths", " ".join(f"{x:.2e}" for x in r["bits"] + r["halves"]), words_[0])
            show(f"{line[0]} dB, wrong messages", " ".join(f"{x:.4f}" for x in r["messages"]), words_[1])
            show(f"{line[0]} dB, fewer wrong bits and half width, then both in percent",
                 f"{r['less']:.2e} {r['less_half']:.1e} {100 * r['saved']:.1f}"
                 f" {100 * r['less_half'] / r['bits'][0]:.1f}", words_[2])
        show("shift of the first points, dB", " ".join(f"{shift(lines, i):.3f}" for i in range(len(lines) - 1)),
             SHIFTS[name])
        show("smallest counts, wrong bits and wrong messages",
             f"{min(min(x[3], x[6]) for x in lines)} {min(min(x[2], x[5]) for x in lines)}", SMALLEST[name])


SMALL_POINTS = [("9.24e-02 8.80e-02 1.36e-04 1.22e-04", "1.0000 1.0000", "4.44e-03 5.7e-05 4.8 0.1"),
                ("4.20e-02 4.04e-02 9.05e-05 8.35e-05", "1.0000 1.0000", "1.59e-03 3.4e-05 3.8 0.1"),
                ("1.43e-02 1.39e-02 3.49e-05 3.29e-05", "0.9940 0.9955", "3.68e-04 1.2e-05 2.6 0.1"),
                ("3.56e-03 3.51e-03 9.86e-06 9.50e-06", "0.7870 0.7994", "5.10e-05 2.9e-06 1.4 0.1"),
                ("6.42e-04 6.38e-04 2.59e-06 2.54e-06", "0.2905 0.2952", "4.23e-06 6.2e-07 0.7 0.1"),
                ("8.22e-05 8.20e-05 4.70e-07 4.66e-07", "0.0517 0.0520", "2.61e-07 8.0e-08 0.3 0.1")]
SEVEN_POINTS = [("1.54e-01 1.43e-01 3.13e-04 2.74e-04", "1.0000 1.0000", "1.12e-02 1.3e-04 7.3 0.1"),
                ("4.05e-02 3.84e-02 1.65e-04 1.48e-04", "0.9762 0.9872", "2.15e-03 6.1e-05 5.3 0.1"),
                ("5.25e-03 5.11e-03 3.51e-05 3.30e-05", "0.4954 0.5318", "1.38e-04 1.1e-05 2.6 0.2"),
                ("3.84e-04 3.79e-04 4.83e-06 4.69e-06", "0.0686 0.0719", "4.65e-06 1.2e-06 1.2 0.3")]
SHIFTS = {"small": "0.062 0.036 0.019 0.008 0.003", "seven": "0.056 0.027 0.010"}
SMALLEST = {"small": "245947 100000", "seven": "189613 34300"}


def calibration():
    """What the output probabilities are worth, at 1 dB."""
    head("Computed probability against share of ones")
    lines = records("calibration")
    stated = ["0.0095 0.0095  0.0030 0.0225", "0.1441 0.1439  0.1449 0.3093", "0.2471 0.2466  0.2476 0.3790",
              "0.3485 0.3485  0.3488 0.4316", "0.4496 0.4498  0.4497 0.4781", "0.5504 0.5508  0.5505 0.5221",
              "0.6514 0.6506  0.6511 0.5683", "0.7529 0.7527  0.7524 0.6210", "0.8559 0.8562  0.8551 0.6897",
              "0.9905 0.9905  0.9970 0.9775"]
    for (g, held, ones, said, held2, ones2, said2), words_ in zip(lines, stated):
        show(f"group {g / 10:.1f} to {(g + 1) / 10:.1f}, computed and counted, true then halved",
             f"{said / held:.4f} {ones / held:.4f}  {said2 / held2:.4f} {ones2 / held2:.4f}", words_)
    show("fewest bits in a group, true and halved", " ".join(str(min(x[i] for x in lines)) for i in (1, 4)),
         "1038657 470613")
    show("largest gap, true and halved",
         " ".join(f"{max(abs(x[i + 2] - x[i + 1]) / x[i] for x in lines):.4f}" for i in (1, 4)), "0.0008 0.1653")


def work():
    """Operations and memory of one block, counted in the run and from the formulas."""
    head("Work")
    held = True
    for k, m in ((4, 2), (3, 2), (10, 2), (9, 4), (20, 6)):
        code = {2: SMALL, 4: (0o23, 0o35, 4), 6: (0o171, 0o133, 6)}[m]
        count = {}
        bcjr(shift_register(k, code), k, flips((0,) * (2 * (k + m)), 0.1), (0.5,) * k, count=count)
        held &= tuple(count.values()) == load(k, m)
    show("the run agrees with the formulas in five cases", held, True)
    for k, m, ours, theirs, both_ in (
            (4, 2, "78 36 4 11", "28 11", "118 39 3.03"),
            (1000, 2, "23,982 13,980 1,000 3,995", "7,996 3,995", "38,962 11,991 3.25"),
            (1000, 6, "382,326 252,716 1,000 63,679", "127,484 63,679", "636,042 191,163 3.33")):
        branches = (k - m + 2) * 2 ** (m + 1) - 4
        choices = (k - m + 1) * 2 ** m - 1
        show(f"k={k} m={m}, products, additions, divisions, kept", " ".join(f"{x:,}" for x in load(k, m)), ours)
        show(f"k={k} m={m}, Viterbi, additions and comparisons", f"{branches:,} {choices:,}", theirs)
        a, b, c, _ = load(k, m)
        show("operations of the two, and their ratio",
             f"{a + b + c:,} {branches + choices:,} {(a + b + c) / (branches + choices):.2f}", both_)
    kept = load(1000, 6)[3]
    show("kept numbers of 64 bits, and choices of one bit", f"{64 * kept:,} {kept:,}", "4,075,456 63,679")


def load(k, m):
    """Products, additions, divisions and kept forward numbers for k message bits, k at least m."""
    branches = (k - m + 2) * 2 ** (m + 1) - 4
    choices = (k - m + 1) * 2 ** m - 1
    return 2 * branches + 2 * choices, 4 * choices - 2 * k, k, choices


def examples(trellis):
    """The worked examples and the exercises."""
    head("Examples and exercises")
    # the opening code on its trellis with two states
    even = [[(0, 0, 0, 0, 0), (0, 1, 1, 1, 1)],
            [(0, 0, 0, 0, 0), (0, 1, 1, 1, 1), (1, 1, 0, 0, 0), (1, 0, 1, 1, 1)],
            [(0, 0, 0, 0, 0), (1, 0, 1, 1, 1)]]
    fit = lambda t, u, x, y: (3, 4, 4)[t] if x == READ[t] else 1
    f, b, s = bcjr(even, 2, fit, scale=lambda t: 2 if t < 2 else 1)
    show("two states, forward", " | ".join(" ".join(f"{q}:{v}" for q, v in sorted(x.items())) for x in f),
         "0:1 | 0:1 1:3 | 0:7 1:13 | 0:41")
    show("two states, backward", " | ".join(" ".join(f"{q}:{v}" for q, v in sorted(x.items())) for x in b),
         "0:41 | 0:17 1:8 | 0:4 1:1 | 0:1")
    show("two states, sums for 0 and 1", "  ".join(f"{x} {y}" for x, y in s), "17 24  28 13")
    weigh = flips(RECEIVED, Fraction(1, 10))
    _, _, flat = bcjr(trellis, 3, weigh)
    _, _, leaning = bcjr(trellis, 3, weigh, (Fraction(1, 2), Fraction(9, 10), Fraction(1, 2)))
    show("prior 0.9 on the second bit", row(map(share, leaning), "{:.4f}"), "0.8184 0.0920 0.8164")
    show("ratios before and after", row(map(ratio, flat), "{:.3f}") + "  " + row(map(ratio, leaning), "{:.3f}"),
         "-2.092 4.486 -2.080  -1.506 2.289 -1.492")
    _, _, free = bcjr(trellis[:3], 3, weigh, last={s: 1 for s in range(4)})
    show("no tail, probability of a 1", row(map(share, free), "{:.4f}"), "0.6311 0.3361 0.3361")
    show("expected wrong bits of the block", f"{float(sum(min(share(s), 1 - share(s)) for s in flat)):.3f}", "0.232")
    _, _, unsure = bcjr(trellis, 3, flips(RECEIVED, Fraction(1, 5)))
    show("told a flip probability of 0.2", row(map(share, unsure), "{:.4f}"), "0.7628 0.0511 0.7518")
    show("powers of ten lost per tick, and ticks to 323.3 and 44.9 of them",
         f"{582.3 / 1002:.3f} {323.3 / 582.3 * 1002:.0f} {44.9 / 582.3 * 1002:.0f}", "0.581 556 77")
    show("probability of a 1 for ratios 2 and -3",
         f"{1 / (1 + math.exp(2)):.4f} {1 / (1 + math.exp(-3)):.4f}", "0.1192 0.9526")


def main():
    """Run every check in the order of the chapter."""
    opening()
    trellis, sums = small_trellis()
    theorems(trellis)
    splitting(sums)
    fading()
    exact_rates()
    simulated()
    calibration()
    work()
    examples(trellis)
    print("All chapter 91 numbers reproduced.")


if __name__ == "__main__":
    main()
