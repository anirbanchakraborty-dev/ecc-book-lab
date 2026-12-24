"""Recompute the numbers of chapter 76 of Error Correction Coding, "Hybrid ARQ".

    python3 python/ch76_hybrid_arq.py

Every number the chapter states is computed again and printed beside the value in
the text. The program stops with exit code 1 at the first one that differs. The
simulated counts are read from data/ch76/simulation.txt, which
ch76_simulation.py writes and checks.

A message is the four bits m1 m2 m3 m4, and COLUMNS lists which of them are added
to give each of the twelve code bits, in the order in which the bits are sent.
"""

import itertools
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COLUMNS = ["1000", "0100", "0010", "0001", "1011", "1101", "0111", "1110", "1100", "0110", "0011", "1001"]
MESSAGES = [format(v, "04b") for v in range(16)]


def encode(message):
    return [sum(int(a) & int(b) for a, b in zip(message, column)) % 2 for column in COLUMNS]


WORDS = [encode(m) for m in MESSAGES]
FIRST = list(range(6))
SECOND = list(range(6, 12))


def show(label, value, stated):
    ok = str(value) == str(stated)
    print(f"{label}: {value} (chapter: {stated}) {'ok' if ok else 'DIFFERS'}")
    if not ok:
        sys.exit(1)


def head(title):
    print(f"== {title}")


def bits(word):
    return "".join(map(str, word))


def fix(x, digits):
    return f"{x:.{digits}f}"


def sci(x):
    mantissa, power = f"{x:.2e}".split("e")
    return f"{mantissa}e{int(power)}"


def percent(x):
    """A share as a percentage, with two decimals, or three below one percent."""
    return f"{100 * x:.3f}" if x < 0.01 else f"{100 * x:.2f}"


def distance(a, b):
    return sum(x != y for x, y in zip(a, b))


def weights(places):
    """Numbers of messages by the weight of their bits at the given places, places counted with repeats."""
    out = {}
    for w in WORDS:
        k = sum(w[i] for i in places)
        out[k] = out.get(k, 0) + 1
    return out


def spectrum(places):
    return " ".join(f"{k}:{v}" for k, v in sorted(weights(places).items()))


def least(places):
    """The minimum distance, which is 0 when two messages give the same bits."""
    w = weights(places)
    return 0 if w[0] > 1 else min(k for k in w if k)


def crossing(f, low, high):
    """A zero of f between low and high, by bisection."""
    sign = f(low) > 0
    for _ in range(100):
        middle = (low + high) / 2
        if (f(middle) > 0) == sign:
            low = middle
        else:
            high = middle
    return (low + high) / 2


# Four ways to use a short code: clean, alarm and slip probabilities.

def parity(p):
    clean = (1 - p) ** 8
    alarm = (1 - (1 - 2 * p) ** 8) / 2
    return clean, alarm, 1 - clean - alarm


def detect(p):
    q = 1 - p
    clean = q ** 8
    slip = 14 * p ** 4 * q ** 4 + p ** 8
    return clean, 1 - clean - slip, slip


def type_one(p):
    q = 1 - p
    clean = q ** 8 + 8 * p * q ** 7
    alarm = 28 * p ** 2 * q ** 6 + 56 * p ** 4 * q ** 4 + 28 * p ** 6 * q ** 2
    slip = 56 * p ** 3 * q ** 5 + 14 * p ** 4 * q ** 4 + 56 * p ** 5 * q ** 3 + 8 * p ** 7 * q + p ** 8
    return clean, alarm, slip


def correct(p):
    q = 1 - p
    clean = q ** 7 + 7 * p * q ** 6
    return clean, 0.0, 1 - clean


USES = [("parity ARQ", 7 / 8, parity), ("type I", 1 / 2, type_one), ("correction alone", 4 / 7, correct)]


def goodput(rate, use, p):
    return rate * use(p)[0]


def residual(use, p):
    clean, alarm, slip = use(p)
    return slip / (1 - alarm)


def information(snr):
    """Bits per BPSK value at a^2/sigma^2 = snr, by Simpson's rule over ten standard deviations each side."""
    s = math.sqrt(1 / snr)
    steps = 2000
    low, high = 1 - 10 * s, 1 + 10 * s
    h = (high - low) / steps
    total = 0.0
    for i in range(steps + 1):
        y = low + i * h
        z = -2 * y * snr
        loss = math.log2(1 + math.exp(z)) if z < 700 else z / math.log(2)
        weight = 1 if i in (0, steps) else 4 if i % 2 else 2
        total += weight * math.exp(-(y - 1) ** 2 * snr / 2) / (s * math.sqrt(2 * math.pi)) * loss
    return 1 - total * h / 3


def ratio(db):
    return 10 ** (db / 10)


def tail(x):
    return math.erfc(x / math.sqrt(2)) / 2


def union(places, snr):
    return sum(v * tail(math.sqrt(k * snr)) for k, v in weights(places).items() if k)


def score(message, places, values):
    word = encode(message)
    return sum((1 - 2 * word[i]) * y for i, y in zip(places, values))


def ranking(places, values):
    """The two best messages with their correlations."""
    order = sorted(((score(m, places, values), m) for m in MESSAGES), reverse=True)
    return " ".join(f"{m}:{s:.1f}" for s, m in order[:2])


COPY_1 = [-1.6, -0.6, -0.6, 0.6, -0.9, 1.6]
COPY_2 = [-1.3, 0.5, 0.2, -0.9, 0.1, 1.5]
FRESH = [-0.1, -0.2, -0.4, -0.8, 0.9, 2.0]


def read_record():
    with open(os.path.join(HERE, "..", "data", "ch76", "simulation.txt"), encoding="utf-8") as handle:
        return [[int(v) for v in line.split()[1:]] for line in handle if line.startswith("rounds ")]


def by_hand():
    head("eight bits that cannot be repaired, and four more")
    word = encode("1011")
    show("the word of 1011", bits(word), "101110001100")
    received = word[:8]
    received[1] ^= 1
    received[4] ^= 1
    show("received, bits 2 and 5 wrong", bits(received), "11110000")
    show("nearest distance in eight bits", min(distance(w[:8], received) for w in WORDS), 2)
    near = [i for i, w in enumerate(WORDS) if distance(w[:8], received) == 2]
    show("messages at that distance", " ".join(MESSAGES[i] for i in near), "0111 1011 1101 1110")
    show("their last four bits", " ".join(bits(WORDS[i][8:]) for i in near), "1001 1100 0110 0011")
    longer = received + word[8:]
    show("their distances in twelve bits", " ".join(str(distance(WORDS[i], longer)) for i in near), "4 2 4 6")
    show("nearest and next of all sixteen", " ".join(map(str, sorted(distance(w, longer) for w in WORDS)[:2])), "2 4")


def family():
    head("the nested family")
    stated = ["1 0:1 1:4 2:6 3:4 4:1", "1 0:1 1:1 2:6 3:6 4:1 5:1", "2 0:1 2:3 3:8 4:3 6:1", "3 0:1 3:7 4:7 7:1",
              "4 0:1 4:14 8:1", "4 0:1 4:6 5:8 8:1", "4 0:1 4:2 5:8 6:4 8:1", "5 0:1 5:6 6:6 7:2 8:1",
              "6 0:1 6:12 8:3"]
    for n, want in zip(range(4, 13), stated):
        show(f"{n} bits, distance and weights", f"{least(range(n))} {spectrum(range(n))}", want)
    show("bits 7 to 12 alone", f"{least(SECOND)} {spectrum(SECOND)}", "2 0:1 2:4 3:6 4:3 5:2")
    show("bits 1 to 6 twice", f"{least(FIRST * 2)} {spectrum(FIRST * 2)}", "4 0:1 4:3 6:8 8:3 12:1")
    show("bits 9 to 12 alone, distance", least(range(8, 12)), 0)
    show("messages with zeros in bits 9 to 12", " ".join(m for m, w in zip(MESSAGES, WORDS) if not any(w[8:])),
         "0000 1111")
    show("bits 5 to 8 alone, distance", least(range(4, 8)), 1)
    back = all(int(m[0]) == (w[4] + w[5] + w[7]) % 2 and int(m[1]) == (w[5] + w[6] + w[7]) % 2
               and int(m[2]) == (w[4] + w[6] + w[7]) % 2 and int(m[3]) == (w[4] + w[5] + w[6]) % 2
               for m, w in zip(MESSAGES, WORDS))
    show("the message from bits 5 to 8", back, "True")
    show("bits 1 to 4 with bits 9 and 10", least([0, 1, 2, 3, 8, 9]), 1)
    for n, want in zip(range(5, 8), (1, 2, 3)):
        show(f"greatest distance of {n} bits out of the first eight",
             max(least(chosen) for chosen in itertools.combinations(range(8), n)), want)
    show("bits 1 to 8 twice", least(list(range(8)) * 2), 8)


def short_code():
    head("one short code, four uses")
    counts = {}
    for pattern in range(256):
        e = [pattern >> (7 - i) & 1 for i in range(8)]
        d = min(distance(w[:8], e) for w in WORDS)
        kind = "alarm" if d == 2 else "clean" if sum(e) <= 1 else "slip"
        counts[kind, sum(e)] = counts.get((kind, sum(e)), 0) + 1
    for kind, want in (("clean", "0:1 1:8"), ("alarm", "2:28 4:56 6:28"), ("slip", "3:56 4:14 5:56 7:8 8:1")):
        show(f"{kind} patterns by weight", " ".join(f"{w}:{n}" for (k, w), n in sorted(counts.items()) if k == kind), want)
    q = 0.99
    show("p = 0.01, type I clean", fix(type_one(0.01)[0], 6), "0.997310")
    show("p = 0.01, type I alarm", sci(type_one(0.01)[1]), "2.64e-3")
    show("p = 0.01, type I slip", sci(type_one(0.01)[2]), "5.34e-5")
    show("p = 0.01, words sent per word accepted", fix(1 / (1 - type_one(0.01)[1]), 5), "1.00264")
    show("p = 0.01, type I accepted throughput", fix((1 - type_one(0.01)[1]) / 2, 4), "0.4987")
    show("p = 0.01, eight bits all right", fix(q ** 8, 4), "0.9227")
    show("p = 0.01, detection alone, throughput", fix(detect(0.01)[0] / 2, 4), "0.4614")
    show("p = 0.01, detection alone, share wrong", sci(residual(detect, 0.01)), "1.46e-7")
    stated = {0.001: "0.8680 2.81e-5 0.5000 5.57e-8 0.5714 2.09e-5", 0.01: "0.8074 2.85e-3 0.4987 5.35e-5 0.5703 2.03e-3",
              0.05: "0.5805 7.24e-2 0.4714 5.80e-3 0.5461 4.44e-2", 0.1: "0.3767 2.63e-1 0.4066 4.06e-2 0.4859 1.50e-1"}
    for p, want in stated.items():
        row = " ".join(f"{goodput(rate, use, p):.4f} {sci(residual(use, p))}" for _, rate, use in USES)
        show(f"p = {p:g}, throughput and share wrong", row, want)
    show("wrong share, correction alone over type I, p = 0.01",
         fix(residual(correct, 0.01) / residual(type_one, 0.01), 0), "38")
    first = crossing(lambda p: goodput(7 / 8, parity, p) - goodput(4 / 7, correct, p), 1e-4, 0.3)
    show("parity ARQ meets correction alone", fix(first, 4), "0.0592")
    show("the same from the quadratic", fix((290 - math.sqrt(290 ** 2 - 4 * 49 * 17)) / 98, 4), "0.0592")
    second = crossing(lambda p: goodput(7 / 8, parity, p) - goodput(1 / 2, type_one, p), 1e-4, 0.3)
    show("parity ARQ meets type I", fix(second, 4), "0.0857")
    show("three thirty-fifths", fix(3 / 35, 4), "0.0857")
    for (name, _, use), want in zip(USES, ("0.0059", "0.0271", "0.0070")):
        show(f"{name}, p where one accepted word in 1000 is wrong",
             fix(crossing(lambda p: residual(use, p) - 1e-3, 1e-5, 0.2), 4), want)
    for (name, rate, use), want in zip(USES, ("0.8343", "0.4908", "0.5709")):
        p = crossing(lambda v: residual(use, v) - 1e-3, 1e-5, 0.2)
        show(f"{name}, throughput there", fix(goodput(rate, use, p), 4), want)


def two_copies():
    head("two copies added")
    total = [a + b for a, b in zip(COPY_1, COPY_2)]
    show("bits 1 to 6 of the word", bits(encode("1011")[:6]), "101110")
    show("signs of the first copy", bits([int(y < 0) for y in COPY_1]), "111010")
    show("signs of the second copy", bits([int(y < 0) for y in COPY_2]), "100100")
    show("the sums", " ".join(f"{y:.1f}" for y in total), "-2.9 -0.1 -0.4 -0.3 -0.8 3.1")
    show("signs of the sums", bits([int(y < 0) for y in total]), "111110")
    show("first copy, two best", ranking(FIRST, COPY_1), "1100:4.7 1110:4.1")
    show("first copy, 1011", fix(score("1011", FIRST, COPY_1), 1), "3.5")
    show("second copy, two best", ranking(FIRST, COPY_2), "1001:4.5 1011:3.9")
    show("sums, two best", ranking(FIRST, total), "1011:7.4 1100:6.2")
    show("SNR of copies with noise variances 1 and 4, weighted", fix(1 + 1 / 4, 2), "1.25")
    show("the same, added without weights", fix(4 / 5, 2), "0.80")
    show("weighted gain over the first copy in dB", fix(10 * math.log10(1.25), 2), "0.97")
    show("two equal copies in dB", fix(10 * math.log10(2), 2), "3.01")
    show("three equal copies in dB", fix(10 * math.log10(3), 2), "4.77")


def new_bits():
    head("six new bits")
    show("bits 7 to 12 of the word", bits(encode("1011")[6:]), "001100")
    show("signs of the new values", bits([int(y < 0) for y in FRESH]), "111100")
    show("new values alone, two best", ranking(SECOND, FRESH), "0100:4.4 1011:3.8")
    show("all twelve values, two best", ranking(FIRST + SECOND, COPY_1 + FRESH), "1011:7.3 1100:3.9")


def accumulate():
    head("mutual information")
    stated = {-10: "0.0687 0.1375 0.1314 1.05", -6: "0.1614 0.3229 0.2916 1.11", -3: "0.2910 0.5821 0.4867 1.20",
              0: "0.4859 0.9719 0.7215 1.35", 3: "0.7207 1.4413 0.9124 1.58", 6: "0.9119 1.8238 0.9903 1.84"}
    for db, want in stated.items():
        one, two = information(ratio(db)), information(2 * ratio(db))
        show(f"{db} dB, one value, two new bits, one bit twice, their ratio",
             f"{one:.4f} {2 * one:.4f} {two:.4f} {2 * one / two:.2f}", want)


def level(target, factor):
    """The SNR in dB at which one BPSK value at factor times that SNR carries target bits."""
    return 10 * math.log10(crossing(lambda g: information(factor * g) - target, 0.01, 10))


def thresholds():
    head("thresholds of long codes with 4 message bits for each 6 sent at first")
    show("first piece alone", fix(level(2 / 3, 1), 2), "2.31")
    show("two pieces of new bits", fix(level(1 / 3, 1), 2), "-2.26")
    show("one piece twice", fix(level(2 / 3, 2), 2), "-0.70")
    show("difference", fix(level(2 / 3, 2) - level(1 / 3, 1), 2), "1.55")


def simulated():
    head("the simulation, from the record")
    wrong = {-2: "45.18 45.86 21.90 17.45", 0: "29.69 30.58 9.14 6.05",
             2: "14.98 15.76 2.21 1.02", 4: "4.94 5.44 0.276 0.053"}
    spread = {-2: "0.154 0.154 0.128 0.118", 0: "0.142 0.143 0.089 0.074",
              2: "0.111 0.113 0.046 0.031", 4: "0.067 0.070 0.016 0.007"}
    bounds = {-2: "126.15 127.31 41.49 34.71", 0: "64.44 65.80 13.28 9.29",
              2: "24.81 26.03 2.64 1.28", 4: "6.40 7.08 0.271 0.063"}
    both = {-2: "17.54 14.55 0.3787 0.3924", 0: "6.90 4.84 0.4786 0.4892",
            2: "1.55 0.792 0.5708 0.5752", 4: "0.170 0.039 0.6342 0.6351"}
    once = {-2: "0.3655", 0: "0.4687", 2: "0.5668", 4: "0.6338"}
    places = (FIRST, SECOND, FIRST * 2, FIRST + SECOND)
    margins = []
    for db, words, *counts in read_record():
        shares = [c / words for c in counts]
        half = [1.96 * math.sqrt(v * (1 - v) / words) for v in shares]
        show(f"{db} dB, percent wrong", " ".join(percent(v) for v in shares[:4]), wrong[db])
        show(f"{db} dB, 95 percent margins", " ".join(fix(100 * v, 3) for v in half[:4]), spread[db])
        show(f"{db} dB, union bounds in percent", " ".join(percent(union(p, ratio(db))) for p in places),
             bounds[db])
        rate = [2 / 3 * (1 - v) / (1 + shares[0]) for v in shares[4:]]
        show(f"{db} dB, wrong after two rounds in percent, throughput",
             " ".join([percent(v) for v in shares[4:]] + [fix(v, 4) for v in rate]), both[db])
        show(f"{db} dB, throughput without a second round", fix(2 / 3 * (1 - shares[0]), 4), once[db])
        margins += [(2 / 3 * h + v * half[0]) / (1 + shares[0]) for h, v in zip(half[4:], rate)]
        gap = shares[1] - shares[0]
        show(f"{db} dB, bits 7 to 12 are worse than bits 1 to 6 by more than both margins", gap > half[0] + half[1], "True")
    show("every throughput margin is below 0.001", max(margins) < 0.001, "True")


def buffer():
    head("the circular buffer of base graph 1, lifting size 384")
    size = 66 * 384
    show("length", size, 25344)
    starts = [0] + [(k * size // (66 * 384)) * 384 for k in (17, 33, 56)]
    show("starts", " ".join(map(str, starts)), "0 6528 12672 21504")
    show("message positions kept", 20 * 384, 7680)
    show("message bits", 22 * 384, 8448)
    show("last position of 12000 bits from start 56", (21504 + 12000 - 1) % size, 8159)
    show("bits before the wrap", size - 21504, 3840)
    second = {(6528 + j) % size for j in range(12000)}
    show("positions shared by two transmissions of 12000 bits, versions 0 and 1", len(second & set(range(12000))), 5472)
    third = {(12672 + j) % size for j in range(12000)}
    show("the same for versions 0 and 2", len(third & set(range(12000))), 0)


def main():
    by_hand()
    family()
    short_code()
    two_copies()
    new_bits()
    accumulate()
    thresholds()
    simulated()
    buffer()
    print("All chapter 76 numbers reproduced.")


if __name__ == "__main__":
    main()
