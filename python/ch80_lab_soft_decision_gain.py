#!/usr/bin/env python3
"""The numbers of "Lab: Soft-Decision Gain", Python 3.10+, standard library only.

The hand example, the exact formulas, the bounds and the arithmetic of the examples and
exercises are computed here. The simulated counts are read from data/ch80/, which
ch80_simulation.py writes and checks. A few intermediate values, sums and differences, and the
operation counts of the single word in the examples, are worked by hand. Each line shows the value beside the one the chapter
states, and the script stops with an error at the first disagreement.
"""

import itertools
import math
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data" / "ch80"
LABELS = [5, 7, 6, 3, 4, 2, 1, 0]
SENT = [1, 1, 0, 0, 0, 1, 0, 1]
RECEIVED = [-6, 1, -2, 9, 5, -7, 8, 3]
WIDTH = {"small": (8, 4, 1, 4), "large": (32, 21, 2, 6)}
SMALL_COLUMNS = [8 | x for x in LABELS]


def show(label, value, stated):
    if value != stated:
        print(f"{label}: {value} (chapter: {stated}) DIFFERS")
        sys.exit(1)
    print(f"{label}: {value} (chapter: {stated}) ok")


def words(values, form="%d"):
    return " ".join(form % v for v in values)


# Formulas of the chapter

def ratio(decibels):
    return 10 ** (decibels / 10)


def tail(x):
    """Q(x), the probability that a standard normal value exceeds x."""
    return 0.5 * math.erfc(x / math.sqrt(2))


def flip(n, k, decibels):
    return tail(math.sqrt(2 * k / n * ratio(decibels)))


def bounded(name, decibels):
    """Exact word error rate of the decoder that corrects up to t errors and no more."""
    n, k, t, _ = WIDTH[name]
    p = flip(n, k, decibels)
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(t + 1, n + 1))


def uncoded(k, decibels):
    return -math.expm1(k * math.log1p(-tail(math.sqrt(2 * ratio(decibels)))))


def solve(f, target):
    """The Eb/N0 in dB at which the decreasing function f reaches the target, by halving."""
    low, high = -5, 40
    for _ in range(100):
        middle = (low + high) / 2
        if f(middle) > target:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def wilson(k, n, z=1.96):
    p = k / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return centre - half, centre + half


def crossing(points, target):
    """Where straight segments through (dB, log rate) reach the target, None if they do not."""
    for (x0, y0), (x1, y1) in zip(points, points[1:]):
        if y0 >= target >= y1:
            return x0 + (x1 - x0) * math.log(y0 / target) / math.log(y0 / y1)
    return None


def paired_half(more, fewer, n):
    return 1.96 * math.sqrt(more + fewer - (more - fewer) ** 2 / n) / n


def weights(columns, m):
    """Weight distribution of a code from its check matrix, by the MacWilliams identity."""
    n = len(columns)
    rows = [sum((c >> b & 1) << i for i, c in enumerate(columns)) for b in range(m)]
    dual, w = [0] * (n + 1), 0
    dual[0] = 1
    for i in range(1, 1 << m):
        w ^= rows[(i & -i).bit_length() - 1]
        dual[bin(w).count("1")] += 1
    out = []
    for j in range(n + 1):
        total = sum(b * sum((-1) ** a * math.comb(i, a) * math.comb(n - i, j - a) for a in range(j + 1))
                    for i, b in enumerate(dual) if b)
        out.append(total // (1 << m))
    return out


def bch_columns():
    """Columns of the extended (32,21) code, a one, then x, then x cubed, over F_32."""
    power = [1]
    for _ in range(30):
        v = power[-1] << 1
        power.append(v ^ 0b100101 if v & 32 else v)
    labels = [power[30 - i] for i in range(31)]
    cube = {power[i]: power[3 * i % 31] for i in range(31)}
    return [1 << 10 | x << 5 | cube[x] for x in labels] + [1 << 10]


def union(name, spectrum, decibels):
    n, k, _, _ = WIDTH[name]
    return sum(a * tail(math.sqrt(2 * w * k / n * ratio(decibels)))
               for w, a in enumerate(spectrum) if w and a)


# Records of the simulation

def table(file):
    lines = (DATA / file).read_text(encoding="utf-8").splitlines()
    return lines[0].split()[1:], [[float(v) for v in ln.split()] for ln in lines[1:]]


def load(name):
    """Counts by decoder and noise level, the bound counts, and the paired counts."""
    names, rows = table(f"{name}_wrong.txt")
    wrong = {d: {r[0]: int(r[i]) for r in rows} for i, d in enumerate(names) if i > 1}
    columns, near = table(f"{name}_closer.txt")
    closer = {d: {r[0]: int(r[i]) for r in near} for i, d in enumerate(columns) if i > 1}
    order = names[2:]
    pairs = {}
    for r in table(f"{name}_pairs.txt")[1]:
        for j, d in enumerate(order):
            pairs[r[0], order[int(r[1])], d] = int(r[2 + j])
    return wrong, closer, pairs, [r[0] for r in rows], int(rows[0][1])


def simulated_crossing(counts, n, target):
    """Crossing of the measured rates, and of the two ends of their Wilson intervals."""
    out = []
    for f in (lambda c: c / n, lambda c: wilson(c, n)[0], lambda c: wilson(c, n)[1]):
        out.append(crossing([(x, f(c)) for x, c in counts.items()], target))
    return out


def loss(wrong, n, a, b, target):
    """Decibels lost by decoder a against decoder b, with the two half-widths in quadrature."""
    one, two = simulated_crossing(wrong[a], n, target), simulated_crossing(wrong[b], n, target)
    return one[0] - two[0], math.hypot((one[2] - one[1]) / 2, (two[2] - two[1]) / 2)


# Decoders for the hand example

def small_table(bits):
    """Flipped position, None for no error, or -1 when the hard decoder gives up."""
    parity, label = sum(bits) % 2, 0
    for b, x in zip(bits, LABELS):
        label ^= x if b else 0
    if parity:
        return LABELS.index(label)
    return None if label == 0 else -1


def discrepancy(word, z, r):
    return sum(q for a, b, q in zip(word, z, r) if a != b)


def small_chase(z, r, p):
    low = sorted(range(8), key=r.__getitem__)[:p]
    best = None
    for m in range(1 << p):
        g = m ^ m >> 1
        trial = [b ^ (g >> low.index(i) & 1 if i in low else 0) for i, b in enumerate(z)]
        e = small_table(trial)
        if e == -1:
            continue
        if e is not None:
            trial[e] ^= 1
        d = discrepancy(trial, z, r)
        if best is None or d < best[0]:
            best = (d, trial)
    return best


def small_codewords():
    return [list(w) for w in itertools.product((0, 1), repeat=8) if small_table(w) is None]


def example():
    z = [int(v < 0) for v in RECEIVED]
    r = [abs(v) for v in RECEIVED]
    show("hard decisions", words(z), "1 0 1 0 0 1 0 0")
    hard = small_chase(z, r, 0)
    show("hard decoder", words(hard[1]), "1 0 1 0 0 1 1 0")
    show("positions the hard answer changes and the sent word changes",
         words([sum(a != b for a, b in zip(w, z)) for w in (hard[1], SENT)]), "1 3")
    show("discrepancies of the hard answer and the sent word",
         words([hard[0], discrepancy(SENT, z, r)]), "8 6")
    show("Chase discrepancies for one and two tested positions",
         words([small_chase(z, r, p)[0] for p in (1, 2)]), "8 6")
    show("Chase with two positions finds the sent word", str(int(small_chase(z, r, 2)[1] == SENT)), "1")
    book = small_codewords()
    basis = []
    for q in sorted(range(8), key=lambda i: -r[i]):
        trial = basis + [q]
        seen = {tuple(w[i] for i in trial) for w in book}
        if len(seen) == 1 << len(trial):
            basis = trial
    show("labels of the most reliable basis", words([LABELS[i] for i in basis]), "3 1 2 5")
    again = [w for w in book if all(w[i] == z[i] for i in basis)]
    show("codewords that agree with the basis, and whether that one was sent",
         words([len(again), int(again[0] == SENT)]), "1 1")
    show("three least discrepancies of the 16 codewords",
         words(sorted(discrepancy(w, z, r) for w in book)[:3]), "6 8 13")


def order_one():
    """The structure that the order-1 theorem uses, checked for every information set."""
    book = [w for w in small_codewords()]
    sets = good = 0
    for basis in itertools.combinations(range(8), 4):
        if len({tuple(w[i] for i in basis) for w in book}) < 16:
            continue
        sets += 1
        outside = [i for i in range(8) if i not in basis]
        rows = [next(w for w in book if [w[i] for i in basis] == [int(a == b) for b in range(4)])
                for a in range(4)]
        missing = [[i for i in outside if row[i] == 0] for row in rows]
        good += all(len(m) == 1 for m in missing) and len({m[0] for m in missing}) == 4
    show("information sets of the (8,4) code, and those with the pattern of the proof",
         words([sets, good]), "56 56")


def order_zero():
    """A received word on which order 0 fails although the noise is too short for an ML error."""
    book = small_codewords()
    y = [{3: -0.5, 2: 0.4, 1: 0.4, 0: 0.4}.get(x, 1.0) for x in LABELS]
    z, r = [int(v < 0) for v in y], [abs(v) for v in y]
    kept = []
    for i in sorted(range(8), key=lambda i: -r[i]):
        if len({tuple(w[j] for j in kept + [i]) for w in book}) == 2 * 2 ** len(kept):
            kept.append(i)
    answer = [w for w in book if all(w[j] == z[j] for j in kept)]
    show("order 0 on the counterexample, labels of the ones",
         words(sorted(x for x, bit in zip(LABELS, answer[0]) if bit)), "0 1 2 3")
    show("its discrepancy, that of the sent word, squared length of the noise",
         words([discrepancy(answer[0], z, r), discrepancy([0] * 8, z, r), sum((v - 1) ** 2 for v in y)], "%.2f"),
         "1.20 0.50 3.33")
    ws, _, _, xs, _ = load("small")
    show("errors of order 0 against maximum likelihood at 2 and 6.5 dB",
         words([ws["osd0"][x] / ws["ml"][x] for x in (xs[0], xs[-1])], "%.2f"), "1.44 3.96")
    hard, ml = ws["hard"][6], ws["ml"][6]
    show("(8,4) at 6 dB, hard decisions against maximum likelihood, 95% half-width",
         words([hard / ml, 1.96 * hard / ml * math.sqrt(1 / hard + 1 / ml)], "%.0f"), "32 3")
    p = flip(8, 4, 6)
    show("(8,4) at 6 dB, no wrong decision and one",
         words([(1 - p) ** 8, 8 * p * (1 - p) ** 7], "%.5f"), "0.83010 0.15638")
    show("order 1, the two logarithms",
         words([math.log(0.011194 / 0.01), math.log(0.011194 / 0.003925)], "%.5f"), "0.11279 1.04801")
    p = flip(3, 1, 4)
    show("majority of three copies at 4 dB", "%.5f" % (3 * p ** 2 - 2 * p ** 3), "0.02684")
    show("limiting gain of 3 copies in dB", "%.2f" % (10 * math.log10(6 / 4)), "1.76")


def main():
    example()
    order_one()

    small, large = weights(SMALL_COLUMNS, 4), weights(bch_columns(), 11)
    show("weights of the (8,4) code", words([w for w, a in enumerate(small) if a]), "0 4 8")
    show("codewords of the (8,4) code by weight", words([a for a in small if a]), "1 14 1")
    show("codewords of the (32,21) code of weights 6 and 8", words([large[6], large[8]]), "992 10540")
    show("codewords of the (32,21) code", str(sum(large)), "2097152")

    show("bit error rates at 4 dB", words([flip(8, 4, 4), flip(32, 21, 4)], "%.5f"), "0.05650 0.03471")
    show("exact hard-decision word error rates at 4 dB",
         words([bounded("small", 4), bounded("large", 4)], "%.5f"), "0.07119 0.09848")

    ws, cs, ps, xs, n = load("small")
    wl, cl, pl, xl, _ = load("large")
    show("words at each point, points", words([n, len(xs), len(xl)]), "1000000 10 8")
    worst = max(abs(w["hard"][x] - n * bounded(name, x))
                / math.sqrt(n * bounded(name, x) * (1 - bounded(name, x)))
                for name, w, points in (("small", ws, xs), ("large", wl, xl)) for x in points)
    show("largest distance from the exact formula in standard errors", "%.2f" % worst, "1.73")

    record = dict(ln.split() for ln in (DATA / "chapter79.txt").read_text().splitlines())
    show("chapter 79 repeated with its seed",
         words([int(record[d]) for d in ("hard", "chase3", "bits5")]), "19664 1974 2123")
    show("the same decoders on new noise at 4 dB",
         words([wl[d][4] for d in ("hard", "chase3", "bits5")]), "98438 9998 10613")

    show("(8,4) hard", words(ws["hard"].values()),
         "199456 160884 126651 96305 71551 50456 34156 22121 13690 7720")
    show("(8,4) Chase p=1", words(ws["chase1"].values()),
         "88341 64646 45695 30672 19797 12028 6737 3605 1775 799")
    show("(8,4) Chase p=2", words(ws["chase2"].values()),
         "59236 40708 26863 16685 9874 5344 2678 1255 508 207")
    show("(8,4) order 0", words(ws["osd0"].values()),
         "78492 57031 39919 26826 17147 10237 5793 3099 1556 681")
    show("(8,4) maximum likelihood", words(ws["ml"].values()),
         "54524 37222 24284 14738 8743 4631 2254 1075 429 172")
    show("(8,4) words on which order 1 and maximum likelihood differ",
         str(sum(ps[x, a, b] for x in xs for a, b in (("osd1", "ml"), ("ml", "osd1")))), "0")
    for d, stated in (
            ("hard", "431793 330360 237561 159829 98438 55773 28484 13135"),
            ("chase2", "224708 145460 84883 44994 20796 8340 2936 848"),
            ("chase3", "162914 97602 51870 24789 9998 3418 1046 241"),
            ("chase6", "102512 55378 26286 11121 3865 1196 300 64"),
            ("osd0", "220505 149743 94772 55873 30425 14973 6936 2834"),
            ("osd1", "102491 55467 26387 11194 3925 1221 314 65"),
            ("osd2", "100015 53781 25417 10753 3731 1153 297 59")):
        show(f"(32,21) {d}", words(wl[d].values()), stated)
    show("(32,21) bound on maximum likelihood", words(cl["any"].values()),
         "100011 53778 25416 10753 3731 1153 297 59")
    lo, hi = wilson(wl["chase3"][4], n)
    show("Chase p=3 at 4 dB, rate and interval", words([wl["chase3"][4] / n, lo, hi], "%.5f"),
         "0.01000 0.00980 0.01019")

    show("4 dB, p=3 wrong and p=6 right, then the reverse",
         words([pl[4, "chase3", "chase6"], pl[4, "chase6", "chase3"]]), "6539 406")
    show("4 dB, order 1 wrong and order 2 right, then the reverse",
         words([pl[4, "osd1", "osd2"], pl[4, "osd2", "osd1"]]), "268 74")
    a, b = pl[4, "osd1", "chase6"], pl[4, "chase6", "osd1"]
    show("4 dB, order 1 wrong and p=6 right, then the reverse", words([a, b]), "309 249")
    show("paired difference in millionths, and its half-width",
         words([(a - b) / n * 1e6, paired_half(a, b, n) * 1e6], "%.1f"), "60.0 46.3")
    rate_a, rate_b = wl["osd1"][4] / n, wl["chase6"][4] / n
    show("half-width from two independent runs, in millionths",
         "%.0f" % (1.96 * math.sqrt((rate_a + rate_b) / n) * 1e6), "173")

    for name, w, k, stated in (
            ("small", ws, 4, {1e-2: "6.281 5.951", 1e-3: "7.991 7.823"}),
            ("large", wl, 21, {1e-2: "5.660 7.368", 1e-3: "6.794 8.816"})):
        for target in (1e-2, 1e-3):
            show(f"{name}, dB for hard decisions and for uncoded words at {target:g}",
                 words([solve(lambda x: bounded(name, x), target),
                        solve(lambda x: uncoded(k, x), target)], "%.3f"), stated[target])
    gains = {
        ("small", 1e-2): {"chase1": "1.62 1.60 1.64", "chase2": "2.29 2.28 2.31",
                          "chase3": "2.41 2.39 2.43", "osd0": "1.76 1.74 1.78", "ml": "2.41 2.39 2.43"},
        ("small", 1e-3): {"chase1": "1.63 1.59 1.67", "chase2": "2.37 2.33 2.40",
                          "chase3": "2.45 2.42 2.48", "osd0": "1.72 1.68 1.76", "ml": "2.45 2.42 2.48"},
        ("large", 1e-2): {"chase1": "0.71 0.70 0.72", "chase2": "1.26 1.25 1.27",
                          "chase3": "1.66 1.65 1.67", "chase4": "1.93 1.92 1.94",
                          "chase5": "2.06 2.05 2.07", "chase6": "2.11 2.10 2.12",
                          "osd0": "0.90 0.88 0.91", "osd1": "2.11 2.10 2.12", "osd2": "2.13 2.12 2.13"},
        ("large", 1e-3): {"chase2": "1.36 1.33 1.38", "chase3": "1.78 1.76 1.80",
                          "chase4": "2.07 2.05 2.09", "chase5": "2.19 2.17 2.22",
                          "chase6": "2.23 2.20 2.25", "osd1": "2.22 2.20 2.24", "osd2": "2.24 2.22 2.26"}}
    for (name, target), row in gains.items():
        w = ws if name == "small" else wl
        exact = solve(lambda x: bounded(name, x), target)
        for d, stated in row.items():
            mid, first, last = simulated_crossing(w[d], n, target)
            show(f"{name}, gain of {d} at {target:g}, dB and interval",
                 words([exact - mid, exact - last, exact - first], "%.2f"), stated)
    error = 0
    for name, points, spectrum in (("small", xs, small), ("large", xl, large)):
        for f in (lambda x: bounded(name, x), lambda x: union(name, spectrum, x)):
            for target in (1e-2, 1e-3):
                read = crossing([(x, f(x)) for x in points], target)
                if read is not None:
                    error = max(error, abs(read - solve(f, target)))
    show("largest reading error on a half-decibel grid, dB", "%.3f" % error, "0.007")
    show("dB from order 1 to order 2 at 0.01, and half-width",
         words(loss(wl, n, "osd1", "osd2", 1e-2), "%.2f"), "0.02 0.01")

    ops = dict(ln.split() for ln in (DATA / "work.txt").read_text().splitlines())
    show("operations per word, hard and p=1 to 6",
         words([int(ops[d]) / int(ops["words"]) for d in ["hard"] + [f"chase{p}" for p in range(1, 7)]], "%.0f"),
         "34 70 110 157 221 319 489")
    show("operations per word, orders 0 to 2",
         words([int(ops[f"osd{i}"]) / int(ops["words"]) for i in range(3)], "%.0f"), "321 486 2295")

    show("few bits at 4 dB, 5 4 3 2 bits and sign with one bit",
         words([wl[d][4] for d in ("bits5", "bits4", "bits3", "bits2", "sign2")]),
         "10613 12749 24031 217119 30375")
    show("few bits at 5.5 dB, 2 bits and hard decisions", words([wl["bits2"][5.5], wl["hard"][5.5]]), "85919 13135")
    for d, stated in (("bits5", "0.03 0.01"), ("bits4", "0.12 0.01"), ("bits3", "0.55 0.01"), ("sign2", "0.70 0.02")):
        show(f"dB lost by {d} at 0.01, and half-width",
             words(loss(wl, n, d, "chase3", 1e-2), "%.2f"), stated)
    s = math.sqrt(1 / (2 * 21 / 32 * ratio(4)))
    zero = tail(0.5 / s) - tail(1.5 / s)
    show("share of zeros with two bits at 4 dB, and zeros in a word", words([zero, 32 * zero], "%.3f"), "0.179 5.720")

    show("limiting gains for d of 3, 5, 7 and any even d, dB",
         words([10 * math.log10(2 * d / (d + 1)) for d in (3, 5, 7)] + [10 * math.log10(2)], "%.2f"),
         "1.76 2.22 2.43 3.01")
    for name, spectrum, stated in (("small", small, "2.41 2.61 2.71 2.80 2.92"),
                                   ("large", large, "2.14 2.44 2.55 2.67 2.86")):
        show(f"{name}, guaranteed gain at 1e-3, 1e-6, 1e-9, 1e-15 and 1e-50",
             words([solve(lambda x: bounded(name, x), 10.0 ** -e)
                    - solve(lambda x: union(name, spectrum, x), 10.0 ** -e) for e in (3, 6, 9, 15, 50)], "%.2f"),
             stated)
    show("ten times the logarithm of pi over 2", "%.2f" % (10 * math.log10(math.pi / 2)), "1.96")
    lost = []
    for copies in (3, 11, 101, 1001):
        p = tail(math.sqrt(2 * ratio(4) / copies))
        fail = sum(math.exp(math.lgamma(copies + 1) - math.lgamma(i + 1) - math.lgamma(copies - i + 1)
                            + i * math.log(p) + (copies - i) * math.log1p(-p))
                   for i in range(copies // 2 + 1, copies + 1))
        lost.append(4 - solve(lambda x: tail(math.sqrt(2 * ratio(x))), fail))
    show("repetition code at 4 dB, dB lost by majority voting, 3 11 101 1001 copies",
         words(lost, "%.2f"), "1.30 1.79 1.94 1.96")

    p = flip(8, 4, 6)
    show("(8,4) at 6 dB, bit error rate and exact word error rate",
         words([p, bounded("small", 6)], "%.5f"), "0.02301 0.01351")
    step = math.log(wl["osd1"][3.5] / 1e4) / math.log(wl["osd1"][3.5] / wl["osd1"][4])
    show("order 1, share of the half decibel and crossing", words([step, 3.5 + step / 2], "%.4f"), "0.1076 3.5538")
    values = [0.93, -0.31, 1.62, -0.09]
    for bits, stated in ((5, "7 -2 13 -1"), (4, "4 -1 6 0"), (3, "2 -1 3 0"), (2, "1 0 1 0")):
        out = []
        for v in values:
            m = min(math.floor(abs(v) * 2 ** (bits - 2) + 0.5), 2 ** (bits - 1) - 1)
            out.append(-m if v < 0 else m)
        show(f"four values in {bits} bits", words(out), stated)
    show("exercise, coding gain of hard and ML decoding of the (8,4) code at 0.001",
         words([solve(lambda x: uncoded(4, x), 1e-3) - solve(lambda x: bounded("small", x), 1e-3),
                solve(lambda x: uncoded(4, x), 1e-3) - simulated_crossing(ws["ml"], n, 1e-3)[0]], "%.2f"),
         "-0.17 2.28")
    a, b = pl[5, "chase3", "osd1"], pl[5, "osd1", "chase3"]
    show("exercise, 5 dB, p=3 against order 1", words([a, b]), "784 52")
    show("exercise, difference and half-width in millionths",
         words([a - b, paired_half(a, b, n) * 1e6], "%.0f"), "732 57")
    order_zero()
    print("All chapter 80 numbers reproduced.")


if __name__ == "__main__":
    main()
