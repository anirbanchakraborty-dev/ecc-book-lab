"""Reproduce the numbers in chapter 83 of Error Correction Coding, "The Viterbi Algorithm".

    python3 python/ch83_the_viterbi_algorithm.py

It needs Python 3.10 or later and the standard library. Each line prints a computed value beside the
value stated in the chapter, and the script stops with a non-zero exit status at the first disagreement.

A state is a number of m bits, newest message bit first, and a branch is named by its next state and the
bit it drops from the register, as in chapter 81. A received value counts for a 0 when it is positive and
for a 1 when it is negative, and a branch pays the magnitude of every value that it contradicts. Hard
decisions are the values +1 and -1, so that the payment is the Hamming distance. The checks of the
theorems run over the cases that their lines name, and a passing line is no proof. The simulated rates
are computed from the counts in data/ch83/, which ch83_simulation.py repeats. The bounds are summed over
the weights up to 200, which leaves out nothing visible at the points of the tables.
"""

import math
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import feedforward, first_returns, head, show, tick
from ch82_distance_and_catastrophic_encoders import q_function

DATA = Path(__file__).resolve().parent.parent / "data" / "ch83"
SMALL, SEVEN = (0o5, 0o7, 2), (0o171, 0o133, 6)
NAMES = ("00", "01", "10", "11")
SENT = (1, 0, 1, 1)
SOFT = (-0.9, -1.1, -0.2, -1.3, 0.8, -0.1, -1.2, -0.3, -0.7, 1.0, -1.1, -0.8)
TOP = 200


def encode(message, code):
    """The ended word of a message: its output bits, with the tail."""
    g1, g2, m = code
    pairs, _ = feedforward(list(message) + [0] * m, g1, g2, m)
    return [bit for pair in pairs for bit in pair]


def messages(k):
    return [[r >> (k - 1 - i) & 1 for i in range(k)] for r in range(1 << k)]


def pulses(bits):
    return [-1 if b else 1 for b in bits]


def digits(values):
    return "".join(map(str, values))


def paired(bits):
    return " ".join(digits(bits[i:i + 2]) for i in range(0, len(bits), 2))


def flipped(word, places):
    return [b ^ (i in places) for i, b in enumerate(word)]


def price(word, values):
    """The metric of a word: the sum of the magnitudes of the values that it contradicts."""
    return sum(abs(y) for b, y in zip(word, values) if (y < 0) != (b == 1) and y != 0)


def viterbi(values, code, k):
    """Run the algorithm on an ended word, or on a word without a tail if there are 2k values.

    Returns the metrics by time, the dropped bit kept by each state, the candidates of each state and
    the work: states, branches and comparisons. A state that no path reaches has the metric None, and
    of two equal candidates the one that drops a 0 is kept.
    """
    g1, g2, m = code
    size, ticks = 1 << m, len(values) // 2
    now = [0] + [None] * (size - 1)
    table, kept, candidates, work = [now], [], [], [1, 0, 0]
    for t in range(ticks):
        after, drop, met = [None] * size, [None] * size, [[] for _ in range(size)]
        for state in range(size):
            bit = state >> (m - 1)
            if t >= k and bit:
                continue
            for x in (0, 1):
                before = (state << 1 | x) & (size - 1)
                if now[before] is None:
                    continue
                a, b, _ = tick(before, bit, g1, g2, m)
                total = now[before] + price((a, b), values[2 * t:2 * t + 2])
                met[state].append(total)
                if after[state] is None or total < after[state]:
                    after[state], drop[state] = total, x
        now = after
        table.append(now)
        kept.append(drop)
        candidates.append(met)
        work[0] += sum(value is not None for value in now)
        work[1] += sum(map(len, met))
        work[2] += sum(len(c) == 2 for c in met)
    return table, kept, candidates, work


def trace(kept, state, m):
    """The bits and the states of the survivor that ends in a state."""
    bits, states = [], [state]
    for drop in reversed(kept):
        bits.append(state >> (m - 1))
        state = (state << 1 | drop[state]) & ((1 << m) - 1)
        states.append(state)
    return bits[::-1], states[::-1]


def decode(values, code, k):
    """The message of the best path to state 0, and its metric."""
    table, kept, _, _ = viterbi(values, code, k)
    return trace(kept, 0, code[2])[0][:k], table[-1][0]


def show_table(name, values, places, stated):
    """The metrics of all states of the small code, one line for each time."""
    for t, metrics in enumerate(viterbi(values, SMALL, 4)[0]):
        text = " ".join("-" if v is None else f"{v:.{places}f}" for v in metrics)
        show(f"{name}, metrics of 00 01 10 11 at time {t}", text, stated[t])


def pair_error(w, p):
    """At least half of w positions wrong, on a channel that flips each with probability p."""
    return sum(math.comb(w, i) * p ** i * (1 - p) ** (w - i) for i in range((w + 1) // 2, w + 1))


def snr(decibels):
    return 10 ** (decibels / 10)


def pairwise(label, w, rate, decibels):
    """The bound on the probability that a path that differs in w bits looks at least as good."""
    if label == "soft":
        return q_function(math.sqrt(2 * w * rate * snr(decibels)))
    return pair_error(w, q_function(math.sqrt(2 * rate * snr(decibels))))


def bounds(spectrum, label, rate, decibels):
    """The bound on error events, the bound on wrong bits and the free-distance term of the latter."""
    a, c = spectrum
    each = [pairwise(label, w, rate, decibels) if w else 0 for w in range(len(a))]
    first = next(w for w in range(len(a)) if a[w])
    return (sum(x * y for x, y in zip(a, each)), sum(x * y for x, y in zip(c, each)),
            c[first] * each[first])


def limits(growth):
    """Where the bounds begin to diverge at rate 1/2: soft in dB, hard as p and in dB."""
    z = 1 / growth
    p = (1 - math.sqrt(1 - z * z)) / 2
    low, high = 0.0, 10.0
    for _ in range(100):
        middle = (low + high) / 2
        low, high = (middle, high) if q_function(middle) > p else (low, middle)
    return 10 * math.log10(2 * math.log(growth)), p, 20 * math.log10(low)


def records(name):
    """The record of a simulation: decibels, words, flips and the four counts of each decoder."""
    out = {}
    for text in (DATA / f"{name}.txt").read_text(encoding="utf-8").splitlines()[1:]:
        cells = text.split()
        counts = [int(c) for c in cells[2:]]
        out[float(cells[0])] = {"words": int(cells[1]), "flips": counts[0],
                                "hard": counts[1:5], "soft": counts[5:9]}
    return out


def interval(counts, words, k):
    """The simulated bit error rate and half its 95 percent interval, from the counts per message."""
    mean = counts[1] / words
    spread = counts[2] / words - mean * mean
    return mean / k, 1.96 * math.sqrt(spread / words) / k


def crossing(points, level):
    """Where a simulated curve meets a rate, on straight lines between points on a log scale."""
    for (x0, r0), (x1, r1) in zip(points, points[1:]):
        if r0 >= level > r1:
            return x0 + (x1 - x0) * math.log(r0 / level) / math.log(r0 / r1)
    return math.nan


ROWS = """
small soft 2 | 4.92e-03 1.84e-02 | 9.94e-01 1.84e+01 | 1.43e-02 4.9e-05 | 1.55e-01 2.46e-03
small soft 4 | 3.43e-04 4.27e-04 | 2.91e-01 4.27e-01 | 6.43e-04 2.6e-06 | 9.22e-04 2.00e-04
small soft 6 | 5.44e-06 5.56e-06 | 5.43e-03 5.56e-03 | 7.17e-06 2.1e-07 | 7.46e-06 4.15e-06
small hard 4 | 4.13e-03 3.85e-02 | 9.87e-01 3.85e+01 | 1.16e-02 1.3e-05 | 4.05e-01 1.67e-03
small hard 6 | 3.22e-04 8.65e-04 | 2.76e-01 8.65e-01 | 6.61e-04 2.6e-06 | 2.38e-03 1.19e-04
seven soft 3 | 7.07e-05 1.25e-04 | 6.83e-02 1.25e-01 | 3.83e-04 3.4e-06 | 1.01e-03 1.52e-04
seven soft 4 | 4.09e-06 4.67e-06 | 4.08e-03 4.67e-03 | 1.72e-05 6.0e-07 | 2.06e-05 1.05e-05
seven soft 5 | 1.29e-07 1.33e-07 | 1.29e-04 1.33e-04 | 4.99e-07 6.9e-08 | 4.91e-07 3.71e-07
seven hard 5 | 1.12e-04 6.19e-04 | 1.06e-01 6.19e-01 | 5.79e-04 2.9e-06 | 6.11e-03 6.21e-04
seven hard 7 | 4.80e-07 1.10e-06 | 4.80e-04 1.10e-03 | 1.77e-06 1.3e-07 | 4.16e-06 2.96e-06
"""


def by_hand():
    head("a received word with two errors")
    sent = encode(SENT, SMALL)
    received = flipped(sent, (1, 8))
    book = [(message, encode(message, SMALL)) for message in messages(4)]
    show("sent", paired(sent), "11 01 00 10 10 11")
    show("received", paired(received), "10 01 00 10 00 11")
    apart = [price(word, pulses(received)) for _, word in book]
    show("distances of the 16 ended words, messages 0000 to 1111", " ".join(map(str, apart)),
         "5 4 10 5 6 5 7 6 6 5 7 2 7 6 8 7")
    show("bits compared one word at a time", 16 * 12, 192)
    show("decimal digits of 2^1000", len(str(2 ** 1000)), 302)

    head("the algorithm by hand")
    show_table("hard", pulses(received), 0,
               ["0 - - -", "1 - 1 -", "2 1 2 3", "2 3 1 3", "3 3 3 1", "3 2 - -", "2 - - -"])
    _, kept, met, work = viterbi(pulses(received), SMALL, 4)
    stated = ["1 / - / 1 / -", "2 / 1 / 2 / 3", "2 3 / 3 4 / 4 1 / 3 4", "3 4 / 3 3 / 3 4 / 1 5",
              "3 5 / 4 2 / - / -", "5 2 / - / - / -"]
    for t, cells in enumerate(met):
        text = " / ".join(" ".join(map(str, c)) or "-" for c in cells)
        show(f"candidates at time {t + 1}", text, stated[t])
    bits, states = trace(kept, 0, 2)
    show("states of the survivor of 00 at time 6", " ".join(NAMES[s] for s in states),
         "00 10 01 10 11 01 00")
    show("its bits", digits(bits), "101100")
    show("states, branches, comparisons", " ".join(map(str, work)), "18 28 11")

    head("three errors")
    three = flipped(received, (0,))
    show("received", paired(three), "00 01 00 10 00 11")
    apart = [price(word, pulses(three)) for _, word in book]
    show("least distance and the messages at it", f"{min(apart)}: " + " ".join(
        digits(m) for (m, _), d in zip(book, apart) if d == min(apart)), "3: 0001 1011")
    show("answer", digits(decode(pulses(three), SMALL, 4)[0]), "0001")

    head("hard and soft decisions")
    signs = [int(y < 0) for y in SOFT]
    show("signs", paired(signs), "11 11 01 11 10 11")
    show("ended word of 1111", paired(encode((1, 1, 1, 1), SMALL)), "11 10 01 01 10 11")
    for label, column, stated in (("hard", pulses(signs), ("1111 2.0", "3.0 2.0")),
                                  ("soft", SOFT, ("1011 0.6", "0.6 2.5"))):
        answer, best = decode(column, SMALL, 4)
        show(f"{label} answer and metric", f"{digits(answer)} {best:.1f}", stated[0])
        show(f"{label} metrics of 1011 and 1111", " ".join(
            f"{price(encode(m, SMALL), column):.1f}" for m in (SENT, (1, 1, 1, 1))), stated[1])
    show_table("soft", SOFT, 1, ["0.0 - - -", "2.0 - 0.0 -", "3.5 0.2 2.0 1.3", "1.0 2.0 0.3 1.3",
                                 "2.0 1.5 1.0 0.6", "2.5 0.6 - -", "0.6 - - -"])

    head("the word of the exercise")
    word = flipped(encode((0, 1, 1, 0), SMALL), (3, 6))
    show("received", paired(word), "00 10 10 00 11 00")
    show_table("exercise", pulses(word), 0,
               ["0 - - -", "0 - 2 -", "1 4 1 2", "2 2 2 1", "2 2 2 2", "2 3 - -", "2 - - -"])
    answer, best = decode(pulses(word), SMALL, 4)
    show("answer and distance", f"{digits(answer)} {best}", "0110 2")
    return book


def brute_force(book):
    head("against brute force")
    metric = nearest = single = corrected = 0
    for word in messages(12):
        costs = {digits(message): price(code, pulses(word)) for message, code in book}
        best = min(costs.values())
        answer, found = decode(pulses(word), SMALL, 4)
        metric += found == best
        nearest += costs[digits(answer)] == best
        single += sum(c == best for c in costs.values()) == 1
        corrected += best <= 2
    show("received words whose metric is the least distance", metric, 4096)
    show("received words decoded to a nearest word", nearest, 4096)
    show("received words with a single nearest word", single, 2800)
    show("received words within distance 2 of an ended word", corrected, 1264)
    x = 83
    for label, code, k in (("5 and 7, 4 message bits", SMALL, 4),
                           ("171 and 133, 6 message bits", SEVEN, 6)):
        words = [encode(message, code) for message in messages(k)]
        good = 0
        for _ in range(200):
            values = []
            for _ in range(2 * (k + code[2])):
                x = 48271 * x % (2 ** 31 - 1)
                values.append(x % 2001 - 1000)
            answer, found = decode(values, code, k)
            good += found == min(price(w, values) for w in words) == price(encode(answer, code), values)
        show(f"200 words of scattered values, {label}, metric as by brute force", good, 200)


def cost():
    head("the cost of a block")
    for (g1, g2, m), k, stated in ((SMALL, 4, "18 28 11"), (SMALL, 1000, "4002 7996 3995"),
                                   (SEVEN, 1000, "63806 127484 63679")):
        done = viterbi([1] * (2 * (k + m)), (g1, g2, m), k)[3]
        show(f"m = {m}, k = {k}: states, branches, comparisons counted", " ".join(map(str, done)), stated)
    for m, k, stated in ((2, 1000, "4002 7996 3995"), (6, 1000, "63806 127484 63679"),
                         (8, 1000, "254718 508924 254207"), (14, 1000, "16203774 32374780 16171007"),
                         (8, 100, "24318 48124 23807")):
        form = [(k - m + 3) * 2 ** m - 2, (k - m + 2) * 2 ** (m + 1) - 4, (k - m + 1) * 2 ** m - 1]
        show(f"m = {m}, k = {k}: by the formulas", " ".join(map(str, form)), stated)
    show("decisions of 64 states over 1,006 ticks", 64 * 1006, 64384)


def exact(book):
    """Error rates of the ended words with 4 message bits on the binary symmetric channel, p = 0.1."""
    p = 0.1
    ended, mapped, bare = ([0.0] * 4 for _ in range(3))
    lost = lost_map = 0.0
    for word in messages(12):
        weights = [p ** d * (1 - p) ** (12 - d) / 16 for d in (price(c, pulses(word)) for _, c in book)]
        answer, _ = decode(pulses(word), SMALL, 4)
        choice = []
        for i in range(4):
            one = sum(w for w, (m, _) in zip(weights, book) if m[i])
            zero = sum(w for w, (m, _) in zip(weights, book) if not m[i])
            ended[i] += zero if answer[i] else one
            mapped[i] += min(zero, one)
            choice.append(int(one > zero * (1 + 1e-9)))      # a tie decides for 0
        lost += sum(weights) - weights[int(digits(answer), 2)]
        lost_map += sum(weights) - weights[int(digits(choice), 2)]
    for word in messages(8):
        weights = [p ** d * (1 - p) ** (8 - d) / 16 for d in (price(c[:8], pulses(word)) for _, c in book)]
        table, kept, _, _ = viterbi(pulses(word), SMALL, 4)
        answer, _ = trace(kept, table[-1].index(min(table[-1])), 2)
        for i in range(4):
            bare[i] += sum(w for w, (m, _) in zip(weights, book) if m[i] != answer[i])
    return ended, mapped, bare, lost, lost_map


def small_channel(book):
    head("four message bits at p = 0.1, exactly")
    ended, mapped, bare, lost, lost_map = exact(book)
    show("wrong bits 1 to 4 with the tail", " ".join(f"{x:.4f}" for x in ended), "0.0212 0.0253 0.0254 0.0216")
    show("wrong bits 1 to 4 without it", " ".join(f"{x:.4f}" for x in bare), "0.0487 0.0600 0.0804 0.1498")
    show("Viterbi, wrong messages and wrong bits", f"{lost:.4f} {sum(ended) / 4:.4f}", "0.0561 0.0234")
    show("bit by bit, wrong messages and wrong bits", f"{lost_map:.4f} {sum(mapped) / 4:.4f}", "0.0652 0.0223")

    head("the simulation against the exact rate")
    (decibels, counts), = records("short").items()
    p = q_function(math.sqrt(2 / 3 * snr(decibels)))
    rate = 0.0
    for word in messages(12):
        answer, _ = decode(pulses(word), SMALL, 4)
        for message, code in book:
            d = price(code, pulses(word))
            wrong = sum(x != y for x, y in zip(message, answer))
            rate += p ** d * (1 - p) ** (12 - d) / 64 * wrong
    got, half = interval(counts["hard"], counts["words"], 4)
    show("exact bit error rate, simulated, half interval", f"{rate:.5f} {got:.5f} {half:.5f}",
         "0.02331 0.02330 0.00010")


def performance():
    head("terms by hand")
    rate = 1000 / 2012
    terms = [a * pairwise("soft", w, rate, 4) for w, a in ((10, 11), (12, 38), (14, 193), (16, 1331))]
    show("171 and 133, soft, 4 dB, event terms of weights 10 to 16", " ".join(f"{x:.2e}" for x in terms),
         "3.20e-06 8.37e-07 3.25e-07 1.73e-07")
    terms = [c * pairwise("soft", w, 1000 / 2004, 5) for w, c in ((5, 1), (6, 4), (7, 12), (8, 32))]
    show("5 and 7, soft, 5 dB, bit terms of weights 5 to 8", " ".join(f"{x:.2e}" for x in terms),
         "3.56e-05 2.70e-05 1.56e-05 8.07e-06")
    half = pair_error(6, 0.1) - 0.5 * 20 * 0.1 ** 3 * 0.9 ** 3
    show("p = 0.1, five bits, six bits, six bits with ties split",
         f"{pair_error(5, 0.1):.5f} {pair_error(6, 0.1):.5f} {half:.5f}", "0.00856 0.01585 0.00856")
    show("no coding at 0 dB", f"{q_function(math.sqrt(2)):.4f}", "0.0786")

    head("where the bounds diverge")
    spectra = {}
    for name, code, stated in (("small", SMALL, "2.0000 1.42 0.0670 3.51"),
                               ("seven", SEVEN, "2.3876 2.41 0.0460 4.53")):
        a, c, _ = first_returns(*code, TOP)
        spectra[name] = a, c
        growth = math.sqrt(a[TOP] / a[TOP - 2])
        soft, p, hard = limits(growth)
        show(f"{name}: growth per weight, soft limit in dB, hard limit as p and in dB",
             f"{growth:.4f} {soft:.2f} {p:.4f} {hard:.2f}", stated)
    a = spectra["seven"][0]
    show("seven: detours of odd weight, growth for two units of weight",
         f"{sum(a[1::2])} {a[TOP] / a[TOP - 2]:.2f}", "0 5.70")
    z = math.exp(-0.5 * snr(6))
    show("small, soft, 6 dB, rate 1/2: closed form and sum of the bit bound",
         f"{0.5 * z ** 5 / (1 - 2 * z) ** 2:.1e} {bounds(spectra['small'], 'soft', 0.5, 6)[1]:.1e}", "4.5e-05 7.3e-06")

    head("bounds beside the simulations, 1,000 message bits")
    for name, m, stated in (("small", 2, "0.009"), ("seven", 6, "0.026")):
        show(f"{name}: loss of the tail in dB", f"{10 * math.log10((1000 + m) / 1000):.3f}", stated)
    for row in ROWS.strip().splitlines():
        cells = [cell.strip() for cell in row.split("|")]
        name, label, decibels = cells[0].split()
        point = records(name)[float(decibels)]
        counts, words = point[label], point["words"]
        rate = 1000 / (2 * (1000 + (2 if name == "small" else 6)))
        event, bit, first = bounds(spectra[name], label, rate, float(decibels))
        got, half = interval(counts, words, 1000)
        where = f"{name} {label} {decibels} dB"
        show(f"{where}: events per message bit, bound", f"{counts[3] / words / 1000:.2e} {event:.2e}", cells[1])
        show(f"{where}: wrong messages, bound", f"{counts[0] / words:.2e} {1000 * event:.2e}", cells[2])
        show(f"{where}: bit error rate, half interval", f"{got:.2e} {half:.1e}", cells[3])
        show(f"{where}: bit bound, free-distance term", f"{bit:.2e} {first:.2e}", cells[4])
    for decibels, stated in ((5, "5.5 2.9"), (7, "2.3 1.2")):
        a, rate = spectra["seven"][0], 1000 / 2012
        p = q_function(math.sqrt(2 * rate * snr(decibels)))
        full = bounds(spectra["seven"], "hard", rate, decibels)[0]
        ties = sum(a[w] * math.comb(w, w // 2) * (p * (1 - p)) ** (w // 2) for w in range(2, TOP + 1, 2))
        point = records("seven")[float(decibels)]
        got = point["hard"][3] / point["words"] / 1000
        show(f"seven hard {decibels} dB: event bound over simulation, with full and with half ties",
             f"{full / got:.1f} {(full - ties / 2) / got:.1f}", stated)
    for name, stated, low in (("small", "5.74 3.74 1.99", "0.198 0.093 0.130 0.042"),
                              ("seven", "4.75 2.63 2.12", "0.370 0.154 0.251 0.041")):
        curves = {label: [(x, interval(r[label], r["words"], 1000)[0]) for x, r in records(name).items()]
                  for label in ("hard", "soft")}
        at = [crossing(curves[label], 1e-3) for label in ("hard", "soft")]
        show(f"{name}: decibels for a bit error rate of 1e-3, hard and soft, and the gain",
             f"{at[0]:.2f} {at[1]:.2f} {at[0] - at[1]:.2f}", stated)
        show(f"{name}: simulated bit error rates at 0 and 1 dB, hard and soft", " ".join(
            f"{curves[label][i][1]:.3f}" for i in (0, 1) for label in ("hard", "soft")), low)


def main():
    book = by_hand()
    brute_force(book)
    cost()
    small_channel(book)
    performance()
    print("All chapter 83 numbers reproduced.")


if __name__ == "__main__":
    main()
