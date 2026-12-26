"""Reproduce the numbers in chapter 103 of Error Correction Coding, "Belief Propagation".

    python3 python/ch103_belief_propagation.py

Every value the chapter states is recomputed here and printed beside the stated one, and the script stops
with an error at the first difference. The messages are passed on short graphs whose code words can all be
listed, so the exact ratios stand beside the ones the algorithm finds. The simulated counts are read from
data/ch103, where ch103_simulation.py wrote them. It needs Python 3.10 or later and no packages.
"""

import math
from pathlib import Path

from ch80_lab_soft_decision_gain import paired_half, wilson
from ch81_convolutional_encoders_and_trellises import head, show
from ch101_ldpc_codes_and_tanner_graphs import SMALL, rank, recorded
from ch101_ldpc_codes_and_tanner_graphs import record as record101
from ch101_ldpc_codes_and_tanner_graphs import words as code_words

DATA = Path(__file__).resolve().parent.parent / "data" / "ch103"
NAMES = "ABCD"
CHAIN = [[0, 1, 2], [2, 3, 4], [4, 5, 6]]
OPEN = (-0.9, 0.2, 0.7, 1.1, -0.6, -1.2)                        # received values, the word 110011 was sent
TREE = (0.7, 1.2, -0.3, 0.5, 0.9, -0.1, 1.4)
ASTRAY = (1.2, 0.8, 1.2, 2.4, -1.8, -0.5)
STUCK = (0.4, 0.1, 1.3, 0.5, 0.2, -0.7)


def check(label, value):
    show(label, value, CHAPTER[label])


def reals(values, digits=3):
    return " ".join(f"{v + 0:.{digits}f}" for v in values)


def bits(values):
    return "".join(str(int(v < 0)) for v in values)


def phi(x):
    """-ln tanh(x / 2), its own inverse."""
    return math.inf if x == 0 else math.log1p(2 / math.expm1(x))


def box(values):
    """The ratio of the sum of independent bits, with signs and sizes kept apart."""
    sign = -1 if sum(v < 0 for v in values) % 2 else 1
    return sign * phi(sum(phi(abs(v)) for v in values))


def iterate(rows, ratios, rounds):
    """Flooding. For every iteration the messages in, the messages out, and the totals."""
    back = {(i, j): 0.0 for i, row in enumerate(rows) for j in row}
    totals, out = list(ratios), []
    for _ in range(rounds):
        there = {(i, j): totals[j] - back[i, j] for i, j in back}
        back = {(i, j): box([there[i, q] for q in rows[i] if q != j]) for i, j in back}
        totals = [r + sum(back[i, j] for i, row in enumerate(rows) if j in row) for j, r in enumerate(ratios)]
        out.append((there, back, totals))
    return out


def satisfied(rows, values):
    return all(sum(values[j] < 0 for j in row) % 2 == 0 for row in rows)


def exact(rows, ratios):
    """The ratio of every bit summed over all code words, and the most likely word."""
    n = len(ratios)
    weight = {w: math.exp(sum(r for j, r in enumerate(ratios) if not w >> j & 1)) for w in code_words(rows, n)}
    parts = [[sum(p for w, p in weight.items() if (w >> j & 1) == b) for b in (0, 1)] for j in range(n)]
    best = max(weight, key=weight.get)
    return [math.log(zero / one) for zero, one in parts], "".join(str(best >> j & 1) for j in range(n))


def opening():
    head("One iteration")
    ratios = [4 * y for y in OPEN]
    check("ratios of the opening word", reals(ratios, 1))
    check("hard decisions", bits(ratios))
    check("checks that fail", "".join(NAMES[i] for i, row in enumerate(SMALL) if sum(ratios[j] < 0 for j in row) % 2))
    halves = [math.tanh(ratios[0] / 2), math.tanh(ratios[2] / 2)]
    check("half tanh of bits 1 and 3, product", reals(halves + [halves[0] * halves[1]], 4))
    halves = [math.tanh(ratios[3] / 2), math.tanh(ratios[5] / 2)]
    check("half tanh of bits 4 and 6, product", reals(halves + [halves[0] * halves[1]], 4))
    steps = iterate(SMALL, ratios, 50)
    for i, row in enumerate(SMALL):
        check(f"check {NAMES[i]} to its bits", reals(steps[0][1][i, j] for j in row))
    check("totals after one iteration", reals(steps[0][2]))
    check("word after one iteration, satisfied", f"{bits(steps[0][2])} {'yes' if satisfied(SMALL, steps[0][2]) else 'no'}")
    truth, best = exact(SMALL, ratios)
    check("exact ratios, most likely word", f"{reals(truth)} {best}")


def rules():
    head("Rules")
    p = [1 / (1 + math.exp(abs(4 * y))) for y in (OPEN[0], OPEN[2])]
    check("chance that bits 1 and 3 are read wrong", reals(p, 4))
    even = 1 - p[0]                                             # bit 1 is read as 1, so this is P(1)
    direct = (1 - even) * (1 - p[1]) + even * p[1]
    check("sum of bits 1 and 3 even, directly and by the lemma",
          reals([direct, (1 + (1 - 2 * even) * (1 - 2 * p[1])) / 2], 4))
    check("ratio of that sum", reals([math.log(direct / (1 - direct))]))
    steps = iterate(SMALL, [4 * y for y in OPEN], 2)
    check("bit 2 to A and to C in iteration 2", reals([steps[1][0][0, 1], steps[1][0][2, 1]]))


def trees():
    head("Without cycles")
    ratios = [4 * y for y in TREE]
    check("chain, ratios", reals(ratios, 1))
    truth, best = exact(CHAIN, ratios)
    check("chain, code words", str(len(code_words(CHAIN, 7))))
    check("chain, exact", reals(truth))
    check("chain, hard decisions, exact signs, most likely word", f"{bits(ratios)} {bits(truth)} {best}")
    steps = iterate(CHAIN, ratios, 4)
    for t in range(4):
        check(f"chain, iteration {t + 1}", reals(steps[t][2]))
    first = [next(t + 1 for t in range(4) if abs(steps[t][2][j] - truth[j]) < 1e-9) for j in range(7)]
    check("chain, first exact iteration of each bit", " ".join(map(str, first)))


def cycles():
    head("With cycles")
    ratios = [4 * y for y in OPEN]
    truth = exact(SMALL, ratios)[0]
    steps = iterate(SMALL, ratios, 50)
    for t in (2, 5, 10, 20, 50):
        check(f"opening word, iteration {t}", reals(steps[t - 1][2]))
    check("bit 1, exact chance that it is a 0", f"{1 / (1 + math.exp(-truth[0])):.1e}")
    check("bit 1, chance claimed after 10 iterations", f"{1 / (1 + math.exp(-steps[9][2][0])):.1e}")
    ratios = [4 * y for y in ASTRAY]
    truth, best = exact(SMALL, ratios)
    steps = iterate(SMALL, ratios, 50)
    halt = next(t for t in range(50) if satisfied(SMALL, steps[t][2]))
    check("astray, hard decisions", bits(ratios))
    check("astray, exact, most likely word", f"{reals(truth)} {best}")
    check("astray, totals of iterations 1 and 2", " / ".join(reals(steps[t][2]) for t in (0, 1)))
    check("astray, stops in iteration, word", f"{halt + 1} {bits(steps[halt][2])}")
    check("astray, word without the test after 50", bits(steps[49][2]))
    score = [sum(r * (-1) ** int(b) for r, b in zip(ratios, w)) for w in (best, bits(steps[halt][2]))]
    check("astray, correlations of the two words", reals(score, 1))
    ratios = [4 * y for y in STUCK]
    truth, best = exact(SMALL, ratios)
    steps = iterate(SMALL, ratios, 1000)
    check("stuck, exact, most likely word", f"{reals(truth)} {best}")
    check("stuck, iterations that pass the test", str(sum(satisfied(SMALL, s[2]) for s in steps)))
    check("stuck, totals of iteration 1000", reals(steps[-1][2]))
    check("stuck, signs exact and after 1000", f"{bits(truth)} {bits(steps[-1][2])}")


def symmetry():
    head("Symmetry")
    turned = [-4 * y if c == "1" else 4 * y for y, c in zip(OPEN, "110011")]
    check("opening word turned to all zeros, totals", reals(iterate(SMALL, turned, 1)[0][2]))
    one, two = iterate(SMALL, [4 * y for y in OPEN], 50), iterate(SMALL, turned, 50)
    worst = max(abs(abs(a) - abs(b)) for s, t in zip(one, two) for a, b in zip(s[2], t[2]))
    check("sizes agree in all 50 iterations", "yes" if worst < 1e-9 else "no")


def erased(rows, known):
    """Belief propagation on ratios that are minus infinity, 0 or plus infinity, held as -1, 0 and 1."""
    back = {(i, j): 0 for i, row in enumerate(rows) for j in row}
    out = []
    while not out or out[-1].count(0) and (len(out) < 2 or out[-1] != out[-2]):
        there = {}
        for i, j in back:
            others = [known[j]] + [back[a, b] for a, b in back if b == j and a != i]
            there[i, j] = max(others, key=abs)
        back = {(i, j): math.prod(there[i, q] for q in rows[i] if q != j) for i, j in back}
        out.append([max([known[j]] + [back[a, b] for a, b in back if b == j], key=abs) for j in range(len(known))])
    return out


def erasures():
    head("Erasures")
    letters = {1: "0", 0: "?", -1: "1"}
    for start in ("??00?1", "??0?11"):
        known = [{"0": 1, "1": -1, "?": 0}[c] for c in start]
        check(f"from {start}", " ".join("".join(letters[v] for v in t) for t in erased(SMALL, known)))


def table(x, step=4, top=31):
    """A lookup table for phi on 5-bit sizes that count quarters."""
    return top if x == 0 else min(top, math.floor(step * phi(x / step) + 0.5))


def saturation():
    head("Saturation")
    check("tanh of 20 is 1 in double precision", "yes" if math.tanh(20) == 1 else "no")
    check("first whole ratio whose half tanh is 1", str(next(x for x in range(1, 100) if math.tanh(x / 2) == 1)))
    check("ratios 40 and 40 by phi, 40 less ln 2", reals([box([40, 40]), 40 - math.log(2)]))
    check("phi of 3.6 and 2.8, sum, phi of the sum",
          reals([phi(3.6), phi(2.8), phi(3.6) + phi(2.8)], 4) + " " + reals([phi(phi(3.6) + phi(2.8))]))
    check("phi of 0.1, 1, 3, 8, 40", " ".join(f"{phi(x):.2e}" for x in (0.1, 1, 3, 8, 40)))
    check("largest answer of a check of weight 6, inputs clipped at 5, 10 and 20",
          reals(phi(5 * phi(c)) for c in (5, 10, 20)))
    twice = [table(table(k)) for k in range(32)]
    check("table, sizes sent to zero from", f"{next(k for k in range(1, 32) if table(k) == 0) / 4:.2f}")
    check("table, sizes left after two passes", " ".join(f"{v / 4:.2f}" for v in sorted(set(twice))))
    check("table, sizes that return unchanged", f"{sum(k == v for k, v in enumerate(twice))} of 32")


def read(name):
    lines = (DATA / f"{name}.txt").read_text(encoding="utf-8").splitlines()
    return [[int(v) for v in line.split()] for line in lines if not line.startswith("#")]


def rate(k, n):
    low, high = wilson(k, n)
    return f"{k / n:.5f} ({low:.5f} to {high:.5f})"


def bit_rate(count, squares, n, length):
    half = 1.96 * math.sqrt((squares - count * count / n) / n / n) / length
    return f"{count / n / length:.2e} +- {half:.1e}"


def only(joint, a, b):
    """Words that decoder a ends wrong and decoder b does not."""
    return sum(v for x, v in enumerate(joint) if x >> a & 1 and not x >> b & 1)


def paired(joint, a, b, n):
    more, fewer = only(joint, a, b), only(joint, b, a)
    return f"{more} {fewer} {(more - fewer) / n:.5f} +- {paired_half(more, fewer, n):.5f}"


def runs():
    head("Simulation")
    rows = recorded(record101("large")[2], 1008, 6)
    check("long code, edges, dimension", f"{sum(map(len, rows))} {1008 - rank(rows)}")
    silent = alone = 0
    for line in read("large"):
        db, n, joint = f"{line[0] / 100:.1f}", line[1], line[32:]
        wrong = line[2:32:6]
        silent += sum(line[3:32:6])
        alone += sum(v for x, v in enumerate(joint) if 16 <= x < 31)
        check(f"{db} dB, wrong words of flip all, flip most, serial, A, belief propagation, sent",
              " ".join(map(str, wrong + [n])))
        check(f"{db} dB, belief propagation, words, iterations", f"{rate(wrong[4], n)} {line[30] / n:.1f}")
        if wrong[4] >= 50:
            check(f"{db} dB, belief propagation, bits", bit_rate(line[28], line[29], n, 1008))
        best = wrong.index(min(wrong[:4]))
        name = ("flip all", "flip most", "serial", "A")[best]
        check(f"{db} dB, best hard decoder, words", f"{name} {rate(wrong[best], n)}")
        check(f"{db} dB, only it wrong, only belief propagation wrong, difference", paired(joint, best, 4, n))
    check("long code, words sent", str(sum(line[1] for line in read("large"))))
    check("long code, wrong words that satisfy every check", str(silent))
    check("long code, words that belief propagation loses and some other decoder does not", str(alone))


def short():
    head("Short code")
    for line in read("small"):
        db, n, joint = f"{line[0] / 100:.1f}", line[1], line[20:]
        for d, name in enumerate(("belief propagation", "most likely word", "exact bits")):
            wrong, quiet, bad, squares, _, _ = line[2 + 6 * d:8 + 6 * d]
            check(f"short, {db} dB, {name}, words", rate(wrong, n))
            check(f"short, {db} dB, {name}, bits", bit_rate(bad, squares, n, 20))
            if d == 0:
                check(f"short, {db} dB, undetected, failures, share", f"{quiet} {wrong - quiet} {quiet / wrong:.3f}")
        check(f"short, {db} dB, belief propagation against most likely", paired(joint, 0, 1, n))


def clips():
    head("Clipping")
    for line in read("clip"):
        db, n, joint = f"{line[0] / 100:.1f}", line[1], line[26:]
        for d, clip in enumerate((5, 10, 20, 100)):
            check(f"{db} dB, clip {clip}, words", rate(line[2 + 6 * d], n))
        for d, clip in enumerate((5, 10, 20)):
            check(f"{db} dB, clip {clip} against 100", paired(joint, d, 3, n))
        check(f"{db} dB, share of words that reach 100", f"{line[2 + 6 * 3 + 5] / n:.5f}")


def costs(n, w_c, w_r, q):
    edges = n * w_c
    checks = edges // w_r
    return (edges, checks, 2 * edges, checks * (2 * w_r - 1), checks * (2 * w_r - 1), n * 2 * w_c, checks * (w_r - 1),
            2 * edges * q, edges * q, n * q)


def hardware():
    head("Hardware")
    names = ("edges, checks", "lookups", "adders in the checks", "exclusive ors in the checks", "adders at the bits",
             "exclusive ors in the test", "message bits in an iteration", "message bits stored, ratio bits stored")
    v = costs(1008, 3, 6, 6)
    values = (f"{v[0]} {v[1]}", *map(str, v[2:8]), f"{v[8]} {v[9]}")
    for name, value in zip(names, values):
        check(name, value)
    check("adders per edge", f"{(v[3] + v[5]) / v[0]:.2f}")
    check("bits of table, one for every lookup", f"{32 * 5} {32 * 5 * v[2]}")
    mean = next(line for line in read("large") if line[0] == 250)
    check("message bits for a word at 2.5 dB", f"{mean[2 + 6 * 4 + 4] / mean[1] * v[7]:.0f}")


def examples():
    head("Examples and exercises")
    halves = [math.tanh(x / 2) for x in (2, -1, 3)]
    check("three inputs, half tanh, product, ratio", reals(halves + [math.prod(halves)], 4) + " " + reals([box([2, -1, 3])]))
    check("three inputs, two at a time", reals([box([2, -1]), box([box([2, -1]), 3])]))
    check("one weak input", reals([box([0.1, 8, 8]), box([1, 8, 8])], 4))
    steps = iterate(SMALL, [4 * y for y in OPEN], 2)
    check("iteration 2, into A, out of A", reals(steps[1][0][0, j] for j in SMALL[0]) + " / "
          + reals(steps[1][1][0, j] for j in SMALL[0]))
    v = costs(2000, 4, 8, 5)
    check("length 2000, edges, checks, lookups, adders, message bits", f"{v[0]} {v[1]} {v[2]} {v[3] + v[5]} {v[7]}")
    check("exercise, ratios 1.5 and -0.5", reals([box([1.5, -0.5])]))
    check("exercise, 10 and 10", reals([box([10, 10])]))
    one, two, out = 1, 2, []
    for _ in range(4):
        one, two = 1 + two, 2 + one
        out.append(f"{one},{two}")
    check("exercise, messages of bits 1 and 2 in iterations 2 to 5", " ".join(out))
    chain = [[2 * i, 2 * i + 1, 2 * i + 2] for i in range(5)]
    ratios = [1 + j / 10 for j in range(11)]
    truth, steps = exact(chain, ratios)[0], iterate(chain, ratios, 6)
    check("exercise, five checks in a chain, first exact iteration",
          " ".join(str(next(t + 1 for t in range(6) if abs(steps[t][2][j] - truth[j]) < 1e-9)) for j in range(11)))
    v = costs(1008, 3, 6, 4)
    check("exercise, messages of 4 bits", f"{v[7]} {v[8] + v[9]}")


def main():
    opening()
    rules()
    trees()
    cycles()
    symmetry()
    erasures()
    saturation()
    runs()
    short()
    clips()
    hardware()
    examples()
    print("All chapter 103 numbers reproduced.")


CHAPTER = {                                                     # what the chapter states, the Octave script reads the same lines
    "ratios of the opening word": "-3.6 0.8 2.8 4.4 -2.4 -4.8",
    "hard decisions": "100011",
    "checks that fail": "AC",
    "half tanh of bits 1 and 3, product": "-0.9468 0.8854 -0.8383",
    "half tanh of bits 4 and 6, product": "0.9757 -0.9837 -0.9598",
    "check A to its bits": "0.700 -2.431 -0.753",
    "check B to its bits": "-2.274 2.139 -3.229",
    "check C to its bits": "-3.887 -0.786 0.779",
    "check D to its bits": "2.314 -2.674 -1.892",
    "totals after one iteration": "-5.174 -5.518 4.361 5.754 -8.303 -5.914",
    "word after one iteration, satisfied": "110011 yes",
    "exact ratios, most likely word": "-6.968 -6.187 6.561 7.007 -7.942 -6.753 110011",
    "chance that bits 1 and 3 are read wrong": "0.0266 0.0573",
    "sum of bits 1 and 3 even, directly and by the lemma": "0.0809 0.0809",
    "ratio of that sum": "-2.431",
    "bit 2 to A and to C in iteration 2": "-3.087 -1.631",
    "chain, ratios": "2.8 4.8 -1.2 2.0 3.6 -0.4 5.6",
    "chain, code words": "16",
    "chain, exact": "3.334 5.278 3.216 3.320 4.243 3.916 5.208",
    "chain, hard decisions, exact signs, most likely word": "0010010 0000000 0000000",
    "chain, iteration 1": "1.624 3.766 3.293 0.879 2.334 3.073 5.222",
    "chain, iteration 2": "3.409 5.345 3.216 3.320 4.243 2.276 5.250",
    "chain, iteration 3": "3.334 5.278 3.216 3.320 4.243 3.916 5.208",
    "chain, iteration 4": "3.334 5.278 3.216 3.320 4.243 3.916 5.208",
    "chain, first exact iteration of each bit": "3 3 2 2 2 3 3",
    "opening word, iteration 2": "-9.969 -9.850 9.666 8.817 -6.822 -8.443",
    "opening word, iteration 5": "-20.053 -20.300 19.595 19.146 -19.029 -18.982",
    "opening word, iteration 10": "-37.829 -36.884 37.384 38.121 -37.529 -38.342",
    "opening word, iteration 20": "-74.082 -73.391 73.642 73.903 -73.671 -74.038",
    "opening word, iteration 50": "-182.790 -181.971 182.352 182.583 -182.516 -182.736",
    "bit 1, exact chance that it is a 0": "9.4e-04",
    "bit 1, chance claimed after 10 iterations": "3.7e-17",
    "astray, hard decisions": "000011",
    "astray, exact, most likely word": "-0.712 -0.635 3.980 1.885 -1.404 -1.298 110011",
    "astray, totals of iterations 1 and 2": "0.703 5.307 9.811 3.145 -4.350 -3.515 / -1.616 -3.840 2.890 -4.254 1.141 0.398",
    "astray, stops in iteration, word": "2 110100",
    "astray, word without the test after 50": "110011",
    "astray, correlations of the two words": "15.6 -22.0",
    "stuck, exact, most likely word": "0.702 0.618 3.853 0.703 -0.615 -0.705 000000",
    "stuck, iterations that pass the test": "0",
    "stuck, totals of iteration 1000": "0.634 0.589 3.991 0.643 -0.575 -0.650",
    "stuck, signs exact and after 1000": "000011 000011",
    "opening word turned to all zeros, totals": "5.174 5.518 4.361 5.754 8.303 5.914",
    "sizes agree in all 50 iterations": "yes",
    "from ??00?1": "?10011 110011",
    "from ??0?11": "??0?11 ??0?11",
    "tanh of 20 is 1 in double precision": "yes",
    "first whole ratio whose half tanh is 1": "39",
    "ratios 40 and 40 by phi, 40 less ln 2": "39.307 39.307",
    "phi of 3.6 and 2.8, sum, phi of the sum": "0.0547 0.1218 0.1764 2.431",
    "phi of 0.1, 1, 3, 8, 40": "3.00e+00 7.72e-01 9.97e-02 6.71e-04 8.50e-18",
    "largest answer of a check of weight 6, inputs clipped at 5, 10 and 20": "3.391 8.391 18.391",
    "table, sizes sent to zero from": "3.00",
    "table, sizes left after two passes": "0.00 0.25 0.50 0.75 1.00 1.50 2.00 7.75",
    "table, sizes that return unchanged": "8 of 32",
    "long code, edges, dimension": "3024 506",
    "1.0 dB, wrong words of flip all, flip most, serial, A, belief propagation, sent": "10000 10000 10000 10000 7146 10000",
    "1.0 dB, belief propagation, words, iterations": "0.71460 (0.70567 to 0.72337) 41.7",
    "1.0 dB, belief propagation, bits": "5.81e-02 +- 8.1e-04",
    "1.0 dB, best hard decoder, words": "flip all 1.00000 (0.99962 to 1.00000)",
    "1.0 dB, only it wrong, only belief propagation wrong, difference": "2854 0 0.28540 +- 0.00885",
    "1.5 dB, wrong words of flip all, flip most, serial, A, belief propagation, sent": "25000 25000 25000 25000 5008 25000",
    "1.5 dB, belief propagation, words, iterations": "0.20032 (0.19540 to 0.20533) 22.1",
    "1.5 dB, belief propagation, bits": "1.34e-02 +- 3.5e-04",
    "1.5 dB, best hard decoder, words": "flip all 1.00000 (0.99985 to 1.00000)",
    "1.5 dB, only it wrong, only belief propagation wrong, difference": "19992 0 0.79968 +- 0.00496",
    "2.0 dB, wrong words of flip all, flip most, serial, A, belief propagation, sent": "100000 100000 100000 100000 1573 100000",
    "2.0 dB, belief propagation, words, iterations": "0.01573 (0.01498 to 0.01652) 10.2",
    "2.0 dB, belief propagation, bits": "9.14e-04 +- 4.8e-05",
    "2.0 dB, best hard decoder, words": "flip all 1.00000 (0.99996 to 1.00000)",
    "2.0 dB, only it wrong, only belief propagation wrong, difference": "98427 0 0.98427 +- 0.00077",
    "2.5 dB, wrong words of flip all, flip most, serial, A, belief propagation, sent": "200000 199999 200000 200000 97 200000",
    "2.5 dB, belief propagation, words, iterations": "0.00049 (0.00040 to 0.00059) 6.5",
    "2.5 dB, belief propagation, bits": "2.19e-05 +- 5.2e-06",
    "2.5 dB, best hard decoder, words": "flip most 0.99999 (0.99997 to 1.00000)",
    "2.5 dB, only it wrong, only belief propagation wrong, difference": "199902 0 0.99951 +- 0.00010",
    "3.0 dB, wrong words of flip all, flip most, serial, A, belief propagation, sent": "200000 199950 199974 200000 3 200000",
    "3.0 dB, belief propagation, words, iterations": "0.00002 (0.00001 to 0.00004) 4.9",
    "3.0 dB, best hard decoder, words": "flip most 0.99975 (0.99967 to 0.99981)",
    "3.0 dB, only it wrong, only belief propagation wrong, difference": "199947 0 0.99974 +- 0.00007",
    "4.0 dB, wrong words of flip all, flip most, serial, A, belief propagation, sent": "100000 92526 96113 98646 0 100000",
    "4.0 dB, belief propagation, words, iterations": "0.00000 (0.00000 to 0.00004) 3.2",
    "4.0 dB, best hard decoder, words": "flip most 0.92526 (0.92361 to 0.92687)",
    "4.0 dB, only it wrong, only belief propagation wrong, difference": "92526 0 0.92526 +- 0.00163",
    "5.0 dB, wrong words of flip all, flip most, serial, A, belief propagation, sent": "99901 35423 54144 32742 0 100000",
    "5.0 dB, belief propagation, words, iterations": "0.00000 (0.00000 to 0.00004) 2.3",
    "5.0 dB, best hard decoder, words": "A 0.32742 (0.32452 to 0.33034)",
    "5.0 dB, only it wrong, only belief propagation wrong, difference": "32742 0 0.32742 +- 0.00291",
    "6.0 dB, wrong words of flip all, flip most, serial, A, belief propagation, sent": "87696 3390 10871 149 0 100000",
    "6.0 dB, belief propagation, words, iterations": "0.00000 (0.00000 to 0.00004) 1.7",
    "6.0 dB, best hard decoder, words": "A 0.00149 (0.00127 to 0.00175)",
    "6.0 dB, only it wrong, only belief propagation wrong, difference": "149 0 0.00149 +- 0.00024",
    "long code, words sent": "835000",
    "long code, wrong words that satisfy every check": "0",
    "long code, words that belief propagation loses and some other decoder does not": "0",
    "short, 0.0 dB, belief propagation, words": "0.43886 (0.43669 to 0.44104)",
    "short, 0.0 dB, belief propagation, bits": "1.20e-01 +- 6.5e-04",
    "short, 0.0 dB, undetected, failures, share": "23575 64197 0.269",
    "short, 0.0 dB, most likely word, words": "0.27241 (0.27046 to 0.27437)",
    "short, 0.0 dB, most likely word, bits": "8.17e-02 +- 6.3e-04",
    "short, 0.0 dB, exact bits, words": "0.31886 (0.31682 to 0.32091)",
    "short, 0.0 dB, exact bits, bits": "7.95e-02 +- 5.8e-04",
    "short, 0.0 dB, belief propagation against most likely": "33878 588 0.16645 +- 0.00167",
    "short, 2.0 dB, belief propagation, words": "0.16377 (0.16275 to 0.16480)",
    "short, 2.0 dB, belief propagation, bits": "4.31e-02 +- 2.9e-04",
    "short, 2.0 dB, undetected, failures, share": "35117 46769 0.429",
    "short, 2.0 dB, most likely word, words": "0.10068 (0.09985 to 0.10152)",
    "short, 2.0 dB, most likely word, bits": "2.71e-02 +- 2.4e-04",
    "short, 2.0 dB, exact bits, words": "0.11153 (0.11066 to 0.11241)",
    "short, 2.0 dB, exact bits, bits": "2.67e-02 +- 2.3e-04",
    "short, 2.0 dB, belief propagation against most likely": "33404 1858 0.06309 +- 0.00072",
    "short, 4.0 dB, belief propagation, words": "0.02940 (0.02907 to 0.02973)",
    "short, 4.0 dB, belief propagation, bits": "7.14e-03 +- 8.4e-05",
    "short, 4.0 dB, undetected, failures, share": "19268 10131 0.655",
    "short, 4.0 dB, most likely word, words": "0.02020 (0.01992 to 0.02047)",
    "short, 4.0 dB, most likely word, bits": "4.75e-03 +- 6.7e-05",
    "short, 4.0 dB, exact bits, words": "0.02104 (0.02076 to 0.02133)",
    "short, 4.0 dB, exact bits, bits": "4.73e-03 +- 6.6e-05",
    "short, 4.0 dB, belief propagation against most likely": "10714 1511 0.00920 +- 0.00022",
    "short, 6.0 dB, belief propagation, words": "0.00218 (0.00212 to 0.00225)",
    "short, 6.0 dB, belief propagation, bits": "4.71e-04 +- 1.4e-05",
    "short, 6.0 dB, undetected, failures, share": "3892 467 0.893",
    "short, 6.0 dB, most likely word, words": "0.00180 (0.00174 to 0.00186)",
    "short, 6.0 dB, most likely word, bits": "3.80e-04 +- 1.3e-05",
    "short, 6.0 dB, exact bits, words": "0.00181 (0.00175 to 0.00187)",
    "short, 6.0 dB, exact bits, bits": "3.79e-04 +- 1.3e-05",
    "short, 6.0 dB, belief propagation against most likely": "1165 402 0.00038 +- 0.00004",
    "1.5 dB, clip 5, words": "0.22770 (0.21959 to 0.23602)",
    "1.5 dB, clip 10, words": "0.19850 (0.19080 to 0.20643)",
    "1.5 dB, clip 20, words": "0.20030 (0.19257 to 0.20826)",
    "1.5 dB, clip 100, words": "0.20050 (0.19277 to 0.20846)",
    "1.5 dB, clip 5 against 100": "380 108 0.02720 +- 0.00430",
    "1.5 dB, clip 10 against 100": "5 25 -0.00200 +- 0.00107",
    "1.5 dB, clip 20 against 100": "0 2 -0.00020 +- 0.00028",
    "1.5 dB, share of words that reach 100": "0.00010",
    "2.0 dB, clip 5, words": "0.02161 (0.02073 to 0.02253)",
    "2.0 dB, clip 10, words": "0.01503 (0.01429 to 0.01580)",
    "2.0 dB, clip 20, words": "0.01586 (0.01510 to 0.01665)",
    "2.0 dB, clip 100, words": "0.01592 (0.01516 to 0.01671)",
    "2.0 dB, clip 5 against 100": "836 267 0.00569 +- 0.00065",
    "2.0 dB, clip 10 against 100": "38 127 -0.00089 +- 0.00025",
    "2.0 dB, clip 20 against 100": "4 10 -0.00006 +- 0.00007",
    "2.0 dB, share of words that reach 100": "0.00023",
    "2.5 dB, clip 5, words": "0.00235 (0.00215 to 0.00257)",
    "2.5 dB, clip 10, words": "0.00030 (0.00023 to 0.00038)",
    "2.5 dB, clip 20, words": "0.00044 (0.00036 to 0.00055)",
    "2.5 dB, clip 100, words": "0.00045 (0.00037 to 0.00055)",
    "2.5 dB, clip 5 against 100": "412 32 0.00190 +- 0.00021",
    "2.5 dB, clip 10 against 100": "7 38 -0.00015 +- 0.00007",
    "2.5 dB, clip 20 against 100": "4 5 -0.00001 +- 0.00003",
    "2.5 dB, share of words that reach 100": "0.00010",
    "edges, checks": "3024 504",
    "lookups": "6048",
    "adders in the checks": "5544",
    "exclusive ors in the checks": "5544",
    "adders at the bits": "6048",
    "exclusive ors in the test": "2520",
    "message bits in an iteration": "36288",
    "message bits stored, ratio bits stored": "18144 6048",
    "adders per edge": "3.83",
    "bits of table, one for every lookup": "160 967680",
    "message bits for a word at 2.5 dB": "235355",
    "three inputs, half tanh, product, ratio": "0.7616 -0.4621 0.9051 -0.3186 -0.660",
    "three inputs, two at a time": "-0.735 -0.660",
    "one weak input": "0.0999 0.9984",
    "iteration 2, into A, out of A": "-5.874 -3.087 5.114 / -2.964 -4.730 3.027",
    "length 2000, edges, checks, lookups, adders, message bits": "8000 1000 16000 31000 80000",
    "exercise, ratios 1.5 and -0.5": "-0.314",
    "exercise, 10 and 10": "9.307",
    "exercise, messages of bits 1 and 2 in iterations 2 to 5": "3,3 4,5 6,6 7,8",
    "exercise, five checks in a chain, first exact iteration": "5 5 4 4 3 3 3 4 4 5 5",
    "exercise, messages of 4 bits": "24192 16128",
}

if __name__ == "__main__":
    main()
