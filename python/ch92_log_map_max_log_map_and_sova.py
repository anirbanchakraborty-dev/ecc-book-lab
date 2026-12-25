"""Reproduce the numbers in chapter 92 of Error Correction Coding, "Log-MAP, Max-Log-MAP and SOVA".

Every line printed carries the value computed here and the value the chapter prints, and the script
exits with an error at the first line where the two disagree. It needs Python 3.10 or later and its
standard library only. The simulated error rates are read from the records in data/ch92/, which
ch92_simulation.py makes.

Metrics are logarithms and the larger one is the better one. On the small trellis with hard
decisions a metric counts agreements, in units of ln 9, so its values are whole numbers.
"""

import math
from itertools import product
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import head, show
from ch83_the_viterbi_algorithm import NAMES
from ch91_bcjr_and_map_decoding import RECEIVED, bcjr, flips, ratio, recursive, shift_register, words

DATA = Path(__file__).resolve().parent.parent / "data" / "ch92"
INF = math.inf
UNIT = math.log(9)                              # ln((1 - p) / p) for p = 0.1
FOUR = (7, 4, 6, 3)                             # agreements of the messages 000, 001, 010, 011
WEAK = (0, 0, 0, 0, 0, 0, 0, 1, 1, 0)           # the word on which the first SOVA rule is too large
OTHER = (0, 0, 0, 0, 0, 0, 1, 0, 1, 0)          # the word of an exercise
TOLD = (0, 0, 0, 0, 0, 0, 0, 1, 1, 1)           # the word whose third bit depends on the channel value
TABLES = ((4, 1.0, 8), (8, 0.5, 16), (16, 0.25, 32))   # entries, step, entries are multiples of 1 / this
POINTS = (0, 1, 2, 3, 4)
BINS = 12


def correction(d):
    return math.log1p(math.exp(-d))


def star(a, b):
    """ln(exp(a) + exp(b))"""
    return max(a, b) + correction(abs(a - b))


def entries(size, step, parts):
    """The value at the middle of each interval, rounded to the nearest multiple of 1 / parts."""
    return [math.floor(correction((i + 0.5) * step) * parts + 0.5) / parts for i in range(size)]


def looked_up(d, table, step):
    i = math.floor(d / step)
    return table[i] if i < len(table) else 0.0


def constant(d):
    return 0.5 if d <= 1.5 else 0.0


def hard(received, unit=1):
    """Branch metric on hard decisions: one unit for each output bit that agrees."""
    return lambda t, u, x, y: unit * ((x == received[2 * t]) + (y == received[2 * t + 1]))


def soft(values, factor=1):
    """Branch metric on received values, with bit 0 sent as +1 and bit 1 as -1."""
    return lambda t, u, x, y: factor * ((1 - 2 * x) * values[2 * t] + (1 - 2 * y) * values[2 * t + 1])


def primed(weigh, k, prior):
    """The metric with the logarithm of the prior added, prior being the ratio of each message bit."""
    return lambda t, u, x, y: weigh(t, u, x, y) + (prior[t] if t < k and u == 0 else 0)


def passes(trellis, k, weigh, join):
    """Forward metrics, backward metrics and the output of each message bit."""
    forward = [{0: 0}]
    for t, rows in enumerate(trellis):
        new = {}
        for a, b, u, x, y in rows:
            value = forward[-1][a] + weigh(t, u, x, y)
            new[b] = join(new[b], value) if b in new else value
        forward.append(new)
    backward, out = [{0: 0}], []
    for t in range(len(trellis) - 1, -1, -1):
        new, side = {}, {}
        for a, b, u, x, y in trellis[t]:
            value = backward[0][b] + weigh(t, u, x, y)
            new[a] = join(new[a], value) if a in new else value
            whole = forward[t][a] + value
            side[u] = join(side[u], whole) if u in side else whole
        backward.insert(0, new)
        if t < k:
            out.insert(0, side[0] - side[1])
    return forward, backward, out


def sova(trellis, k, weigh, second=False, log=None):
    """The Viterbi algorithm with a reliability for every message bit of every survivor.

    At a merge the reliabilities are lowered where the two paths' bits differ, and with second set
    also where they agree. A tie keeps the branch that is listed first. It returns the metric of the
    path kept at the end and its bits as signed reliabilities, positive for bit 0.
    """
    now = {0: (0, (), ())}
    for t, rows in enumerate(trellis):
        new = {}
        for a, b, u, x, y in rows:
            metric, bits, trust = now[a]
            path = (metric + weigh(t, u, x, y), bits + (u,), trust + (INF,))
            if b not in new:
                new[b] = path
                continue
            keep, drop = (path, new[b]) if path[0] > new[b][0] else (new[b], path)
            gap = keep[0] - drop[0]
            lowered = []
            for i, trusted in enumerate(keep[2]):
                if keep[1][i] != drop[1][i]:
                    trusted = min(trusted, gap)
                elif second:
                    trusted = min(trusted, gap + drop[2][i])
                lowered.append(trusted)
            new[b] = (keep[0], keep[1], tuple(lowered))
            if log is not None:
                log.append((t + 1, b, keep, drop, gap, new[b][2]))
        now = new
    metric, bits, trust = now[0]
    return metric, [r if u == 0 else -r for u, r in zip(bits, trust)][:k]


def best_paths(trellis, k, weigh):
    """The best metric with each value of each message bit, over a list of all paths."""
    best = [[-INF, -INF] for _ in range(k)]
    for bits, out in words(trellis):
        total = sum(weigh(t, bits[t], out[2 * t], out[2 * t + 1]) for t in range(len(trellis)))
        for i in range(k):
            best[i][bits[i]] = max(best[i][bits[i]], total)
    return best


def listed(numbers, form="{:.3f}"):
    return " ".join(form.format(x) for x in numbers)


def states(place):
    return " ".join(f"{NAMES[s]}:{place[s]}" for s in sorted(place))


def text(bits):
    return "".join(map(str, bits))


def records(name):
    lines = (DATA / f"{name}.txt").read_text(encoding="utf-8").splitlines()
    return [line.split() for line in lines if not line.startswith("#")]


def opening():
    head("Weights and their logarithms")
    show("weights of the four words", " ".join(f"{9 ** d:,}" for d in FOUR), "4,782,969 6,561 531,441 729")
    show("their sum", f"{sum(9 ** d for d in FOUR):,}", "5,321,700")
    show("their logarithms", listed(d * UNIT for d in FOUR), "15.381 8.789 13.183 6.592")
    show("logarithm of the two largest together", f"{star(7 * UNIT, 6 * UNIT):.3f}", "15.486")
    show("the correction in it", f"{correction(UNIT):.3f}", "0.105")
    total = 7 * UNIT
    for d in FOUR[1:]:
        total = star(total, d * UNIT)
    show("logarithm of the sum of all four", f"{total:.3f} {math.log(5321700):.3f}", "15.487 15.487")
    show("largest logarithm alone", f"{7 * UNIT:.3f}", "15.381")
    show("added by the other three together", f"{total - 7 * UNIT:.3f}", "0.107")
    trellis = shift_register(1000)
    received = [int(i % 10 == 9) for i in range(2 * len(trellis))]
    chance = (math.log(0.01), math.log(0.09), math.log(0.81))
    now = {0: 0.0}
    for t, rows in enumerate(trellis):
        new = {}
        for a, b, _, x, y in rows:
            agree = (x == received[2 * t]) + (y == received[2 * t + 1])
            value = now[a] + chance[agree] + (math.log(0.5) if t < 1000 else 0)
            new[b] = star(new[b], value) if b in new else value
        now = new
    show("natural and common logarithm at the end of the long block",
         f"{now[0]:.1f} {now[0] / math.log(10):.1f}", "-1340.8 -582.3")


def corrections():
    head("The correction")
    show("correction at 0, 1, 2 and 4", listed(correction(d) for d in range(3)) + f" {correction(4):.3f}",
         "0.693 0.313 0.127 0.018")
    grid = [i / 1000 for i in range(10001)]
    show("falls from each grid point to the next", all(correction(a) > correction(b) for a, b in zip(grid, grid[1:])), True)
    show("eight entries", listed(entries(8, 0.5, 16), "{:.4f}"),
         "0.5625 0.3750 0.2500 0.1875 0.1250 0.0625 0.0625 0.0000")
    found = []
    for size, step, parts in TABLES:
        table = entries(size, step, parts)
        found.append(max((abs(looked_up(d, table, step) - correction(d)), -d) for d in grid))
    show("largest error with 4, 8 and 16 entries", listed((e for e, _ in found), "{:.4f}"), "0.1931 0.1306 0.0681")
    show("where it is found", listed((-d for _, d in found), "{:.1f}"), "0.0 0.0 0.0")
    worst = max((abs(constant(d) - correction(d)), d) for d in grid)
    show("largest error of the constant, and where", f"{worst[0]:.4f} {worst[1]:.1f}", "0.2986 1.5")
    show("largest error of the maximum alone", f"{max(correction(d) for d in grid):.4f}", "0.6931")
    many = [star(math.log(n), 0) - math.log(n + 1) for n in range(1, 100)]
    show("n equal numbers give ln n more, largest rounding error below 1e-12", max(map(abs, many)) < 1e-12, True)


def small_trellis():
    head("The small trellis in logarithms")
    trellis = recursive(3)
    forward, backward, out = passes(trellis, 3, hard(RECEIVED, UNIT), star)
    show("log-MAP outputs", listed(out), "-2.092 4.486 -2.080")
    _, _, sums = bcjr(trellis, 3, flips(RECEIVED, 0.1))
    show("largest difference from chapter 91 below 1e-12",
         max(abs(a - ratio(s)) for a, s in zip(out, sums)) < 1e-12, True)
    forward, backward, out = passes(trellis, 3, hard(RECEIVED), max)
    for t in range(1, 6):
        show(f"max forward, tick {t}", states(forward[t]),
             ("", "00:1 10:1", "00:2 01:3 10:2 11:1", "00:4 01:4 10:4 11:3", "00:6 01:5", "00:8")[t])
    for t in range(5):
        show(f"max backward, tick {t}", states(backward[t]),
             ("00:8", "00:6 10:7", "00:5 01:5 10:4 11:3", "00:4 01:2 10:1 11:1", "00:2 01:0")[t])
    show("best agreements with bit 0 and bit 1", " ".join(f"{a}/{b}" for a, b in best_paths(trellis, 3, hard(RECEIVED))),
         "7/8 8/6 7/8")
    show("max-log-MAP outputs in units of ln 9", listed(out, "{}"), "-1 2 -1")
    show("max-log-MAP outputs", listed(x * UNIT for x in out), "-2.197 4.394 -2.197")
    worst = same = agree = ties = lost = 0
    for word in product((0, 1), repeat=10):
        _, _, top = passes(trellis, 3, hard(word), max)
        same += top == [a - b for a, b in best_paths(trellis, 3, hard(word))]
        _, _, full = passes(trellis, 3, hard(word, UNIT), star)
        worst = max([worst] + [abs(a * UNIT - b) for a, b in zip(top, full)])
        metric, path = sova(trellis, 3, hard(word))
        agree += all(a == 0 or (a > 0) == (b > 0) for a, b in zip(top, path))
        ties += 0 in top
        lost += any(a * b < 0 for a, b in zip(top, full))
    show("words where the output is the difference of two best paths", same, 1024)
    show("words where every nonzero output has the sign of the path kept", agree, 1024)
    show("words with an output of 0", ties, 264)
    show("largest gap between the outputs, and its bound", f"{worst:.3f} {math.log(4):.3f}", "0.798 1.386")
    show("words with a decision that differs at p = 0.1", lost, 0)


def channel_value():
    head("The channel's scale")
    trellis = recursive(3)
    for flip, unit, stated in ((0.1, UNIT, "-2.092 4.486 -2.080"), (0.2, math.log(4), "-1.168 2.922 -1.108")):
        show(f"log-MAP told p = {flip}", listed(passes(trellis, 3, hard(RECEIVED, unit), star)[2]), stated)
    right = passes(trellis, 3, hard(RECEIVED, UNIT), star)[2]
    show("first output if it scaled", f"{right[0] * math.log(4) / UNIT:.3f}", "-1.320")
    top = passes(trellis, 3, hard(RECEIVED), max)[2]
    show("max-log-MAP told p = 0.2", listed(x * math.log(4) for x in top), "-1.386 2.773 -1.386")
    changed = 0
    for word in product((0, 1), repeat=10):
        a = passes(trellis, 3, hard(word, UNIT), star)[2]
        b = passes(trellis, 3, hard(word, math.log(1.5)), star)[2]
        changed += any(x * y < 0 and min(abs(x), abs(y)) > 1e-9 for x, y in zip(a, b))
    show("words with a decision that changes from p = 0.1 to p = 0.4", changed, 128)
    show("one of them, told 0.1", listed(passes(trellis, 3, hard(TOLD, UNIT), star)[2]), "2.302 6.582 -1.504")
    show("the same, told 0.4", listed(passes(trellis, 3, hard(TOLD, math.log(1.5)), star)[2]), "0.690 1.079 0.131")
    show("the same, max-log-MAP", listed(passes(trellis, 3, hard(TOLD), max)[2], "{}"), "1 3 -1")
    show("agreements of the eight words", " ".join(
        str(sum(a == b for a, b in zip(out, TOLD))) for _, out in words(trellis)), "7 8 4 5 7 2 4 3")


def merges(word):
    log = []
    metric, first = sova(recursive(3), 3, hard(word), log=log)
    _, second = sova(recursive(3), 3, hard(word), second=True)
    return metric, first, second, sorted(log)


def reliabilities():
    head("SOVA by hand")
    metric, first, second, log = merges(RECEIVED)
    stated = ("101 over 000 by 1: 1 inf 1", "010 over 111 by 3: 3 inf 3", "100 over 001 by 1: 1 inf 1",
              "110 over 011 by 1: 1 inf 1", "1010 over 0101 by 2: 1 2 1 2", "1000 over 1101 by 1: 1 1 1 1",
              "10100 over 10001 by 3: 1 2 1 2 3")
    for (t, s, keep, drop, gap, trust), want in zip(log, stated):
        show(f"tick {t}, state {NAMES[s]}", f"{text(keep[1])} over {text(drop[1])} by {gap}: {listed(trust, '{}')}", want)
    show("number of merges", len(log), 7)
    show("metric and outputs, both rules", f"{metric}: {listed(first, '{}')}, {listed(second, '{}')}", "8: -1 2 -1, -1 2 -1")
    metric, first, second, log = merges(WEAK)
    stated = ("000 over 101 by 5: 5 inf 5", "010 over 111 by 1: 1 inf 1", "001 over 100 by 1: 1 inf 1",
              "011 over 110 by 1: 1 inf 1", "0000 over 0101 by 3: 5 3 5 3", "0010 over 0111 by 3: 1 3 1 3",
              "00000 over 00101 by 1: 5 3 1 3 1")
    for (t, s, keep, drop, gap, trust), want in zip(log, stated):
        show(f"tick {t}, state {NAMES[s]}", f"{text(keep[1])} over {text(drop[1])} by {gap}: {listed(trust, '{}')}", want)
    show("outputs of the two rules", f"{listed(first, '{}')}, {listed(second, '{}')}", "5 3 1, 2 3 1")
    show("max-log-MAP outputs", listed(passes(recursive(3), 3, hard(WEAK), max)[2], "{}"), "2 3 1")
    show("agreements of the eight words", " ".join(
        str(sum(a == b for a, b in zip(out, WEAK))) for _, out in words(recursive(3))), "8 7 5 4 6 3 3 4")

    head("The two rules on every word")
    equal = larger = below = 0
    for word in product((0, 1), repeat=10):
        top = [abs(x) for x in passes(recursive(3), 3, hard(word), max)[2]]
        one = [abs(x) for x in sova(recursive(3), 3, hard(word))[1]]
        equal += [abs(x) for x in sova(recursive(3), 3, hard(word), True)[1]] == top
        larger += any(a > b for a, b in zip(one, top))
        below += any(a < b for a, b in zip(one, top))
    show("words where the second rule gives the max-log-MAP reliabilities", equal, 1024)
    show("words where the first rule is larger, and smaller, somewhere", f"{larger} {below}", "388 0")
    equal = below = cases = 0
    for build in (recursive, shift_register):
        for k in range(1, 9):
            for shift in range(12):
                values = [((37 * i * i + 11 * i + 5 * shift) % 23 - 11) / 4 for i in range(2 * k + 4)]
                prior = [((7 * i + shift) % 9 - 4) / 2 for i in range(k)]
                weigh = primed(soft(values), k, prior)
                top = [abs(x) for x in passes(build(k), k, weigh, max)[2]]
                equal += [abs(x) for x in sova(build(k), k, weigh, True)[1]] == top
                below += any(abs(a) < b for a, b in zip(sova(build(k), k, weigh)[1], top))
                cases += 1
    show("soft blocks with priors: tested, equal, smaller somewhere", f"{cases} {equal} {below}", "192 192 0")


def splitting():
    head("Parts of the output")
    trellis = recursive(3)
    full = passes(trellis, 3, hard(RECEIVED, UNIT), star)[2]
    top = passes(trellis, 3, hard(RECEIVED), max)[2]
    system = [1 - 2 * RECEIVED[2 * t] for t in range(3)]
    show("systematic parts in units of ln 9", listed(system, "{}"), "1 1 1")
    show("extrinsic, max-log-MAP in units of ln 9", listed((a - b for a, b in zip(top, system)), "{}"), "-2 1 -2")
    show("extrinsic, max-log-MAP", listed((a - b) * UNIT for a, b in zip(top, system)), "-4.394 2.197 -4.394")
    show("extrinsic, log-MAP", listed(a - b * UNIT for a, b in zip(full, system)), "-4.289 2.289 -4.277")
    kept = cases = 0
    for t in range(3):
        for prior in (-3, 0, 2):
            for flip in (0, 1):
                word = list(RECEIVED)
                word[2 * t] ^= flip
                ratios = [0, 0, 0]
                ratios[t] = prior
                out = passes(trellis, 3, primed(hard(word), 3, ratios), max)[2][t]
                kept += out - prior - (1 - 2 * word[2 * t]) == top[t] - system[t]
                cases += 1
    show("changes of a bit's own prior and value that leave its extrinsic part", f"{kept} of {cases}", "18 of 18")


def ratio_of(row, base):
    """Ratio of two decoders' wrong bits and the half width of its 95 percent interval, from whole messages."""
    r = row[0] / base[0]
    cross = (row[2] + base[2] - row[3]) / 2
    return r, 1.96 * math.sqrt(row[2] - 2 * r * cross + r * r * base[2]) / base[0]


def errors():
    table = {}
    for db, messages, name, *counts in records("errors"):
        table[int(db), name] = [int(c) for c in counts] + [int(messages)]
    return table


def simulated():
    head("Simulated error rates")
    table = errors()
    show("messages", f"{sum(table[p, 'log'][4] for p in POINTS):,}", "780,000")
    show("wrong bits of log-MAP", " ".join(f"{table[p, 'log'][0]:,}" for p in POINTS),
         "3,245,975 1,637,131 1,572,702 890,752 364,816")
    show("bit error rate of log-MAP", listed((table[p, "log"][0] / table[p, "log"][4] / 1000 for p in POINTS), "{:.2e}"),
         "8.11e-02 4.09e-02 1.57e-02 4.45e-03 9.12e-04")
    for name, stated in (("table", "1.001 1.001 1.001 1.000 1.000"), ("constant", "1.014 1.010 1.007 1.003 1.002"),
                         ("max", "1.065 1.046 1.027 1.014 1.007"), ("double", "1.032 1.023 1.013 1.007 1.004"),
                         ("half", "1.215 1.225 1.173 1.096 1.040")):
        found = [ratio_of(table[p, name], table[p, "log"]) for p in POINTS]
        show(f"wrong bits over those of log-MAP, {name}", listed((r for r, _ in found)), stated)
        show(f"widest half interval, {name}", f"{max(h for _, h in found):.4f}",
             {"table": "0.0004", "constant": "0.0008", "max": "0.0011", "double": "0.0010", "half": "0.0020"}[name])
    slope = math.log10(table[2, "log"][0] / table[2, "log"][4] / (table[3, "log"][0] / table[3, "log"][4]))
    show("decibels that the max-log ratio is worth at 2 dB",
         f"{math.log10(table[2, 'max'][0] / table[2, 'log'][0]) / slope:.2f}", "0.02")
    show("SOVA counts equal those of max-log-MAP",
         all(table[p, "max"] == table[p, "sova1"] == table[p, "sova2"] for p in POINTS), True)
    rows = [[float(x) for x in row] for row in records("sova")]
    show("bits where SOVA decides otherwise than max-log-MAP", int(sum(r[2] for r in rows)), 0)
    show("percent of bits with a larger reliability", listed((r[3] / r[1] / 10 for r in rows), "{:.1f}"),
         "40.0 36.9 33.0 28.9 24.9")
    show("percent by which the average reliability is larger", listed((100 * r[4] / r[5] for r in rows), "{:.1f}"),
         "19.3 13.9 9.6 6.5 4.4")


def best_factors():
    """The factor with the smallest average loss, for each point and decoder, from each of twenty parts."""
    found = {}
    for db, name, _, *sums in records("loss"):
        sums = [float(x) for x in sums]
        i = min(range(1, len(sums) - 1), key=sums.__getitem__)
        a, b, c = sums[i - 1:i + 2]
        found.setdefault((int(db), name), []).append(0.40 + 0.05 * (i + (a - c) / (2 * (a - 2 * b + c))))
    result = {}
    for key, values in found.items():
        mean = sum(values) / len(values)
        spread = math.sqrt(sum((x - mean) ** 2 for x in values) / (len(values) - 1))
        result[key] = mean, 2.093 * spread / math.sqrt(len(values))
    return result


def bins():
    found = {}
    for db, name, i, size, miss, told in records("bins"):
        found[int(db), name, int(i)] = int(size), int(miss), float(told)
    return found


def confidence():
    head("Stated and observed error shares")
    table = bins()
    for name, stated in (("log", "1,275,529 2,026 0.00164 0.00159"), ("max", "2,068,893 11,187 0.00162 0.00541"),
                         ("sova1", "3,081,439 33,796 0.00160 0.01097")):
        size, miss, told = table[0, name, 6]
        show(f"0 dB, magnitudes from 6 to 7, {name}", f"{size:,} {miss:,} {told / size:.5f} {miss / size:.5f}", stated)
    for name, stated in (("log", "0.0118 0.0118"), ("max", "0.0117 0.0312"), ("sova1", "0.0116 0.0392")):
        size, miss, told = table[0, name, 4]
        show(f"0 dB, magnitudes from 4 to 5, {name}, stated and observed", f"{told / size:.4f} {miss / size:.4f}", stated)
    size, miss, told = table[3, "max", 6]
    show("3 dB, magnitudes from 6 to 7, max, observed over stated", f"{miss / told:.1f}", "1.4")
    worst = [abs(m / t - 1) for (p, n, i), (s, m, t) in table.items() if n == "log" and m >= 1000]
    show("log-MAP bins with 1,000 errors, and largest relative difference", f"{len(worst)} {max(worst):.3f}", "44 0.043")

    head("The factor")
    table = best_factors()
    for name, stated in (("log", "1.00 1.00 1.00 1.00 1.00"), ("max", "0.74 0.83 0.90 0.94 0.97"),
                         ("sova1", "0.71 0.78 0.85 0.90 0.95")):
        show(f"best factor, {name}", listed((table[p, name][0] for p in POINTS), "{:.2f}"), stated)
    show("widest half interval", f"{max(h for _, h in table.values()):.4f}", "0.0013")
    show("largest distance of the log-MAP factor from 1", f"{max(abs(table[p, 'log'][0] - 1) for p in POINTS):.4f}", "0.0018")
    sums = {}
    for db, name, _, *values in records("loss"):
        old = sums.get((int(db), name), [0.0] * len(values))
        sums[int(db), name] = [a + float(b) for a, b in zip(old, values)]
    show("average loss at 0 dB: log-MAP, max-log-MAP with 1 and with 0.75",
         listed((x / 4e7 for x in (sums[0, "log"][12], sums[0, "max"][12], sums[0, "max"][7])), "{:.4f}"),
         "0.3649 0.3894 0.3770")
    gains = []
    for p in POINTS:
        lost = sums[p, "max"][12] - sums[p, "log"][12]
        gains.append(100 * (sums[p, "max"][12] - min(sums[p, "max"])) / lost)
    show("percent of the difference recovered by the best factor of the grid", listed(gains, "{:.0f}"), "51 38 28 18 2")


def count(size, kept=0, second=False):
    """Operations of one message tick with the given number of states, done as the text describes.

    The result holds log-MAP or max-log-MAP additions and joins, then for the Viterbi part additions
    and selections, and for the SOVA part comparisons of bits, additions and minimums.
    """
    adds = joins = 0
    for _ in range(size):                       # forward: two additions and one join for each state
        adds += 2
        joins += 1
    for _ in range(size):                       # backward: the same
        adds += 2
        joins += 1
    for _ in range(2):                          # one value of the bit: size branches
        adds += size
        joins += size - 1
    adds += 1
    bits = extra = least = 0
    for _ in range(size):
        for _ in range(kept):
            bits += 1
            extra += second
            least += 1
    return adds, joins, 2 * size, size, bits, extra, least


def work():
    head("Operations of one message tick")
    for size, stated in ((4, "25 14 8 4"), (8, "49 30 16 8"), (64, "385 254 128 64")):
        found = count(size)
        show(f"{size} states: additions, joins, Viterbi additions, selections", listed(found[:4], "{}"), stated)
        show("the formulas 6S + 1 and 4S - 2", f"{6 * size + 1} {4 * size - 2}", " ".join(stated.split()[:2]))
    show("4 states, 20 kept ticks: bit comparisons, additions, minimums", listed(count(4, 20, True)[4:], "{}"), "80 80 80")


def examples():
    head("Examples and exercises")
    table = entries(8, 0.5, 16)
    values = sorted((d * UNIT for d in FOUR), reverse=True)
    total = values[0]
    steps = []
    for v in values[1:]:
        steps.append((total - v, looked_up(total - v, table, 0.5)))
        total += steps[-1][1]
    show("differences met", listed(d for d, _ in steps), "2.197 6.717 8.914")
    show("entries read", listed((e for _, e in steps), "{:.3f}"), "0.125 0.000 0.000")
    show("result and its error", f"{total:.3f} {total - math.log(5321700):.3f}", "15.506 0.018")
    trellis = recursive(3)
    weigh = primed(hard(RECEIVED, UNIT), 3, (UNIT, 0, 0))
    show("prior 0.9 for the first bit, log-MAP", f"{passes(trellis, 3, weigh, star)[2][0]:.3f}", "0.105")
    weigh = primed(hard(RECEIVED), 3, (1, 0, 0))
    show("prior 0.9 for the first bit, max-log-MAP", passes(trellis, 3, weigh, max)[2][0], 0)
    weigh = primed(hard(RECEIVED, 2), 3, (1, 0, 0))
    show("the same with the channel part doubled", passes(trellis, 3, weigh, max)[2][0], -1)
    show("scaled value 0.74 times 5", f"{0.74 * 5:.2f}", "3.70")
    show("its error probability before and after",
         f"{1 / (1 + math.exp(5)):.4f} {1 / (1 + math.exp(3.7)):.4f}", "0.0067 0.0241")
    show("max-star of 2 and 2.5, with the exact correction and the constant",
         f"{star(2, 2.5):.3f} {2.5 + constant(0.5):.3f}", "2.974 3.000")
    show("eight equal numbers", f"{math.log(8):.3f}", "2.079")
    metric, first, second, log = merges(OTHER)
    t, s, keep, drop, gap, trust = log[-1]
    show("last merge of the other word", f"{text(keep[1])} over {text(drop[1])} by {gap}, first bit {keep[2][0]} and {drop[2][0]}",
         "00000 over 01111 by 2, first bit 5 and 1")
    show("its first bit by the two rules", f"{first[0]} {second[0]}", "5 3")
    show("agreements of its eight words", " ".join(
        str(sum(a == b for a, b in zip(out, OTHER))) for _, out in words(trellis)), "8 5 5 6 4 3 5 4")


def main():
    opening()
    corrections()
    small_trellis()
    channel_value()
    reliabilities()
    splitting()
    simulated()
    confidence()
    work()
    examples()
    print("All chapter 92 numbers reproduced.")


if __name__ == "__main__":
    main()
