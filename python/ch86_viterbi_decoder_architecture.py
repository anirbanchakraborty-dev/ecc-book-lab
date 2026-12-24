"""Reproduce the numbers in chapter 86 of Error Correction Coding, "Viterbi Decoder Architecture".

    python3 python/ch86_viterbi_decoder_architecture.py

It needs Python 3.10 or later and the standard library. Each line prints a computed value beside the
value stated in the chapter, which stands under the same label in data/ch86/stated.txt. The script stops
with a non-zero exit status at the first disagreement, and it fails if a stated value is never computed.

A code of rate 1/2 is a triple (g1, g2, m) of two generators, newest message bit first, and a memory. An
output pair is the number 2 v1 + v2, and the branch into state s that drops the bit d has the pair of the
register contents 2 s + d. Path metrics are whole numbers that start equal. The searches cover the cases
that their lines name, and a passing line is no proof. The error rates come from the counts in data/ch86/,
which ch86_simulation.py repeats, and the gate counts and the bench totals from the records there, which
synth/synth_viterbi.py and tb/viterbi/run_viterbi.py repeat.
"""

import json
import math
import random
import sys
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import head
from ch83_the_viterbi_algorithm import crossing, interval, price

DATA = Path(__file__).resolve().parent.parent / "data" / "ch86"
SMALL = (0o5, 0o7, 2)
SEVEN = (0o171, 0o133, 6)
CODES = [("5/7", SMALL), ("15/17", (0o15, 0o17, 3)), ("23/35", (0o23, 0o35, 4)), ("171/133", SEVEN)]
STATED, USED = {}, set()


def read_stated():
    rows = (DATA / "stated.txt").read_text().splitlines()
    STATED.update(row.rsplit(": ", 1) for row in rows if row and not row.startswith("#"))


def show(label, value):
    stated = STATED.get(label, "nothing")
    USED.add(label)
    print(f"{label}: {value} (chapter: {stated}) {'ok' if value == stated else 'DIFFERS'}")
    if value != stated:
        sys.exit(1)


def listed(form, values):
    return " ".join(format(v, form) for v in values)


def output(code, contents):
    """The output pair 2 v1 + v2 of the encoder with the given register contents."""
    g1, g2, _ = code
    return 2 * ((contents & g1).bit_count() % 2) + (contents & g2).bit_count() % 2


def branches(code):
    """For each state the two branches into it, as pairs of the state before and the output pair."""
    size = 1 << code[2]
    return [[((2 * s + d) % size, output(code, 2 * s + d)) for d in (0, 1)] for s in range(size)]


def costs(y1, y2):
    """The four branch metrics of two quantized values, by output pair."""
    return [max(0, -y1 if v < 2 else y1) + max(0, -y2 if v % 2 == 0 else y2) for v in range(4)]


def tick(into, metrics, cost):
    """One tick: the new metrics, the dropped bits and the differences of the second sums and the first."""
    sums = [(metrics[a] + cost[va], metrics[b] + cost[vb]) for (a, va), (b, vb) in into]
    return [min(x) for x in sums], [int(x[1] < x[0]) for x in sums], [x[1] - x[0] for x in sums]


def least_weights(code):
    """The least weight of a path from the zero state into each state."""
    into, size = branches(code), 1 << code[2]
    best = [0] + [math.inf] * (size - 1)
    while True:
        new = [min(best[a] + v.bit_count() for a, v in pair) for pair in into]
        new[0] = 0
        if new == best:
            return best
        best = new


def free_distance(code):
    """The least weight of a path that leaves the zero state and returns to it, which it does from state 1."""
    return least_weights(code)[1] + output(code, 1).bit_count()


def round_trip(code, x, y):
    """The least weight of a path from the zero state to itself whose last two ticks drop y and then x."""
    size = 1 << code[2]
    before = (2 * x + y) % size
    return (least_weights(code)[before] + output(code, 2 * x + y).bit_count() + output(code, x).bit_count())


def part_tick():
    head("the work of one tick")
    states = 1 << 6
    show("64 states: additions, comparisons, decision bits", listed("d", [2 * states, states, states]))


def part_branch():
    head("branch metrics")
    show("received +3 -2: metrics of 00 01 10 11", listed("d", costs(3, -2)))
    show("received -1 +3: metrics of 00 01 10 11", listed("d", costs(-1, 3)))
    for q in (3, 4):
        top = (1 << (q - 1)) - 1
        levels = range(-top, top + 1)
        checked = agree = halves = paired = 0
        for y1 in levels:
            for y2 in levels:
                cost = costs(y1, y2)
                paired += cost[0] + cost[3] == cost[1] + cost[2] == abs(y1) + abs(y2) and min(cost) == 0
                for v in range(4):
                    word = (v >> 1, v & 1)
                    checked += 1
                    agree += cost[v] == price(word, (y1, y2))
                    match = (1 - 2 * word[0]) * y1 + (1 - 2 * word[1]) * y2
                    halves += 2 * cost[v] == abs(y1) + abs(y2) - match
        show(f"{q} bits: received pairs, metrics, equal to the sum of contradicted magnitudes",
             f"{len(levels) ** 2} {checked} {agree}")
        show(f"{q} bits: metrics equal to the correlation form", str(halves))
        show(f"{q} bits: pairs with opposite metrics adding to the magnitudes and a smallest metric 0", str(paired))


def part_butterfly():
    head("butterflies")
    for name, code in CODES:
        half = 1 << (code[2] - 1)
        shape, count = 0, [0] * 4
        for j in range(half):
            pairs = [output(code, 2 * s + d) for s in (j, j + half) for d in (0, 1)]
            shape += pairs == [pairs[0], 3 - pairs[0], 3 - pairs[0], pairs[0]]
            count[pairs[0]] += 1
        show(f"{name}: butterflies, with labels c and its opposite", f"{half} {shape}")
        show(f"{name}: butterflies with first label 00 01 10 11", listed("d", count))
    first = [output(SEVEN, 2 * j) for j in range(32)]
    for row in range(4):
        show(f"171/133: first labels of butterflies {8 * row} to {8 * row + 7}",
             listed("02b", first[8 * row:8 * row + 8]))


def part_select():
    head("one add, compare and select in bits")
    metric0, cost0, metric1, cost1, w = 66, 3, 61, 0, 6
    sum0, sum1 = (metric0 + cost0) % 64, (metric1 + cost1) % 64
    gap = (sum1 - sum0) % 64
    show("true sums", f"{metric0 + cost0} {metric1 + cost1}")
    show("stored metrics 66 and 61", f"{metric0 % 64:06b} {metric1 % 64:06b}")
    show("stored sums", f"{sum0:06b} {sum1:06b}")
    show("difference and its sign bit", f"{gap:06b} {gap >> (w - 1)}")


def reachable(code, top):
    """All vectors of path metrics less their minimum that equal metrics lead to, with the extremes met."""
    into = branches(code)
    prices = [costs(a, b) for a in range(-top, top + 1) for b in range(-top, top + 1)]
    start = (0,) * len(into)
    seen, now, spread, widest = {start}, [start], 0, 0
    while now:
        after = []
        for metrics in now:
            for cost in prices:
                new, _, gaps = tick(into, metrics, cost)
                low = min(new)
                spread = max(spread, max(new) - low)
                widest = max(widest, max(map(abs, gaps)))
                key = tuple(v - low for v in new)
                if key not in seen:
                    seen.add(key)
                    after.append(key)
        now = after
    return len(seen), spread, widest


def strong_zeros(code, top, ticks):
    """Spread and largest compared difference after each tick of full strength zeros."""
    into, metrics, found = branches(code), [0] * (1 << code[2]), []
    for _ in range(ticks):
        metrics, _, gaps = tick(into, metrics, costs(top, top))
        found.append((max(metrics) - min(metrics), max(map(abs, gaps))))
    return metrics, found


def part_spread():
    head("the spread of the path metrics")
    show("5/7: least weights into states 00 01 10 11", listed("d", least_weights(SMALL)))
    for name, code in CODES:
        weights = least_weights(code)
        show(f"{name}: memory, D, free distance", f"{code[2]} {max(weights)} {free_distance(code)}")
    far = [s for s, w in enumerate(least_weights(SEVEN)) if w == 8]
    show("171/133: states of weight 8", listed("06b", far))
    for name, code, top in (("5/7", SMALL, 1), ("5/7", SMALL, 3), ("15/17", CODES[1][1], 1)):
        show(f"{name}, largest value {top}: sets of differences, largest spread, largest compared difference",
             listed("d", reachable(code, top)))
    metrics, _ = strong_zeros(SMALL, 3, 20)
    show("5/7, value 3: metrics after 20 ticks of full strength zeros", listed("d", metrics))
    metrics, found = strong_zeros(SEVEN, 3, 40)
    show("171/133, value 3, full strength zeros: spread and compared difference reached", listed("d", found[-1]))
    show("171/133, value 3, full strength zeros: ticks until each is reached",
         listed("d", [1 + [f[i] for f in found].index(found[-1][i]) for i in (0, 1)]))
    show("171/133, value 3: metrics are 3 times the least weights",
         str(metrics == [3 * w for w in least_weights(SEVEN)]))


def noisy(ticks):
    """Quantized pairs of a random message of the code 171/133 at 3 dB, seven levels with step 0.45."""
    rng = random.Random(8600)
    state, sent = 0, []
    for _ in range(ticks):
        contents = rng.getrandbits(1) << 6 | state
        pair = output(SEVEN, contents)
        sent += [1 - 2 * (pair >> 1), 1 - 2 * (pair & 1)]
        state = contents >> 1
    sigma = 1 / math.sqrt(10 ** 0.3)
    levels = []
    for x in sent:
        size = (x + rng.gauss(0, sigma)) / 0.45
        level = math.floor(abs(size) + 0.5)
        levels.append(int(math.copysign(min(3, level), size)))
    return list(zip(levels[::2], levels[1::2]))


def noise_track():
    """Spread and largest compared difference per tick, for 200 ticks of noise and 40 of strong zeros."""
    into, metrics, track, gaps_seen = branches(SEVEN), [0] * 64, [], []
    for y1, y2 in noisy(200) + [(3, 3)] * 40:
        metrics, _, gaps = tick(into, metrics, costs(y1, y2))
        track.append((max(metrics) - min(metrics), max(map(abs, gaps))))
        gaps_seen.append(gaps)
    return track, gaps_seen


def part_modulo():
    head("wrapped metrics")
    track, gaps_seen = noise_track()
    show("171/133 in 200 ticks of noise: largest spread, largest compared difference",
         listed("d", [max(t[i] for t in track[:200]) for i in (0, 1)]))
    show("171/133 with 40 ticks of full strength zeros after it", listed("d", [max(t[i] for t in track) for i in (0, 1)]))
    for w in (4, 5, 6):
        wrong = [sum(((g % (1 << w)) >> (w - 1)) != (g < 0) for g in gaps) for gaps in gaps_seen]
        show(f"171/133, {w} bits: wrong decisions of 12800 in noise, of 2560 in zeros",
             f"{sum(wrong[:200])} {sum(wrong[200:])}")
    right = all((((x % (1 << w)) >> (w - 1)) == (x < 0)) == (-(1 << (w - 1)) <= x < 1 << (w - 1))
                for w in range(2, 9) for x in range(-(1 << w) + 1, 1 << w))
    show("sign bit right exactly from -2^(w-1) to 2^(w-1)-1, for w from 2 to 8", str(right))
    for name, code, top in (("5/7", SMALL, 3), ("171/133", SEVEN, 3), ("171/133", SEVEN, 7), ("171/133", SEVEN, 15)):
        bound = free_distance(code) * top
        show(f"{name}, largest value {top}: spread bounds, compared difference, metric bits",
             f"{2 * code[2] * top} {max(least_weights(code)) * top} {bound} {bound.bit_length() + 1}")
    metrics, _ = strong_zeros(SMALL, 3, 20)
    new, dropped, gaps = tick(branches(SMALL), metrics, costs(3, 3))
    show("5/7, metrics 0 9 6 9, received +3 +3: first and second sum of state 00", f"{new[0]} {new[0] + gaps[0]}")
    show("the difference in 5 bits and in 4 bits", f"{gaps[0] % 32:05b} {gaps[0] % 16:04b}")
    show("5/7, metrics 0 9 6 9, received +3 +3: new metrics", listed("d", new))
    show("171/133, value 3: the difference 30 in 6 bits and in 5 bits", f"{30:06b} {30:05b}")
    new, dropped, gaps = tick(branches(SMALL), [0, 4, 3, 1], costs(3, -2))
    show("5/7, metrics 0 4 3 1, received +3 -2: new metrics, dropped bits",
         listed("d", new) + " | " + listed("d", dropped))
    show("5/7, metrics 0 4 3 1, received +3 -2: second sums less first sums", listed("d", gaps))


def two_ticks(code, metrics, first, second):
    """Four sums into each state for two ticks: index 2x + y for the bit y dropped first and x second."""
    into, found = branches(code), []
    for s in range(1 << code[2]):
        sums = []
        for i in range(4):
            middle, later = into[s][i >> 1]
            start, earlier = into[middle][i & 1]
            sums.append(metrics[start] + first[earlier] + second[later])
        found.append(sums)
    return found


def part_radix():
    head("two ticks in one step")
    show("64 states, two ticks, radix 2: additions, comparisons", listed("d", [2 * 2 * 64, 2 * 64]))
    show("64 states, two ticks, radix 4: branch sums, path sums, comparisons in parallel, in a tree",
         listed("d", [16, 4 * 64, 6 * 64, 3 * 64]))
    show("64 states, three ticks, radix 8: branch sums, path sums, comparisons in parallel, in a tree",
         listed("d", [64, 8 * 64, 28 * 64, 7 * 64]))
    for name, code in CODES:
        show(f"{name}: weights of the three patterns of dropped bits 01 10 11",
             listed("d", [round_trip(code, *p) for p in ((0, 1), (1, 0), (1, 1))]))
    into, metrics, same, widest = branches(SEVEN), [0] * 64, 0, 0
    values = noisy(200) + [(3, 3)] * 40
    for t in range(0, 240, 2):
        first, second = costs(*values[t]), costs(*values[t + 1])
        middle, early, _ = tick(into, metrics, first)
        new, late, _ = tick(into, middle, second)
        for s, sums in enumerate(two_ticks(SEVEN, metrics, first, second)):
            index = 2 * late[s] + early[into[s][late[s]][0]]
            same += min(sums) == new[s] and sums.index(min(sums)) == index
            widest = max(widest, max(sums) - min(sums))
        metrics = new
    show("171/133: selections of 7680 equal to two steps of radix 2, largest difference of the four sums",
         f"{same} {widest}")


def read_counts(name):
    rows = [row.split() for row in (DATA / name).read_text().splitlines() if not row.startswith("#")]
    return rows


QUANTIZERS = ["unrounded", "seven levels", "eight levels", "fifteen levels"]


def rates():
    """For each signal-to-noise ratio the words and, for each decoder, its four counts."""
    table = []
    for row in read_counts("loss.txt"):
        words = int(row[1])
        table.append((float(row[0]), words, [[int(v) for v in row[2 + 4 * i:6 + 4 * i]] for i in range(4)]))
    return table


def log_ratio_error(counts, base, words):
    """Half the 95 percent interval of the logarithm of the ratio of two rates found on the same words."""
    a, b = counts[1] / words, base[1] / words
    spread = ((counts[2] / words - a * a) / (a * a) + (base[2] / words - b * b) / (b * b)
              - 2 * (counts[3] / words - a * b) / (a * b))
    return 1.96 * math.sqrt(spread / words)


def loss(i, level):
    """The loss of quantizer i in dB at a bit error rate, with half an interval.

    The interval is that of the ratio of the two rates, the larger of the two points around the crossing,
    divided by the slope of the unrounded curve there."""
    table = rates()
    curves = [[(x, c[k][1] / words / 1000) for x, words, c in table] for k in (0, i)]
    at = [crossing(points, level) for points in curves]
    j = max(n for n, (x, _) in enumerate(curves[0]) if x <= at[0])
    (x0, r0), (x1, r1) = curves[0][j:j + 2]
    slope = math.log(r0 / r1) / (x1 - x0)
    error = max(log_ratio_error(table[n][2][i], table[n][2][0], table[n][1]) for n in (j, j + 1))
    return at[1] - at[0], error / slope


def part_quantizer():
    head("quantized values")
    levels = lambda y, step, top: int(math.copysign(min(top, math.floor(abs(y) / step + 0.5)), y))
    show("step 0.45, largest value 3: levels of 1.13 -0.20 0.50 -1.71",
         listed("d", [levels(y, 0.45, 3) for y in (1.13, -0.20, 0.50, -1.71)]))
    rows = read_counts("steps.txt")
    for i, top in ((1, 3), (2, -4), (3, 7)):
        points = [(float(r[1]), int(r[8]) / int(r[2]) / 1000) for r in rows if int(r[0]) == top]
        best = min(points, key=lambda p: p[1])
        show(f"{QUANTIZERS[i]} at 3 dB: best step tried, its bit error rate", f"{best[0]:.2f} {best[1]:.2e}")
        show(f"{QUANTIZERS[i]} at 3 dB: bit error rate at the smallest and the largest step tried",
             f"{points[0][0]:.2f} {points[0][1]:.2e} {points[-1][0]:.2f} {points[-1][1]:.2e}")
    first = rows[0]
    show("unrounded on the same words: bit error rate", f"{int(first[4]) / int(first[2]) / 1000:.2e}")
    for x, words, counts in rates():
        text = " ".join("{:.2e} {:.1e}".format(*interval(c, words, 1000)) for c in counts)
        show(f"{x:.1f} dB, {words} words: bit error rates and half intervals", text)
    show("fewest wrong bits behind a rate", str(min(c[1] for _, _, counts in rates() for c in counts)))
    plain = [(x, counts[0][1] / words / 1000) for x, words, counts in rates()]
    show("unrounded: dB at 1e-03 and at 1e-04", listed(".2f", [crossing(plain, 1e-3), crossing(plain, 1e-4)]))
    for i in (1, 2, 3):
        for level in (1e-3, 1e-4):
            show(f"{QUANTIZERS[i]}: loss in dB at {level:.0e}, half interval", "{:.2f} {:.3f}".format(*loss(i, level)))
    for level in (1e-3, 1e-4):
        show(f"gain in dB over seven levels at {level:.0e}, eight and fifteen levels",
             listed(".3f", [loss(1, level)[0] - loss(i, level)[0] for i in (2, 3)]))


def rotated(value, m, places):
    for _ in range(places):
        value = value << 1 & (1 << m) - 1 | value >> m - 1
    return value


def part_serial():
    head("fewer units than states")
    show("64 states: clocks for one tick with 1, 4, 32 butterfly units", listed("d", [32 // u for u in (1, 4, 32)]))
    for t in range(4):
        show(f"8 states, tick {t}: addresses read by butterflies 0 to 3",
             " ".join(f"{rotated(2 * j, 3, t)},{rotated(2 * j + 1, 3, t)}" for j in range(4)))
    for m in range(2, 9):
        stays = low = parity = 0
        for t in range(2 * m):
            for j in range(1 << (m - 1)):
                a, b = rotated(2 * j, m, t), rotated(2 * j + 1, m, t)
                after = {rotated(j, m, t + 1), rotated(j + (1 << (m - 1)), m, t + 1)}
                stays += after == {a, b} and a ^ b == 1 << (t % m)
                low += (a ^ b) & 1
                parity += (a.bit_count() ^ b.bit_count()) & 1
        show(f"memory {m}, {2 * m} ticks: butterflies, in place, apart by the lowest bit, apart by parity",
             f"{2 * m << (m - 1)} {stays} {low} {parity}")


def part_circuits():
    head("circuits")
    designs = json.loads((DATA / "viterbi_gates.json").read_text())["designs"]
    for name, d in designs.items():
        show(f"{name}: two-input gates, flip-flops, levels, levels in the loop",
             f"{d['two_input']} {d['flip_flops']} {d['depth']} {d.get('loop', '-')}")
    two = designs["path_metrics2 Q=3 W=6"]
    for parallel, name in ((1, "six comparisons"), (0, "a tree of three")):
        four = designs[f"path_metrics4 Q=3 W=6 PARALLEL={parallel}"]
        show(f"radix 4 with {name}: levels less radix 2 in percent, rate ratio, gate ratio",
             f"{100 * (four['loop'] / two['loop'] - 1):.0f} {2 * two['loop'] / four['loop']:.2f} "
             f"{four['two_input'] / two['two_input']:.2f}")
    bench = json.loads((DATA / "bench.json").read_text())
    for name, count in bench["vectors"].items():
        show(f"bench, {name}", str(count))
    show("bench: wrong outputs, faults planted, faults reported",
         f"{sum(bench['totals'].values())} {len(bench['faults'])} {sum(f['count'] > 0 for f in bench['faults'])}")


def main():
    read_stated()
    part_tick()
    part_branch()
    part_butterfly()
    part_select()
    part_spread()
    part_modulo()
    part_radix()
    part_quantizer()
    part_serial()
    part_circuits()
    unused = sorted(set(STATED) - USED)
    if unused:
        print("stated but never computed: " + ", ".join(unused))
        sys.exit(1)
    print("All chapter 86 numbers reproduced.")


if __name__ == "__main__":
    main()
