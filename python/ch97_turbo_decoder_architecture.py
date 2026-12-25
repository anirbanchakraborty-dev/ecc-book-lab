"""Reproduce the numbers in chapter 97 of Error Correction Coding, "Turbo Decoder Architecture".

    python3 python/ch97_turbo_decoder_architecture.py

The script follows a windowed soft-input soft-output unit cycle by cycle, counts its cycles, its memory
words and the accesses to every bank, tests the bound on the state metrics on a small case that it
searches completely, compares wrapped with unlimited arithmetic, and computes the design of the chapter.
The simulated error counts are read from the records in data/ch97/, which ch97_simulation.py writes.

Places of the message are counted from 0. The forward metrics before place t are a[t], the backward
metrics after it are b[t + 1]. The four-state encoder is the one of chapters 93 to 96, with feedback
1 + D + D^2 and parity 1 + D^2. The branch metric of a tick is the sum of those of its two values, v for
the message bit and q for the parity bit, whose bit is 0.

Python 3.10 or later, standard library only. The script exits 1 on the first number that differs.
"""

import math
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import head, show
from ch95_exit_charts import listed

DATA = Path(__file__).resolve().parent.parent / "data" / "ch97"
FAR = 160
EXTRA = [3, 2, 2, 2, 1, 1, 1, 1, 1]

TO = [[0, 0] for _ in range(4)]
PARITY = [[0, 0] for _ in range(4)]
for s in range(4):
    for u in range(2):
        newer, older = s >> 1, s & 1
        w = u ^ newer ^ older
        TO[s][u], PARITY[s][u] = 2 * w + newer, w ^ older
FROM = [[(s, u) for s in range(4) for u in range(2) if TO[s][u] == e] for e in range(4)]


def records(name):
    rows = (DATA / f"{name}.txt").read_text().splitlines()
    return [[float(v) for v in row.split()] for row in rows if not row.startswith("#")]


# Arithmetic of one tick ----------------------------------------------------------------------------

def plain(v):
    return v


def wrapped(bits):
    half = 1 << (bits - 1)
    return lambda v: (v + half) % (2 * half) - half


def maximum(a, b, keep=plain):
    return a if keep(a - b) >= 0 else b


def table_join(a, b, keep=plain):
    gap = keep(a - b)
    top, gap = (a, gap) if gap >= 0 else (b, -gap)
    return keep(top + (EXTRA[gap] if gap < 9 else 0))


def branch(s, u, v, q):
    return (0 if u else v) + (0 if PARITY[s][u] else q)


def forward(a, v, q, join=table_join, keep=plain):
    return [join(*[keep(a[s] + branch(s, u, v, q)) for s, u in FROM[e]], keep) for e in range(4)]


def backward(b, v, q, join=table_join, keep=plain):
    return [join(*[keep(b[TO[s][u]] + branch(s, u, v, q)) for u in range(2)], keep) for s in range(4)]


def extrinsic(a, b, q, join=table_join, keep=plain):
    side = []
    for u in range(2):
        r = [keep(keep(a[s] + (0 if PARITY[s][u] else q)) + b[TO[s][u]]) for s in range(4)]
        side.append(join(join(r[0], r[1], keep), join(r[2], r[3], keep), keep))
    return keep(side[0] - side[1])


def decode(v, q, start, end, join=table_join, keep=plain):
    """Forward and backward recursion over all places given, with the output of every place."""
    a = [list(start)]
    for x, y in zip(v, q):
        a.append(forward(a[-1], x, y, join, keep))
    b, out = list(end), [0] * len(v)
    for t in range(len(v) - 1, -1, -1):
        out[t] = extrinsic(a[t], b, q[t], join, keep)
        b = backward(b, v[t], q[t], join, keep)
    return out, a, b


def relative(m):
    return [x - max(m) for x in m]


def spread(m):
    return max(m) - min(m)


# The opening example -------------------------------------------------------------------------------

SENT = [1, 0, 1, 0, 1, 1, 1, 1]
SENT_PARITY = [1, 1, 0, 1, 1, 1, 0, 1]
SMALL_V = [-1, 1, -1, -1, -3, -2, -1, -1]
SMALL_Q = [-1, -1, 1, 1, -3, -3, 2, -2]
KNOWN = [0, -99, -99, -99]


def opening():
    """Total outputs with the whole trellis, and of the first window from an equal and a trained start."""
    out, a, _ = decode(SMALL_V, SMALL_Q, KNOWN, KNOWN, maximum)
    ends = {}
    for name, first, metrics in (("whole", 8, KNOWN), ("equal", 4, [0] * 4), ("trained", 6, [0] * 4)):
        for t in range(first - 1, 3, -1):
            metrics = backward(metrics, SMALL_V[t], SMALL_Q[t], maximum)
        ends[name] = metrics
    total = {"whole": [x + y for x, y in zip(out, SMALL_V)]}
    for name in ("equal", "trained"):
        part = decode(SMALL_V[:4], SMALL_Q[:4], KNOWN, ends[name], maximum)[0]
        total[name] = [x + y for x, y in zip(part, SMALL_V)]
    return total, a, ends


# The schedule, cycle by cycle ----------------------------------------------------------------------

def interleave(t):
    return (31 * t + 64 * t * t) % 1024


def schedule(k, units, window, pipeline, trained=False, order=plain):
    """Run one half iteration of a decoder with several units, all of them in step.

    In every slot of `window` cycles a unit loads one window, runs the forward recursion over a window
    in rising order and the backward recursion with the output over the window before it in falling
    order. With training a third recursion runs over the window that is being loaded, so everything
    else is one slot later. In its first slot a unit trains for the unit before it, whose last window
    ends there. Reading a memory word comes before writing it in the same cycle.
    """
    block = k // units
    windows = block // window
    late = 1 if trained else 0
    first_words = [None] * window
    buffer, peak, active, loads = set(), 0, 0, 0
    read_at, write_at, made_first, made_last = {}, {}, {}, {}
    clashes = 0
    for cycle in range((windows + 1 + late) * window):
        slot, i = divmod(cycle, window)
        busy = 0
        load = slot * window + (window - 1 - i if trained else i)
        if slot < windows:
            loads += 1
            places = [order(u * block + load) for u in range(units)]
            clashes += units - len({x // block for x in places})
            read_at.update((x, cycle) for x in places)
            buffer.add(load)
        ahead, behind = slot - late, slot - late - 1
        if trained and (1 <= slot < windows or slot == 0 and units > 1):
            busy += 1
        if 0 <= behind < windows:
            t = behind * window + window - 1 - i
            address = t % window if behind % 2 == 0 else window - 1 - t % window
            if first_words[address] != t or t not in buffer:
                raise SystemExit("a unit reads a word that is not there")
            buffer.remove(t)
            busy += 1
            made_first.setdefault("backward", cycle)
            made_last[behind] = cycle
            places = [order(u * block + t) for u in range(units)]
            clashes += units - len({x // block for x in places})
            write_at.update((x, cycle + pipeline) for x in places)
        if 0 <= ahead < windows:
            t = ahead * window + i
            if t not in buffer:
                raise SystemExit("the forward recursion has no input")
            first_words[t % window if ahead % 2 == 0 else window - 1 - t % window] = t
            busy += 1
        active = max(active, busy)
        peak = max(peak, len(buffer))
    if sorted(read_at) != list(range(k)) or sorted(write_at) != list(range(k)):
        raise SystemExit("a place is missing")
    if any(write_at[x] <= read_at[x] for x in range(k)):
        raise SystemExit("a value is overwritten before it is read")
    # The last window of a subblock starts with the metrics that the next unit has at its first window.
    fresh = windows > 1 and made_last[0] < made_last[windows - 1] - window + 1
    # Values of the next unit's first window that are gone if they are asked for in a slot after the last.
    gone = sum(write_at[order((u + 1) * block + window - 1 - i)] < block + i
               for u in range(units - 1) for i in range(window))
    return {"gone": gone, "cycles": max(write_at.values()) + 1, "first": min(write_at.values()) + 1, "buffer": peak,
            "alpha": len(first_words), "active": active, "clashes": clashes, "loads": loads, "fresh": fresh}


# Metric bounds -------------------------------------------------------------------------------------

def reach(top_v, top_q):
    """Every set of forward metrics, less that of state 00, that clipped values produce after one or more ticks."""
    far = top_v + top_q + 3
    todo = [(0, 0, 0, 0), (0, -far, -far, -far)]
    seen = set()
    while todo:
        fresh = []
        for a in todo:
            for v in range(-top_v, top_v + 1):
                for q in range(-top_q, top_q + 1):
                    n = forward(a, v, q)
                    n = tuple(x - n[0] for x in n)
                    if n not in seen:
                        seen.add(n)
                        fresh.append(n)
        todo = fresh
    return len(seen), max(spread(a) for a in seen)


def corners(ticks):
    """The widest spread after a number of ticks whose values all lie at the clipping levels."""
    level = [[0, 0, 0, 0], [0, -FAR, -FAR, -FAR]]
    widest = 0
    for _ in range(ticks):
        level = [forward(a, v, q) for a in level for v in (-127, 127) for q in (-31, 31)]
        widest = max(widest, max(spread(a) for a in level))
    return widest


def rough_values(rows, places):
    """Values that lie at a clipping level half of the time, from the generator 16807 x mod 2^31 - 1."""
    x, out = 97, []
    for _ in range(rows):
        row = []
        for _ in range(places):
            pair = []
            for top in (127, 31):
                x = 16807 * x % 2147483647
                n = x % (4 * top + 2)
                pair.append(n - top if n <= 2 * top else (top if n % 2 else -top))
            row.append(pair)
        out.append(row)
    return out


def wrong_places(bits, data):
    """Places whose output, and boundaries whose metric differences, change in arithmetic of this width."""
    keep, bad_out, bad_metric = wrapped(bits), 0, 0
    for row in data:
        v, q = [p[0] for p in row], [p[1] for p in row]
        out, a, _ = decode(v, q, [0] * 4, [0] * 4)
        other, c, _ = decode(v, q, [0] * 4, [0] * 4, table_join, keep)
        bad_out += sum(x != y for x, y in zip(out, other))
        bad_metric += sum(any(keep(m[s] - m[0]) != n[s] - n[0] for s in range(4)) for m, n in zip(c, a))
    return bad_out, bad_metric


# Two ticks at once ---------------------------------------------------------------------------------

def paths(e):
    """The four paths of two ticks into state e, in pairs that share the state in the middle."""
    return [[(s, u, m, w) for s, u in FROM[m]] for m, w in FROM[e]]


def two_ticks(a, first, second):
    out = []
    for e in range(4):
        pair = [table_join(*[a[s] + (branch(s, u, *first) + branch(m, w, *second)) for s, u, m, w in p])
                for p in paths(e)]
        out.append(table_join(*pair))
    return out


def exact(values):
    return math.log(sum(math.exp(v) for v in values))


# The design ----------------------------------------------------------------------------------------

K, WINDOW, PIPE, ROUNDS, STATES, WIDTH = 1024, 32, 4, 8, 4, 11


def cycles(units, window=WINDOW, pipeline=PIPE, rounds=ROUNDS):
    return 2 * rounds * (K // units + window + pipeline)


def rate(count, clock=200):
    return f"{K * clock / count:.1f}"


ERRORS = {}
for d, db, i, _, blocks, _, total in records("errors"):
    ERRORS[int(d), db, int(i)] = (int(blocks), int(total))
STOPS = {(int(r[0]), r[1]): [int(x) for x in r[2:]] for r in records("stops")}
EBN0 = [0.4, 0.6, 0.8, 1.0, 1.2, 1.4]


def counts(decoders, db, i=8):
    return listed([ERRORS[d, db, i][0] for d in decoders], "{:d}")


def average(rule, db):
    made = STOPS[rule, db][2:10]
    return sum(n * m for n, m in enumerate(made, 1)) / STOPS[rule, db][10]


def main():
    head("A trellis cut in two")
    total, a, ends = opening()
    show("sent parity bits", listed(encode(SENT), "{:d}"), listed(SENT_PARITY, "{:d}"))
    show("outputs with the whole trellis", listed(total["whole"], "{:d}"), "-2 1 -1 1 -5 -6 -5 -5")
    show("first window from equal metrics", listed(total["equal"], "{:d}"), "-4 3 -3 -2")
    show("first window after two training steps", listed(total["trained"], "{:d}"), "-2 1 -1 1")
    show("backward metrics at the cut, whole trellis", listed(relative(ends["whole"]), "{:d}"), "-5 0 -7 -7")
    show("backward metrics at the cut, trained", listed(relative(ends["trained"]), "{:d}"), "-2 0 -3 -3")
    show("forward metrics before place 3", listed(a[3], "{:d}"), "-1 0 -1 2")

    head("Memory for the metrics")
    show("bits for 1024 places", str(K * STATES * WIDTH), "45056")
    show("bits for a window of 32", str(WINDOW * STATES * WIDTH), "1408")
    show("metrics for 6144 places and eight states", str(6144 * 8), "49152")

    head("Schedule")
    form = "{cycles} {first} {alpha} {buffer} {active} {loads} {clashes}"
    show("one unit, trained: cycles, first output, vectors, words, recursions, loads, clashes",
         form.format(**schedule(K, 1, 32, 4, True)), "1092 69 32 64 3 1024 0")
    show("one unit, kept values", form.format(**schedule(K, 1, 32, 4)), "1060 37 32 32 2 1024 0")
    show("the drawn example, trained", form.format(**schedule(16, 1, 4, 0, True)), "24 9 4 8 3 16 0")
    show("the drawn example, kept", form.format(**schedule(16, 1, 4, 0)), "20 5 4 4 2 16 0")
    show("eight units, trained", form.format(**schedule(K, 8, 32, 4, True)), "196 69 32 64 3 128 0")
    for name, order in (("in order", plain), ("interleaved", interleave)):
        show(f"neighbor values gone in a late slot, 2 4 8 16 32 units, {name}",
             listed([schedule(K, m, 32, 4, True, order)["gone"] for m in (2, 4, 8, 16, 32)], "{:d}"), "32 96 224 0 0")
    for units, stated in ((8, "164"), (32, "68")):
        one, two = schedule(K, units, 32, 4), schedule(K, units, 32, 4, False, interleave)
        show(f"cycles with {units} units", str(one["cycles"]), stated)
        show(f"bank clashes with {units} units, in order and interleaved", f"{one['clashes']} {two['clashes']}", "0 0")
        show(f"next unit has its new metrics in time with {units} units", str(one["fresh"]).lower(),
             "true" if units == 8 else "false")

    head("Two ticks in one clock")
    show("adders and joins of two single steps", f"{2 * 8} {2 * 4}", "16 8")
    joined = sum(len(p) - 1 for e in range(4) for p in [sum(paths(e), [])])
    show("adders and joins of one double step", f"{sum(len(sum(paths(e), [])) for e in range(4))} {joined}", "16 12")
    same = 0
    data = rough_values(50, 64)
    for row in data:
        m = [0] * 4
        for t in range(0, 64, 2):
            single = forward(forward(m, *row[t]), *row[t + 1])
            same += single == two_ticks(m, row[t], row[t + 1])
            m = [x - max(single) for x in single]
    show("double steps equal to two single steps", f"{same} of {50 * 32}", "1600 of 1600")
    show("four equal metrics, exact", f"{exact([0] * 4):.3f}", "1.386")
    show("four equal metrics, one correction", f"{math.log(2):.3f}", "0.693")
    pair = [exact([5.0, 4.0]), exact([4.5, 2.0])]
    show("5 4 4.5 2 in pairs", f"{pair[0]:.3f} {pair[1]:.3f} {exact(pair):.3f} {exact([5, 4, 4.5, 2]):.3f}",
         "5.313 4.579 5.705 5.705")
    show("best two of the four", f"{exact([5, 4.5]):.3f}", "5.474")
    kinds = {(branch(s, u, 1, 10), branch(m, w, 100, 1000)) for e in range(4) for s, u, m, w in sum(paths(e), [])}
    show("different two-tick branch metrics", str(len(kinds)), "16")

    head("Width of a metric")
    show("branch range and bound", f"{127 + 31} {2 * (127 + 31 + 3)}", "158 322")
    show("small case: metric sets and widest spread", listed(reach(7, 3), "{:d}"), "2107 15")
    show("small case: bound", str(2 * (7 + 3 + 3)), "26")
    show("widest spread from values at the clipping levels", str(corners(6)), "222")
    show("sums in the recursion and at the output", f"{322 + 158} {322 + 31 + 322} {675 + 6}", "480 675 681")
    show("sums in a double step", str(322 + 2 * 158 + 3), "641")
    data = rough_values(100, 64)
    for bits, stated in ((11, "0 0"), (10, "0 0"), (9, "2771 1895")):
        show(f"changed outputs and metric sets of 6400 and 6500, {bits} bits", listed(wrong_places(bits, data), "{:d}"),
             stated)
    show("widest measured spreads", listed([max(r[1] for r in records("ranges")), max(r[2] for r in records("ranges"))],
                                           "{:.0f}"), "219 392")

    head("Cycles and memory of the design")
    show("cycles allowed", str(math.floor(K * 200 / 75)), "2730")
    show("cycles for 1 2 4 8 16 32 units", listed([cycles(m) for m in (1, 2, 4, 8, 16, 32)], "{:d}"),
         "16960 8768 4672 2624 1600 1088")
    show("Mbit/s at 200 MHz", " ".join(rate(cycles(m)) for m in (1, 2, 4, 8, 16, 32)), "12.1 23.4 43.8 78.0 128.0 188.2")
    show("efficiency", listed([(K / m) / (K / m + 36) for m in (1, 2, 4, 8, 16, 32)], "{:.3f}"),
         "0.966 0.934 0.877 0.780 0.640 0.471")
    show("time of a block in microseconds", f"{2624 / 200:.2f}", "13.12")
    show("speedup of 32 over 8 units", f"{cycles(8) / cycles(32):.2f}", "2.41")
    double = 2 * ROUNDS * ((128 + 32) // 2 + PIPE)
    show("double steps: cycles, Mbit/s", f"{double} {rate(double)}", "1344 152.4")
    show("ratio of cycles", f"{2624 / double:.2f}", "1.95")
    memory = [3080 * 6, K * 8, 8 * 32 * 44, 8 * 32 * 14, 2 * (31 + 7) * 44, K]
    show("memory bits", listed(memory, "{:d}"), "18480 8192 11264 3584 3344 1024")
    show("sum, and with a second channel memory", f"{sum(memory)} {sum(memory) + memory[0]}", "45888 64368")

    head("Error counts")
    show("blocks for each Eb/N0", listed([ERRORS[0, db, 8][1] for db in EBN0], "{:d}"),
         "14000 14000 28000 84000 84000 84000")
    show("noise variance at 1 dB", f"{3080 / 1024 / 2 / pow(10, 0.1):.4f}", "1.1946")
    show("cost of the check bits in dB", f"{10 * math.log10(1024 / 1000):.3f}", "0.103")
    rows = (("floating point and integers, whole recursions", (0, 1), "832 887", "70 80"),
            ("equal start, windows 8 16 32 64", (2, 3, 4, 5), "84000 77426 44347 11369", "83962 60084 24896 3719"),
            ("trained", (6, 7, 8, 9), "10601 1045 896 888", "3115 81 81 80"),
            ("kept", (10, 11, 12, 13), "4483 1923 1280 1057", "258 126 102 82"),
            ("kept, 8 units and 32 units", (14, 15), "1301 2133", "95 153"))
    for label, group, at_1, at_14 in rows:
        show(f"1.0 dB, {label}", counts(group, 1.0), at_1)
        show(f"1.4 dB, {label}", counts(group, 1.4), at_14)
    by_iteration = ((1, "whole", "84000 79519 37726 11777 4271 2035 1268 887"),
                    (8, "trained 32", "84000 79531 37720 11784 4283 2040 1284 896"),
                    (12, "kept 32", "84000 83220 57440 23045 8509 3795 2030 1280"),
                    (10, "kept 8", "84000 84000 81992 62692 34564 16819 8227 4483"),
                    (14, "8 units", "84000 83293 58435 23779 8668 3799 2081 1301"))
    for d, label, stated in by_iteration:
        show(f"1.0 dB by iteration, {label}", listed([ERRORS[d, 1.0, i][0] for i in range(1, 9)], "{:d}"), stated)
    show("error rates at 1.0 dB, whole, 8 units, 32 units", listed([ERRORS[d, 1.0, 8][0] / 840 for d in (1, 14, 15)],
                                                                 "{:.2f}%"), "1.06% 1.55% 2.54%")
    show("trellis steps per place, 5 trained and 8 kept iterations", f"{2 * 3 * 5} {2 * 2 * 8}", "30 32")

    head("Early stopping")
    rules = ((0, "agreement", "7.14 6.26 5.37 4.63 4.08 3.66", "6133 2781 2008 2270 1214 849",
              "6485 2931 1949 1472 359 75", "0 1 7917 37448 24525 8583 2927 2599"),
             (1, "check bits", "6.89 5.88 4.90 4.14 3.58 3.18", "5996 2602 1648 1253 338 88",
              "5996 2602 1648 1253 338 88", "0 707 24863 34730 15133 4842 1704 2021"))
    for rule, label, mean, wrong, never, made in rules:
        show(f"average iterations, {label}", listed([average(rule, db) for db in EBN0], "{:.2f}"), mean)
        show(f"wrong blocks, {label}", listed([STOPS[rule, db][1] for db in EBN0], "{:d}"), wrong)
        show(f"blocks that never meet the rule, {label}", listed([STOPS[rule, db][0] for db in EBN0], "{:d}"), never)
        show(f"iterations made at 1.0 dB, {label}", listed(STOPS[rule, 1.0][2:10], "{:d}"), made)
    show("wrong blocks after eight iterations", listed([ERRORS[14, db, 8][0] for db in EBN0], "{:d}"),
         "6012 2627 1682 1301 359 95")
    show("wrong blocks that agreement adds, in percent of all blocks",
         listed([100 * (STOPS[0, db][1] - ERRORS[14, db, 8][0]) / ERRORS[14, db, 8][1] for db in EBN0], "{:.2f}"),
         "0.86 1.10 1.16 1.15 1.02 0.90")
    show("average cycles at 1.0 dB", f"{average(0, 1.0) * 328:.0f} {average(1, 1.0) * 328:.0f}", "1519 1358")
    late = sum(STOPS[1, 1.0][7:10])
    show("blocks with more than five iterations, check bits", f"{late} {late / 840:.1f}%", "8567 10.2%")
    show("agreeing wrong blocks at least, 1.0 and 1.4 dB", f"{2270 - 1472} {849 - 75}", "798 774")

    head("Examples and exercises")
    places = [interleave(128 * unit + 5) for unit in range(8)]
    show("places read by eight units at step 5", listed(places, "{:d}"), "731 603 475 347 219 91 987 859")
    show("their banks", listed([x // 128 for x in places], "{:d}"), "5 4 3 2 1 0 7 6")
    show("their addresses in the banks", listed(sorted({x % 128 for x in places}), "{:d}"), "91")
    show("four units with windows of 64: memory bits, cycles", f"{4 * 64 * 44} {cycles(4, 64)}", "11264 5184")
    show("windows of 16 with 8 units: cycles, Mbit/s", f"{cycles(8, 16)} {rate(cycles(8, 16))}", "2368 86.5")
    kept = 2 * (63 + 7) * 44
    show("windows of 16 with 8 units: kept values, bits saved in all", f"{kept} {8 * 16 * (44 + 14) + 3344 - kept}",
         "6160 4608")
    top = 2 * (63 + 15 + 3)
    show("narrower values: bound, recursion, output", f"{top} {top + 78} {top + 15 + top + 6}", "162 240 345")
    show("three differences: bits saved", f"{8 * 32 * 14} {2 * 38 * 14} {8 * 32 * 14 + 2 * 38 * 14}", "3584 1064 4648")
    show("120 Mbit/s: cycles allowed, with 16 units, memory bits, clock with double steps",
         f"{K * 200 // 120} {cycles(16)} {16 * 32 * 44} {120 * double / K:.1f}", "1706 1600 22528 157.5")
    long = 11 * ((6144 // 8 + 32) // 2 + 4)
    show("LTE block: cycles, clock in MHz", f"{long} {326.4 * long / 6144:.1f}", "4444 236.1")
    show("eight states: adders and joins, single and double", f"{2 * 16} {2 * 8} {8 * 4} {8 * 3}", "32 16 32 24")
    print("All chapter 97 numbers reproduced.")


def encode(bits):
    s, out = 0, []
    for u in bits:
        out.append(PARITY[s][u])
        s = TO[s][u]
    if s:
        raise SystemExit("the encoder does not end in state 00")
    return out


if __name__ == "__main__":
    main()
