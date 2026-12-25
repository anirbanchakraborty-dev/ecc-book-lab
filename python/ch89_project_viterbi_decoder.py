"""Recompute the numbers of chapter 89 of Error Correction Coding, "Project: A Viterbi Decoder".

    python3 python/ch89_project_viterbi_decoder.py

Each number is computed again, or read from the record of a run, and compared with the value that
data/ch89/stated.txt gives for the chapter. The program prints every line and exits with 1 if one
differs. The records are rates.txt and places.txt of ch89_simulation.py, bench.json of
tb/viterbi/run_decoder.py and decoder_gates.json of synth/synth_viterbi_decoder.py, all in data/ch89/.

A state holds the last m message bits with the newest one on top. The state that a decision d drops
back to is (2 s mod 2^m) + d. Received values are whole numbers from -A to A, and a branch pays the
size of every value whose sign contradicts its code bit. Ticks and clocks are counted from 0.
It needs Python 3.10 or later and its standard library.
"""

import json
import math
import random
import sys
from itertools import product
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data" / "ch89"
STATED, USED = {}, set()
WRONG = []

SOFT = [-0.9, -1.1, -0.2, -1.3, 0.8, -0.1, -1.2, -0.3, -0.7, 1.0, -1.1, -0.8]
STEP = 0.45


def show(label, value):
    stated = STATED.get(label, "nothing")
    USED.add(label)
    good = value == stated
    print(f"{label}: {value} (chapter: {stated}) {'ok' if good else 'DIFFERS'}")
    if not good:
        WRONG.append(label)


def head(title):
    print(f"== {title}")


def read_stated():
    for row in (DATA / "stated.txt").read_text().splitlines():
        if row and row[0] != "#":
            label, value = row.rsplit(": ", 1)
            STATED[label] = value


def joined(values):
    return " ".join(str(v) for v in values)


def labels(m, generators):
    """The two code bits for every content of the encoder's m + 1 places."""
    return [tuple((w & g).bit_count() % 2 for g in generators) for w in range(2 << m)]


FOUR = labels(2, (0o5, 0o7))
SIXTYFOUR = labels(6, (0o171, 0o133))


def price(label, pair):
    return sum(max(0, y if bit else -y) for bit, y in zip(label, pair))


def forward(table, m, pairs):
    """The metrics and decisions of a block that starts in state 0, and the widest difference compared.

    A state that no path has reached has the metric None.
    """
    size = 1 << m
    metrics, trace, words, widest = [0] + [None] * (size - 1), [], [], 0
    for pair in pairs:
        word, new = [0] * size, [None] * size
        for s in range(size):
            p = 2 * s % size
            sums = [None if metrics[p + d] is None else metrics[p + d] + price(table[2 * s + d], pair) for d in (0, 1)]
            if sums[1] is not None:
                widest = max(widest, abs(sums[1] - sums[0]))
                word[s] = int(sums[1] < sums[0])
            new[s] = sums[word[s]]
        metrics = new
        trace.append(metrics)
        words.append(word)
    return trace, words, widest


def back(words, m, start, state, stop):
    """The states of the walk from the end of tick start to the beginning of tick stop."""
    states = [state]
    for t in range(start, stop - 1, -1):
        word = words[t] if t < len(words) else [0] * (1 << m)
        state = 2 * state % (1 << m) + word[state]
        states.append(state)
    return states


def hand():
    head("One block of the code 5/7 by hand")
    levels = [max(-3, min(3, round(v / STEP))) for v in SOFT]
    pairs = list(zip(levels[::2], levels[1::2]))
    show("levels of the twelve values", joined(levels))
    trace, words, widest = forward(FOUR, 2, pairs)
    for t, (metrics, word) in enumerate(zip(trace, words)):
        shown = joined("-" if v is None else v for v in metrics)
        show(f"tick {t}, metrics and decisions of states 00 01 10 11", f"{shown} | {joined(word)}")
    show("widest difference compared", str(widest))
    states = back(words, 2, 5, 0, 0)
    show("states from the end back to the start", joined(format(s, "02b") for s in states))
    show("message with its two zeros", "".join(str(s >> 1) for s in reversed(states[:-1])))
    long = back(words, 2, 9, 0, 0)
    show("states of the trace from tick 9", joined(format(s, "02b") for s in long))


def specification():
    head("The specification")
    top = 7
    for name, table, a in (("5/7 with 3 bits", FOUR, 3), ("171/133 with 4 bits", SIXTYFOUR, top)):
        m = 2 if table is FOUR else 6
        weight = sum(sum(table[1 << k]) for k in range(m + 1))
        bound = a * weight
        width = 1
        while (1 << (width - 1)) - 1 < bound:
            width += 1
        show(f"{name}, weight of one impulse, bound and least width", f"{weight} {bound} {width}")
    show("largest differences that 7 and 8 bits hold", "63 127" if (2 ** 6 - 1, 2 ** 7 - 1) == (63, 127) else "?")
    depth = 64
    show("survivor memory bits", str(3 * depth * 64))
    show("marks memory bits", str(4 * depth * 2))
    show("all memory bits", str(3 * depth * 64 + 4 * depth * 2))
    show("shortest and longest walk back in ticks", f"{2 * depth - 1 - (depth - 1)} {2 * depth - 1}")
    show("latency in clocks", str(4 * depth + 3))
    show("padding ticks after the last pair", str(4 * depth + 1))
    show("longest block that is always decoded exactly", str(depth + 1))
    show("clocks from the first pair of 1,006 to the last bit", str(1005 + 4 * depth + 3))
    show("share of message bits in a block of 1,006 pairs", f"{100 * 1000 / 1006:.2f}%")


def difference():
    head("The bound on the difference, tried on every sequence of extreme values")
    found = []
    for ticks in range(1, 7):
        widest = 0
        for signs in product((-3, 3), repeat=2 * ticks):
            widest = max(widest, forward(FOUR, 2, list(zip(signs[::2], signs[1::2])))[2])
        found.append(widest)
    show("5/7, widest difference after 1 to 6 ticks", joined(found))


def decoded(words, m, first, depth):
    """The message bits when tick 0 of the block is tick first of a stream cut into groups of depth ticks.

    Only words of zeros follow the block, as padding and the first ticks of a later block supply them.
    """
    bits = [0] * len(words)
    t = 0
    while t < len(words):
        group = (first + t) // depth
        limit = min((group + 1) * depth - first, len(words))
        start = (group + 2) * depth - 1 - first
        states = back(words, m, start, 0, t)
        for k in range(t, limit):
            bits[k] = states[start - k] >> (m - 1)
        t = limit
    return bits


def cost_of(bits, pairs):
    state = cost = 0
    for bit, pair in zip(bits, pairs):
        cost += price(FOUR[bit << 2 | state], pair)
        state = (bit << 2 | state) >> 1
    return cost if state == 0 else None


def ends():
    head("Blocks of the code 5/7 against a search of every message, groups of 5 ticks")
    rng = random.Random(89)
    tried, missed = {"short": 0, "long": 0}, {"short": 0, "long": 0}
    for size in range(3, 11):
        for first in range(5):
            for _ in range(30):
                pairs = [(rng.randrange(7) - 3, rng.randrange(7) - 3) for _ in range(size)]
                trace, words, _ = forward(FOUR, 2, pairs)
                best = min(cost_of([*bits, 0, 0], pairs) for bits in product((0, 1), repeat=size - 2))
                if trace[-1][0] != best:
                    sys.exit("the metric of state 0 is not the smallest cost")
                kind = "short" if size <= 6 else "long"
                tried[kind] += 1
                missed[kind] += cost_of(decoded(words, 2, first, 5), pairs) != best
    show("blocks of 3 to 6 pairs, tried and not decoded to a best path", f"{tried['short']} {missed['short']}")
    show("blocks of 7 to 10 pairs, tried and not decoded to a best path", f"{tried['long']} {missed['long']}")


def control(valid, last, m, depth):
    """The control registers of the decoder during every clock, from its rules."""
    age = owed = 0
    real, pads = [0, 0], [0, 0]
    rows = []
    for v, e in zip(valid, last):
        pad = int(not v and age == 0 and owed > 0)
        rows.append((v, e, age, owed, pad, real[1], pads[1], real[1] | pads[1]))
        real, pads = [v, real[0]], [pad, pads[0]]
        if v:
            age = 0 if e else min(m, age + 1)
            owed = 4 * depth + 1 if e else owed
        elif pad:
            owed -= 1
    return rows


VALID = [1, 1, 0, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0]
LAST = [0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0, 0]


def clocks():
    head("The control of the small decoder, clock by clock")
    rows = control(VALID, LAST, 2, 5)
    for name, column in zip(("valid", "last", "age", "owed", "pad", "real_tick", "pad_2", "tick"), zip(*rows)):
        show(name, joined(column))
    head("The latency from the control")
    size = 1006
    valid, last = [1] * size + [0] * 300, [0] * (size - 1) + [1] + [0] * 300
    ticks = [clock for clock, row in enumerate(control(valid, last, 6, 64)) if row[-1]]
    # the tick of pair 0 enters the survivor memory at the edge that ends clock ticks[0], and its bit
    # leaves after the edge that ends the clock of the tick 257 places later
    delays = {ticks[k + 257] - k for k in range(size)}
    show("edges from a pair to its bit, over a block of 1,006 pairs", joined(sorted(delays)))
    show("ticks of padding that the block receives", str(len(ticks) - size))


def bench():
    head("The bench")
    record = json.loads((DATA / "bench.json").read_text())
    for name, counts in record["streams"].items():
        for key, value in counts.items():
            show(f"{name}, {key}", f"{value:,}")
    show("clocks in all", f"{sum(c['clocks'] for c in record['streams'].values()):,}")
    show("disagreements of the circuit", str(sum(record["totals"].values())))
    for row in record["faults"]:
        show(f"{row['kind']} fault, {row['fault']}", f"{row['seen_in'].split('_')[1]} {row[row['seen_in']]:,}")
    show("faults and faults caught", f"{len(record['faults'])} {sum(r[r['seen_in']] > 0 for r in record['faults'])}")
    kinds = [row["kind"] for row in record["faults"]]
    show("faults by kind", ", ".join(f"{kind} {kinds.count(kind)}" for kind in dict.fromkeys(kinds)))


def gates():
    head("The netlists")
    designs = json.loads((DATA / "decoder_gates.json").read_text())["designs"]
    for name, row in designs.items():
        show(f"{name}, gates, inverters, flip-flops, memory bits, levels",
             " ".join(f"{row[k]:,}" for k in ("two_input", "not", "flip_flops", "memory_bits", "depth")))
    whole = designs["viterbi_decoder"]
    array = next(v for k, v in designs.items() if k.startswith("path_metrics_block"))
    older = next(v for k, v in designs.items() if k.startswith("path_metrics2"))
    branch = next(v for k, v in designs.items() if k.startswith("branch_metrics"))
    memory = next(v for k, v in designs.items() if k.startswith("survivor_traceback"))
    rest = {k: whole[k] - array[k] - memory[k] for k in ("two_input", "not", "flip_flops", "memory_bits")}
    show("remainder with control and marks, gates, inverters, flip-flops, memory bits", joined(f"{v:,}" for v in rest.values()))
    units = array["two_input"] - branch["two_input"]
    show("the 64 units with their control, gates and share", f"{units:,} {100 * units / whole['two_input']:.1f}%")
    parts = (branch["two_input"], array["two_input"], memory["two_input"], rest["two_input"])
    show("shares of branch metrics, block array, survivor memory, rest",
         joined(f"{100 * v / whole['two_input']:.1f}%" for v in parts))
    show("gates and levels that the known start adds",
         f"{array['two_input'] - older['two_input']} {array['depth'] - older['depth']}")
    show("added gates for each state", f"{(array['two_input'] - older['two_input']) / 64:.1f}")
    show("flip-flops that hold metrics", str(whole["metric_registers"]))
    show("levels of the loop of the metrics", str(whole["loop"]))


NAMES = ("unrounded", "rounded", "circuit")


def rates():
    """One dictionary for each point, with the counts of the three decoders."""
    out = []
    for row in (DATA / "rates.txt").read_text().splitlines():
        if row[0] == "#":
            continue
        v = row.split()
        numbers = [int(x) for x in v[1:]]
        point = {"db": float(v[0]), "words": numbers[0]}
        for i, name in enumerate(NAMES):
            point[name] = dict(zip(("words", "bits", "events", "squares"), numbers[1 + 4 * i:5 + 4 * i]))
        point["differences"] = dict(zip(((0, 1), (1, 2), (0, 2)), numbers[13:16]))
        out.append(point)
    return out


def rate(point, name):
    """The bit error rate and half the width of its 95 % interval from the scatter between messages."""
    n, row = point["words"], point[name]
    mean = row["bits"] / n
    return mean / 1000, 1.96 * math.sqrt((row["squares"] / n - mean * mean) / n) / 1000


def crossing(points, name, target):
    """Eb/N0 at the target rate on straight lines through the logarithms, and its slope at the two points."""
    logs = [math.log10(rate(p, name)[0]) for p in points]
    goal = math.log10(target)
    i = next(i for i in range(len(logs) - 1) if logs[i] >= goal > logs[i + 1])
    step, drop = points[i + 1]["db"] - points[i]["db"], logs[i] - logs[i + 1]
    where = points[i]["db"] + step * (logs[i] - goal) / drop
    return where, {i: step * (goal - logs[i + 1]) / drop ** 2, i + 1: step * (logs[i] - goal) / drop ** 2}


def loss(points, a, b, target):
    """How much more Eb/N0 decoder b needs than decoder a, with half its interval, on the same noise."""
    xa, ga = crossing(points, NAMES[a], target)
    xb, gb = crossing(points, NAMES[b], target)
    variance = 0
    for i in set(ga) | set(gb):
        p = points[i]
        n, one, two = p["words"], p[NAMES[a]], p[NAMES[b]]
        ma, mb = one["bits"] / n, two["bits"] / n
        both = (one["squares"] + two["squares"] - p["differences"][(a, b)]) / 2 / n
        va, vb, c = one["squares"] / n / ma ** 2 - 1, two["squares"] / n / mb ** 2 - 1, both / ma / mb - 1
        s, t = ga.get(i, 0), gb.get(i, 0)
        variance += (s * s * va + t * t * vb - 2 * s * t * c) / n
    return xb - xa, 1.96 * math.sqrt(variance) / math.log(10)


def simulation():
    head("The simulation")
    points = rates()
    show("messages and message bits", f"{sum(p['words'] for p in points):,} {sum(p['words'] for p in points) * 1000:,}")
    for p in points:
        for name in NAMES:
            value, half = rate(p, name)
            power = math.floor(math.log10(value))
            scale = math.pow(10, power)
            row = p[name]
            show(f"{p['db']:g} dB, {name}, rate, wrong bits, events, wrong messages",
                 f"({value / scale:.2f} +- {half / scale:.2f})e{power} {row['bits']:,} {row['events']:,} {row['words']:,}")
    for p in points:
        more = p["circuit"]["bits"] - p["rounded"]["bits"]
        half = 1.96 * math.sqrt(p["differences"][(1, 2)] - more * more / p["words"])
        whole = p["rounded"]["bits"]
        show(f"{p['db']:g} dB, more wrong bits of the circuit than of the rounded decoder",
             f"{more:,} ({100 * more / whole:.2f} +- {100 * half / whole:.2f})%")
    p = points[2]
    show("3 dB, wrong bits of the rounded decoder over the unrounded one",
         f"{p['rounded']['bits'] / p['unrounded']['bits']:.3f}")
    show("3 dB, wrong bits in one error event of the circuit",
         f"{p['circuit']['bits'] / p['circuit']['events']:.2f}")
    for target in (1e-3, 1e-4):
        where = [crossing(points, name, target)[0] for name in NAMES]
        show(f"dB at {target:g}, unrounded, rounded, circuit", joined(f"{x:.3f}" for x in where))
        for a, b, name in ((0, 1, "rounding"), (1, 2, "the short trace"), (0, 2, "both")):
            value, half = loss(points, a, b, target)
            show(f"dB lost at {target:g} by {name}", f"{value:.4f} +- {half:.4f}")


def places():
    """Wrong bits by place: rounded and circuit in the group of 64, and the circuit in the message."""
    rows = [row for row in (DATA / "places.txt").read_text().splitlines() if row[0] != "#"]
    return [[int(v) for v in row.split()] for row in rows]


def depth():
    head("Wrong bits by the length of the walk, at 3 dB")
    full, circuit, message = places()
    extra = [c - f for f, c in zip(full, circuit)]
    show("wrong bits counted and extra bits of the circuit", f"{sum(circuit):,} {sum(extra):,}")
    same = 127 - min(i for i in range(64) if extra[i])
    show("longest walk with a difference between the counts", str(same))
    for low, high in ((64, 71), (72, 79), (80, 95), (96, 127)):
        chosen = [i for i in range(64) if low <= 127 - i <= high]
        more, base = sum(extra[i] for i in chosen), sum(full[i] for i in chosen)
        show(f"walks of {low} to {high} ticks, extra bits and their share", f"{more:,} {100 * more / base:.2f}%")
    show("walk of 64 ticks, wrong bits of the rounded decoder and the circuit", f"{full[63]:,} {circuit[63]:,}")
    show("wrong bits at the first and the last bit of the message", f"{message[0]} {message[-1]}")
    middle = message[100:900]
    show("mean of the bits 100 to 899", f"{sum(middle) / 800:.0f}")


def exact_ticks(first, size, depth):
    """The ticks of a block whose walk begins at its last tick or later."""
    return [t for t in range(first, first + size) if (t // depth + 2) * depth - 1 >= first + size - 1]


def examples():
    head("Worked examples and exercises")
    for name, a, weight in (("5/7 with 4 bits", 7, 5), ("171/133 with 5 bits", 15, 10)):
        show(f"{name}, bound and least width", f"{a * weight} {(a * weight).bit_length() + 1}")
    exact = exact_ticks(30, 100, 64)
    show("100 pairs from tick 30, exact ticks", f"{exact[0]} to {exact[-1]}, {len(exact)} of 100")
    show("100 pairs from tick 30, shortest and longest walk of the others", f"{127 - 63} {127 - 30}")
    show("blocks of 65 and 66 pairs that are exact at every start",
         " ".join(str(sum(len(exact_ticks(f, n, 64)) == n for f in range(64))) for n in (65, 66)))
    valid = [1] * 40 + [0] * 20 + [1] * 30 + [0] * 300
    last = [0] * 89 + [1] + [0] * 300
    ticks = [clock for clock, row in enumerate(control(valid, last, 6, 64)) if row[-1]]
    show("70 pairs with 20 idle clocks inside, edge of the first and the last bit", f"{ticks[257]} {ticks[69 + 257]}")
    p = rates()[2]
    n, row = p["words"], p["circuit"]
    mean, square = row["bits"] / n, row["squares"] / n
    half, plain = rate(p, "circuit")[1], 1.96 * math.sqrt(row["bits"]) / n / 1000
    show("3 dB, mean and mean square of the wrong bits in a message", f"{mean:.3f} {square:.3f}")
    show("3 dB, half interval by messages, by single bits, and their ratio",
         f"{half * 1e6:.2f}e-6 {plain * 1e6:.2f}e-6 {half / plain:.1f}")
    trace, _, widest = forward(FOUR, 2, [(3, 3)] * 3)
    show("three pairs of highest values, difference in the last tick", str(widest))
    show("groups of 32 ticks, memory bits and latency", f"{3 * 32 * 64 + 2 * 4 * 32} {4 * 32 + 3}")


def main():
    read_stated()
    hand()
    specification()
    difference()
    ends()
    clocks()
    bench()
    gates()
    simulation()
    depth()
    examples()
    missing = [label for label in STATED if label not in USED]
    if missing:
        print("stated but never computed:", *missing, sep="\n")
    if missing or WRONG:
        sys.exit(1)
    print("All chapter 89 numbers reproduced.")


if __name__ == "__main__":
    main()
