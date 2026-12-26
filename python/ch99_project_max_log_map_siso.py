"""Recompute the numbers of chapter 99 of Error Correction Coding, "Project: A Max-Log-MAP SISO Decoder".

    python3 python/ch99_project_max_log_map_siso.py

Each number is computed again, or read from the record of a run, and compared with the value that
data/ch99/stated.txt gives for the chapter. The program prints every line and exits with 1 if one
differs. The records are bench.json of tb/turbo/run_siso.py, gates.json of synth/synth_turbo.py and
errors.txt of ch99_simulation.py, all in data/ch99/. The decoder and the bounds are the functions of
the reference model tb/turbo/siso_model.py.

A state holds the three register bits with the newest one on top. Places and clocks are counted from 0.
It needs Python 3.10 or later and its standard library.
"""

import json
import math
import sys
from itertools import product
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch99"
sys.path.insert(0, str(LAB / "tb" / "turbo"))

from siso_model import (BRANCHES, Clocks, backward, bounds, decode, encode, forward, needed_start, scaled,  # noqa: E402
                        spread, whole)

STATED, USED, WRONG = {}, set(), []

# the example: a message of four bits with its tail, and a value for every bit
MESSAGE = [1, 0, 1, 0]
V = [-3, 3, -3, -3, 2, -2, -1]
Q = [-2, -1, 1, 2, -1, 3, -1]
FAR = -99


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


def commas(values):
    return " ".join(f"{v:,}" for v in values)


# --- the example ---------------------------------------------------------------------------------

def example():
    """Forward metrics from state 0, backward metrics of the whole block and of the first window from zeros."""
    known, places = [0] + [FAR] * 7, list(zip(V, Q))
    alpha = [known]
    for v, q in places:
        alpha.append(forward(alpha[-1], v, q))
    full, cut = [known], [[0] * 8]
    for v, q in reversed(places):
        full.append(backward(full[-1], v, q))
    for v, q in reversed(places[:4]):
        cut.append(backward(cut[-1], v, q))
    return alpha, full[::-1], cut[::-1]


def hand():
    head("A window of four places by hand")
    parity, tail, tail_parity = encode(MESSAGE)
    show("message with its tail inputs", joined(MESSAGE + tail))
    show("parity bits", joined(parity + tail_parity))
    alpha, full, cut = example()
    for t in range(4):
        show(f"forward metrics before place {t}", joined("-" if a < FAR / 2 else a for a in alpha[t]))
    for t in range(4, 0, -1):
        show(f"backward metrics behind place {t - 1}, from zeros", joined(cut[t]))
    show("backward metrics in front of the second window", joined(full[4]))
    for name, beta in (("zeros", cut), ("the kept metrics", full)):
        best = []
        for bit in (0, 1):
            best.append(max(alpha[3][s] + (0 if z else Q[3]) + beta[4][n] for s, u, n, z in BRANCHES if u == bit))
        show(f"place 3 from {name}, best sums for 0 and 1", joined(best))
        x = [whole(alpha[t], beta[t + 1], Q[t]) for t in range(4)]
        show(f"extrinsic values from {name}", joined(x))
        show(f"sums with v from {name}", joined(a + v for a, v in zip(x, V)))
        show(f"three quarters from {name}", joined(scaled(a, 7) for a in x))


# --- the bounds ----------------------------------------------------------------------------------

def steps_needed(start, highest_v, highest_q):
    """The fewest places in which the start value of long blocks is reached and kept."""
    return min(n for n in range(3, 41) if all(needed_start(highest_v, highest_q, m)[0] == start for m in range(n, 41)))


def every_block(length):
    """Every sequence of extreme values of size 1 for a block of the given length."""
    signs = list(product((-1, 1), repeat=2))
    return product(signs, repeat=length)


def outputs(places, start):
    known = [0] + [-start] * 7
    alpha, beta, out = [known], known, []
    for v, q in places:
        alpha.append(forward(alpha[-1], v, q))
    for t in reversed(range(len(places))):
        out.append(whole(alpha[t], beta, places[t][1]))
        beta = backward(beta, *places[t])
    return out


def width():
    head("The width of the metrics and the start value")
    start, back, free, state = needed_start(127, 31)
    show("needed start value for 127 and 31", joined([start]))
    show("places after which it no longer changes", joined([steps_needed(start, 127, 31)]))
    for s in (344, 0):
        b = bounds(s, 127, 31)
        show(f"start {s}, forward, backward, forward sums, backward sums, output sums, extrinsic",
             joined(b[n] for n in ("forward", "backward", "forward_step", "backward_step", "sums", "extrinsic")))
        show(f"start {s}, settled forward and backward", joined(b["settled"]))
    f = [0] + [344] * 7
    peaks = [344]
    for _ in range(8):
        f = spread(f, 127, 31)
        peaks.append(max(f))
    show("largest forward difference before places 0 to 8", joined(peaks))
    show("largest differences that 10 and 11 bits hold", joined([2 ** 9 - 1, 2 ** 10 - 1]))
    small = needed_start(7, 3)[0]
    b = bounds(small, 7, 3)
    show("values of 4 and 3 bits, start value and largest difference", joined([small, b["sums"]]))

    # all 4^6 blocks of six places with values of size 1
    length = 6
    start = needed_start(1, 1, length)[0]
    widest = [[[0] * 8 for _ in range(length + 1)] for _ in "fb"]
    changed = [0, 0]
    count = 0
    for places in every_block(length):
        count += 1
        for back, rows in enumerate(widest):
            m = [0] + [-start] * 7
            for t in range(length + 1):
                for d in range(8):
                    rows[t][d] = max(rows[t][d], max(m[s] - m[s ^ d] for s in range(8)))
                if t < length:
                    m = (backward if back else forward)(m, *places[t])
        right = outputs(places, 1000)
        for i, s in enumerate((start, start - 1)):
            changed[i] += outputs(places, s) != right
    agree = 0
    for back, rows in enumerate(widest):
        f = [0] + [start] * 7
        for row in rows:
            agree += sum(a == b for a, b in zip(row, f))
            f = spread(f, 1, 1, bool(back))
    show("blocks of six places with values of size 1", commas([count]))
    show("start value for them", joined([start]))
    show("largest differences equal to the bound, of", joined([agree, 2 * 8 * (length + 1)]))
    show("blocks changed by the start value and by one less", commas(changed))


# --- the clocks ----------------------------------------------------------------------------------

def small_run():
    """Two blocks of the small unit, the second one with a gap of two clocks."""
    first = [(v, q, t, int(t == 6), 1, 0) for t, (v, q) in enumerate(zip(V, Q))]
    return Clocks(4, 24, 7).run([*first, *first[:2], None, None, *first[2:]], 29)


def clocks():
    head("The clocks")
    _, ready, out = small_run()
    show("small unit, clocks with ready low", joined(c for c, r in enumerate(ready) if not r))
    show("small unit, clocks with a value", joined(c for c, o in enumerate(out) if o))
    show("small unit, places of the values", joined(o[3] for o in out if o))
    show("small unit, values", joined(o[1] for o in out if o))
    record = json.loads((DATA / "bench.json").read_text())
    for k, (first, last) in record["latency"].items():
        show(f"k = {int(k):,}, clocks to the first and the last value", commas([first, last]))
    n = 1027
    show("k = 1,024, clocks between back-to-back blocks", commas([32 * math.ceil(n / 32)]))
    for k in (1024, 6144):
        show(f"k = {k:,}, clocks of 16 half iterations one after the other, message bits for each clock",
             f"{16 * (k + 40):,} {k / (16 * (k + 40)):.4f}")
    show("k = 40, message bits for each clock", f"{40 / (16 * 80):.5f}")


# --- the records ---------------------------------------------------------------------------------

def bench():
    head("The bench")
    record = json.loads((DATA / "bench.json").read_text())
    total = values = 0
    for name, counts in record["streams"].items():
        for key, value in counts.items():
            show(f"{name}, {key}", commas([value]))
        total += counts["clocks"]
        values += counts["values"]
    show("clocks and values in all", commas([total, values]))
    show("disagreements of the circuit", joined([sum(record["totals"].values())]))
    streams = ("small", "large", "link")
    for fault in record["faults"]:
        show(fault["fault"], commas(fault[f"{s}_times"] + fault[f"{s}_values"] for s in streams))
    caught = sum(f["caught"] for f in record["faults"])
    show("faults and faults caught", joined([len(record["faults"]), caught]))
    alone = [sum(f[f"{s}_times"] + f[f"{s}_values"] > 0 for f in record["faults"]) for s in streams]
    show("faults caught in each stream", joined(alone))


def gates():
    head("The netlists")
    designs = json.loads((DATA / "gates.json").read_text())["designs"]

    def row(d):
        return [d["two_input"], d["not"], d["flip_flops"], sum(d["memory_bits"])]
    for name, d in designs.items():
        show(f"{name}, gates, inverters, flip-flops, memory bits, levels", commas([*row(d), d["depth"]]))
    unit, step, value, wide = (row(designs[n]) for n in ("siso_unit", "metric_step", "extrinsic_value", "siso_unit W=12"))
    rest = [a - 2 * b - c for a, b, c in zip(unit, step, value)]
    show("remainder, gates, inverters, flip-flops, memory bits", commas(rest))
    show("shares of the two steps, the output and the rest",
         " ".join(f"{100 * x / unit[0]:.1f}%" for x in (2 * step[0], value[0], rest[0])))
    show("levels of the forward and the backward loop", joined([designs["siso_unit"][f"{m}_q_loop"] for m in ("alpha", "beta")]))
    show("bits of the window bank and of the kept metrics", commas(designs["siso_unit"]["memory_bits"]))
    show("one bit more, added gates, their share and added memory bits",
         f"{wide[0] - unit[0]} {100 * (wide[0] - unit[0]) / unit[0]:.1f}% {wide[3] - unit[3]:,}")
    show("forward metrics of a whole block of 6,147 places, bits", commas([6147 * 88]))


NAMES = ("floating point", "integers", "unit")


def errors():
    """The lines of the record as k, dB, the wrong blocks of the three decoders, both and the blocks."""
    out = []
    for line in (DATA / "errors.txt").read_text().splitlines():
        if line[0] != "#":
            v = line.split()
            out.append((int(v[0]), float(v[1]), (int(v[3]), int(v[5]), int(v[7])), int(v[8]), int(v[9])))
    return out


def half_width(wrong, blocks):
    p = wrong / blocks
    return 1.96 * math.sqrt(p * (1 - p) / blocks)


def crossing(points, d, target):
    """Eb/N0 at the target rate on straight lines through the logarithms, and the variance of this value."""
    logs = [math.log10(p[2][d] / p[4]) for p in points]
    goal = math.log10(target)
    i = next(i for i in range(len(logs) - 1) if logs[i] >= goal > logs[i + 1])
    step, drop = points[i + 1][1] - points[i][1], logs[i] - logs[i + 1]
    where = points[i][1] + step * (logs[i] - goal) / drop
    slopes = step * (goal - logs[i + 1]) / drop ** 2, step * (logs[i] - goal) / drop ** 2
    variance = 0
    for slope, p in zip(slopes, points[i:i + 2]):
        rate = p[2][d] / p[4]
        variance += slope ** 2 * (1 - rate) / rate / p[4] / math.log(10) ** 2
    return where, variance


def simulation():
    head("The simulation")
    points = errors()
    show("blocks sent", commas([sum(p[4] for p in points)]))
    for k, dB, wrong, both, blocks in points:
        show(f"k = {k:,}, {dB} dB, blocks and wrong blocks of the three decoders", commas([blocks, *wrong]))
        show(f"k = {k:,}, {dB} dB, rates of the three decoders in percent",
             " ".join(f"{100 * w / blocks:.3f}+-{100 * half_width(w, blocks):.3f}" for w in wrong))
    k, dB, wrong, both, blocks = points[3]
    show("k = 1,024, 1.0 dB, blocks wrong in floating point and in the unit", commas([both]))
    for k, target in ((1024, 0.01), (6144, 0.1)):
        chosen = [p for p in points if p[0] == k]
        found = [crossing(chosen, d, target) for d in range(3)]
        show(f"k = {k:,}, dB at a rate of {target}", " ".join(f"{x:.3f}" for x, _ in found))
        for name, a, b in (("rounding", 0, 1), ("the windows", 1, 2), ("both", 0, 2)):
            loss = found[b][0] - found[a][0]
            show(f"k = {k:,}, dB lost by {name}", f"{loss:.3f} +- {1.96 * math.sqrt(found[a][1] + found[b][1]):.3f}")


def examples():
    head("Worked examples and exercises")
    b = bounds(needed_start(63, 15)[0], 63, 15)
    show("values of 7 and 5 bits, start value, output sums", joined([needed_start(63, 15)[0], b["sums"]]))
    show("three quarters of 2, 6, -6, 170", joined(scaled(x, 127) for x in (2, 6, -6, 170)))
    show("300 minus -500 in 10 bits", joined([(300 + 500 + 512) % 1024 - 512]))
    n = 67
    show("k = 64, clocks for a block alone and between blocks", joined([n + 32 + 5, 32 * math.ceil(n / 32)]))
    show("k = 64, clocks with ready low", joined([32 * math.ceil(n / 32) - n]))
    show("windows of 16, bank, kept entries, kept bits", commas([16 * 115, 2 * 384, 2 * 384 * 88]))
    show("windows of 64, bank, kept entries, kept bits", commas([64 * 115, 2 * 96, 2 * 96 * 88]))
    show("windows of 64, clocks for k = 1,024", commas([1027 + 64 + 5]))


def main():
    read_stated()
    hand()
    width()
    clocks()
    bench()
    gates()
    simulation()
    examples()
    missing = sorted(set(STATED) - USED)
    if missing:
        print("stated but never computed:", *missing, sep="\n")
    if missing or WRONG:
        sys.exit(1)
    print("All chapter 99 numbers reproduced.")


if __name__ == "__main__":
    main()
