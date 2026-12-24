"""Test the circuits of hdl/viterbi/ against Python models with Verilator.

    python3 tb/viterbi/run_viterbi.py            # run and compare with data/ch86/bench.json
    python3 tb/viterbi/run_viterbi.py --write    # run and write that record

The models compute what every circuit must hold, from the definitions of the
chapter and not from the SystemVerilog. Path metrics are plain integers in the
models, they are never normalized, and only the comparison with a circuit
reduces them modulo 2^W.

branch_metrics   every pair of levels at 3 and at 4 bits
acs2             W = 6, B = 3, every input whose two true sums differ by at most 31
acs4             both forms, W = 3 and B = 2 with every input whose four true sums
                 differ by at most 3 in pairs, and 20000 random inputs with W = 6
                 and B = 4 whose sums differ by at most 31, with many equal sums
path_metrics2    generators 5 and 7 with Q = 3 and W = 5: a walk that takes each of
                 the 49 received pairs in each set of path metric differences that a
                 reset can lead to. Generators 171 and 133 with Q = 3 and W = 6: noise,
                 random levels, full strength and runs of zeros, with idle clocks and resets
path_metrics4    both forms, generators 171 and 133, with a stream of the same kinds

Then one fault at a time is planted in a copy of the sources, and the counter
named beside the fault must report it. Seed 8600. The program exits with 0 when
the circuits pass, every fault is caught and the record agrees, 1 when one of
these fails, and 2 when Verilator is missing.
"""

import argparse
import json
import random
import re
import shutil
import subprocess
import sys
import tempfile
from collections import deque
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent.parent
HDL = LAB / "hdl" / "viterbi"
BENCH = LAB / "tb" / "viterbi" / "viterbi_bench.sv"
RECORD = LAB / "data" / "ch86" / "bench.json"
FILES = ("branch_metrics.sv", "acs2.sv", "acs4.sv", "path_metrics2.sv", "path_metrics4.sv")
SEED = 8600

# name, file, text that occurs once, text put in its place, result line that must show it
FAULTS = [
    ("the second value is charged to the opposite bit", "branch_metrics.sv",
     "zero2   = y2[Q-1] ?", "zero2   = !y2[Q-1] ?", "wrong_branch"),
    ("a tie goes to the branch that drops a 1", "acs2.sv",
     "dropped = gap[W-1];", "dropped = gap[W-1] | (gap == '0);", "wrong_acs2"),
    ("the sums are compared as plain numbers", "acs2.sv",
     "dropped = gap[W-1];", "dropped = sum1 < sum0;", "wrong_acs2"),
    ("the comparison is one bit narrower", "acs2.sv",
     "dropped = gap[W-1];", "dropped = gap[W-2];", "wrong_small2"),
    ("the larger sum is kept", "acs2.sv",
     "dropped ? sum1 : sum0", "dropped ? sum0 : sum1", "wrong_acs2"),
    ("one of the six comparisons is reversed", "acs4.sv",
     "gap21      = sum[2] - sum[1];", "gap21      = sum[1] - sum[2];", "wrong_acs4_six"),
    ("the tree reports the loser of the last comparison", "acs4.sv",
     "last[W-1] ? gap32[W-1] : gap10[W-1]", "last[W-1] ? gap10[W-1] : gap32[W-1]", "wrong_acs4_tree"),
    ("both branches into a state carry the label of the first", "path_metrics2.sv",
     "held[outputs(2 * s + 1)]", "held[outputs(2 * s)]", "wrong_large2"),
    ("the two generators are exchanged", "path_metrics2.sv",
     "{^(r & G1), ^(r & G2)}", "{^(r & G2), ^(r & G1)}", "wrong_large2"),
    ("a reset leaves the path metrics as they are", "path_metrics2.sv",
     "metrics <= '0;", "metrics <= metrics;", "wrong_large2"),
    ("an idle clock is taken as a tick", "path_metrics2.sv",
     "if (loaded) begin", "if (loaded | ready) begin", "wrong_large2"),
    ("the two ticks of a radix-4 step are exchanged", "path_metrics4.sv",
     "{outputs(EARLIER), outputs(LATER)}", "{outputs(LATER), outputs(EARLIER)}", "wrong_large4_six"),
]


def signed(value, bits):
    return value - (1 << bits) if value >> (bits - 1) else value


def pack(fields):
    value = 0
    for number, bits in fields:
        value = (value << bits) | (number & ((1 << bits) - 1))
    return value


def packed(values, bits):
    """The values side by side with number 0 in the lowest bits, as a packed array holds them."""
    return sum((v & ((1 << bits) - 1)) << (bits * i) for i, v in enumerate(values))


def costs(y1, y2):
    """The four branch metrics, at 2 v1 + v2: each value whose sign contradicts the bit is paid in full."""
    return [max(0, -y1 if v < 2 else y1) + max(0, -y2 if v % 2 == 0 else y2) for v in range(4)]


def branch_vectors(q):
    top = (1 << (q - 1)) - 1
    for y1 in range(-top, top + 1):
        for y2 in range(-top, top + 1):
            yield pack([(y1, q), (y2, q), (packed(costs(y1, y2), q), 4 * q)])


def winner(sums, w):
    """The first smallest sum when wrapped sums stand for integers no two of which differ by 2^(w-1) or more.

    The sums are read around a circle from each of its places in turn. The right place has every sum within the
    half circle in front of it and one sum on it. None is returned when there is no such place."""
    for start in set(sums):
        if all((s - start) % (1 << w) < 1 << (w - 1) for s in sums):
            return sums.index(start)
    return None


def acs_vector(metrics, prices, w, b):
    ways = len(metrics)
    sums = [(m + c) % (1 << w) for m, c in zip(metrics, prices)]
    best = winner(sums, w)
    if best is None:
        return None
    return pack([(packed(metrics, w), ways * w), (packed(prices, b), ways * b), (sums[best], w), (best, ways // 2)])


def acs2_vectors():
    for m in range(4096):
        for c in range(64):
            yield acs_vector([m & 63, m >> 6], [c & 7, c >> 3], 6, 3)


def acs4_small_vectors():
    for m in range(4096):
        metrics = [(m >> (3 * i)) & 7 for i in range(4)]
        for c in range(256):
            yield acs_vector(metrics, [(c >> (2 * i)) & 3 for i in range(4)], 3, 2)


def acs4_vectors(rng):
    for n in range(20000):
        base, width = rng.randrange(64), 3 if n % 2 else 32
        prices = [rng.randrange(13) for _ in range(4)]
        metrics = [(base + rng.randrange(width) - c) % 64 for c in prices]
        yield acs_vector(metrics, prices, 6, 4)


class Array:
    """The path metrics as integers, with the clocked behaviour that the headers of the circuits describe."""

    def __init__(self, m, g1, g2):
        self.m, self.states = m, 1 << m
        self.into = []
        for s in range(self.states):
            pair = []
            for y in (0, 1):
                r = 2 * s + y
                pair.append((r % self.states, 2 * ((r & g1).bit_count() % 2) + (r & g2).bit_count() % 2))
            self.into.append(pair)
        self.held, self.loaded, self.ready = [], False, False
        self.metrics, self.dropped = [0] * self.states, [0] * self.states
        self.widest = 0

    def step(self, metrics, price):
        """One tick: the new path metrics, the dropped bits and the largest difference of two compared sums."""
        new, dropped, widest = [], [], 0
        for (a, va), (b, vb) in self.into:
            first, second = metrics[a] + price[va], metrics[b] + price[vb]
            new.append(min(first, second))
            dropped.append(int(second < first))
            widest = max(widest, abs(first - second))
        return new, dropped, widest

    def clock(self, reset, enable, values):
        """One clock with the values of one tick, or of several ticks one after the other."""
        ready, held, loaded = self.loaded, self.held, self.loaded
        if enable:
            self.held = [costs(*pair) for pair in values]
        self.loaded = bool(enable) and not reset
        if reset:
            self.metrics, self.dropped, self.ready = [0] * self.states, [0] * self.states, False
            return
        self.ready = ready
        if loaded:
            metrics, paths = self.metrics, [0] * self.states
            for tick, price in enumerate(held):
                new, dropped, widest = self.step(metrics, price)
                self.widest = max(self.widest, widest)
                # a survivor takes along the bits that its path dropped at the earlier ticks of this clock
                paths = [paths[self.into[s][d][0]] | (d << tick) for s, d in enumerate(dropped)]
                metrics = new
            self.metrics, self.dropped = metrics, paths

    def outputs(self, w, bits):
        """ready, dropped and metrics as the circuit shows them."""
        return [(int(self.ready), 1), (packed(self.dropped, bits), bits * self.states),
                (packed(self.metrics, w), w * self.states)]


def small_walk():
    """Inputs that take every received pair in every set of differences reachable from equal metrics.

    Returns the clocks and the number of sets. Each step takes a pair not yet used in the present set, or
    else the shortest way to a set that has one, where a reset leads back to equal metrics."""
    code = Array(2, 5, 7)
    pairs = [(a, b) for a in range(-3, 4) for b in range(-3, 4)]
    start = (0, 0, 0, 0)
    follow, found, known = {}, [start], {start}
    for state in found:
        follow[state] = []
        for pair in pairs:
            new, _, _ = code.step(state, costs(*pair))
            low = min(new)
            after = tuple(v - low for v in new)
            follow[state].append(after)
            if after not in known:
                known.add(after)
                found.append(after)
    left = {state: list(range(49)) for state in found}
    clocks, state = [(1, 0, (0, 0))], start
    while True:
        if left[state]:
            way = [left[state][-1]]
        else:
            seen, queue, goal = {state: None}, deque([state]), None
            while queue and goal is None:
                here = queue.popleft()
                for step, after in [*enumerate(follow[here]), (-1, start)]:
                    if after not in seen:
                        seen[after] = (here, step)
                        queue.append(after)
                        if left[after]:
                            goal = after
                            break
            if goal is None:
                break
            way = []
            while seen[goal]:
                goal, step = seen[goal]
                way.append(step)
            way.reverse()
        for step in way:
            if step < 0:
                # the pending tick is finished on an idle clock before the reset
                clocks += [(0, 0, (0, 0)), (1, 0, (0, 0))]
                state = start
            else:
                clocks.append((0, 1, pairs[step]))
                if step in left[state]:
                    left[state].remove(step)
                state = follow[state][step]
    clocks.append((0, 0, (0, 0)))
    return clocks, len(found)


def large_stream(rng, ticks):
    """Quantized pairs of the code with generators 171 and 133, in blocks of 200 ticks of four kinds."""
    values, state = [], 0
    for block in range(ticks // 200):
        for _ in range(200):
            if block % 4 == 0:
                values.append((3, 3))
            elif block % 4 == 1:
                state = rng.getrandbits(1) << 6 | state
                pair = []
                for g in (0o171, 0o133):
                    y = (1 - 2 * ((state & g).bit_count() % 2)) + rng.gauss(0, 0.8)
                    pair.append(max(-3, min(3, round(y / 0.45))))
                values.append(tuple(pair))
                state >>= 1
            elif block % 4 == 2:
                values.append((rng.randrange(-3, 4), rng.randrange(-3, 4)))
            else:
                values.append((rng.choice((-3, 3)), rng.choice((-3, 3))))
    return values


def large_clocks(rng, ticks, each):
    """The stream with each ticks to a clock, one idle clock in ten and one reset in five hundred."""
    values = large_stream(rng, ticks)
    clocks = [(1, 0, [(0, 0)] * each)]
    for i in range(0, len(values), each):
        while rng.random() < 0.1:
            clocks.append((0, 0, [(rng.randrange(-3, 4), rng.randrange(-3, 4)) for _ in range(each)]))
        clocks.append((int(rng.random() < 0.002), 1, values[i:i + each]))
    return clocks


def array_vectors(code, clocks, w, bits):
    for reset, enable, values in clocks:
        code.clock(reset, enable, values)
        flat = [(y, 3) for pair in values for y in pair]
        yield pack([(reset, 1), (enable, 1), *flat, *code.outputs(w, bits)])


def write_vectors(folder):
    rng = random.Random(SEED)
    walk, sets = small_walk()
    small, large, fast = Array(2, 5, 7), Array(6, 0o171, 0o133), Array(6, 0o171, 0o133)
    files = {
        "branch3": branch_vectors(3),
        "branch4": branch_vectors(4),
        "acs2": acs2_vectors(),
        "acs4_small": acs4_small_vectors(),
        "acs4": acs4_vectors(rng),
        "small2": array_vectors(small, [(r, e, [p]) for r, e, p in walk], 5, 1),
        "large2": array_vectors(large, large_clocks(rng, 8000, 1), 6, 1),
        "large4": array_vectors(fast, large_clocks(rng, 8000, 2), 6, 2),
    }
    lengths = {}
    for name, vectors in files.items():
        lines = [f"{v:x}" for v in vectors if v is not None]
        (folder / f"{name}.hex").write_text("\n".join(lines) + "\n")
        lengths[name] = len(lines)
    (folder / "lengths.svh").write_text(
        "".join(f"  localparam int {name.upper()} = {n};\n" for name, n in lengths.items()))
    return {**lengths, "small2_sets": sets, "small2_widest": small.widest, "large2_widest": large.widest,
            "large4_widest": fast.widest}


def run(sources, folder):
    build = subprocess.run(
        ["verilator", "--binary", "--timing", "-Wall", "-Wno-DECLFILENAME", "-Wno-BLKSEQ", "-Wno-UNUSEDSIGNAL",
         f"-I{folder}", "--top-module", "viterbi_bench", "--Mdir", str(folder / "obj"), "-o", "bench", "-j", "0",
         *map(str, sources), str(BENCH)], capture_output=True, text=True, cwd=folder)
    if build.returncode:
        sys.exit("Verilator failed:\n" + build.stderr)
    done = subprocess.run([str(folder / "obj" / "bench")], capture_output=True, text=True, cwd=folder)
    if done.returncode:
        sys.exit("the bench stopped:\n" + done.stdout + done.stderr)
    return {key: int(value) for key, value in re.findall(r"(wrong_\w+) (\d+)", done.stdout)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch86/bench.json")
    write = parser.parse_args().write
    if shutil.which("verilator") is None:
        print("verilator is not installed")
        sys.exit(2)
    caught = []
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name)
        vectors = write_vectors(folder)
        print("  ".join(f"{k} {v}" for k, v in vectors.items()))
        totals = run([HDL / f for f in FILES], folder)
        print("  ".join(f"{k} {v}" for k, v in totals.items()))
        good = len(totals) == 8 and all(v == 0 for v in totals.values())
        for label, file, old, new, where in FAULTS:
            text = (HDL / file).read_text()
            if text.count(old) != 1:
                sys.exit(f"the text of the fault '{label}' does not occur exactly once")
            for f in FILES:
                (folder / f).write_text(text.replace(old, new) if f == file else (HDL / f).read_text())
            shutil.rmtree(folder / "obj")
            result = run([folder / f for f in FILES], folder)
            seen = result[where] > 0
            good = good and seen
            caught.append({"fault": label, "file": file, "seen_in": where, "count": result[where]})
            print(f"fault: {label}: {where} {result[where]} {'caught' if seen else 'MISSED'}")
    record = {"seed": SEED, "vectors": vectors, "totals": totals, "faults": caught}
    if write:
        RECORD.parent.mkdir(parents=True, exist_ok=True)
        RECORD.write_text(json.dumps(record, indent=2) + "\n")
        print("wrote data/ch86/bench.json")
    elif not RECORD.exists() or json.loads(RECORD.read_text()) != record:
        print("data/ch86/bench.json DIFFERS")
        good = False
    else:
        print("data/ch86/bench.json agrees")
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()
