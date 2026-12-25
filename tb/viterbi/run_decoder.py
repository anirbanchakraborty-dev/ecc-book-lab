"""Test the complete decoder of hdl/viterbi/ against a Python model with Verilator.

    python3 tb/viterbi/run_decoder.py            # run and compare with data/ch89/bench.json
    python3 tb/viterbi/run_decoder.py --write    # run and write that record

The model works on lists. Every tick since the last reset has a number, the metrics are whole
numbers without a limit, a block starts from state 0 alone, and each message bit is found by walking
back from state 0, either at the end of its block or at the last tick of the group after its own,
whichever comes first. It shares with the circuit the groups of ticks counted
from the reset, the ticks owed after a block, and the delay that the header of the circuit states.
It knows nothing of registers, banks, wrapped metrics, forced decisions or stored padding words.

small  the code 5/7 with values of 3 bits, metrics of 5 bits and groups of 5 ticks
large  the decoder of the chapter for 171/133 with 4 and 8 bits and groups of 64 ticks
link   the decoder of the chapter on the first 100 messages that ch89_simulation.c makes at 2 dB.
       Here the bits of that program, of the model and of the circuit all have to agree

small and large mix clean blocks, noise, random levels, strong random signs, zeros and constant
extremes, with short and long blocks, idle clocks inside and between blocks and resets. On clocks
without valid the other inputs are random. Every register and memory starts with random contents.

Then one fault at a time is planted in a copy of the sources, and the counter named beside the fault
must report it. Seed 8900. The program exits with 0 when the circuit passes, every fault is caught
and the record agrees, 1 when one of these fails, and 2 when Verilator or a C compiler is missing.
"""

import argparse
import json
import random
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent.parent
HDL = LAB / "hdl" / "viterbi"
BENCH = LAB / "tb" / "viterbi" / "decoder_bench.sv"
LINK = LAB / "python" / "ch89_simulation.c"
RECORD = LAB / "data" / "ch89" / "bench.json"
FILES = ("branch_metrics.sv", "acs2.sv", "path_metrics_block.sv", "decision_bank.sv", "survivor_traceback.sv",
         "viterbi_decoder.sv")
SEED = 8900
LINK_MESSAGES, LINK_DECIBELS, LINK_SEED = 100, 2, 8900

ARRAY, TOP = "path_metrics_block.sv", "viterbi_decoder.sv"
# name, kind, file, text that occurs once, text put in its place, result line that must show it
FAULTS = [
    ("the first six ticks are compared like the others", "start", ARRAY,
     "forced <= known;", "forced <= 1'b0;", "large_bits"),
    ("only five ticks are forced", "start", TOP,
     "known = age != C'(M);", "known = age < C'(M - 1);", "large_bits"),
    ("seven ticks are forced", "start", TOP,
     "known = age != C'(M);", "known = age <= C'(M);", "large_bits"),
    ("a forced unit replaces the metric and keeps the cost", "start", ARRAY,
     "cost1   = forced ? cost0 : held", "cost1   = held", "large_bits"),
    ("the last pair does not close the block", "end", TOP,
     "age <= last ? '0 : known", "age <= known", "large_time"),
    ("last closes a block on a clock without valid", "end", TOP,
     "else if (pad) owed", "else if (last) age <= '0; else if (pad) owed", "large_time"),
    ("padding stores the last decisions of the array", "end", TOP,
     "word = pad_2 ? '0 : dropped;", "word = dropped;", "large_bits"),
    ("one tick of padding is missing", "end", TOP,
     "owed <= O'(DELAY);", "owed <= O'(DELAY - 1);", "large_time"),
    ("a second block does not renew the count of padding", "end", TOP,
     "if (last) owed <=", "if (last & owed == '0) owed <=", "large_time"),
    ("the traces start in state 1", "end", TOP,
     ".start('0)", ".start(M'(1))", "large_bits"),
    ("padding fills the gaps inside a block", "gap", TOP,
     "~valid & age == '0 & owed != '0", "~valid & owed != '0", "large_time"),
    ("an idle clock counts as a pair", "gap", TOP,
     ".enable(valid)", ".enable(valid | (age != '0))", "large_time"),
    ("padding comes one clock early and covers the last pair", "gap", TOP,
     "pad_2  <= pad_1 & ~reset;", "pad_2  <= pad & ~reset;", "large_time"),
    ("a reset does not close the block", "reset", TOP,
     "if (reset) begin\n      age  <= '0;", "if (reset) begin", "large_bits"),
    ("a reset leaves the padding running", "reset", TOP,
     "      owed <= '0;\n", "", "large_bits"),
    ("the marks come out one tick early", "marks", TOP,
     "out_valid = turned_out & mark[1]", "out_valid = turned_out & mark_q[1]", "large_time"),
    ("padding is marked as a pair", "marks", TOP,
     ".d({real_tick, last_2})", ".d({tick, last_2})", "large_time"),
    ("the path metrics have 7 bits", "width", TOP,
     "parameter int W     = 8", "parameter int W     = 7", "large_bits"),
]


def pack(fields):
    value = 0
    for number, bits in fields:
        value = (value << bits) | (number & ((1 << bits) - 1))
    return value


class Code:
    def __init__(self, m, generators, top, depth):
        self.m, self.top, self.depth, self.delay = m, top, depth, 4 * depth + 1
        self.labels = [tuple((w & g).bit_count() % 2 for g in generators) for w in range(2 << m)]
        self.widest = 0

    def pulses(self, message):
        """The labels of the message bits and of m zeros after them, as levels of size 1."""
        state, out = 0, []
        for bit in [*message, *[0] * self.m]:
            contents = bit << self.m | state
            out.append(tuple(1 - 2 * v for v in self.labels[contents]))
            state = contents >> 1
        return out

    def words(self, pairs):
        """The decisions of a block that starts in state 0, one list for each tick."""
        size = 1 << self.m
        metrics, out = [None] * size, []
        metrics[0] = 0
        for y1, y2 in pairs:
            price = [max(0, y1 if a else -y1) + max(0, y2 if b else -y2) for a, b in self.labels]
            word, new = [0] * size, [None] * size
            for s in range(size):
                p = 2 * s % size
                a, b = metrics[p], metrics[p + 1]
                if a is not None and b is not None:
                    a += price[2 * s]
                    b += price[2 * s + 1]
                    if abs(b - a) > self.widest:
                        self.widest = abs(b - a)
                    word[s] = int(b < a)
                    new[s] = b if b < a else a
                elif a is not None:
                    new[s] = a + price[2 * s]
            metrics = new
            out.append(word)
        return out

    def outputs(self, clocks):
        """(out_valid, out_last, message) after each clock of a run that follows a reset."""
        ticks, blocks, pairs, newest = [], [], None, None
        for clock, (valid, last, y1, y2) in enumerate(clocks):
            if valid:
                if pairs is None:
                    pairs = []
                    blocks.append([len(ticks), None, pairs])
                pairs.append((y1, y2))
                ticks.append((clock, last))
                if last:
                    newest, blocks[-1][1], pairs = len(ticks) - 1, len(ticks) - 1, None
            elif pairs is None and newest is not None and len(ticks) - 1 < newest + self.delay:
                ticks.append((clock, 0))
        out, mask, depth = [(0, 0, 0)] * len(clocks), (1 << self.m) - 1, self.depth
        for first, end, pairs in blocks:
            words, tick = self.words(pairs), first
            stop = first + len(pairs)
            while tick < stop:
                limit = min((tick // depth + 1) * depth, stop)
                start = (tick // depth + 2) * depth - 1
                if end is not None and start > end:
                    start = end
                if start >= stop:
                    break
                state = 0
                for t in range(start, tick - 1, -1):
                    if t < limit and t + self.delay < len(ticks):
                        clock = ticks[t + self.delay][0] + 2
                        if clock < len(clocks):
                            out[clock] = (1, ticks[t][1], state >> (self.m - 1))
                    state = (2 * state + words[t - first][state]) & mask
                tick = limit
        self.edges = {(end + 1) % (6 * depth) for _, end, _ in blocks if end is not None}
        return out


def block(code, rng, kind, length):
    """The levels of one block and its message. Kinds without noise return the message for a check."""
    message = [rng.getrandbits(1) for _ in range(length - code.m)]
    top = code.top
    if kind == "clean":
        return [(top * a, top * b) for a, b in code.pulses(message)], message
    if kind in ("noise", "strong noise"):
        sigma = 0.7 if kind == "noise" else 1.5

        def level(v):
            return max(-top, min(top, round((v + rng.gauss(0, sigma)) * top / 1.68)))
        return [(level(a), level(b)) for a, b in code.pulses(message)], None
    if kind == "levels":
        return [(rng.randint(-top, top), rng.randint(-top, top)) for _ in range(length)], None
    if kind == "signs":
        return [(rng.choice((-top, top)), rng.choice((-top, top))) for _ in range(length)], None
    value = {"zeros": 0, "highest": top, "lowest": -top}[kind]
    return [(value, value)] * length, None


KINDS = ("clean", "clean", "noise", "noise", "noise", "strong noise", "levels", "signs", "zeros", "highest", "lowest")


def runs(code, rng, clocks, longest):
    """Runs of clocks, each after a reset, as lists of (valid, last, y1, y2) and the clean messages."""
    def idle():
        return 0, rng.getrandbits(1), rng.randint(-code.top, code.top), rng.randint(-code.top, code.top)
    # shortest blocks without a gap, whose ends fall on every place of six groups when M + 1 permits it
    run, size = [], code.m + 1
    for _ in range(6 * code.depth):
        pairs, _ = block(code, rng, "levels", size)
        run += [(1, int(i == size - 1), *pair) for i, pair in enumerate(pairs)]
    yield run + [idle() for _ in range(code.delay + 5)], []
    total = 0
    while total < clocks:
        # half of the runs begin with idle clocks, on which nothing may enter the survivor memory
        run, clean = [idle() for _ in range(rng.choice((0, rng.randrange(1, 2 * code.depth))))], []
        length = rng.randrange(clocks // 60, clocks // 10)
        while len(run) < length:
            size = rng.randrange(code.m + 1, longest) if rng.random() < 0.4 else rng.randrange(code.m + 1, 8 * code.m)
            pairs, message = block(code, rng, rng.choice(KINDS), size)
            wait = rng.choice((0, 0, 0.1, 0.5))
            clean.append((sum(row[0] for row in run), message))
            for i, (y1, y2) in enumerate(pairs):
                while i and rng.random() < wait:
                    run.append(idle())
                run.append((1, int(i == size - 1), y1, y2))
            if rng.random() < 0.5:
                run += [idle() for _ in range(rng.randrange(1, 2 * code.delay))]
        # half of the runs are cut anywhere, and the others end while the padding runs or after it
        run = run[:length] if rng.random() < 0.5 else run + [idle() for _ in range(rng.randrange(code.delay))]
        yield run, clean
        total += len(run)


def rows(code, run, outputs, rng, resets):
    """The vectors of a run, with one or two clocks of reset in front of it on which the inputs are random."""
    q = code.top.bit_length() + 1
    for _ in range(resets):
        yield pack([(1, 1), (rng.getrandbits(1), 1), (rng.getrandbits(1), 1), (rng.randint(-code.top, code.top), q),
                    (rng.randint(-code.top, code.top), q), (0, 3)])
    for (valid, last, y1, y2), (a, b, c) in zip(run, outputs):
        yield pack([(0, 1), (valid, 1), (last, 1), (y1, q), (y2, q), (a, 1), (b, 1), (c, 1)])


def mixed(code, rng, clocks, longest):
    """The vectors of one mixed stream and what it holds."""
    out, counts = [], {"clocks": 0, "resets": 0, "blocks": 0, "pairs": 0, "bits": 0}
    edges = set()
    for run, clean in runs(code, rng, clocks, longest):
        expected = code.outputs(run)
        given = [row[2] for row in expected if row[0]]
        for place, message in clean:
            if message is not None:
                seen = given[place:place + len(message)]
                if seen != message[:len(seen)]:
                    sys.exit("the model does not return a clean message")
        out += rows(code, run, expected, rng, rng.choice((1, 2)))
        edges |= code.edges
        counts["resets"] += 1
        counts["blocks"] += sum(row[0] & row[1] for row in run)
        counts["pairs"] += sum(row[0] for row in run)
        counts["bits"] += len(given)
    counts["clocks"] = len(out)
    counts["widest"] = code.widest
    counts["block_ends"] = len(edges)
    return out, counts


def link(code, rng, folder):
    """The vectors of the simulated link, on which the C program and the model must agree."""
    program = folder / "link"
    subprocess.run(["cc", "-O2", "-ffp-contract=off", "-o", str(program), str(LINK), "-lm"], check=True)
    text = subprocess.run([str(program), str(LINK_MESSAGES), str(LINK_DECIBELS), str(LINK_SEED), "dump"],
                          capture_output=True, text=True, check=True).stdout
    ticks = [tuple(map(int, line.split())) for line in text.splitlines()]
    size = len(ticks) // LINK_MESSAGES
    run = [(1, int(i % size == size - 1), y1, y2) for i, (y1, y2, _, _) in enumerate(ticks)]
    run += [(0, 0, 0, 0)] * (code.delay + 2)
    expected = code.outputs(run)
    given = [row[2] for row in expected if row[0]]
    if given != [t[3] for t in ticks]:
        sys.exit("the model and ch89_simulation.c do not agree")
    out = list(rows(code, run, expected, rng, 1))
    wrong = [i for i, t in enumerate(ticks) if t[2] != t[3]]
    return out, {"clocks": len(out), "messages": LINK_MESSAGES, "bits": len(given),
                 "wrong_bits": len(wrong), "wrong_messages": len({i // size for i in wrong})}


def write_vectors(folder):
    rng, contents = random.Random(SEED), {}
    streams = (("small", *mixed(Code(2, (0o5, 0o7), 3, 5), rng, 60000, 60)),
               ("large", *mixed(Code(6, (0o171, 0o133), 7, 64), rng, 60000, 700)),
               ("link", *link(Code(6, (0o171, 0o133), 7, 64), rng, folder)))
    for name, vectors, counts in streams:
        (folder / f"{name}.hex").write_text("\n".join(f"{v:x}" for v in vectors) + "\n")
        contents[name] = counts
    (folder / "lengths.svh").write_text(
        "".join(f"  localparam int {name.upper()} = {c['clocks']};\n" for name, c in contents.items()))
    return contents


def run_bench(sources, folder):
    build = subprocess.run(
        ["verilator", "--binary", "--timing", "-Wall", "-Wno-DECLFILENAME", "-Wno-BLKSEQ", "-Wno-UNUSEDSIGNAL",
         "--x-initial", "unique", f"-I{folder}", "--top-module", "decoder_bench", "--Mdir", str(folder / "obj"),
         "-o", "bench", "-j", "0", *map(str, sources), str(BENCH)], capture_output=True, text=True, cwd=folder)
    if build.returncode:
        sys.exit("Verilator failed:\n" + build.stderr)
    done = subprocess.run([str(folder / "obj" / "bench"), "+verilator+rand+reset+2", f"+verilator+seed+{SEED}"],
                          capture_output=True, text=True, cwd=folder)
    if done.returncode:
        sys.exit("the bench stopped:\n" + done.stdout + done.stderr)
    return {key: int(value) for key, value in re.findall(r"(\w+_(?:time|bits)) (\d+)", done.stdout)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch89/bench.json")
    write = parser.parse_args().write
    for tool in ("verilator", "cc"):
        if shutil.which(tool) is None:
            print(f"{tool} is not installed")
            sys.exit(2)
    caught = []
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name)
        contents = write_vectors(folder)
        for stream, counts in contents.items():
            print(f"{stream}: " + "  ".join(f"{k} {v}" for k, v in counts.items()))
        totals = run_bench([HDL / f for f in FILES], folder)
        print("  ".join(f"{k} {v}" for k, v in totals.items()))
        good = len(totals) == 6 and all(v == 0 for v in totals.values())
        for label, kind, file, old, new, where in FAULTS:
            text = (HDL / file).read_text()
            if text.count(old) != 1:
                sys.exit(f"the text of the fault '{label}' does not occur exactly once")
            for f in FILES:
                (folder / f).write_text(text.replace(old, new) if f == file else (HDL / f).read_text())
            shutil.rmtree(folder / "obj")
            result = run_bench([folder / f for f in FILES], folder)
            seen = result[where] > 0
            good = good and seen
            caught.append({"fault": label, "kind": kind, "file": file, "seen_in": where, **result})
            print(f"fault: {label}: {where} {result[where]} {'caught' if seen else 'MISSED'}")
    record = {"seed": SEED, "streams": contents, "totals": totals, "faults": caught}
    if write:
        RECORD.parent.mkdir(parents=True, exist_ok=True)
        RECORD.write_text(json.dumps(record, indent=2) + "\n")
        print("wrote data/ch89/bench.json")
    elif not RECORD.exists() or json.loads(RECORD.read_text()) != record:
        print("data/ch89/bench.json DIFFERS")
        good = False
    else:
        print("data/ch89/bench.json agrees")
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()
