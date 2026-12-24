"""Test the survivor circuits of hdl/viterbi/ against a Python model with Verilator.

    python3 tb/viterbi/run_survivor.py            # run and compare with data/ch87/bench.json
    python3 tb/viterbi/run_survivor.py --write    # run and write that record

The model keeps the decision bits and the starting states of every tick since the
last reset, and it finds each message bit by walking back through them from the
starting state that the header of the circuit names. It knows nothing of
registers, banks or directions.

small   survivor_exchange and survivor_traceback with M = 2 and DEPTH = 5, random
        decision bits and random starting states, with idle clocks and resets
large   both units with M = 6 and DEPTH = 64, some runs with the decisions that a
        decoder of 171/133 takes on noisy values and the others with random decision
        bits, with random starting states, idle clocks and resets
chain   path_metrics2 for 171/133 with Q = 3 and W = 6 in front of both units, whose
        starting state is always 0, on noisy values with idle clocks and resets

Then one fault at a time is planted in a copy of the sources, and the counter
named beside the fault must report it. Seed 8700. The program exits with 0 when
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
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent.parent
HDL = LAB / "hdl" / "viterbi"
BENCH = LAB / "tb" / "viterbi" / "survivor_bench.sv"
RECORD = LAB / "data" / "ch87" / "bench.json"
FILES = ("branch_metrics.sv", "acs2.sv", "path_metrics2.sv", "decision_bank.sv", "survivor_exchange.sv",
         "survivor_traceback.sv")
SEED = 8700

EXCHANGE, TRACEBACK, BANK = "survivor_exchange.sv", "survivor_traceback.sv", "decision_bank.sv"
# name, file, text that occurs once, text put in its place, result line that must show it
FAULTS = [
    ("the multiplexers take the losing survivor", EXCHANGE,
     "dropped[s] ? history[P1][i-1] : history[P0][i-1]", "dropped[s] ? history[P0][i-1] : history[P1][i-1]",
     "wrong_large_x"),
    ("a register keeps its place and does not shift", EXCHANGE,
     "history[P1][i-1]", "history[P1][i]", "wrong_large_x"),
    ("the output always follows state 0", EXCHANGE,
     "{start[M-2:0], dropped[start]}", "{start[M-2:0] & '0, dropped[0]}", "wrong_large_x"),
    ("ready comes one tick early", EXCHANGE,
     "ticks == C'(DEPTH)", "ticks >= C'(DEPTH - 1)", "wrong_small_x"),
    ("the bank is written before it is read", BANK,
     "q <= words[address];", "q <= write ? d : words[address];", "wrong_large_t"),
    ("the bank ignores its write signal", BANK,
     "if (write) words", "if (write | 1'b1) words", "wrong_large_t"),
    ("the direction never turns", TRACEBACK,
     "down <= ~down;", "down <= down;", "wrong_large_t"),
    ("the trace reads in the order of writing", TRACEBACK,
     "traced_down ? place : LAST - place", "traced_down ? LAST - place : place", "wrong_large_t"),
    ("the trace reads the idle bank", TRACEBACK,
     "trace_from  <= traced;", "trace_from  <= bank == 2'd2 ? 2'd0 : bank + 2'd1;", "wrong_large_t"),
    ("the decoder starts from the named state and not where the trace ended", TRACEBACK,
     "first ? trace : decode", "first ? held : decode", "wrong_large_t"),
    ("the trace goes on across blocks", TRACEBACK,
     "first ? held : trace", "trace", "wrong_large_t"),
    ("the starting state is taken one tick early", TRACEBACK,
     "if (last) held <= start;", "if (place == LAST - 1'b1) held <= start;", "wrong_large_t"),
    ("the decoder appends the opposite decision bit", TRACEBACK,
     "q[decode_from][decode_now]", "~q[decode_from][decode_now]", "wrong_large_t"),
    ("the bits of a block are not turned around", TRACEBACK,
     "turned ? LAST - place : place", "place", "wrong_large_t"),
    ("the two generators are exchanged in the array", "path_metrics2.sv",
     "{^(r & G1), ^(r & G2)}", "{^(r & G2), ^(r & G1)}", "wrong_chain_t"),
]


def pack(fields):
    value = 0
    for number, bits in fields:
        value = (value << bits) | (number & ((1 << bits) - 1))
    return value


class Survivors:
    """The decision words and the starting states of the ticks since the last reset."""

    def __init__(self, m, depth):
        self.m, self.depth, self.words, self.starts = m, depth, [], []

    def bit(self, tick, start):
        """The message bit of a tick on the survivor of the starting state at the tick start."""
        state = self.starts[start]
        for t in range(start, tick, -1):
            state = (2 * state + (self.words[t] >> state & 1)) % (1 << self.m)
        return state >> (self.m - 1)

    def clock(self, reset, enable, word, start):
        """ready and message of both units after this clock."""
        if reset:
            self.words, self.starts = [], []
            return [(0, 1)] * 4
        if not enable:
            return [(0, 1)] * 4
        self.words.append(word)
        self.starts.append(start)
        now, depth = len(self.words) - 1, self.depth
        out = [(0, 1)] * 4
        if now >= depth:
            out[:2] = [(1, 1), (self.bit(now - depth, now), 1)]
        old = now - 4 * depth - 1
        if old >= 0:
            out[2:] = [(1, 1), (self.bit(old, (old // depth + 2) * depth - 1), 1)]
        return out


class Decoder:
    """The decision words of 171/133 on noisy values of 3 bits, with a random message."""

    def __init__(self, rng):
        self.rng, self.state, self.metrics = rng, 0, [0] * 64

    def values(self):
        contents = self.rng.getrandbits(1) << 6 | self.state
        self.state = contents >> 1
        pair = []
        for g in (0o171, 0o133):
            y = 1 - 2 * ((contents & g).bit_count() % 2) + self.rng.gauss(0, 0.8)
            pair.append(max(-3, min(3, round(y / 0.45))))
        return pair

    def word(self, pair):
        def price(contents):
            return sum(max(0, -y if (contents & g).bit_count() % 2 == 0 else y)
                       for y, g in zip(pair, (0o171, 0o133)))
        word, new = 0, []
        for s in range(64):
            a, b = (self.metrics[(2 * s + d) % 64] + price(2 * s + d) for d in (0, 1))
            new.append(min(a, b))
            word |= int(b < a) << s
        self.metrics = new
        return word


def plan(rng, ticks, longest):
    """(reset, enable) of each clock: runs of ticks with one idle clock in ten, each run after a reset."""
    clocks, done = [], 0
    while done < ticks:
        clocks += [(1, rng.getrandbits(1)) for _ in range(rng.choice((1, 2)))]
        for _ in range(rng.randrange(longest // 4, longest)):
            while rng.random() < 0.1:
                clocks.append((0, 0))
            clocks.append((0, 1))
            done += 1
    return clocks


def small_vectors(rng):
    model = Survivors(2, 5)
    for reset, enable in plan(rng, 40000, 400):
        word, start = rng.getrandbits(4), rng.getrandbits(2)
        yield pack([(reset, 1), (enable, 1), (word, 4), (start, 2), *model.clock(reset, enable, word, start)])


def large_vectors(rng):
    model, decoder, runs = Survivors(6, 64), Decoder(rng), 0
    for reset, enable in plan(rng, 12000, 1500):
        runs += reset
        if runs % 3 and enable:
            word = decoder.word(decoder.values())
        else:
            word = rng.getrandbits(64)
        start = rng.getrandbits(6)
        yield pack([(reset, 1), (enable, 1), (word, 64), (start, 6), *model.clock(reset, enable, word, start)])


def chain_vectors(rng):
    """The array registers its values, so its decisions come to the survivor units two edges after them."""
    model, decoder, loaded, waiting = Survivors(6, 64), Decoder(rng), None, None
    for reset, enable in plan(rng, 6000, 1500):
        pair = decoder.values() if enable else [rng.randrange(-3, 4) for _ in range(2)]
        outputs = model.clock(reset, waiting is not None, waiting, 0)
        waiting = None if reset or loaded is None else decoder.word(loaded)
        if reset:
            decoder.metrics = [0] * 64
        loaded = pair if enable and not reset else None
        yield pack([(reset, 1), (enable, 1), (pair[0], 3), (pair[1], 3), *outputs])


def write_vectors(folder):
    rng = random.Random(SEED)
    lengths = {}
    for name, vectors in (("small", small_vectors(rng)), ("large", large_vectors(rng)),
                          ("chain", chain_vectors(rng))):
        rows = [f"{v:x}" for v in vectors]
        (folder / f"{name}.hex").write_text("\n".join(rows) + "\n")
        lengths[name] = len(rows)
    (folder / "lengths.svh").write_text(
        "".join(f"  localparam int {name.upper()} = {n};\n" for name, n in lengths.items()))
    return lengths


def run(sources, folder):
    build = subprocess.run(
        ["verilator", "--binary", "--timing", "-Wall", "-Wno-DECLFILENAME", "-Wno-BLKSEQ", "-Wno-UNUSEDSIGNAL",
         f"-I{folder}", "--top-module", "survivor_bench", "--Mdir", str(folder / "obj"), "-o", "bench", "-j", "0",
         *map(str, sources), str(BENCH)], capture_output=True, text=True, cwd=folder)
    if build.returncode:
        sys.exit("Verilator failed:\n" + build.stderr)
    done = subprocess.run([str(folder / "obj" / "bench")], capture_output=True, text=True, cwd=folder)
    if done.returncode:
        sys.exit("the bench stopped:\n" + done.stdout + done.stderr)
    return {key: int(value) for key, value in re.findall(r"(wrong_\w+) (\d+)", done.stdout)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch87/bench.json")
    write = parser.parse_args().write
    if shutil.which("verilator") is None:
        print("verilator is not installed")
        sys.exit(2)
    caught = []
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name)
        vectors = write_vectors(folder)
        print("clocks: " + "  ".join(f"{k} {v}" for k, v in vectors.items()))
        totals = run([HDL / f for f in FILES], folder)
        print("  ".join(f"{k} {v}" for k, v in totals.items()))
        good = len(totals) == 6 and all(v == 0 for v in totals.values())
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
        print("wrote data/ch87/bench.json")
    elif not RECORD.exists() or json.loads(RECORD.read_text()) != record:
        print("data/ch87/bench.json DIFFERS")
        good = False
    else:
        print("data/ch87/bench.json agrees")
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()
