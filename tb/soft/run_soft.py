"""Test the circuits of hdl/soft/ against Python models with Verilator.

    python3 tb/soft/run_soft.py            # run and compare with data/ch77/bench.json
    python3 tb/soft/run_soft.py --write    # run and write that record

The models below compute what every circuit must hold after every clock, from the
definitions and not from the SystemVerilog. The sorter is checked on 400 words of
16 reliabilities, half of them drawn from only three values so that ties are
common. The two pattern generators are checked on 500 random sets of a syndrome
and four columns, for 17 clocks each, so that the hold after the last pattern is
seen too. The combiner is checked on all 1024 inputs. Seed 7700.

Then one fault at a time is planted in a copy of the sources, and the bench must
report it. The program exits with 0 when the circuits pass, every fault is caught
and the record agrees, 1 when one of these fails, and 2 when Verilator is missing.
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
HDL = LAB / "hdl" / "soft"
BENCH = LAB / "tb" / "soft" / "soft_bench.sv"
RECORD = LAB / "data" / "ch77" / "bench.json"
FILES = ("least_reliable.sv", "gray_syndrome.sv", "count_syndrome.sv", "saturating_combiner.sv")
SEED = 7700

# name, file, text that occurs once, text put in its place, result line that must show it
FAULTS = [
    ("a tie moves the later position in front", "least_reliable.sv",
     "(reliability < held_r[j])", "(reliability <= held_r[j])", "wrong_sorter"),
    ("the empty flag of a cell is ignored", "least_reliable.sv",
     "start || !full[j] || ", "start || ", "wrong_sorter"),
    ("a new word does not empty the cells", "least_reliable.sv",
     " && !start;", ";", "wrong_sorter"),
    ("the Gray step flips the lowest 1", "gray_syndrome.sv",
     "~count & (count + 1'b1)", "count & (~count + 1'b1)", "wrong_gray"),
    ("the Gray pattern is the plain count", "gray_syndrome.sv",
     "count ^ (count >> 1)", "count", "wrong_gray"),
    ("the counting circuit forgets the hard decision", "count_syndrome.sv",
     "syndrome = base;", "syndrome = '0;", "wrong_count"),
    ("the sum wraps instead of saturating at the top", "saturating_combiner.sv",
     "if (sum > TOP) ", "if (1'b0) ", "wrong_combiner"),
    ("the sum wraps instead of saturating at the bottom", "saturating_combiner.sv",
     "(sum < -TOP)", "(1'b0)", "wrong_combiner"),
    ("the first copy is added to the old content", "saturating_combiner.sv",
     "(first ? '0 : (S + 1)'(stored))", "(S + 1)'(stored)", "wrong_combiner"),
]


def pack(fields):
    value = 0
    for number, bits in fields:
        value = (value << bits) | (number & ((1 << bits) - 1))
    return value


def sorter_vectors(rng):
    lines = []
    for word in range(400):
        choices = [2, 9, 15] if word % 2 else list(range(16))
        seen = []
        for i in range(16):
            r = rng.choice(choices)
            seen.append((r, i))
            best = sorted(seen)[:4]
            full = (1 << len(best)) - 1
            held_r = sum(v << (4 * j) for j, (v, _) in enumerate(best))
            held_i = sum(p << (4 * j) for j, (_, p) in enumerate(best))
            lines.append(pack([(i == 0, 1), (r, 4), (i, 4), (full, 4), (held_r, 16), (held_i, 16)]))
    return lines


def flipped(syndrome, columns, pattern):
    for j, column in enumerate(columns):
        if pattern >> j & 1:
            syndrome ^= column
    return syndrome


def pattern_vectors(rng):
    lines = []
    for _ in range(500):
        syndrome = rng.randrange(256)
        columns = [rng.randrange(1, 256) for _ in range(4)]
        for clock in range(17):
            k = min(clock, 15)
            gray = k ^ (k >> 1)
            lines.append(pack([(clock == 0, 1), (syndrome, 8)] + [(c, 8) for c in reversed(columns)] +
                              [(gray, 4), (flipped(syndrome, columns, gray), 8),
                               (k, 4), (flipped(syndrome, columns, k), 8), (k == 15, 1)]))
    return lines


def combiner_vectors():
    lines = []
    for first in range(2):
        for received in range(-8, 8):
            for stored in range(-16, 16):
                total = received + (0 if first else stored)
                lines.append(pack([(first, 1), (received, 4), (stored, 5), (max(-15, min(15, total)), 5)]))
    return lines


def write_vectors(folder):
    rng = random.Random(SEED)
    for name, lines in (("sorter.hex", sorter_vectors(rng)), ("patterns.hex", pattern_vectors(rng)),
                        ("combiner.hex", combiner_vectors())):
        (folder / name).write_text("\n".join(f"{v:x}" for v in lines) + "\n")


def run(sources, folder):
    build = subprocess.run(["verilator", "--binary", "--timing", "-Wall", "-Wno-DECLFILENAME", "-Wno-BLKSEQ",
                            "-Wno-UNUSEDSIGNAL", "--top-module", "soft_bench", "--Mdir", str(folder / "obj"),
                            "-o", "bench", "-j", "0"] + [str(s) for s in sources] + [str(BENCH)],
                           capture_output=True, text=True)
    if build.returncode:
        sys.exit("Verilator failed:\n" + build.stderr)
    done = subprocess.run([str(folder / "obj" / "bench")], capture_output=True, text=True, cwd=folder)
    if done.returncode:
        sys.exit("the bench stopped:\n" + done.stdout + done.stderr)
    return {key: int(value) for key, value in re.findall(r"(\w+_\w+) (\d+)", done.stdout)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch77/bench.json")
    write = parser.parse_args().write
    if shutil.which("verilator") is None:
        print("verilator is not installed")
        sys.exit(2)
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name)
        write_vectors(folder)
        totals = run([HDL / f for f in FILES], folder)
    print("  ".join(f"{k} {v}" for k, v in totals.items()))
    good = all(v == 0 for k, v in totals.items() if k.startswith("wrong"))
    caught = []
    for label, file, old, new, where in FAULTS:
        text = (HDL / file).read_text()
        if text.count(old) != 1:
            sys.exit(f"the text of the fault '{label}' does not occur exactly once")
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            write_vectors(folder)
            for f in FILES:
                (folder / f).write_text(text.replace(old, new) if f == file else (HDL / f).read_text())
            result = run([folder / f for f in FILES], folder)
        others = [k for k, v in result.items() if k.startswith("wrong") and k != where and v]
        seen = result[where] > 0 and not others
        good = good and seen
        caught.append({"fault": label, "file": file, "seen_in": where, "count": result[where]})
        print(f"fault: {label}: {where} {result[where]} {'caught' if seen else 'MISSED'}")
    record = {"seed": SEED, "totals": totals, "faults": caught}
    if write:
        RECORD.parent.mkdir(parents=True, exist_ok=True)
        RECORD.write_text(json.dumps(record, indent=2) + "\n")
        print("wrote data/ch77/bench.json")
    elif not RECORD.exists() or json.loads(RECORD.read_text()) != record:
        print("data/ch77/bench.json DIFFERS")
        good = False
    else:
        print("data/ch77/bench.json agrees")
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()
