"""Test the encoders of hdl/conv/ against a Python model with Verilator.

    python3 tb/conv/run_conv.py            # run and compare with data/ch81/bench.json
    python3 tb/conv/run_conv.py --write    # run and write that record

The model has no shift register. It multiplies and divides polynomials: the feedforward
encoder must send u g1 and u g2, and the recursive one must send w g1 and w g2, where w is
the message divided by g1 and cut to the length of the message. Every message of 1 to 8 bits
is sent through both encoders and ended, for the masks 5 and 7 and for 171 and 133, with idle
clocks drawn at random between the ticks. Seed 8100.

Then one fault at a time is planted in a copy of the sources, and the bench must report it.
The program exits with 0 when the circuits pass, every fault is caught and the record agrees,
1 when one of these fails, and 2 when Verilator is missing.
"""

import argparse
import itertools
import json
import random
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent.parent
HDL = LAB / "hdl" / "conv"
BENCH = LAB / "tb" / "conv" / "conv_bench.sv"
RECORD = LAB / "data" / "ch81" / "bench.json"
FILES = ("conv_feedforward.sv", "conv_recursive.sv")
SEED = 8100
CODES = (("small.hex", 2, "101", "111"), ("large.hex", 6, "1111001", "1011011"))

# name, file, text that occurs once, text put in its place, start of the result lines that must show it
FAULTS = [
    ("the register shifts while valid is low", "conv_feedforward.sv",
     "else if (valid) state", "else state", "wrong_forward"),
    ("the feedback leaves out the oldest bit", "conv_recursive.sv",
     "^(state & G1[M-1:0])", "^(state[M-1:1] & G1[M-1:1])", "wrong_recursive"),
    ("the tail sends zeros", "conv_recursive.sv",
     "tail ? feedback : message_bit", "tail ? 1'b0 : message_bit", "wrong_recursive"),
    ("the second output taps the input, not the sum", "conv_recursive.sv",
     "^(window & G2)", "^({first, state} & G2)", "wrong_recursive"),
]


def product(p, q, n):
    out = [0] * n
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            if a and b and i + j < n:
                out[i + j] ^= 1
    return out


def quotient(p, q):
    """The first len(p) coefficients of p/q by long division from the constant term up."""
    left, out = list(p), []
    for t in range(len(p)):
        out.append(left[t])
        if left[t]:
            for j, b in enumerate(q):
                if b and t + j < len(p):
                    left[t + j] ^= 1
    return out


def vectors(m, g1, g2, rng):
    g1, g2 = [int(c) for c in g1], [int(c) for c in g2]
    lines = []
    for k in range(1, 9):
        for u in itertools.product((0, 1), repeat=k):
            w = quotient(u, g1)
            want = [product(p, g, k + m) for p in (u, w) for g in (g1, g2)]
            lines.append("1" + "0" * 8)
            for t in range(k + m):
                while rng.random() < 0.2:
                    lines.append("00" + str(rng.randrange(2)) + str(rng.randrange(2)) + "0" * 5)
                bit = u[t] if t < k else rng.randrange(2)
                lines.append(f"01{int(t >= k)}{bit}{int(t == k + m - 1)}" + "".join(str(x[t]) for x in want))
    return lines


def write_vectors(folder):
    rng = random.Random(SEED)
    for name, m, g1, g2 in CODES:
        (folder / name).write_text("\n".join(f"{int(v, 2):x}" for v in vectors(m, g1, g2, rng)) + "\n")


def run(sources, folder):
    build = subprocess.run(["verilator", "--binary", "--timing", "-Wall", "-Wno-DECLFILENAME", "-Wno-BLKSEQ",
                            "-Wno-UNUSEDSIGNAL", "--top-module", "conv_bench", "--Mdir", str(folder / "obj"),
                            "-o", "bench", "-j", "0"] + [str(s) for s in sources] + [str(BENCH)],
                           capture_output=True, text=True)
    if build.returncode:
        sys.exit("Verilator failed:\n" + build.stderr)
    done = subprocess.run([str(folder / "obj" / "bench")], capture_output=True, text=True, cwd=folder)
    if done.returncode:
        sys.exit("the bench stopped:\n" + done.stdout + done.stderr)
    return {key: int(value) for key, value in re.findall(r"(\w+_\d) (\d+)", done.stdout)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch81/bench.json")
    write = parser.parse_args().write
    if shutil.which("verilator") is None:
        print("verilator is not installed")
        sys.exit(2)
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name)
        write_vectors(folder)
        totals = run([HDL / f for f in FILES], folder)
    print("  ".join(f"{k} {v}" for k, v in totals.items()))
    good = len(totals) == 8 and all(v == 0 for k, v in totals.items() if k.startswith("wrong"))
    good = good and all(totals[f"ticks_{i}"] == sum(2 ** k * (k + m) for k in range(1, 9))
                        for i, m in ((0, 2), (1, 6)))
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
        count = sum(v for k, v in result.items() if k.startswith(where))
        good = good and count > 0
        caught.append({"fault": label, "file": file, "seen_in": where, "count": count})
        print(f"fault: {label}: {where} {count} {'caught' if count else 'MISSED'}")
    record = {"seed": SEED, "totals": totals, "faults": caught}
    if write:
        RECORD.parent.mkdir(parents=True, exist_ok=True)
        RECORD.write_text(json.dumps(record, indent=2) + "\n")
        print("wrote data/ch81/bench.json")
    elif not RECORD.exists() or json.loads(RECORD.read_text()) != record:
        print("data/ch81/bench.json DIFFERS")
        good = False
    else:
        print("data/ch81/bench.json agrees")
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()
