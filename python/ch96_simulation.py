"""The simulated error rates and curves of chapter 96, "Serial and Product Turbo Codes".

Compiles ch96_simulation.c with the C compiler, runs it with fixed seeds and
compares what it prints with the records in data/ch96/. With --write it
replaces the records.

Every run is split in 14 independent parts with their own seeds, and the
records hold the sums over the parts. The error records count wrong message
bits, wrong blocks and the sum over the blocks of the squared number of wrong
bits after every iteration, so that a standard error can be formed from whole
blocks. Code 0 is the serial code and code 1 the parallel one, and the other
numbers are those of the commands in ch96_simulation.c. The curve record keeps
the mean score and its standard error, which is taken from the scatter of the
14 parts. The endings record lists the blocks that two runs of the repeat
record leave wrong, one line for each block. The counts are compared exactly, the
decimals to within 0.000002.
"""

import argparse
import math
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch96"
SOURCE = Path(__file__).resolve().with_name("ch96_simulation.c")

PARTS = 14
WORKERS = 14
K = 1000

# Blocks in each part, for every value of Eb/N0 in dB.
SERIAL = {0.5: 500, 0.75: 1000, 1.0: 4000, 1.25: 20000, 1.5: 60000}
PARALLEL = {0.5: 500, 0.75: 1000, 1.0: 4000, 1.25: 4000, 1.5: 4000}
REPEAT = {0.5: 1000, 1.0: 1000, 1.5: 1000, 2.0: 2000}
PLAIN = {1.0: 100, 2.0: 100, 3.0: 100}
LENGTHS = {100: 10000, 200: 10000, 400: 10000, 800: 10000}
PRODUCT = {2.0: 5000, 2.5: 10000, 3.0: 30000, 3.5: 60000}
TAPS = {3.0: 1000, 4.0: 2000, 5.0: 2000, 6.0: 4000}
PRECODED = {2.5: 1000, 3.0: 2000, 3.5: 4000, 4.0: 4000}

# (kind, Eb/N0 in dB) of the transfer curves, 20 blocks in each part.
CURVES = ((0, 1.0), (1, 1.0), (2, 1.0), (3, 0.0), (4, 4.0), (5, 4.0))
SIGMAS = (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 10.0)
CURVE_BLOCKS = 20

ERRORS = "iteration wrong-bits wrong-blocks sum-of-squares blocks"
HEADERS = {
    "concatenated": "code dB " + ERRORS,
    "repeat": "loop k dB " + ERRORS,
    "product": "kind dB " + ERRORS,
    "channel": "kind dB " + ERRORS,
    "curves": "kind dB sigma score standard-error",
    "endings": "loop dB wrong-bits decided-word-is-likelier",
}


def simulate(program, pool):
    """Start every run, then collect the records in a fixed order."""
    seed = 9600

    first_seed = {}

    def start(blocks, *arguments):
        nonlocal seed
        first_seed[arguments] = seed
        parts = []
        for _ in range(PARTS):
            seed += 1
            command = [program, *map(str, arguments), str(blocks), str(seed)]
            parts.append(pool.submit(subprocess.run, command, check=True,
                                     capture_output=True, text=True))
        return parts

    def errors(label, blocks, *arguments):
        return label, blocks * PARTS, start(blocks, *arguments)

    runs = {
        "concatenated": [
            errors((code, dB), blocks, name, K, 10, dB)
            for code, name, plan in ((0, "serial", SERIAL), (1, "parallel", PARALLEL))
            for dB, blocks in plan.items()
        ],
        "repeat": [
            errors((loop, K, dB), blocks, "repeat", 3, loop, K, 30, dB)
            for loop, plan in ((1, REPEAT), (0, PLAIN))
            for dB, blocks in plan.items()
        ] + [
            errors((1, k, 3.0), blocks, "repeat", 3, 1, k, 30, 3.0)
            for k, blocks in LENGTHS.items()
        ],
        "product": [
            errors((kind, dB), blocks, "product", kind, dB)
            for kind in (0, 1, 2)
            for dB, blocks in PRODUCT.items()
        ],
        "channel": [
            errors((kind, dB), blocks, "channel", kind, K, rounds, dB)
            for kind, plan, rounds in ((0, TAPS, 10), (1, PRECODED, 10), (2, TAPS, 1))
            for dB, blocks in plan.items()
        ],
    }
    curves = [
        ((kind, dB, sigma), start(CURVE_BLOCKS, "curve", kind, K, dB, sigma))
        for kind, dB in CURVES
        for sigma in SIGMAS
    ]

    # The same blocks as in the repeat record, from the same seeds, with every
    # block that is wrong after 30 iterations listed.
    endings = []
    for loop, dB, blocks in ((1, 2.0, REPEAT[2.0]), (0, 1.0, PLAIN[1.0])):
        seed = first_seed[("repeat", 3, loop, K, 30, dB)]
        endings.append(((loop, dB), start(blocks, "endings", 3, loop, K, 30, dB)))

    records = {}
    for name, entries in runs.items():
        lines = []
        for label, blocks, parts in entries:
            tables = [[list(map(int, row.split())) for row in part.result().stdout.splitlines()]
                      for part in parts]
            for rows in zip(*tables):
                sums = [sum(column) for column in list(zip(*rows))[1:]]
                lines.append((*label, rows[0][0], *sums, blocks))
        records[name] = lines
    lines = []
    for label, parts in curves:
        means = [float(part.result().stdout) / CURVE_BLOCKS for part in parts]
        mean = sum(means) / PARTS
        spread = sum((value - mean) ** 2 for value in means) / (PARTS - 1)
        lines.append((*label, f"{mean:.6f}", f"{math.sqrt(spread / PARTS):.6f}"))
    records["curves"] = lines
    records["endings"] = [(*label, *map(int, row.split()))
                          for label, parts in endings for part in parts
                          for row in part.result().stdout.splitlines()]
    return records


def alike(old, new):
    """The same words and whole numbers, and decimals to within 0.000002."""
    old_lines, new_lines = old.splitlines(), new.splitlines()
    if len(old_lines) != len(new_lines) or old_lines[0] != new_lines[0]:
        return False
    for before, after in zip(old_lines[1:], new_lines[1:]):
        a, b = before.split(), after.split()
        if len(a) != len(b):
            return False
        for x, y in zip(a, b):
            if x != y and not ("." in x and "." in y and abs(float(x) - float(y)) <= 0.000002):
                return False
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", action="store_true", help="replace the records")
    write = parser.parse_args().write
    began = time.monotonic()
    with tempfile.TemporaryDirectory() as folder:
        program = os.path.join(folder, "ch96")
        subprocess.run([os.environ.get("CC", "cc"), "-O3", "-o", program, str(SOURCE), "-lm"],
                       check=True)
        with ThreadPoolExecutor(WORKERS) as pool:
            records = simulate(program, pool)
    same = True
    for name, lines in records.items():
        text = f"# {HEADERS[name]}\n" + "".join(" ".join(map(str, line)) + "\n" for line in lines)
        path = DATA / f"{name}.txt"
        if write:
            path.write_text(text, encoding="utf-8", newline="\n")
            print(f"wrote data/ch96/{name}.txt")
        else:
            agree = path.exists() and alike(path.read_text(encoding="utf-8"), text)
            same = same and agree
            print(f"data/ch96/{name}.txt {'agrees' if agree else 'DIFFERS'}")
    print(f"took {(time.monotonic() - began) / 60:.1f} minutes", file=sys.stderr)
    if not same:
        sys.exit(1)


if __name__ == "__main__":
    main()
