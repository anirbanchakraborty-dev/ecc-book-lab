"""Repeat the searches and simulations of chapter 94 of Error Correction Coding, "Interleavers and Error Floors".

It compiles ch94_simulation.c, which holds the permutations, the complete search for code words of
low weight, the channel and the decoder of chapter 93. Every simulated point is split into
independent parts with fixed seeds, and all permutations of a message meet the same bits and noise.

Without options it compares the results with the records in data/ch94/ and exits with an error if
they differ. With --write it rewrites the records. All records are integers and are compared
exactly. It needs Python 3.10 or later, its standard library, and a C compiler called cc. The noise
and the metrics use the C library's log, sqrt, exp and log1p, so a library that rounds them
differently could change a count in block.txt.
"""

import argparse
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch94"
SOURCE = Path(__file__).resolve().with_name("ch94_simulation.c")
PARTS = 20
FIRST_SEED = 9400
K = 1024
ROUNDS = 10
APART = 30

# The permutations of the simulation. The number in the records is the place in this list.
NAMES = ("new", "random:1", "spread:20:1", "qpp:31:64")
# Eb/N0 in dB and messages in all parts together.
POINTS = ((0.5, 10_000), (1.0, 100_000), (1.5, 400_000), (2.0, 1_000_000))
# Permutation, largest weight, and most message ones (64 stands for no limit).
SPECTRA = ((1, 20, 64), (2, 22, 64), (3, 24, 64), (1, 30, 4), (2, 30, 4), (3, 30, 4))
SEARCHES = ((8, 1_000), (12, 1_000), (16, 100_000), (18, 100_000), (20, 1_000_000), (22, 1_000_000))
PAIRS = ((64, 100_000), (256, 100_000), (1024, 100_000), (4096, 100_000))
LIGHTEST = 100

HEADERS = {
    "orders": "permutation (1 random:1, 2 spread:20:1) searches_started order[0] ... order[1023]",
    "search": "S searches_started searches_finished",
    "pairs": "k permutations a+b pairs permutations_with_none",
    "spectrum": "permutation most_weight most_message_ones message_weight code_weight number",
    "lightest": "seed lowest_weight number, complete up to weight 18, 0 when none was found",
    "block": "permutation (0 new for every message, 1 random:1, 2 spread:20:1, 3 qpp:31:64) tenths_of_dB "
             "messages wrong_bits wrong_blocks sum_of_squares two nearer nearer_within_30",
}


def run(program, *arguments):
    done = subprocess.run([program, *map(str, arguments)], capture_output=True, text=True, check=True)
    return [[int(v) for v in line.split()] for line in done.stdout.splitlines()]


def jobs():
    """Every call of the program: record, the numbers that open its lines, and the arguments."""
    found = []
    for i in (1, 2):
        found.append(("orders", (i,), ("order", K, NAMES[i])))
    for s, starts in SEARCHES:
        found.append(("search", (s, starts), ("search", K, s, starts, 1)))
    for k, draws in PAIRS:
        found.append(("pairs", (k, draws), ("pairs", k, draws, 1)))
    for i, most, ones in SPECTRA:
        found.append(("spectrum", (i, most, ones), ("spectrum", K, most, NAMES[i], ones)))
    for seed in range(1, LIGHTEST + 1):
        found.append(("lightest", (seed,), ("spectrum", K, 18, f"random:{seed}")))
    seed = FIRST_SEED
    for db, messages in POINTS:
        for part in range(PARTS):
            found.append(("block", (db, messages), ("block", K, ROUNDS, db, messages // PARTS, seed + part, APART, *NAMES)))
        seed += PARTS
    return found


def records(program):
    listed = jobs()
    with ThreadPoolExecutor(os.cpu_count()) as pool:
        results = list(pool.map(lambda job: run(program, *job[2]), listed))
    rows = {name: [] for name in HEADERS}
    sums = {}
    for (name, key, _), lines in zip(listed, results):
        if name == "orders":
            rows[name].append((*key, lines[0][0], *lines[1]))
        elif name == "pairs":
            rows[name] += [(*key, c, *line) for c, line in enumerate(lines, 2)]
        elif name == "lightest":
            weight = min((d for _, d, _ in lines), default=0)
            rows[name].append((*key, weight, sum(n for _, d, n in lines if d == weight)))
        elif name == "block":
            old = sums.setdefault(key, [[0] * 6 for _ in NAMES])
            sums[key] = [[a + b for a, b in zip(x, y)] for x, y in zip(old, lines)]
        else:
            rows[name] += [(*key, *line) for line in lines]
    for i in range(len(NAMES)):
        rows["block"] += [(i, round(10 * db), messages, *sums[db, messages][i]) for db, messages in POINTS]
    return {name: f"# {HEADERS[name]}\n" + "".join(" ".join(map(str, row)) + "\n" for row in rows[name])
            for name in HEADERS}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", maxsplit=1)[0])
    parser.add_argument("--write", action="store_true", help="rewrite the records instead of comparing")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        program = str(Path(folder) / "ch94_simulation")
        subprocess.run(["cc", "-O3", "-ffp-contract=off", "-o", program, str(SOURCE), "-lm"], check=True)
        texts = records(program)
    same = True
    for name, text in texts.items():
        path = DATA / f"{name}.txt"
        if options.write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
            print(f"wrote data/ch94/{name}.txt")
        else:
            agree = path.exists() and path.read_text(encoding="utf-8") == text
            same = same and agree
            print(f"data/ch94/{name}.txt {'agrees' if agree else 'DIFFERS'}")
    print(f"messages simulated: {sum(messages for _, messages in POINTS):,}, each with {len(NAMES)} permutations")
    if not same:
        sys.exit(1)


if __name__ == "__main__":
    main()
