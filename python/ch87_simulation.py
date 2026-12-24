"""Run ch87_simulation.c with fixed seeds and compare the counts with data/ch87/.

    python3 python/ch87_simulation.py            # run and compare
    python3 python/ch87_simulation.py --write    # run and write the records

depth.txt    171/133 at 2 to 3.5 dB, survivors followed back 2, 4, ..., 128 ticks
seventh.txt  the same code punctured to rate 7/8 at 4.5 to 5.5 dB, 6, 12, ..., 252 ticks
window.txt   171/133 at 3 dB in blocks of 64 ticks that are decoded alone

Each point adds up 48 streams with seeds of their own. Three numbers describe a
decoder: its wrong bits, and two sums over groups of 1,000 bits, that of the
squared number of wrong bits and that of the squared difference to the whole
decoder, which follows its survivors back from the end of the stream. A row of
depth.txt and seventh.txt holds the decibels, the depth, the bits, the three
numbers for survivors followed back from the best state, the three from state
0, and the ticks at which the survivors of the states had not all merged that
many ticks back. A row of window.txt holds the ticks before and after the block,
the bits and the three numbers. The whole decoder has depth 0 in the first two
files and -1 -1 in the third, and only its first two numbers are filled in. The
program exits with 1 when a record differs.
"""

import argparse
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch87"
SOURCE = Path(__file__).resolve().with_name("ch87_simulation.c")
CODE = ["171", "133", "6"]
STREAMS = 48
BITS, WINDOW_BITS = 1_000_000, 960_000
DEPTH = {"depth": (("1", "1"), (2.0, 2.5, 3.0, 3.5), 128, 2, 11_000),
         "seventh": (("1000101", "1111010"), (4.5, 5.0, 5.5), 252, 6, 12_000)}
HEADS = {"depth": "# decibels depth bits, wrong squares apart from the best state, the same from state 0, unmerged",
         "seventh": "# decibels depth bits, wrong squares apart from the best state, the same from state 0, unmerged",
         "window": "# before after bits wrong squares apart"}
PAIRS = [(t, t) for t in range(6, 61, 6)] + [(t, 60) for t in range(0, 55, 6)] + [(60, t) for t in range(0, 55, 6)]


def table(program, arguments):
    done = subprocess.run([program, *map(str, arguments)], capture_output=True, text=True, check=True)
    return [[int(x) for x in row.split()] for row in done.stdout.splitlines()]


def added(tables, names):
    """The rows of one point over all its streams: the first columns name the row and the others are summed."""
    rows = []
    for lines in zip(*tables):
        rows.append(lines[0][:names] + [sum(column) for column in zip(*(line[names:] for line in lines))])
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write the records in data/ch87/")
    write = parser.parse_args().write
    records = {name: [head] for name, head in HEADS.items()}
    with tempfile.TemporaryDirectory() as folder:
        program = str(Path(folder) / "ch87_simulation")
        subprocess.run(["cc", "-O3", "-ffp-contract=off", "-o", program, str(SOURCE), "-lm"], check=True)
        with ThreadPoolExecutor(os.cpu_count()) as pool:
            for name, (rows, points, deepest, step, seed) in DEPTH.items():
                for i, decibels in enumerate(points):
                    jobs = [["depth", *CODE, *rows, BITS, decibels, seed + 100 * i + s, deepest, step]
                            for s in range(STREAMS)]
                    tables = list(pool.map(lambda job: table(program, job), jobs))
                    bits = BITS * STREAMS
                    wrong, squares = (sum(t[0][c] for t in tables) for c in (0, 1))
                    records[name].append(f"{decibels} 0 {bits} {wrong} {squares} 0 0 0 0 0")
                    for h, *counts in added([t[1:] for t in tables], 1):
                        records[name].append(" ".join(map(str, (decibels, h, bits, *counts))))
            jobs = [["window", *CODE, "1", "1", WINDOW_BITS, 3.0, 13_000 + s, 64, *(x for p in PAIRS for x in p)]
                    for s in range(STREAMS)]
            tables = list(pool.map(lambda job: table(program, job), jobs))
            bits = WINDOW_BITS * STREAMS
            wrong, squares = (sum(t[0][c] for t in tables) for c in (0, 1))
            records["window"].append(f"-1 -1 {bits} {wrong} {squares} 0")
            for before, after, *counts in added([t[1:] for t in tables], 2):
                records["window"].append(" ".join(map(str, (before, after, bits, *counts))))
    good = True
    for name, lines in records.items():
        text, path = "\n".join(lines) + "\n", DATA / f"{name}.txt"
        if write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
            print(f"wrote data/ch87/{name}.txt")
        else:
            same = path.exists() and path.read_text() == text
            good = good and same
            print(f"data/ch87/{name}.txt {'agrees' if same else 'DIFFERS'}")
    runs = sum(len(points) for _, points, *_ in DEPTH.values()) * STREAMS
    print(f"{runs * BITS + STREAMS * WINDOW_BITS:,} message bits in {runs + STREAMS} streams")
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()
