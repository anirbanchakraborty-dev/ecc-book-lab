"""Run belief propagation for chapter 103 of Error Correction Coding beside the decoders it is compared with.

    python3 python/ch103_simulation.py            # compares the new counts with data/ch103/
    python3 python/ch103_simulation.py --write    # replaces data/ch103/

The long code is the (3, 6) code of length 1008 in data/ch101/large.txt, the short one Gallager's (3, 4) code
of length 20 in data/ch101/small.txt. ch103_simulation.c sends words over the Gaussian channel, and all the
decoders of a run see the same received values. Every batch has a seed of its own, so the counts do not depend
on the number of threads. A different mathematical library may round a value differently and move a count by a
word or two, in which case the comparison names the file. It needs Python 3.10 or later and a C compiler. With
ten threads the run takes about three minutes.
"""

import argparse
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from ch101_ldpc_codes_and_tanner_graphs import matrix20, recorded
from ch101_ldpc_codes_and_tanner_graphs import record as record101

DATA = Path(__file__).resolve().parent.parent / "data" / "ch103"
SOURCE = Path(__file__).with_suffix(".c")
LIMIT = 50
BATCHES = 10
CLIP = 100
CLIPS = [5, 10, 20, 100]
LARGE = {100: 1000, 150: 2500, 200: 10000, 250: 20000, 300: 20000, 400: 10000, 500: 10000, 600: 10000}
CLIPPED = {150: 1000, 200: 10000, 250: 20000}
SMALL = {0: 20000, 200: 50000, 400: 100000, 600: 200000}
SIX = "wrong words, wrong words that satisfy every check, wrong bits, sum of their squares, rounds, words clipped"
HEADERS = {
    "large": f"Eb/N0 in hundredths of a decibel, words, then for F, M, S, A and belief propagation: {SIX}. "
             "Last 32 counts, entry F + 2M + 4S + 8A + 16B the words only those end wrong",
    "clip": f"Eb/N0 in hundredths of a decibel, words, then for the clips {CLIPS}: {SIX}. "
            "Last 16 counts, entry a + 2b + 4c + 8d the words only those clips end wrong",
    "small": f"Eb/N0 in hundredths of a decibel, words, then for belief propagation, the most likely word and the exact "
             f"ratio of each bit: {SIX}. Last 8 counts, entry B + 2W + 4E the words only those end wrong",
}


def jobs(folder):
    """Name of the record, decibels, words and arguments of every batch, each with its own seed."""
    seed = 1030000
    for name, points in (("large", LARGE), ("clip", CLIPPED), ("small", SMALL)):
        for level, words in points.items():
            for _ in range(BATCHES):
                seed += 1
                short = name == "small"
                line = [str(folder / ("small.mat" if short else "large.mat")), "small" if short else "large", str(level / 100),
                        "7" if short else "506", str(words), str(seed), str(LIMIT)]
                extra = {"large": [1, CLIP], "clip": [0, *CLIPS], "small": [CLIP]}[name]
                yield name, level, words, line + [str(v) for v in extra]


def write_matrix(path, rows, n, column_weight):
    lines = [f"{n} {len(rows)} {column_weight} {len(rows[0])}"] + [" ".join(str(c) for c in row) for row in rows]
    path.write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", action="store_true", help="replace the recorded counts")
    write = parser.parse_args().write
    start = time.time()
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name)
        program = folder / "simulation"
        subprocess.run(["cc", "-O3", "-o", str(program), str(SOURCE), "-lm"], check=True)
        write_matrix(folder / "large.mat", recorded(record101("large")[2], 1008, 6), 1008, 3)
        write_matrix(folder / "small.mat", matrix20(), 20, 3)

        def run(job):
            out = subprocess.run([str(program), *job[3]], check=True, capture_output=True, text=True).stdout
            return [int(v) for v in out.split()]

        work = list(jobs(folder))
        with ThreadPoolExecutor(10) as pool:
            results = list(pool.map(run, work))
    totals = {}
    for (name, level, words, _), counts in zip(work, results):
        row = totals.setdefault(name, {}).setdefault(level, [0] * (1 + len(counts)))
        for i, v in enumerate([words, *counts]):
            row[i] += v
    different = False
    DATA.mkdir(parents=True, exist_ok=True)
    for name, rows in totals.items():
        lines = ["# " + HEADERS[name]] + [" ".join(str(v) for v in [level, *row]) for level, row in rows.items()]
        text, path = "\n".join(lines) + "\n", DATA / f"{name}.txt"
        if write:
            path.write_text(text, newline="\n")
            print(f"{name}.txt: written")
        else:
            same = path.exists() and path.read_text() == text
            different |= not same
            print(f"{name}.txt: {'equal to the record' if same else 'DIFFERENT from the record'}")
        print(f"{name}: {sum(row[0] for row in rows.values())} words")
    print(f"{time.time() - start:.0f} seconds", file=sys.stderr)
    sys.exit(different)


if __name__ == "__main__":
    main()
