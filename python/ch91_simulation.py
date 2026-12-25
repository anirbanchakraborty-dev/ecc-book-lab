"""Repeat the simulations of chapter 91 of Error Correction Coding, "BCJR and MAP Decoding".

It compiles ch91_simulation.c, which holds the link and the two decoders, and runs one process for
each point: the code with generators 5 and 7 and the code with generators 171 and 133, each with
1,000 message bits and its tail, and a short run of the small code with 4 message bits on hard
decisions, whose error rates the number script computes exactly. Every point has its own fixed
seed, and both decoders of a point meet the same noise.

Without options it compares the counts with the records in data/ch91/ and exits with an error if
they differ. With --write it rewrites the records. It needs Python 3.10 or later, its standard
library, and a C compiler called cc. The noise and the branch weights use the C library's log,
sqrt and exp, so a library that rounds them differently could change a count.
"""

import argparse
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch91"
SOURCE = Path(__file__).resolve().with_name("ch91_simulation.c")
HEADER = ("# decibels messages viterbi_wrong viterbi_bits viterbi_squares bcjr_wrong bcjr_bits"
          " bcjr_squares only_viterbi_wrong only_bcjr_wrong difference_squares")
GROUPS = "# group true_bits true_ones true_sum halved_bits halved_ones halved_sum"
CALIBRATED = ("small", 1)       # the run and the index of the point whose groups are recorded

# name: generators, memory, message bits, first seed, hard decisions, halved variance too,
# and the points as (decibels, messages)
RUNS = {
    "small": ("5", "7", 2, 1000, 9100, 0, 1,
              [(0, 100000), (1, 100000), (2, 200000), (3, 500000), (4, 1000000), (5, 3000000)]),
    "seven": ("171", "133", 6, 1000, 9120, 0, 0,
              [(0, 100000), (1, 100000), (2, 200000), (3, 500000)]),
    "short": ("5", "7", 2, 4, 9140, 1, 0, [(3.92, 4000000)]),
}


def point(program, name, index):
    """The three lines the program prints for one point."""
    g1, g2, m, k, seed, hard, late, points = RUNS[name]
    decibels, count = points[index]
    done = subprocess.run([program, g1, g2, str(m), str(k), str(count), str(decibels),
                           str(seed + index), str(hard), str(late)],
                          capture_output=True, text=True, check=True)
    first, *rest = done.stdout.strip().split("\n")
    return f"{decibels} {count} {first}", rest


def grouped(rest):
    """The record of the calibration: one line for each group of computed probabilities."""
    true, halved = (line.split() for line in rest)
    rows = [" ".join([str(g)] + true[3 * g:3 * g + 3] + halved[3 * g:3 * g + 3]) for g in range(10)]
    return "\n".join([GROUPS] + rows) + "\n"


def main():
    """Run every point, then compare the records or rewrite them."""
    parser = argparse.ArgumentParser(description="Repeat the simulations of chapter 91.")
    parser.add_argument("--write", action="store_true", help="rewrite the records")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        program = str(Path(folder) / "ch91_simulation")
        subprocess.run(["cc", "-O3", "-ffp-contract=off", "-o", program, str(SOURCE), "-lm"], check=True)
        with ThreadPoolExecutor(os.cpu_count()) as pool:
            jobs = {name: [pool.submit(point, program, name, i) for i in range(len(run[7]))]
                    for name, run in RUNS.items()}
            done = {name: [job.result() for job in rows] for name, rows in jobs.items()}
    records = {name: "\n".join([HEADER] + [line for line, _ in rows]) + "\n" for name, rows in done.items()}
    name, index = CALIBRATED
    records["calibration"] = grouped(done[name][index][1])
    different = False
    for name, text in records.items():
        path = DATA / f"{name}.txt"
        if options.write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
            print(f"wrote data/ch91/{name}.txt")
        elif path.exists() and path.read_text(encoding="utf-8") == text:
            print(f"data/ch91/{name}.txt agrees")
        else:
            print(f"data/ch91/{name}.txt DIFFERS")
            different = True
    total = sum(count for run in RUNS.values() for _, count in run[7])
    points = sum(len(run[7]) for run in RUNS.values())
    print(f"{total:,} messages over {points} points, each read by both decoders")
    if different:
        sys.exit(1)


if __name__ == "__main__":
    main()
