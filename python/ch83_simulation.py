"""Repeat the simulations of chapter 83 of Error Correction Coding, "The Viterbi Algorithm".

It compiles ch83_simulation.c, which holds the link and the decoder, and runs one process for each
point: the code with generators 5 and 7 and the code with generators 171 and 133, each with 1,000
message bits and its tail, and a short run of the small code with 4 message bits whose error rates
the number script knows exactly. Every point has its own fixed seed, and both decoders of a point
meet the same noise.

Without options it compares the counts with the records in data/ch83/ and exits with an error if
they differ. With --write it rewrites the records. It needs Python 3.10 or later, its standard
library, and a C compiler called cc. The noise uses the C library's log and sqrt, so a library
that rounds a logarithm differently could change a count.
"""

import argparse
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch83"
SOURCE = Path(__file__).resolve().with_name("ch83_simulation.c")
HEADER = ("# decibels words flips hard_wrong hard_bits hard_squares hard_events"
          " soft_wrong soft_bits soft_squares soft_events")

# name: generators, memory, message bits, first seed, and the points as (decibels, messages)
RUNS = {
    "small": ("5", "7", 2, 1000, 8300,
              [(0, 100000), (1, 100000), (2, 100000), (3, 1000000), (4, 1000000),
               (5, 1000000), (6, 1000000), (7, 2000000)]),
    "seven": ("171", "133", 6, 1000, 8320,
              [(0, 100000), (1, 100000), (2, 100000), (3, 1000000), (4, 1000000),
               (5, 2000000), (6, 2000000), (7, 2000000)]),
    "short": ("5", "7", 2, 4, 8340, [(3.92, 4000000)]),
}


def point(program, name, index):
    """One line of a record: the point, its number of messages and the counts of the program."""
    g1, g2, m, k, seed, points = RUNS[name]
    decibels, words = points[index]
    done = subprocess.run([program, g1, g2, str(m), str(k), str(words), str(decibels),
                           str(seed + index)], capture_output=True, text=True, check=True)
    return f"{decibels} {words} {done.stdout.strip()}"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="rewrite the records")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        program = os.path.join(folder, "ch83_simulation")
        subprocess.run(["cc", "-O3", "-ffp-contract=off", "-o", program, str(SOURCE), "-lm"],
                       check=True)
        with ThreadPoolExecutor(os.cpu_count()) as pool:
            jobs = {name: [pool.submit(point, program, name, i) for i in range(len(run[5]))]
                    for name, run in RUNS.items()}
            records = {name: "\n".join([HEADER] + [job.result() for job in rows]) + "\n"
                       for name, rows in jobs.items()}
    different = False
    for name, text in records.items():
        path = DATA / f"{name}.txt"
        if options.write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
            print(f"wrote data/ch83/{name}.txt")
        elif path.exists() and path.read_text(encoding="utf-8") == text:
            print(f"data/ch83/{name}.txt agrees")
        else:
            print(f"data/ch83/{name}.txt DIFFERS")
            different = True
    total = sum(words for run in RUNS.values() for _, words in run[5])
    count = sum(len(run[5]) for run in RUNS.values())
    print(f"{total:,} messages over {count} points, each decoded twice")
    if different:
        sys.exit(1)


if __name__ == "__main__":
    main()
