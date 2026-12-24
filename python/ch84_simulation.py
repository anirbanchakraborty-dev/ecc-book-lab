"""Repeat the simulations of chapter 84 of Error Correction Coding, "Puncturing and Tail-Biting".

It compiles ch84_simulation.c, which holds the link and the decoders, and runs one process for each
point: the code with generators 5 and 7 and nine message bits, and the code with generators 171 and
133 and thirty-two message bits. Every message is sent truncated, with its tail of zeros and
tail-biting, at the same energy per message bit, and the tail-biting word is decoded by the exact
decoder and by the wrap-around decoder. Every point has its own fixed seed.

Without options it compares the counts with the records in data/ch84/ and exits with an error if
they differ. With --write it rewrites the records. It needs Python 3.10 or later, its standard
library, and a C compiler called cc, and took about eight minutes on eighteen processor
cores. The noise uses the C library's log and sqrt, so a library that rounds a
logarithm differently could change a count.
"""

import argparse
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch84"
SOURCE = Path(__file__).resolve().with_name("ch84_simulation.c")
HEADER = ("# decibels words"
          " cut_wrong cut_bits cut_squares ended_wrong ended_bits ended_squares"
          " exact_wrong exact_bits exact_squares wrap_wrong wrap_bits wrap_squares"
          " stop1 stop2 stop3 stop4 no_stop differ differ_stop1")

# name: generators, memory, message bits, first seed, and the points as (decibels, messages)
RUNS = {
    "small": ("5", "7", 2, 9, 8400,
              [(1, 1000000), (2, 1000000), (3, 1000000), (4, 2000000), (5, 5000000),
               (6, 10000000)]),
    "seven": ("171", "133", 6, 32, 8420,
              [(1, 200000), (2, 500000), (3, 2000000), (4, 5000000), (5, 5000000)]),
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
        program = os.path.join(folder, "ch84_simulation")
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
            print(f"wrote data/ch84/{name}.txt")
        elif path.exists() and path.read_text(encoding="utf-8") == text:
            print(f"data/ch84/{name}.txt agrees")
        else:
            print(f"data/ch84/{name}.txt DIFFERS")
            different = True
    total = sum(words for run in RUNS.values() for _, words in run[5])
    count = sum(len(run[5]) for run in RUNS.values())
    print(f"{total:,} messages over {count} points, each sent in three ways")
    if different:
        sys.exit(1)


if __name__ == "__main__":
    main()
