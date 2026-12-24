"""Repeat the simulations of chapter 85 of Error Correction Coding, "Sequential and Threshold Decoding".

It compiles ch85_simulation.c, which holds the link and the stack algorithm, and runs one process for
each point: the code of memory 31 with generators F045021D and B045021D at three crossover probabilities,
each with 256 message bits and its tail, the same code with 40 message bits, decoded once with the Fano
metric and once with the number of disagreements alone, and a run of the small code with generators 5 and
7 and 4 message bits whose mean work and error rates the number script knows exactly. Every seed is fixed.

The branch values of the long code are the Fano metric in thousandths of a bit, rounded, for the
crossover probability of the point. A word that needs more than the limit of steps is given up.

Without options it compares the counts with the records in data/ch85/ and exits with an error if they
differ. With --write it rewrites the records. It needs Python 3.10 or later, its standard library, and a
C compiler called cc.
"""

import argparse
import math
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch85"
SOURCE = Path(__file__).resolve().with_name("ch85_simulation.c")
LEVELS = (300, 400, 600, 1000, 1500, 2000, 3000, 5000, 7000, 10000, 15000, 20000, 30000, 50000, 70000, 100000)
HEADER = "# crossover words flips given_up wrong wrong_bits steps, then the words over each of " + " ".join(str(n) for n in LEVELS) + " steps\n"


def fano(p):
    """The Fano metric of a pair with 0, 1 and 2 disagreements at rate 1/2, in thousandths of a bit."""
    return tuple(round(1000 * (1 + d * math.log2(p) + (2 - d) * math.log2(1 - p))) for d in range(3))


def small(_):
    return 1, -4, -9


def disagreements(_):
    return 0, -1, -2


# Name of the record, then the branch values, g1, g2, memory, message bits, limit, seed, and the points with
# their words. The records biased and unbiased have the same seed, so they decode the same received words.
RUNS = {
    "work": (fano, "F045021D", "B045021D", 31, 256, 100000, 8500, ((0.03, 4000000), (0.045, 2000000), (0.06, 400000))),
    "biased": (fano, "F045021D", "B045021D", 31, 40, 100000, 8540, ((0.045, 100000),)),
    "unbiased": (disagreements, "F045021D", "B045021D", 31, 40, 100000, 8540, ((0.045, 100000),)),
    "small": (small, "5", "7", 2, 4, 1000, 8550, ((0.045, 4000000),)),
}


def point(program, name, index):
    values, g1, g2, memory, bits, limit, seed, points = RUNS[name]
    p, words = points[index]
    command = [program, g1, g2, memory, bits, words, p, *values(p), limit, seed + index]
    out = subprocess.run([str(c) for c in command], check=True, capture_output=True, text=True).stdout
    return f"{p} {words} {out.strip()}\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", action="store_true", help="rewrite the records")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        program = str(Path(folder) / "ch85_simulation")
        subprocess.run(["cc", "-O3", "-ffp-contract=off", "-o", program, str(SOURCE)], check=True)
        with ThreadPoolExecutor(os.cpu_count()) as pool:
            jobs = {name: [pool.submit(point, program, name, i) for i in range(len(run[-1]))] for name, run in RUNS.items()}
            texts = {name: HEADER + "".join(job.result() for job in some) for name, some in jobs.items()}
    words = bits = 0
    for name, run in RUNS.items():
        words += sum(count for _, count in run[-1])
        bits += sum(count * run[4] for _, count in run[-1])
    different = False
    for name, text in texts.items():
        record = DATA / f"{name}.txt"
        if options.write:
            DATA.mkdir(parents=True, exist_ok=True)
            record.write_text(text, encoding="utf-8")
            print(f"wrote data/ch85/{name}.txt")
        elif record.exists() and record.read_text(encoding="utf-8") == text:
            print(f"data/ch85/{name}.txt agrees")
        else:
            print(f"data/ch85/{name}.txt DIFFERS")
            different = True
    print(f"{words:,} words and {bits:,} message bits simulated")
    if different:
        sys.exit(1)


if __name__ == "__main__":
    main()
