"""Repeat the simulations of chapter 89 of Error Correction Coding, "Project: A Viterbi Decoder".

It compiles ch89_simulation.c, which holds the link and three decoders, and writes two records.
rates.txt holds one row of counts for each value of Eb/N0. places.txt holds the wrong bits at 3 dB by
their place, first in the groups of 64 ticks and then in the message. Every point is divided into runs
of 100,000 messages with their own fixed seeds, and the three decoders of a run meet the same noise.

Without options it compares the counts with the records in data/ch89/ and exits with an error if they
differ. With --write it rewrites the records. It needs Python 3.10 or later, its standard library, and
a C compiler called cc. The noise uses the C library's log and sqrt, so a library that rounds a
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
DATA = LAB / "data" / "ch89"
SOURCE = Path(__file__).resolve().with_name("ch89_simulation.c")
RUN, SEED = 100000, 8900
POINTS = ((2, 1), (2.5, 1), (3, 5), (3.5, 5), (4, 10), (4.5, 20))
PLACES_AT = 3
RATES_HEADER = ("# decibels words, then wrong messages, bits, events and squares of the decoder with unrounded"
                " values, of the one with rounded values and of the circuit, then the squared differences")
PLACES_HEADER = ("# wrong bits at 3 dB: the decoder with rounded values and the circuit by the place in a group"
                 " of 64, then the circuit by the place in the message")


def counts(program, decibels, seed):
    done = subprocess.run([program, str(RUN), str(decibels), str(seed)],
                          capture_output=True, text=True, check=True)
    return [[int(x) for x in line.split()] for line in done.stdout.splitlines()]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="rewrite the records")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        program = os.path.join(folder, "ch89_simulation")
        subprocess.run(["cc", "-O3", "-ffp-contract=off", "-o", program, str(SOURCE), "-lm"], check=True)
        with ThreadPoolExecutor(os.cpu_count()) as pool:
            jobs = [[pool.submit(counts, program, decibels, SEED + 100 * i + r) for r in range(runs)]
                    for i, (decibels, runs) in enumerate(POINTS)]
            rates, places = [RATES_HEADER], [PLACES_HEADER]
            for (decibels, runs), row in zip(POINTS, jobs):
                results = [job.result() for job in row]
                added = [[sum(column) for column in zip(*lines)] for lines in zip(*results)]
                rates.append(" ".join(map(str, [decibels, runs * RUN, *added[0]])))
                if decibels == PLACES_AT:
                    places += [" ".join(map(str, line)) for line in added[1:]]
    different = False
    for name, lines in (("rates", rates), ("places", places)):
        path, text = DATA / f"{name}.txt", "\n".join(lines) + "\n"
        if options.write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
            print(f"wrote data/ch89/{name}.txt")
        elif path.exists() and path.read_text(encoding="utf-8") == text:
            print(f"data/ch89/{name}.txt agrees")
        else:
            print(f"data/ch89/{name}.txt DIFFERS")
            different = True
    print(f"{sum(r for _, r in POINTS) * RUN:,} messages over {len(POINTS)} points, each decoded 3 times")
    for line in rates[1:]:
        f = line.split()
        print(f"{f[0]} dB: {int(f[1]):,} messages, wrong bits {int(f[3]):,} unrounded, {int(f[7]):,} rounded,"
              f" {int(f[11]):,} circuit")
    if different:
        sys.exit(1)


if __name__ == "__main__":
    main()
