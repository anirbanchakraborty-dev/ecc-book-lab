"""Repeat the simulations of chapter 90 of Error Correction Coding, "Lab: Viterbi Design Space".

It compiles ch90_simulation.c, which holds the link and the decoders, and writes three records.
steps.txt holds the wrong bits of eight steps for each width at 3 dB, on 400,000 messages. rates.txt
holds, for each value of Eb/N0, the counts of 21 decoders that meet the same noise, with the steps
STEPS below. short.txt holds the same counts for the smaller steps SHORT_STEPS, on the first 400,000
messages of four of the points. Every point is divided into runs of 100,000 messages with their own fixed seeds, and the
seeds of steps.txt differ from those of the other two.

Without options it compares the counts with the records in data/ch90/ and exits with an error if they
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
DATA = LAB / "data" / "ch90"
SOURCE = Path(__file__).resolve().with_name("ch90_simulation.c")
RUN, SEED, STEP_SEED, STEP_RUNS, STEP_AT = 100000, 9000, 9900, 4, 3
STEPS = (85, 45, 24, 14)
SHORT_STEPS, SHORT_RUNS, SHORT_AT = (75, 35, 16, 8), 4, (3, 3.5, 4, 4.5)
POINTS = ((2.5, 5), (3, 10), (3.5, 10), (4, 20), (4.5, 20), (5, 20))
POINTS_AT = [decibels for decibels, _ in POINTS]
STEPS_HEADER = ("# bits of a value, step in hundredths, wrong message bits, then the sums over the messages of the"
                " products with the wrong bits of the eight steps of this width")
RATES_HEADER = ("# decibels, words, decoder, wrong messages, wrong bits, events, then the sums over the messages of the"
                " products with the wrong bits of the 21 decoders")


def counts(command):
    done = subprocess.run(command, capture_output=True, text=True, check=True)
    return [[int(x) for x in line.split()] for line in done.stdout.splitlines()]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="rewrite the records")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        program = os.path.join(folder, "ch90_simulation")
        subprocess.run(["cc", "-O3", "-ffp-contract=off", "-o", program, str(SOURCE), "-lm"], check=True)
        with ThreadPoolExecutor(os.cpu_count()) as pool:
            sweep = [pool.submit(counts, [program, "steps", str(RUN), str(STEP_AT), str(STEP_SEED + r)])
                     for r in range(STEP_RUNS)]
            def space(points, chosen):
                return [[pool.submit(counts, [program, "space", str(RUN), str(decibels),
                                              str(SEED + 100 * POINTS_AT.index(decibels) + r), *map(str, chosen)])
                         for r in range(runs)] for decibels, runs in points]

            def table(points, jobs):
                out = [RATES_HEADER]
                for (decibels, runs), row in zip(points, jobs):
                    for d, lines in enumerate(zip(*[job.result() for job in row])):
                        out.append(" ".join(map(str, [decibels, runs * RUN, d, *[sum(c) for c in zip(*lines)]])))
                return out

            short_points = [(decibels, SHORT_RUNS) for decibels in SHORT_AT]
            jobs, short_jobs = space(POINTS, STEPS), space(short_points, SHORT_STEPS)
            steps = [STEPS_HEADER]
            for lines in zip(*[job.result() for job in sweep]):
                steps.append(" ".join(map(str, [*lines[0][:2], *[sum(c) for c in list(zip(*lines))[2:]]])))
            rates, short = table(POINTS, jobs), table(short_points, short_jobs)
    different = False
    for name, lines in (("steps", steps), ("rates", rates), ("short", short)):
        path, text = DATA / f"{name}.txt", "\n".join(lines) + "\n"
        if options.write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
            print(f"wrote data/ch90/{name}.txt")
        elif path.exists() and path.read_text(encoding="utf-8") == text:
            print(f"data/ch90/{name}.txt agrees")
        else:
            print(f"data/ch90/{name}.txt DIFFERS")
            different = True
    print(f"steps: {STEP_RUNS * RUN:,} messages at {STEP_AT} dB, each decoded 32 times")
    print(f"rates: {sum(r for _, r in POINTS) * RUN:,} messages over {len(POINTS)} points, each decoded 21 times")
    for line in rates[1:]:
        f = line.split()
        if f[2] == "0":
            print(f"{f[0]} dB: {int(f[1]):,} messages, {int(f[4]):,} wrong bits with unrounded values")
    if different:
        sys.exit(1)


if __name__ == "__main__":
    main()
