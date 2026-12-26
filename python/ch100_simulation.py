"""Run the experiments of chapter 100 of Error Correction Coding, "Lab: Turbo Convergence".

    python3 python/ch100_simulation.py            # compile ch100_simulation.c, run, compare with data/ch100
    python3 python/ch100_simulation.py --write    # the same, and write the records

The C program is compiled with cc. Twelve programs run side by side, each with its own seed. The run
writes eight records.

    check.txt      two rows of data/ch99/errors.txt, computed again with the seeds of that chapter
    steps.txt      the runs that chose the step for received values of 3 to 6 bits, with seeds of their own
    errors.txt     wrong blocks after every iteration and the counts of the two stopping rules
    pairs.txt      the blocks that two decoders both leave wrong, for every pair of a run
    curves.txt     transfer curves of one encoder's decoder
    paths.txt      the information measured inside the loop after every half iteration
    values.txt     the extrinsic values of three half iterations with the bits they belong to
    exercises.txt  the output of two commands that the exercises ask for

A decoder is written as start, window, steps per level distance, bits of the received values, bits of
the extrinsic values and sums, and bits of the metrics, such as k32:8:6:8:11 for the unit of the
project. F is max-log-MAP and L is log-MAP, both on whole blocks in floating point.

It needs Python 3.10 or later, its standard library and a C compiler.
"""

import argparse
import math
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch100"
SOURCE = LAB / "python" / "ch100_simulation.c"
sys.path.insert(0, str(LAB / "tb" / "turbo"))
sys.dont_write_bytecode = True

from siso_model import needed_start  # noqa: E402

PARTS = 12
LANES = 8
EDGE = 1023
UNIT = "k32:8:6:8:11"
WHOLE = "w:8:6:8:11"

# steps per level distance that were tried for each number of bits of the received values
STEPS = {6: (4, 6, 8, 10, 12, 16), 5: (2, 3, 4, 5, 6, 8), 4: (1, 1.5, 2, 2.5, 3, 4), 3: (0.5, 0.75, 1, 1.25, 1.5, 2)}
TUNING = (1024, 0.8, 300, 1000000)

SWEEP = ["F", WHOLE,
         "k8:8:6:8:11", "k16:8:6:8:11", UNIT, "k64:8:6:8:11", "k128:8:6:8:11",
         "e16:8:6:8:11", "e32:8:6:8:11", "e64:8:6:8:11", "e128:8:6:8:11",
         "t8:8:6:8:11", "t16:8:6:8:11", "t32:8:6:8:11",
         "w:8:6:11:16", "w:6:5:11:16", "w:3:4:11:16", "w:1.5:3:11:16",
         "w:8:6:9:12", "w:8:6:7:11", "w:8:6:6:10",
         "w:8:6:8:10", "w:8:6:8:9",
         "w:6:5:7:10", "k32:6:5:7:10", "k16:6:5:7:10", "k32:4:5:6:10", "w:3:4:6:9", "k32:3:4:6:9"]
LONG = ["F", "L", WHOLE, "k16:8:6:8:11", UNIT, "k64:8:6:8:11", "k128:8:6:8:11", "e32:8:6:8:11", "e64:8:6:8:11",
        "t32:8:6:8:11", "k32:6:5:7:10"]
SERIES = ["F", WHOLE, UNIT]
# name, iterations, k, Eb/N0, batches of eight blocks a part, decoders
RUNS = [("sweep", 8, 1024, 0.6, 600, SWEEP), ("sweep", 8, 1024, 0.8, 1750, SWEEP), ("sweep", 8, 1024, 1.0, 3500, SWEEP),
        ("long", 8, 6144, 0.3, 100, LONG), ("long", 8, 6144, 0.4, 200, LONG), ("long", 8, 6144, 0.5, 300, LONG),
        ("series", 16, 1024, 0.4, 500, SERIES), ("series", 16, 1024, 0.6, 1000, SERIES),
        ("series", 16, 1024, 0.8, 2000, SERIES), ("series", 16, 1024, 1.0, 4000, SERIES),
        ("series", 16, 6144, 0.2, 100, SERIES), ("series", 16, 6144, 0.3, 200, SERIES),
        ("series", 16, 6144, 0.4, 400, SERIES), ("series", 16, 6144, 0.5, 800, SERIES)]
FIRST = 1010000

CURVES = ["L", "F", WHOLE, "e16:8:6:8:11", "e32:8:6:8:11", "e64:8:6:8:11", "t32:8:6:8:11", "w:6:5:7:10", "w:3:4:6:9"]
CURVE_RATIOS = [round(0.1 * i, 1) for i in range(-2, 8)]
CURVE_BATCHES, CURVE_SEED = 60, 1020000
INPUTS = [round(0.05 * i, 2) for i in range(20)] + [0.98, 0.99]

PATHS = ["L", "F", WHOLE, UNIT, "e32:8:6:8:11"]
PATH_RUNS = [(6144, 0.4, 50, 1030000), (1024, 0.4, 300, 1030100)]
EXERCISES = ["errors 8 1024 0.6 250 1 F I:k:32:8:31:127:344:11 I:k:48:8:31:127:344:11 I:t:24:8:31:127:344:11",
             "curve 6144 0.4 20 1 0,2.044 F I:e:32:8:31:127:344:11 I:t:32:8:31:127:344:11"]
KEPT = {("F", 1), ("F", 4), (UNIT, 4), ("L", 4)}


def spec(name):
    """The argument of the C program for a decoder."""
    if name in "LF":
        return name
    start, gain, q, v, bits = name.split(":")
    q, v = 2 ** (int(q) - 1) - 1, 2 ** (int(v) - 1) - 1
    far = 344 if (v, q) == (127, 31) else needed_start(v, q)[0]
    return f"I:{start[0]}:{start[1:] or 8}:{gain}:{q}:{v}:{far}:{bits}"


def information(spread):
    """The information about a bit in a consistent Gaussian LLR of this standard deviation."""
    if spread == 0:
        return 0.0
    mean, step, total, weights = spread * spread / 2, 1 / 200, 0.0, 0.0
    for i in range(-2000, 2001):
        z = i * step
        x, w = mean + spread * z, math.exp(-z * z / 2)
        total += w * (math.log1p(math.exp(-x)) if x > 0 else math.log1p(math.exp(x)) - x)
        weights += w
    return 1 - total / weights / math.log(2)


def spread_for(x):
    low, high = 0.0, 12.0
    for _ in range(50 if x else 0):
        middle = (low + high) / 2
        low, high = (middle, high) if information(middle) < x else (low, middle)
    return low if x else 0.0


def table_information(times):
    total = sum(times)
    return sum(a * math.log2(2 * a / (a + b)) for a, b in zip(times, reversed(times)) if a) / total


def table_score(times, unit):
    """The average score of the values j, each taken as the LLR unit * j."""
    total = 0.0
    for i, a in enumerate(times):
        if a:
            x = unit * (i - EDGE)
            total += a * (math.log1p(math.exp(-x)) if x > 0 else math.log1p(math.exp(x)) - x)
    return 1 - total / sum(times) / math.log(2)


def best_factor(times, unit):
    """The factor that gives the largest average score, and that score."""
    low, high = 0.2, 2.0
    for _ in range(40):
        a, b = low + (high - low) / 3, high - (high - low) / 3
        low, high = (a, high) if table_score(times, a * unit) < table_score(times, b * unit) else (low, b)
    return low, table_score(times, low * unit)


def llr_of_one(k, ratio):
    return 4 * k / (3 * k + 12) * 10 ** (ratio / 10)


def main():
    arguments = argparse.ArgumentParser()
    arguments.add_argument("--write", action="store_true")
    write = arguments.parse_args().write
    began = time.time()
    records, sent = {}, 0
    with tempfile.TemporaryDirectory() as folder, ThreadPoolExecutor(PARTS) as pool:
        program = f"{folder}/ch100"
        subprocess.run(["cc", "-O3", "-o", program, str(SOURCE), "-lm"], check=True)

        def call(*words):
            done = subprocess.run([program, *map(str, words)], capture_output=True, text=True, check=True)
            return [row.split() for row in done.stdout.splitlines()]

        def errors(rounds, k, ratio, batches, first, names, parts=PARTS):
            specs = [spec(name) for name in names]
            jobs = [pool.submit(call, "errors", rounds, k, ratio, batches, first + i, *specs) for i in range(parts)]
            return jobs, parts * batches * LANES

        def add(jobs):
            tables = [job.result() for job in jobs]
            return [[sum(int(t[r][c]) for t in tables) for c in range(len(tables[0][r]))] for r in range(len(tables[0]))]

        check = [(k, ratio, errors(8, k, ratio, batches, first, SERIES, 14))
                 for k, ratio, batches, first in ((1024, 0.6, 1000, 9914), (6144, 0.3, 300, 9970))]
        k, ratio, batches, first = TUNING
        tried = [(bits, gain) for bits, gains in STEPS.items() for gain in gains]
        tuning = errors(8, k, ratio, batches, first, ["F"] + [f"w:{gain}:{bits}:11:16" for bits, gain in tried])
        plan, seed = [], FIRST
        for name, rounds, k_, ratio_, batches_, names in RUNS:
            plan.append((name, rounds, k_, ratio_, names, errors(rounds, k_, ratio_, batches_, seed, names)))
            seed += PARTS
        spreads = [spread_for(x) for x in INPUTS]
        curve_jobs = [pool.submit(call, "curve", 6144, ratio_, CURVE_BATCHES, CURVE_SEED + i,
                                  ",".join(f"{s:.6f}" for s in spreads), *map(spec, CURVES))
                      for i, ratio_ in enumerate(CURVE_RATIOS)]
        path_jobs = [[pool.submit(call, "path", 8, k_, ratio_, batches_, first_ + i, *map(spec, PATHS))
                      for i in range(PARTS)] for k_, ratio_, batches_, first_ in PATH_RUNS]

        rows = ["# k, Eb/N0 in dB, then wrong bits and wrong blocks in floating point, in integers on whole blocks",
                "# and of the unit, the blocks wrong in the first and the last, and all blocks"]
        for k_, ratio_, (jobs, blocks) in check:
            t = add(jobs)
            rows.append(f"{k_} {ratio_} {t[3][0]} {t[0][-1]} {t[7][0]} {t[4][-1]} {t[11][0]} {t[8][-1]} {t[12][2]} {blocks}")
            sent += blocks
        records["check.txt"] = rows

        rows = [f"# k = {k} at {ratio} dB, whole blocks, extrinsic values without a limit that is reached",
                "# bits of the received values, steps in the distance from 0 to a sent level, wrong blocks, blocks"]
        t = add(tuning[0])
        rows += [f"F - {t[0][-1]} {tuning[1]}"]
        rows += [f"{bits} {gain} {t[4 * i + 4][-1]} {tuning[1]}" for i, (bits, gain) in enumerate(tried)]
        records["steps.txt"] = rows
        sent += tuning[1]

        rows = ["# run, k, Eb/N0 in dB, blocks, decoder, then a letter and its counts",
                "# w wrong blocks after iterations 1, 2, ...",
                "# m of these, the blocks that are right after the last iteration",
                "# s blocks right after iterations 1, 2, ... and wrong after the last",
                "# e wrong bits after the last iteration",
                "# a half iterations and wrong blocks when two half iterations that decide alike end the decoding",
                "# i half iterations when the first half iteration without a wrong bit ends it"]
        pairs = ["# run, k, Eb/N0 in dB, decoder, then the blocks that it and each decoder from itself on, in the order",
                 "# of errors.txt, both leave wrong after the last iteration"]
        for name, rounds, k_, ratio_, names, (jobs, blocks) in plan:
            t = add(jobs)
            for i, one in enumerate(names):
                w, m, s, (bits, agree, after, ideal) = t[4 * i:4 * i + 4]
                start = f"{name} {k_} {ratio_} {blocks} {one}"
                rows += [f"{start} {letter} {' '.join(map(str, line))}" for letter, line in
                         (("w", w), ("m", m), ("s", s), ("e", [bits]), ("a", [agree, after]), ("i", [ideal]))]
                pairs.append(f"{name} {k_} {ratio_} {one} {' '.join(map(str, t[4 * len(names) + i]))}")
            sent += blocks
        records["errors.txt"], records["pairs.txt"] = rows, pairs

        rows = ["# Eb/N0 in dB, decoder, information of the a priori values, information of the extrinsic values",
                "# from their histogram, average score of the extrinsic values"]
        for ratio_, job in zip(CURVE_RATIOS, curve_jobs):
            t = job.result()
            for c, name in enumerate(CURVES):
                rows += [f"{ratio_} {name} {x} {' '.join(t[p * len(CURVES) + c])}" for p, x in enumerate(INPUTS)]
        records["curves.txt"] = rows

        rows = ["# k, Eb/N0 in dB, decoder, half iteration, information of the extrinsic values from their histogram,",
                "# average score, the factor on the values that makes the score largest, that largest score"]
        values = ["# k, Eb/N0 in dB, decoder, half iteration, value in eighths, times with the sign of the sent level,",
                  "# times with the other sign"]
        for (k_, ratio_, batches_, _), jobs in zip(PATH_RUNS, path_jobs):
            tables = [job.result() for job in jobs]
            for i in range(16 * len(PATHS)):
                name, half = PATHS[i // 16], i % 16 + 1
                times = [sum(map(int, column)) for column in zip(*(t[i][1:] for t in tables))]
                score = sum(float(t[i][0]) for t in tables) / sum(times)
                factor, best = best_factor(times, llr_of_one(k_, ratio_) / 8)
                rows.append(f"{k_} {ratio_} {name} {half} {table_information(times):.5f} {score:.5f} {factor:.3f} {best:.5f}")
                if k_ == 6144 and (name, half) in KEPT:
                    values += [f"{k_} {ratio_} {name} {half} {j} {times[EDGE + j]} {times[EDGE - j]}"
                               for j in range(EDGE + 1) if times[EDGE + j] + times[EDGE - j]]
        records["paths.txt"], records["values.txt"] = rows, values

        rows = ["# what the program prints for the two commands of the exercises, each after a line with its words"]
        for words in EXERCISES:
            rows += [f"> {words}"] + [" ".join(row) for row in call(*words.split())]
        records["exercises.txt"] = rows

    print(f"{sent:,} blocks sent for the error rates, each decoded by between 3 and {len(SWEEP)} decoders")
    wrong = 0
    for name, rows in records.items():
        text, path = "\n".join(rows) + "\n", DATA / name
        if write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text, newline="\n")
        same = path.exists() and path.read_text() == text
        wrong += not same
        print(f"{name}: {len(rows)} lines, {'equal to' if same else 'DIFFERENT from'} data/ch100/{name}")
    theirs = [row for row in (LAB / "data" / "ch99" / "errors.txt").read_text().splitlines()]
    for row in records["check.txt"][2:]:
        same = row in theirs
        wrong += not same
        print(f"row of chapter 99, {' '.join(row.split()[:2])} dB: {'found' if same else 'NOT FOUND'} in data/ch99/errors.txt")
    print(f"took {(time.time() - began) / 60:.1f} minutes", file=sys.stderr)
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
