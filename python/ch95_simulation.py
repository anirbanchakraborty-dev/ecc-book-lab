"""The simulated information values of chapter 95, "EXIT Charts".

Compiles ch95_simulation.c with the C compiler, runs it with fixed seeds and
compares what it prints with the records in data/ch95/. With --write it
replaces the records. A full run took about four minutes on 14 processes.

Every information value is the average of 1 - log2(1 + exp(-s E)) over the
message bits of a block, and a block is one sample in every standard error.
The records keep six decimals of a mean and of its standard error. The last
decimals can differ on a machine whose logarithm or exponential rounds
otherwise, so the run compares numbers to within 0.000002 and counts exactly.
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
DATA = LAB / "data" / "ch95"
SOURCE = Path(__file__).resolve().with_name("ch95_simulation.c")
WORKERS = 14
LONG, SHORT = 65_536, 1_024

# The prior informations of a measured curve: 0, 0.02, ..., 0.98.
STEPS = 50
# Eb/N0 in dB of the curves, below and above the threshold, and blocks.
CURVES, CURVE_PARTS, CURVE_BLOCKS = (-0.2, 0.3), 20, 10
# The search for the threshold, in hundredths of a dB, with ten runs.
SEARCH, SEARCH_RUNS, SEARCH_BLOCKS = tuple(range(-2, 11)), 10, 20
# The real decoder: message bits, messages of one part, parts.
LOOPS, ITERATIONS = ((SHORT, 1_000, 20), (LONG, 20, 20)), 20
# The pool: blocks of one part, parts.
POOL_BLOCKS, POOL_PARTS = 20, 5
HISTOGRAM_DB, HISTOGRAM_PRIOR, HISTOGRAM_BLOCKS = 0.3, 0.5, 200
# The end point: kind (0 recursive, 1 feedforward), message bits, blocks.
ENDS = ((0, 64, 20_000), (0, 1_024, 5_000), (0, LONG, 100), (1, 64, 20_000), (1, 1_024, 5_000), (1, LONG, 100))

HEADERS = {
    "curves": "hundredths_of_dB prior_information blocks mean_extrinsic_information standard_error (k = 65536)",
    "search": "run hundredths_of_dB blocks smallest_gap prior_information_there (k = 65536, run 0 is all runs together)",
    "loop": "k hundredths_of_dB half_iteration messages mean_information standard_error mean_of_sE mean_of_squares wrong_bits wrong_blocks",
    "pool": "hundredths_of_dB half_iteration blocks mean_information standard_error_of_the_parts (k = 65536)",
    "histogram": "bin log_MAP_count max_log_count (bin b holds s E from b/4 to (b + 1)/4, end bins open, k = 65536)",
    "averages": "max_log hundredths_of_dB prior_information blocks average_of_the_formula (k = 65536)",
    "ends": "kind (0 recursive, 1 feedforward) k hundredths_of_dB blocks mean_extrinsic_information standard_error",
}


def j_of(sigma):
    """The information of a Gaussian value with mean sigma^2/2 and variance sigma^2."""
    if sigma == 0:
        return 0.0
    total = 0.0
    for i in range(-800, 801):
        z = i / 80
        x = sigma * sigma / 2 + sigma * z
        total += math.exp(-z * z / 2) * (max(-x, 0.0) + math.log1p(math.exp(-abs(x)))) / math.log(2)
    return 1 - total / 80 / math.sqrt(2 * math.pi)


def sigma_of(information):
    low, high = 0.0, 20.0
    for _ in range(60):
        middle = (low + high) / 2
        low, high = (middle, high) if j_of(middle) < information else (low, middle)
    return (low + high) / 2


def mean_and_error(total, squares, n):
    mean = total / n
    return mean, math.sqrt(max(squares / n - mean * mean, 0.0) / (n - 1))


def words(values):
    return ",".join(repr(value) for value in values)


def simulate(program, pool):
    def start(*arguments):
        return pool.submit(lambda: subprocess.run([program, *map(str, arguments)], check=True, capture_output=True, text=True).stdout)

    def rows(future):
        return [[float(x) for x in line.split()] for line in future.result().splitlines()]

    def added(parts):
        return [[sum(column) for column in zip(*lines)] for lines in zip(*map(rows, parts))]

    priors = [i / STEPS for i in range(STEPS)]
    sigmas = words(sigma_of(x) for x in priors)
    curves = [start("transfer", 0, 0, LONG, CURVE_BLOCKS, 9500 + p, words(CURVES), sigmas) for p in range(CURVE_PARTS)]
    search = [
        start("transfer", 0, 0, LONG, SEARCH_BLOCKS, 9600 + run, words(d / 100 for d in SEARCH), sigmas)
        for run in range(SEARCH_RUNS)
    ]
    loops = {
        (k, dB): [start("loop", k, ITERATIONS, dB, messages, 9700 + 50 * a + p) for p in range(parts)]
        for k, messages, parts in LOOPS
        for a, dB in enumerate(CURVES)
    }
    pools = {
        dB: [start("pool", LONG, 2 * ITERATIONS, dB, POOL_BLOCKS, 9800 + 10 * a + p) for p in range(POOL_PARTS)]
        for a, dB in enumerate(CURVES)
    }
    shapes = [start("histogram", m, LONG, HISTOGRAM_BLOCKS, 9900, HISTOGRAM_DB, repr(sigma_of(HISTOGRAM_PRIOR))) for m in (0, 1)]
    ends = [start("transfer", kind, 0, k, blocks, 9950, HISTOGRAM_DB, -1) for kind, k, blocks in ENDS]

    records = {name: [] for name in HEADERS}
    blocks = CURVE_PARTS * CURVE_BLOCKS
    for i, (total, squares) in enumerate(added(curves)):
        mean, error = mean_and_error(total, squares, blocks)
        records["curves"].append((round(100 * CURVES[i // STEPS]), f"{priors[i % STEPS]:.2f}", blocks, f"{mean:.6f}", f"{error:.6f}"))
    runs = [added(search)] + [rows(part) for part in search]
    for run, lines in enumerate(runs):
        n = SEARCH_BLOCKS * (SEARCH_RUNS if run == 0 else 1)
        for a, d in enumerate(SEARCH):
            gaps = [lines[a * STEPS + b][0] / n - priors[b] for b in range(STEPS)]
            smallest = min(gaps)
            records["search"].append((run, d, n, f"{smallest:.6f}", f"{priors[gaps.index(smallest)]:.2f}"))
    for (k, dB), parts in loops.items():
        n = next(messages * count for size, messages, count in LOOPS if size == k)
        for h, (total, squares, first, second, bits, wrong) in enumerate(added(parts)):
            mean, error = mean_and_error(total, squares, n)
            records["loop"].append(
                (k, round(100 * dB), h + 1, n, f"{mean:.6f}", f"{error:.6f}", f"{first / n:.6f}", f"{second / n:.6f}", int(bits), int(wrong))
            )
    for dB, parts in pools.items():
        for h, lines in enumerate(zip(*map(rows, parts))):
            means = [line[0] / POOL_BLOCKS for line in lines]
            mean, error = mean_and_error(sum(means), sum(x * x for x in means), POOL_PARTS)
            records["pool"].append((round(100 * dB), h + 1, POOL_PARTS * POOL_BLOCKS, f"{mean:.6f}", f"{error:.6f}"))
    exact, short = (rows(part) for part in shapes)
    for m, lines in enumerate((exact, short)):
        average = lines[0][0] / HISTOGRAM_BLOCKS
        records["averages"].append((m, round(100 * HISTOGRAM_DB), f"{HISTOGRAM_PRIOR:.2f}", HISTOGRAM_BLOCKS, f"{average:.6f}"))
    for b, (one, two) in enumerate(zip(exact[1:], short[1:])):
        records["histogram"].append((b - 120, int(one[0]), int(two[0])))
    for (kind, k, n), part in zip(ENDS, ends):
        mean, error = mean_and_error(*rows(part)[0], n)
        records["ends"].append((kind, k, round(100 * HISTOGRAM_DB), n, f"{mean:.6f}", f"{error:.6f}"))
    return records


def alike(old, new):
    """The same header and shape, the same whole numbers, and the same decimals to 0.000002."""
    one, two = old.splitlines(), new.splitlines()
    if len(one) != len(two) or one[0] != two[0]:
        return False
    for a, b in zip(one[1:], two[1:]):
        x, y = a.split(), b.split()
        if len(x) != len(y):
            return False
        for p, q in zip(x, y):
            if p != q and ("." not in p or "." not in q or abs(float(p) - float(q)) > 2.1e-6 * max(1.0, abs(float(p)))):
                return False
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the records in data/ch95")
    options = parser.parse_args()
    same = True
    with tempfile.TemporaryDirectory() as folder:
        program = os.path.join(folder, "ch95_simulation")
        subprocess.run(["cc", "-O3", "-o", program, str(SOURCE), "-lm"], check=True)
        with ThreadPoolExecutor(WORKERS) as pool:
            records = simulate(program, pool)
    for name, lines in records.items():
        text = f"# {HEADERS[name]}\n" + "".join(" ".join(map(str, line)) + "\n" for line in lines)
        path = DATA / f"{name}.txt"
        if options.write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
            print(f"wrote data/ch95/{name}.txt")
        else:
            agree = path.exists() and alike(path.read_text(encoding="utf-8"), text)
            same = same and agree
            print(f"data/ch95/{name}.txt {'agrees' if agree else 'DIFFERS'}")
    if not same:
        sys.exit(1)


if __name__ == "__main__":
    main()
