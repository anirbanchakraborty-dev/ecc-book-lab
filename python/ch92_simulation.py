"""Repeat the simulation of chapter 92 of Error Correction Coding, "Log-MAP, Max-Log-MAP and SOVA".

It compiles ch92_simulation.c, which holds the encoder, the channel and eight decoders, and runs
twenty independent parts for each of five points from 0 to 4 dB. Every part has its own fixed seed,
and all decoders of a message meet the same noise.

Without options it compares the counts with the records in data/ch92/ and exits with an error if
they differ. With --write it rewrites the records. Three files hold integer counts and are compared
exactly. The sums of real numbers are written with six digits. It needs Python 3.10 or later, its
standard library, and a C compiler called cc. The noise and the metrics use the C library's log,
sqrt, exp and log1p, so a library that rounds them differently could change a count.
"""

import argparse
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch92"
SOURCE = Path(__file__).resolve().with_name("ch92_simulation.c")
PARTS = 20
FIRST_SEED = 9200
POINTS = ((0, 40000), (1, 40000), (2, 100000), (3, 200000), (4, 400000))
HEADERS = {
    "errors": "decibels messages decoder wrong_bits wrong_messages squares paired_squares",
    "sova": "decibels messages other_signs larger_reliability excess_sum reliability_sum",
    "bins": "decibels decoder bin values wrong_signs stated_wrong",
    "loss": "decibels decoder part fifteen_sums_for_factors_0.40_to_1.10",
}


def part(program, point, index):
    """Run one part of one point and return its output lines, split into fields."""
    db, messages = POINTS[point]
    seed = FIRST_SEED + PARTS * point + index
    done = subprocess.run(
        [program, str(seed), str(db), str(messages // PARTS)],
        check=True, capture_output=True, text=True,
    )
    return [line.split() for line in done.stdout.splitlines()]


def records(program):
    """Run every part and return the text of the four records."""
    jobs = [(p, i) for p in range(len(POINTS)) for i in range(PARTS)]
    with ThreadPoolExecutor(os.cpu_count()) as pool:
        outputs = list(pool.map(lambda job: part(program, *job), jobs))
    lines = {name: ["# " + header] for name, header in HEADERS.items()}
    largest = [0.0, 0.0]
    for p, (db, messages) in enumerate(POINTS):
        errors, sova, bins = {}, [0] * 4, {}
        for i, output in enumerate(outputs[p * PARTS:(p + 1) * PARTS]):
            for row in output:
                if row[0] == "errors":
                    old = errors.get(row[1], [0] * 4)
                    errors[row[1]] = [a + int(b) for a, b in zip(old, row[2:])]
                elif row[0] == "sova":
                    values = [int(row[1]), int(row[2]), float(row[3]), float(row[4])]
                    sova = [a + b for a, b in zip(sova, values)]
                    largest = [max(a, float(b)) for a, b in zip(largest, row[5:7])]
                elif row[0] == "bin":
                    key = (row[1], int(row[2]))
                    old = bins.get(key, [0, 0, 0.0])
                    new = [int(row[3]), int(row[4]), float(row[5])]
                    bins[key] = [a + b for a, b in zip(old, new)]
                else:
                    sums = " ".join(f"{float(x):.6e}" for x in row[2:])
                    lines["loss"].append(f"{db} {row[1]} {i} {sums}")
        for name, counts in errors.items():
            lines["errors"].append(f"{db} {messages} {name} " + " ".join(map(str, counts)))
        lines["sova"].append(f"{db} {messages} {sova[0]} {sova[1]} {sova[2]:.6e} {sova[3]:.6e}")
        for (name, index), (size, miss, told) in bins.items():
            lines["bins"].append(f"{db} {name} {index} {size} {miss} {told:.6e}")
    if max(largest) > 1e-6:
        sys.exit(f"reliabilities differ by {largest}, more than rounding can explain")
    print("second SOVA rule and max-log-MAP agree within 1e-6 on every message bit")
    print("first SOVA rule is nowhere below max-log-MAP by more than 1e-6")
    return {name: "\n".join(rows) + "\n" for name, rows in lines.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", action="store_true", help="rewrite the records")
    write = parser.parse_args().write
    with tempfile.TemporaryDirectory() as folder:
        program = str(Path(folder) / "ch92_simulation")
        subprocess.run(
            ["cc", "-O3", "-ffp-contract=off", "-o", program, str(SOURCE), "-lm"], check=True
        )
        found = records(program)
    same = True
    for name, text in found.items():
        path = DATA / f"{name}.txt"
        if write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
            print(f"data/ch92/{name}.txt written")
        else:
            agree = path.exists() and path.read_text(encoding="utf-8") == text
            same = same and agree
            print(f"data/ch92/{name}.txt {'agrees' if agree else 'DIFFERS'}")
    print(f"messages simulated: {sum(count for _, count in POINTS):,}")
    if not same:
        sys.exit(1)


if __name__ == "__main__":
    main()
