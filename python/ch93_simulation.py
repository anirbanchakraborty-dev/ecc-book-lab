"""Repeat the simulations of chapter 93 of Error Correction Coding, "Turbo Codes and Iterative Decoding".

It compiles ch93_simulation.c, which holds the encoder, the channel and the decoders, and splits
every point into independent parts with fixed seeds. All decoders of a message meet the same noise,
and one run of a decoder gives the errors after every iteration.

Without options it compares the counts with the records in data/ch93/ and exits with an error if
they differ. With --write it rewrites the records. All records are integer counts and are compared
exactly. It needs Python 3.10 or later, its standard library, and a C compiler called cc. The noise
and the metrics use the C library's log, sqrt, exp and log1p, so a library that rounds them
differently could change a count.
"""

import argparse
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch93"
SOURCE = Path(__file__).resolve().with_name("ch93_simulation.c")
PARTS = 20
FIRST_SEED = 9300

# Message bits, iterations, decoders, and pairs of Eb/N0 in dB and the number of messages.
RUNS = (
    (1000, 10, "0123", ((0.0, 4000), (0.25, 4000), (0.5, 10000), (0.75, 20000), (1.0, 40000),
                        (1.25, 100000), (1.5, 100000), (2.0, 200000))),
    (100, 10, "0", ((0.0, 20000), (0.5, 20000), (1.0, 20000), (1.5, 40000), (2.0, 100000),
                    (2.5, 100000), (3.0, 200000))),
    (10000, 20, "0", ((0.0, 400), (0.2, 400), (0.4, 1000), (0.6, 4000), (0.8, 10000), (2.0, 40000))),
    (65536, 20, "0", ((0.0, 100), (0.1, 100), (0.2, 200), (0.3, 1000), (0.4, 1000), (0.5, 1000))),
)
# Message bits, iterations, and pairs of Eb/N0 in dB and the number of messages.
SMALL = (8, 50, ((1.0, 100000), (3.0, 100000)))

HEADERS = {
    "block": "k dB decoder iteration messages wrong_bits wrong_blocks sum_of_squares two nearer",
    "stop": "k dB messages sum_of_iterations wrong_blocks agreed",
    "small": "k dB messages settled bits_unlike blocks_unlike settled_unlike loop_blocks map_blocks word_blocks",
}


def part(program, job):
    """The lines that one part prints, as lists of words."""
    done = subprocess.run([program, *map(str, job)], check=True, capture_output=True, text=True)
    return [line.split() for line in done.stdout.splitlines()]


def jobs():
    """Every point as (record key, arguments before the count, messages, seed of its first part)."""
    seed = FIRST_SEED
    for k, rounds, decoders, points in RUNS:
        for db, count in points:
            yield ("block", k, db, count), ("block", k, rounds, decoders, db), seed
            seed += PARTS
    k, rounds, points = SMALL
    for db, count in points:
        yield ("small", k, db, count), ("small", k, rounds, db), seed
        seed += PARTS


def records(program):
    """The text of every record."""
    listed = list(jobs())
    rows = {name: [] for name in HEADERS}
    with ThreadPoolExecutor(os.cpu_count()) as pool:
        parts = [[pool.submit(part, program, (*first, key[3] // PARTS, seed + i)) for i in range(PARTS)]
                 for key, first, seed in listed]
        for (key, _, _), waiting in zip(listed, parts):
            kind, k, db, count = key
            for lines in zip(*(each.result() for each in waiting)):
                if kind == "small":
                    rows["small"].append([k, db, count, *(sum(int(v) for v in column) for column in zip(*lines))])
                elif lines[0][0] == "stop":
                    rows["stop"].append([k, db, count, *(sum(int(line[i]) for line in lines) for i in (1, 2, 3))])
                else:
                    totals = [sum(int(line[i]) for line in lines) for i in range(2, 7)]
                    rows["block"].append([k, db, lines[0][0], lines[0][1], count, *totals])
    return {name: f"# {HEADERS[name]}\n" + "".join(" ".join(map(str, row)) + "\n" for row in rows[name])
            for name in HEADERS}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", action="store_true", help="rewrite the records in data/ch93/")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        program = str(Path(folder) / "ch93_simulation")
        subprocess.run(["cc", "-O3", "-ffp-contract=off", "-o", program, str(SOURCE), "-lm"], check=True)
        texts = records(program)
    same = True
    for name, text in texts.items():
        path = DATA / f"{name}.txt"
        if options.write:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
            print(f"wrote data/ch93/{name}.txt")
        else:
            agree = path.exists() and path.read_text(encoding="utf-8") == text
            same = same and agree
            print(f"data/ch93/{name}.txt {'agrees' if agree else 'DIFFERS'}")
    print(f"messages simulated: {sum(key[3] for key, _, _ in jobs()):,}")
    if not same:
        sys.exit(1)


if __name__ == "__main__":
    main()
