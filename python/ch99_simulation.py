"""The simulated block error rates of chapter 99, "Project: A Max-Log-MAP SISO Decoder".

Compiles ch99_simulation.c twice with the C compiler, once with the windows of 32
places that the circuit has and once with a window longer than any block, runs both
programs on the same seeds, which give them the same messages and noise, and compares
the counts with the record data/ch99/errors.txt. With --write it replaces the record.

A line of the record holds the message length, Eb/N0 in dB, the wrong bits and wrong
blocks of the floating-point decoder, of the integer decoder on whole blocks and of
the integer decoder with windows, which is the unit, the blocks that the first and the
last get wrong together, and the blocks, summed over 14 independent parts with their
own seeds. All counts are integers and are compared exactly.
"""

import argparse
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
RECORD = LAB / "data" / "ch99" / "errors.txt"
SOURCE = Path(__file__).resolve().with_name("ch99_simulation.c")
PARTS = 14
SEED = 9900
HEADER = "k dB floating-bits floating-blocks whole-bits whole-blocks unit-bits unit-blocks both-blocks blocks"

# Message length and the batches of eight blocks in each part for every value of Eb/N0 in dB.
PLAN = [
    (1024, {0.4: 500, 0.6: 1000, 0.8: 2000, 1.0: 6000}),
    (6144, {0.2: 200, 0.3: 300, 0.4: 600, 0.5: 2000, 0.6: 4000}),
]


def run(*command):
    text = subprocess.run(list(map(str, command)), check=True, capture_output=True, text=True).stdout
    return list(map(int, text.split()))


def simulate(programs, pool):
    """Start every part, then add the parts up in a fixed order."""
    seed, jobs, rows = SEED, [], []
    for k, points in PLAN:
        for dB, batches in points.items():
            jobs.append((k, dB, [[pool.submit(run, program, "errors", k, dB, batches, seed + i) for i in range(PARTS)]
                                 for program in programs]))
            seed += PARTS
    for k, dB, parts in jobs:
        unit, whole = ([sum(column) for column in zip(*(part.result() for part in half))] for half in parts)
        if unit[:2] != whole[:2]:
            sys.exit("the two programs did not decode the same blocks")
        rows.append((k, dB, *unit[:2], *whole[2:4], *unit[2:]))
        print(f"length {k}, {dB} dB: {unit[1]}, {whole[3]} and {unit[3]} of {unit[5]} blocks wrong", file=sys.stderr)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="replace the record")
    write = parser.parse_args().write
    began = time.monotonic()
    with tempfile.TemporaryDirectory() as folder, ThreadPoolExecutor(PARTS) as pool:
        programs = [Path(folder) / name for name in ("unit", "whole")]
        for program, options in zip(programs, ([], ["-DWINDOW=8192"])):
            subprocess.run(["cc", "-O3", *options, "-o", str(program), str(SOURCE), "-lm"], check=True)
        rows = simulate(programs, pool)
    text = f"# {HEADER}\n" + "".join(" ".join(map(str, row)) + "\n" for row in rows)
    same = True
    if write:
        RECORD.parent.mkdir(parents=True, exist_ok=True)
        RECORD.write_text(text, encoding="utf-8", newline="\n")
        print("wrote data/ch99/errors.txt")
    else:
        same = RECORD.exists() and RECORD.read_text(encoding="utf-8") == text
        print(f"data/ch99/errors.txt {'agrees' if same else 'DIFFERS'}")
    print(f"{sum(row[9] for row in rows)} blocks, wrong in floating point {sum(row[3] for row in rows)}, "
          f"in integers on whole blocks {sum(row[5] for row in rows)}, in the unit {sum(row[7] for row in rows)}")
    print(f"took {(time.monotonic() - began) / 60:.1f} minutes", file=sys.stderr)
    if not same:
        sys.exit(1)


if __name__ == "__main__":
    main()
