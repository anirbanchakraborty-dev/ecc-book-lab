"""The simulated error rates and the light codewords of chapter 98, "Case Study: Turbo in 3G and 4G".

Compiles ch98_simulation.c with the C compiler, runs it with fixed seeds and
compares what it prints with the records in data/ch98/. With --write it
replaces the records.

errors.txt counts, for every code, length and value of Eb/N0, the wrong message
bits, the wrong blocks and the wrong blocks with at most ten wrong bits, summed
over 14 independent parts with their own seeds. Codes 0 and 1, the interleavers
of UMTS and LTE behind the same encoders, share the seeds and so the messages
and the noise. weights.txt holds the smallest codeword weights that the searches
of the chapter find, the number of messages that reach them and the first such
message. The numbers of the codes are those of ch98_simulation.c. All records
are integers and are compared exactly.
"""

import argparse
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch98"
SOURCE = Path(__file__).resolve().with_name("ch98_simulation.c")

PARTS = 14
WORKERS = 14

# Codes, block length and the batches of eight blocks in each part for every value of Eb/N0 in dB.
PLAN = [
    ((0, 1), 40, {1.0: 5000, 2.0: 10000, 3.0: 40000, 4.0: 40000}),
    ((0, 1), 1024, {0.4: 1000, 0.6: 1000, 0.8: 3000, 1.0: 15000, 1.2: 15000, 1.4: 15000}),
    ((0, 1), 5056, {0.2: 500, 0.3: 500, 0.4: 500, 0.5: 1000, 0.6: 2000, 0.7: 4000, 0.8: 4000, 0.9: 4000}),
    ((1,), 1792, {0.4: 500, 0.6: 1000, 0.8: 3000, 1.0: 6000}),
    ((2,), 1784, {0.4: 500, 0.6: 1000, 0.8: 3000, 1.0: 6000}),
    ((1,), 6144, {0.2: 300, 0.3: 300, 0.4: 300, 0.5: 600, 0.6: 1500}),
    ((3,), 8920, {-0.3: 200, -0.2: 200, -0.1: 200, 0.0: 500, 0.1: 2000}),
]

SEARCHES = [(code, k, kind, size) for k, kinds in (
    (40, (("ones", 1), ("ones", 2), ("ones", 3), ("ones", 4))),
    (1024, (("ones", 1), ("ones", 2), ("ones", 3), ("pairs", 10))),
    (5056, (("ones", 1), ("ones", 2), ("pairs", 10))),
) for kind, size in kinds for code in (0, 1)]

HEADERS = {
    "errors": "code k dB wrong-bits wrong-blocks light-blocks blocks",
    "weights": "code k search weight messages place place place place",
}


def run(*command):
    return subprocess.run(list(map(str, command)), check=True, capture_output=True, text=True).stdout.split()


def simulate(program, pool):
    """Start every part, then add the parts up in a fixed order."""
    seed, runs = 9800, []
    for codes, k, points in PLAN:
        for dB, batches in points.items():
            for code in codes:
                parts = [pool.submit(run, program, "errors", code, k, dB, batches, seed + i) for i in range(PARTS)]
                runs.append((code, k, dB, parts))
            seed += PARTS
    searches = [(code, k, kind, size, pool.submit(run, program, kind, code, k, size)) for code, k, kind, size in SEARCHES]

    records = {"errors": [], "weights": []}
    for code, k, dB, parts in runs:
        sums = [sum(column) for column in zip(*(map(int, part.result()) for part in parts))]
        records["errors"].append((code, k, dB, *sums))
        print(f"code {code}, length {k}, {dB} dB: {sums[1]} of {sums[3]} blocks wrong", file=sys.stderr)
    for code, k, kind, size, job in searches:
        weight, many, *places = job.result()
        # A search over all messages of n ones is written as n, the search over two pairs as 22.
        places += ["-1"] * (4 - len(places))
        records["weights"].append((code, k, size if kind == "ones" else 22, weight, many, *places))
    return records


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true", help="replace the records")
    write = parser.parse_args().write
    began, same = time.monotonic(), True
    with tempfile.TemporaryDirectory() as folder, ThreadPoolExecutor(WORKERS) as pool:
        program = str(Path(folder) / "ch98_simulation")
        subprocess.run(["cc", "-O3", "-o", program, str(SOURCE), "-lm"], check=True)
        records = simulate(program, pool)
    for name, rows in records.items():
        text = f"# {HEADERS[name]}\n" + "".join(" ".join(map(str, row)) + "\n" for row in rows)
        path = DATA / f"{name}.txt"
        if write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8", newline="\n")
            print(f"wrote data/ch98/{name}.txt")
        else:
            agree = path.exists() and path.read_text(encoding="utf-8") == text
            same = same and agree
            print(f"data/ch98/{name}.txt {'agrees' if agree else 'DIFFERS'}")
    total = sum(row[6] for row in records["errors"])
    print(f"{total} blocks decoded in all, {sum(row[4] for row in records['errors'])} of them wrong")
    print(f"took {(time.monotonic() - began) / 60:.1f} minutes", file=sys.stderr)
    if not same:
        sys.exit(1)


if __name__ == "__main__":
    main()
