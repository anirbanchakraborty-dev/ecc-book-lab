"""The simulated error rates of chapter 97, "Turbo Decoder Architecture".

Compiles ch97_simulation.c with the C compiler, runs it with fixed seeds and
compares what it prints with the records in data/ch97/. With --write it
replaces the records.

Every value of Eb/N0 is split in 14 independent parts with their own seeds, and
the records hold the sums over the parts. errors.txt counts wrong message bits,
wrong blocks and the sum over the blocks of the squared number of wrong bits
after every iteration. stops.txt counts, for the design of the chapter and two
stopping rules, the blocks by the number of iterations made. ranges.txt holds
the largest metric differences seen in any part. The numbers of the decoders
and of the rules are those of ch97_simulation.c. All records are integers and
are compared exactly.
"""

import argparse
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch97"
SOURCE = Path(__file__).resolve().with_name("ch97_simulation.c")

PARTS = 14
WORKERS = 14

# Blocks in each part, for every value of Eb/N0 in dB.
PLAN = {0.4: 1000, 0.6: 1000, 0.8: 2000, 1.0: 6000, 1.2: 6000, 1.4: 6000}

HEADERS = {
    "errors": "decoder dB iteration wrong-bits wrong-blocks sum-of-squares blocks",
    "stops": "rule dB never-met wrong-blocks made-1 made-2 made-3 made-4 made-5 made-6 made-7 made-8 blocks",
    "ranges": "dB states outputs",
}


def simulate(program, pool):
    """Start every part, then add the parts up in a fixed order."""
    seed, runs = 9700, []
    for dB, blocks in PLAN.items():
        parts = []
        for _ in range(PARTS):
            seed += 1
            command = [program, str(dB), str(blocks), str(seed)]
            parts.append(pool.submit(subprocess.run, command, check=True, capture_output=True, text=True))
        runs.append((dB, blocks * PARTS, parts))

    records = {name: [] for name in HEADERS}
    for dB, blocks, parts in runs:
        errors, stops, ranges = {}, {}, (0, 0)
        for part in parts:
            for line in part.result().stdout.splitlines():
                name, *text = line.split()
                values = tuple(map(int, text))
                if name == "errors":
                    seen = errors.get(values[:2], (0, 0, 0))
                    errors[values[:2]] = tuple(a + b for a, b in zip(seen, values[2:]))
                elif name == "stop":
                    seen = stops.get(values[0], (0,) * 10)
                    stops[values[0]] = tuple(a + b for a, b in zip(seen, values[1:]))
                else:
                    ranges = tuple(map(max, ranges, values))
        records["errors"] += [(d, dB, i, *counts, blocks) for (d, i), counts in errors.items()]
        records["stops"] += [(rule, dB, *counts, blocks) for rule, counts in stops.items()]
        records["ranges"].append((dB, *ranges))
        print(f"{dB} dB done, {blocks} blocks", file=sys.stderr)
    return records


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true", help="replace the records")
    write = parser.parse_args().write
    began, same = time.monotonic(), True
    with tempfile.TemporaryDirectory() as folder, ThreadPoolExecutor(WORKERS) as pool:
        program = str(Path(folder) / "ch97_simulation")
        subprocess.run(["cc", "-O3", "-o", program, str(SOURCE), "-lm"], check=True)
        records = simulate(program, pool)
    for name, rows in records.items():
        text = f"# {HEADERS[name]}\n" + "".join(" ".join(map(str, row)) + "\n" for row in rows)
        path = DATA / f"{name}.txt"
        if write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8", newline="\n")
            print(f"wrote data/ch97/{name}.txt")
        else:
            agree = path.exists() and path.read_text(encoding="utf-8") == text
            same = same and agree
            print(f"data/ch97/{name}.txt {'agrees' if agree else 'DIFFERS'}")
    print(f"took {(time.monotonic() - began) / 60:.1f} minutes", file=sys.stderr)
    if not same:
        sys.exit(1)


if __name__ == "__main__":
    main()
