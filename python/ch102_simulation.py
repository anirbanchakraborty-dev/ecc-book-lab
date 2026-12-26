"""Draw the second matrix of chapter 102 of Error Correction Coding and run its hard-decision decoders.

    python3 python/ch102_simulation.py            # compares the new counts with data/ch102/
    python3 python/ch102_simulation.py --write    # replaces data/ch102/

The first matrix is the (3, 6) matrix of length 1008 in data/ch101/large.txt. The second is a (5, 10)
matrix of length 1000 without cycles of length 4, drawn here. ch102_simulation.c sends words over the
erasure channel to the peeling decoder and to a solver of the check equations, and over the binary
symmetric channel to five decoders that all see the same errors. Every batch has a seed of its own, so
the counts do not depend on the machine or on the number of threads. It needs Python 3.10 or later and
a C compiler. With ten threads the run takes about two minutes.
"""

import argparse
import random
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from ch101_ldpc_codes_and_tanner_graphs import block_rows, record as record101, recorded
from ch102_erasure_decoding_and_bit_flipping import DATA, schedule

SOURCE = Path(__file__).with_suffix(".c")
BATCHES, WORDS, LIMIT = 4, 50000, 50
ERASURES = (36, 38, 40, 42, 44, 46, 48)                                   # percent
NOISE = {3: (10, 15, 20, 25, 30, 35), 5: (20, 25, 30, 35, 40)}            # wrong bits in a thousand
HEADERS = {
    "matrix": "swaps_tried, then the permutations of blocks 2 to 5, n = 1000, column weight 5, row weight 10",
    "erasure": "percent_erased words peeling_left_words equations_left_words peeling_bits peeling_squares "
               "equations_bits equations_squares, the (3, 6) matrix of length 1008",
    "noise": "column_weight wrong_per_1000 words, then for decoders F, M, S, A, B each: wrong_words undetected "
             "wrong_bits squares rounds stopped",
    "joint": "column_weight wrong_per_1000, then 32 counts, entry F + 2M + 4S + 8A + 16B the words only those end wrong",
}


def matrix_without_fours(seed, n, blocks, row_weight):
    """Gallager's blocks. A column that would meet another one twice is swapped with a random one."""
    rng = random.Random(seed)
    met = [set() for _ in range(n)]
    orders, swaps = [list(range(n))], 0
    for b in range(blocks):
        cols = list(range(n))
        if b:
            rng.shuffle(cols)

        def clashes(p):
            first = p // row_weight * row_weight
            return sum(cols[q] in met[cols[p]] for q in range(first, first + row_weight))

        p = clean = 0
        while clean < n:
            before = clashes(p)
            if not before:
                clean, p = clean + 1, (p + 1) % n
                continue
            q = rng.randrange(n)
            before += clashes(q)
            cols[p], cols[q] = cols[q], cols[p]
            if clashes(p) + clashes(q) > before:
                cols[p], cols[q] = cols[q], cols[p]
            swaps, clean = swaps + 1, 0
        for first in range(0, n, row_weight):
            row = cols[first:first + row_weight]
            for c in row:
                met[c].update(x for x in row if x != c)
        if b:
            order = [0] * n
            for place, c in enumerate(cols):
                order[c] = place
            orders.append(order)
    return swaps, orders


def jobs(files):
    seed = 1020000
    for e in ERASURES:
        for _ in range(BATCHES):
            seed += 1
            yield ("erasure", e), [files[3], "erasure", e / 100, WORDS, seed]
    for wc, rates in NOISE.items():
        for p in rates:
            for _ in range(BATCHES):
                seed += 1
                yield ("noise", wc, p), [files[wc], "noise", p / 1000, WORDS, seed, LIMIT,
                                         *schedule(p / 1000, wc, 2 * wc, LIMIT)[0]]


def simulate():
    swaps, orders = matrix_without_fours(102, 1000, 5, 10)
    out = {"matrix": [[swaps] + [v for order in orders[1:] for v in order]], "erasure": [], "noise": [], "joint": []}
    matrices = {3: recorded(record101("large")[2], 1008, 6), 5: block_rows(orders, 10)}
    with tempfile.TemporaryDirectory() as folder:
        program = str(Path(folder) / "decoders")
        subprocess.run(["cc", "-O3", "-o", program, str(SOURCE)], check=True)
        files = {}
        for wc, rows in matrices.items():
            files[wc] = str(Path(folder) / f"matrix{wc}.txt")
            lines = [f"{len(rows) * 2} {len(rows)} {wc} {2 * wc}"] + [" ".join(map(str, row)) for row in rows]
            Path(files[wc]).write_text("\n".join(lines) + "\n", encoding="utf-8")

        def run(job):
            text = subprocess.run([program] + [str(a) for a in job[1]], check=True, capture_output=True, text=True).stdout
            return job[0], [int(v) for v in text.split()]

        sums = {}
        with ThreadPoolExecutor(10) as pool:
            for name, counts in pool.map(run, jobs(files)):
                sums[name] = [a + b for a, b in zip(sums[name], counts)] if name in sums else counts
    for name, counts in sums.items():
        if name[0] == "erasure":
            out["erasure"].append([name[1]] + counts)
        else:
            out["noise"].append([*name[1:], BATCHES * WORDS] + counts[:30])
            out["joint"].append([*name[1:]] + counts[30:])
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", maxsplit=1)[0])
    parser.add_argument("--write", action="store_true", help="replace the records in data/ch102/")
    options = parser.parse_args()
    start = time.time()
    different = False
    out = simulate()
    for name, rows in out.items():
        text = "\n".join([f"# {HEADERS[name]}"] + [" ".join(map(str, row)) for row in rows]) + "\n"
        path = DATA / f"{name}.txt"
        if options.write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8", newline="\n")
            print(f"wrote {name}.txt")
        else:
            same = path.is_file() and path.read_text(encoding="utf-8") == text
            different |= not same
            print(f"{name}.txt: {'equal to the record' if same else 'DIFFERENT from the record'}")
    print(f"words sent over the erasure channel: {sum(row[1] for row in out['erasure'])}")
    print(f"words sent over the binary symmetric channel: {sum(row[2] for row in out['noise'])}")
    print(f"{time.time() - start:.0f} s", file=sys.stderr)
    sys.exit(1 if different else 0)


if __name__ == "__main__":
    main()
