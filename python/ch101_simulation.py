"""Repeat the random draws and searches of chapter 101 of Error Correction Coding, "LDPC Codes and Tanner Graphs".

    python3 python/ch101_simulation.py           # runs everything and compares it with data/ch101/
    python3 python/ch101_simulation.py --write   # rewrites the records

Four records come out of it. "draws" counts the cycles of length four and the rank of random matrices
from Gallager's construction. "counts" says how often each number of cycles came up. "small" is a
15 x 20 matrix found by swapping columns until no cycle of length four was left, and "large" holds the
three stages of the same search at length 1008. It needs Python 3.10 or later and its standard library
only, uses at most ten processes and takes well under a minute. The seeds are fixed.
"""

import argparse
import random
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from ch101_ldpc_codes_and_tanner_graphs import DATA, block_rows, fours, rank, sixes

LENGTHS = (96, 204, 504, 1008)
DRAWS = 10_000
PARTS = 10
SMALL_SEED, LARGE_SEED = 1, 101

HEADERS = {
    "draws": "n column_weight row_weight draws cycles_of_four squares_of_that_number draws_with_none "
             "draws_of_rank_m-2 smallest_rank",
    "counts": "n cycles_of_four draws",
    "small": "swaps_tried, then the permutations of blocks 2 and 3, n = 20, column weight 3, row weight 4",
    "large": "swaps_tried cycles_of_four cycles_of_six, then the permutations of blocks 2 and 3, n = 1008, "
             "column weight 3, row weight 6",
}


def drawn(rng, n, blocks):
    """The permutations of all blocks. The first block keeps its order."""
    return [list(range(n))] + [rng.sample(range(n), n) for _ in range(blocks - 1)]


def draws(job):
    """One part of the draws for one length."""
    n, part = job
    rng = random.Random(1000 * n + part)
    seen, full, lowest = Counter(), 0, n
    for _ in range(DRAWS // PARTS):
        rows = block_rows(drawn(rng, n, 3), 6)
        seen[fours(rows)] += 1
        r = rank(rows)
        full += r == n // 2 - 2
        lowest = min(lowest, r)
    return n, seen, full, lowest


def through(checks, members, bit):
    """Cycles of length four and of length six through one bit node, each counted twice."""
    four = six = 0
    for a in checks[bit]:
        for x in members[a]:
            if x == bit:
                continue
            for b in checks[x]:
                if b == a:
                    continue
                four += bit in members[b]
                for y in members[b]:
                    if y in (bit, x):
                        continue
                    six += sum(c not in (a, b) and bit in members[c] for c in checks[y])
    return four, six


def search(seed, n, row_weight, goals):
    """Swap two columns inside a block and keep the swap when the cycles do not increase.

    The goals are taken in turn: 0 removes the cycles of length four, and 1 those of length six as well.
    One line is kept for the random start and one for each goal.
    """
    rng = random.Random(seed)
    orders = drawn(rng, n, 3)
    rows = n // row_weight

    def graph():
        members = [set(c) for c in block_rows(orders, row_weight)]
        return members, [[b * rows + orders[b][j] // row_weight for b in range(3)] for j in range(n)]

    def state():
        found = block_rows(orders, row_weight)
        return [tried, fours(found), sixes(found), *orders[1], *orders[2]]

    tried = 0
    lines = [state()]
    members, checks = graph()
    for goal in goals:
        while True:
            bad = [j for j in range(n) if any(through(checks, members, j)[:goal + 1])]
            if not bad:
                break
            for i in bad:
                before_i = through(checks, members, i)[:goal + 1]
                if not any(before_i):
                    continue
                j, b = rng.randrange(n), rng.randrange(1, 3)
                r, s = orders[b][i] // row_weight + b * rows, orders[b][j] // row_weight + b * rows
                if r == s:
                    continue
                tried += 1
                before = [x + y for x, y in zip(before_i, through(checks, members, j))]

                def swap(p, q):
                    members[p].discard(i)
                    members[q].discard(j)
                    members[p].add(j)
                    members[q].add(i)
                    checks[i][b], checks[j][b] = q, p
                    orders[b][i], orders[b][j] = orders[b][j], orders[b][i]

                swap(r, s)
                after = [x + y for x, y in zip(through(checks, members, i), through(checks, members, j))]
                if after[:goal + 1] > before[:goal + 1]:
                    members[r].discard(j)
                    members[s].discard(i)
                    members[r].add(i)
                    members[s].add(j)
                    checks[i][b], checks[j][b] = r, s
                    orders[b][i], orders[b][j] = orders[b][j], orders[b][i]
        lines.append(state())
    return lines


def records():
    rows = {name: [] for name in HEADERS}
    with ProcessPoolExecutor(10) as pool:
        small = pool.submit(search, SMALL_SEED, 20, 4, (0,))
        large = pool.submit(search, LARGE_SEED, 1008, 6, (0, 1))
        parts = list(pool.map(draws, [(n, part) for n in LENGTHS for part in range(PARTS)]))
        rows["small"] = [[line[0], *line[3:]] for line in small.result()[1:]]
        rows["large"] = large.result()
    for n in LENGTHS:
        seen = sum((part[1] for part in parts if part[0] == n), Counter())
        rows["draws"].append((n, 3, 6, DRAWS, sum(v * c for v, c in seen.items()),
                              sum(v * v * c for v, c in seen.items()), seen[0],
                              sum(part[2] for part in parts if part[0] == n),
                              min(part[3] for part in parts if part[0] == n)))
        rows["counts"] += [(n, v, seen[v]) for v in sorted(seen)]
    return {name: f"# {HEADERS[name]}\n" + "".join(" ".join(map(str, row)) + "\n" for row in rows[name])
            for name in HEADERS}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", maxsplit=1)[0])
    parser.add_argument("--write", action="store_true", help="rewrite the records instead of comparing")
    options = parser.parse_args()
    same = True
    for name, text in records().items():
        path = Path(DATA) / f"{name}.txt"
        if options.write:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8", newline="\n")
            print(f"wrote {name}: {text.count(chr(10)) - 1} lines")
        else:
            equal = path.exists() and path.read_text(encoding="utf-8") == text
            print(f"{name}: {text.count(chr(10)) - 1} lines, {'as recorded' if equal else 'DIFFERS'}")
            same &= equal
    print(f"{len(LENGTHS) * DRAWS} matrices drawn, two searches run.")
    sys.exit(0 if same else 1)


if __name__ == "__main__":
    main()
