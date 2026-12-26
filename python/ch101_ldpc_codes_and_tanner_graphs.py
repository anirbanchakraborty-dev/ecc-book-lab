"""Reproduce the numbers in chapter 101 of Error Correction Coding, "LDPC Codes and Tanner Graphs".

It prints every number beside the one the chapter states and exits with an error at the first
difference. The matrices found by a search and the counts of the random draws are read from the records
in data/ch101/, which ch101_simulation.py repeats. It needs Python 3.10 or later and its standard
library only.

A matrix is a list of rows, and a row is the sorted list of the columns that hold a one, counted from 0.
"""

from itertools import combinations, combinations_with_replacement
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import head, show

DATA = Path(__file__).resolve().parent.parent / "data" / "ch101"


def block_rows(orders, row_weight):
    """Gallager's matrix. Column j of block b is column orders[b][j] of the first block."""
    n = len(orders[0])
    rows = []
    for order in orders:
        block = [[] for _ in range(n // row_weight)]
        for j, place in enumerate(order):
            block[place // row_weight].append(j)
        rows += block
    return rows


def columns(rows, n):
    out = [[] for _ in range(n)]
    for i, row in enumerate(rows):
        for j in row:
            out[j].append(i)
    return out


def masks(rows):
    return [sum(1 << j for j in row) for row in rows]


def echelon(rows):
    """The reduced echelon form, as rows of integers, with zero rows left out."""
    kept = {}
    for v in masks(rows):
        for p, w in kept.items():
            if v >> p & 1:
                v ^= w
        if v:
            p = (v & -v).bit_length() - 1
            for q, w in kept.items():
                if w >> p & 1:
                    kept[q] = w ^ v
            kept[p] = v
    return [kept[p] for p in sorted(kept)]


def rank(rows):
    basis = {}
    for v in masks(rows):
        while v:
            p = v.bit_length()
            if p not in basis:
                basis[p] = v
                break
            v ^= basis[p]
    return len(basis)


def overlaps(rows):
    """How many rows each pair of columns shares, for the pairs that share any."""
    out = {}
    for row in rows:
        for pair in combinations(row, 2):
            out[pair] = out.get(pair, 0) + 1
    return out


def fours(rows):
    return sum(v * (v - 1) // 2 for v in overlaps(rows).values())


def sixes(rows):
    """Cycles of length six: three columns and three different rows, each row through two of the columns."""
    shared = {}
    for i, row in enumerate(rows):
        for pair in combinations(row, 2):
            shared.setdefault(pair, []).append(i)
    near = {}
    for a, b in shared:
        near.setdefault(a, set()).add(b)
    total = 0
    for (a, b), first in shared.items():
        for c in near.get(a, set()) & near.get(b, set()):
            total += sum(x != y and x != z and y != z for x in first for y in shared[a, c] for z in shared[b, c])
    return total


def girth(rows, n):
    """The length of the shortest cycle, 0 for a graph that has none. Checks are the nodes n, n + 1, ..."""
    near = columns(rows, n)
    near = [[n + i for i in col] for col in near] + rows
    shortest = 0
    for start in range(n):
        level, parent, queue = {start: 0}, {start: -1}, [start]
        for a in queue:
            for b in near[a]:
                if b not in level:
                    level[b], parent[b] = level[a] + 1, a
                    queue.append(b)
                elif b != parent[a]:
                    length = level[a] + level[b] + 1
                    shortest = min(shortest or length, length)
    return shortest


def words(rows, n):
    """All code words of a short code, as integers with bit j for column j."""
    reduced = echelon(rows)
    pivots = [(v & -v).bit_length() - 1 for v in reduced]
    out = [0]
    for j in range(n):
        if j not in pivots:
            word = 1 << j | sum(1 << p for p, v in zip(pivots, reduced) if v >> j & 1)
            out += [word ^ w for w in out]
    return out


def distance(rows, n):
    """The minimum distance, 0 for a code that holds the zero word alone."""
    return min((w.bit_count() for w in words(rows, n) if w), default=0)


def tree_bound(w, g):
    """Tanner's bound for column weights of at least w >= 2 and girth g."""
    if g % 4 == 2:
        return 1 + sum(w * (w - 1) ** s for s in range((g - 2) // 4))
    return 2 * sum((w - 1) ** s for s in range(g // 4))


SMALL = [[0, 1, 2], [0, 3, 4], [1, 3, 5], [2, 4, 5]]           # one column for every pair of four checks
HAMMING = [[0, 2, 3, 4], [0, 1, 3, 5], [1, 2, 3, 6]]
FANO = [sorted((i, (i + 1) % 7, (i + 3) % 7)) for i in range(7)]


def pairs_and_matchings():
    """Columns are the 15 pairs of six things, rows the 15 ways to split the six into three pairs."""
    pairs = list(combinations(range(6), 2))
    return [list(t) for t in combinations(range(15), 3) if len({x for p in t for x in pairs[p]}) == 6]


def record(name):
    lines = (DATA / f"{name}.txt").read_text(encoding="utf-8").splitlines()
    return [[int(v) for v in line.split()] for line in lines if not line.startswith("#")]


def recorded(line, n, row_weight):
    """The matrix whose two last permutations end a line of a record."""
    return block_rows([list(range(n)), line[-2 * n:-n], line[-n:]], row_weight)


def matrix20():
    return recorded(record("small")[0], 20, 4)


def listed(values):
    return " ".join(str(v) for v in values)


def binary(words_, n):
    return " ".join("".join(str(w >> j & 1) for j in range(n)) for w in words_)


def weights(sets):
    """Number of nodes of each degree, as degree:number."""
    sizes = [len(s) for s in sets]
    return listed(f"{v}:{sizes.count(v)}" for v in sorted(set(sizes)))


def opening():
    head("Four checks on six bits")
    show("ones by rows, by columns", f"{sum(map(len, SMALL))}, {sum(map(len, columns(SMALL, 6)))}", "12, 12")
    show("rank, code words", f"{rank(SMALL)}, {len(words(SMALL, 6))}", "3, 8")
    show("code words", binary(sorted(words(SMALL, 6), key=lambda w: binary([w], 6)), 6),
         "000000 000111 011001 011110 101010 101101 110011 110100")
    show("design rate, true rate", f"{1 - 4 / 6:.4f}, {1 - 3 / 6:.4f}", "0.3333, 0.5000")
    show("cycles of length 4 and 6, girth, distance", f"{fours(SMALL)} {sixes(SMALL)} {girth(SMALL, 6)} {distance(SMALL, 6)}",
         "0 4 6 3")


def construction():
    head("Gallager's construction, n = 20")
    line, rows = record("small")[0], matrix20()
    show("permutation of block 2", listed(line[1:21]), "13 0 8 16 3 5 12 19 6 14 18 10 4 1 17 9 2 7 15 11")
    show("permutation of block 3", listed(line[21:]), "4 16 14 1 8 17 3 7 0 13 19 9 11 5 12 2 15 6 10 18")
    show("row 6 holds columns", listed(rows[5]), "1 4 13 16")
    show("swaps tried", str(line[0]), "148")
    show("rows, ones, row weights, column weights",
         f"{len(rows)}, {sum(map(len, rows))}, {weights(rows)}, {weights(columns(rows, 20))}", "15, 60, 4:15, 3:20")
    show("rank, design rate, true rate", f"{rank(rows)}, {1 - 15 / 20:.2f}, {1 - rank(rows) / 20:.2f}", "13, 0.25, 0.35")
    show("cycles of length 4 and 6, girth, distance", f"{fours(rows)} {sixes(rows)} {girth(rows, 20)} {distance(rows, 20)}",
         "0 44 6 4")
    draws = record("draws")
    show("random (3, 6) draws whose rank is m - 2", listed(f"{d[7]}/{d[3]}" for d in draws),
         "10000/10000 10000/10000 10000/10000 10000/10000")
    show("mean number of equal column pairs at n = 1008", f"{1008 * 5 / 2 * (5 / 1007) ** 2:.3f}", "0.062")


def supports(reduced, n):
    return [[j for j in range(n) if v >> j & 1] for v in reduced]


def sparse():
    head("One code, two matrices")
    rows = matrix20()
    other = supports(echelon(rows), 20)
    show("n = 20: rows, ones, cycles of length 4", f"{len(other)}, {sum(map(len, other))}, {fours(other)}", "13, 50, 53")
    show("both matrices give the same words", str(sorted(words(rows, 20)) == sorted(words(other, 20))), "True")
    rows = recorded(record("large")[2], 1008, 6)
    other = supports(echelon(rows), 1008)
    ones = sum(map(len, other))
    show("n = 1008: rows, ones", f"{len(rows)}, {sum(map(len, rows))}", "504, 3024")
    show("n = 1008, reduced: rows, ones, ratio", f"{len(other)}, {ones}, {ones / 3024:.1f}", "502, 70034, 23.2")
    show("share of ones", f"{100 * 3024 / (504 * 1008):.1f}% {100 * ones / (502 * 1008):.1f}%", "0.6% 13.8%")
    show("half of the places of 504 x 1008", str(504 * 1008 // 2), "254016")
    widest = max(map(len, other))
    show("XOR gates and levels, sparse", f"{sum(len(r) - 1 for r in rows)}, {(6 - 1).bit_length()}", "2520, 3")
    show("XOR gates, widest row, levels, reduced", f"{sum(len(r) - 1 for r in other)}, {widest}, {(widest - 1).bit_length()}",
         "69532, 290, 9")
    show("wires for six-bit messages both ways", str(3024 * 2 * 6), "36288")


def fractions(counts):
    """Edges, edge fractions and the mean degree recovered from them, for {degree: number of nodes}."""
    edges = sum(d * c for d, c in counts.items())
    share = {d: d * c / edges for d, c in counts.items()}
    return edges, share, 1 / sum(v / d for d, v in share.items())


def degrees():
    head("Degree distributions")
    show("the (7,4) matrix: columns, rows", f"{weights(columns(HAMMING, 7))}, {weights(HAMMING)}", "1:3 2:3 3:1, 4:3")
    edges, share, mean = fractions({1: 3, 2: 3, 3: 1})
    show("edges, edge fractions, mean", f"{edges}, {listed(f'{v:.2f}' for v in share.values())}, {mean:.4f}",
         "12, 0.25 0.50 0.25, 1.7143")
    show("sum of fraction over degree, rate", f"{1 / mean:.4f}, {1 - mean / 4:.4f}", "0.5833, 0.5714")
    show("cycles of length 4 and 6, girth, distance",
         f"{fours(HAMMING)} {sixes(HAMMING)} {girth(HAMMING, 7)} {distance(HAMMING, 7)}", "3 4 4 3")
    edges, share, mean = fractions({2: 500, 3: 300, 8: 200})
    show("500, 300, 200 bits of degree 2, 3, 8", f"{edges}, {listed(f'{v:.4f}' for v in share.values())}, {mean:.2f}",
         "3500, 0.2857 0.2571 0.4571, 3.50")
    show("checks of degree 7, rate", f"{edges // 7}, {1 - mean / 7:.2f}", "500, 0.50")


def cycles():
    head("Short cycles")
    draws = record("draws")
    show("lengths", listed(d[0] for d in draws), "96 204 504 1008")
    show("mean by the theorem", listed(f"{37.5 * d[0] / (d[0] - 1):.2f}" for d in draws), "37.89 37.68 37.57 37.54")
    show("mean of the draws", listed(f"{d[4] / d[3]:.2f}" for d in draws), "37.86 37.63 37.56 37.40")
    errors = [((d[5] / d[3] - (d[4] / d[3]) ** 2) / d[3]) ** 0.5 for d in draws]
    show("standard error", listed(f"{e:.2f}" for e in errors), "0.06 0.06 0.06 0.06")
    show("difference in standard errors",
         listed(f"{(d[4] / d[3] - 37.5 * d[0] / (d[0] - 1)) / e:.1f}" for d, e in zip(draws, errors)), "-0.6 -0.9 -0.2 -2.2")
    show("draws without a cycle of length 4", listed(d[6] for d in draws), "0 0 0 0")
    counts = record("counts")
    show("fewest and most in one draw", f"{min(c[1] for c in counts)}, {max(c[1] for c in counts)}", "15, 65")
    for line, stated in zip(record("large"), ("0: 35 122 4 2", "68: 0 129 6 4", "404: 0 0 8 6")):
        rows = recorded(line, 1008, 6)
        g = girth(rows, 1008)
        show("n = 1008, swaps tried: cycles of 4 and 6, girth, bound",
             f"{line[0]}: {fours(rows)} {sixes(rows)} {g} {tree_bound(3, g)}", stated)
        show("rank at this stage", str(rank(rows)), "502")


def bounds():
    head("The bound on the distance")
    for name, rows, n, w, stated in (
            ("four checks", SMALL, 6, 2, "6 4 2 3 3 6 3 3"),
            ("seven lines", FANO, 7, 3, "7 7 3 4 3 6 4 4"),
            ("n = 20", matrix20(), 20, 3, "20 15 3 13 7 6 4 4"),
            ("pairs and matchings", pairs_and_matchings(), 15, 3, "15 15 3 10 5 8 6 6")):
        r, g = rank(rows), girth(rows, n)
        show(f"{name}: n, m, column weight, rank, k, girth, bound, distance",
             listed((n, len(rows), w, r, n - r, g, tree_bound(w, g), distance(rows, n))), stated)
    show("bound for column weight 3, girth 6 to 14", listed(tree_bound(3, g) for g in range(6, 15, 2)), "4 6 10 14 22")
    chosen = [c for r in (2, 3, 4) for c in combinations(range(4), r)]
    seen, broken, equal = {}, 0, 0
    for cols in combinations_with_replacement(chosen, 5):
        rows = [[j for j in range(5) if i in cols[j]] for i in range(4)]
        g, d = girth(rows, 5), distance(rows, 5)
        seen[g] = seen.get(g, 0) + 1
        broken += d < tree_bound(2, g)
        equal += d == tree_bound(2, g)
    show("4 x 5 matrices with columns of weight 2 to 4", str(sum(seen.values())), "3003")
    show("girth 4, girth 6, broken, met with equality", f"{seen[4]} {seen[6]} {broken} {equal}", "2997 6 0 2547")


def tree_sizes(w, r, levels):
    """Bit nodes at distance 0, 2, 4, ... from a bit node of a regular tree."""
    return [1] + [w * (r - 1) * ((w - 1) * (r - 1)) ** s for s in range(levels)]


def examples():
    head("Worked examples and exercises")
    show("bits in the tree, weights 3 and 6", listed(tree_sizes(3, 6, 3)), "1 15 150 1500")
    show("running total", listed(sum(tree_sizes(3, 6, s)) for s in range(4)), "1 16 166 1666")
    alone, shared = (2 * 0.1 * 0.9) ** 2, 0.1 * 0.9 ** 2 + 0.9 * 0.1 ** 2
    show("two checks misled, apart and with a shared bit", f"{alone:.4f} {shared:.4f} {shared / alone:.1f}", "0.0324 0.0900 2.8")
    line = record("small")[0]
    orders = [list(range(20)), line[1:21], line[21:]]
    orders[2][0], orders[2][1] = orders[2][1], orders[2][0]
    rows = block_rows(orders, 4)
    twice = [(pair, [i + 1 for i, row in enumerate(rows) if set(pair) <= set(row)])
             for pair, v in sorted(overlaps(rows).items()) if v > 1]
    show("columns 0 and 1 swapped in block 3: rows 12 and 15", f"{listed(rows[11])}, {listed(rows[14])}",
         "1 7 13 17, 0 5 10 19")
    show("pairs of columns that share two rows", "; ".join(f"{listed(p)} in {listed(r)}" for p, r in twice), "1 13 in 6 12")
    five = [[j for j, pair in enumerate(combinations(range(5), 2)) if i in pair] for i in range(5)]
    show("five checks: ones, rank, girth, distance",
         f"{sum(map(len, five))} {rank(five)} {girth(five, 10)} {distance(five, 10)}", "20 4 6 3")
    chain = [[0, 1], [1, 2], [2, 3]]
    show("a chain of three checks: girth, distance", f"{girth(chain, 4)} {distance(chain, 4)}", "0 4")
    show("edge fractions 0.3, 0.3, 0.4 on 2, 3, 10: mean, rate with checks of 8",
         f"{1 / (0.15 + 0.1 + 0.04):.4f}, {1 - 1 / 0.29 / 8:.4f}", "3.4483, 0.5690")
    show("bit nodes of degree 2, 3, 10", listed(f"{v / 0.29:.4f}" for v in (0.15, 0.1, 0.04)), "0.5172 0.3448 0.1379")
    show("mean of the cycles of length 4 for weights 4 and 8", f"{6 * 49 / 2:.1f}", "147.0")
    show("n = 2040, weights 3 and 6: edges, gates", f"{2040 * 3}, {1020 * 5}", "6120, 5100")
    show("n = 2040, weights 4 and 8: edges, gates, bound", f"{2040 * 4}, {1020 * 7}, {tree_bound(4, 6)}", "8160, 7140, 5")


def main():
    opening()
    construction()
    sparse()
    degrees()
    cycles()
    bounds()
    examples()
    print("All chapter 101 numbers reproduced.")


if __name__ == "__main__":
    main()
