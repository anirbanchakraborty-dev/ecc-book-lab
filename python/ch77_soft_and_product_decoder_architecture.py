"""Recompute the numbers of chapter 77 of Error Correction Coding, "Soft and
Product Decoder Architecture".

    python3 python/ch77_soft_and_product_decoder_architecture.py

The numbers of the tables and of the main examples are computed again and printed
beside the values in the text. The program stops with exit code 1 at the first one that differs. The
simulated counts are read from data/ch77/simulation.txt, which ch77_simulation.py
writes and checks, the gate counts from data/ch77/soft_gates.json, which
synth/synth_soft.py writes and checks, and the totals of the bench from
data/ch77/bench.json, which tb/soft/run_soft.py writes and checks.

The syndrome of a word of the Hamming (7, 4) code is the XOR of the positions,
counted from 1, that hold a 1. Reliabilities are whole numbers of tenths.
"""

import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data", "ch77")
LEVELS = [9, 1, -10, 8, -2, -9, -10]


def show(label, value, stated):
    ok = str(value) == str(stated)
    print(f"{label}: {value} (chapter: {stated}) {'ok' if ok else 'DIFFERS'}")
    if not ok:
        sys.exit(1)


def bits(value, width):
    return "".join(str(value >> k & 1) for k in range(width - 1, -1, -1))


def log2_up(value):
    k = 0
    while 2 ** k < value:
        k += 1
    return k


def syndrome(word):
    total = 0
    for i, b in enumerate(word, 1):
        if b:
            total ^= i
    return total


def small_case():
    hard = [1 if x < 0 else 0 for x in LEVELS]
    rel = [abs(x) for x in LEVELS]
    show("hard decision", "".join(map(str, hard)), "0010111")
    stated = ["9@1", "1@2 9@1", "1@2 9@1", "1@2 8@4", "1@2 2@5", "1@2 2@5", "1@2 2@5"]
    partial = ["0", "0", "3", "3", "6", "0", "7"]
    cells = []
    running = 0
    for i, r in enumerate(rel, 1):
        place = 0
        while place < len(cells) and cells[place][0] <= r:
            place += 1
        cells.insert(place, (r, i))
        cells = cells[:2]
        running ^= i if hard[i - 1] else 0
        show(f"clock {i}, cells", " ".join(f"{a}@{b}" for a, b in cells), stated[i - 1])
        show(f"clock {i}, syndrome", running, partial[i - 1])
    places = [b for _, b in cells]
    found = []
    for k, line in enumerate(["00 7 7 10", "01 5 5 3", "11 0 0 3", "10 2 2 3"]):
        pattern = k ^ (k >> 1)
        word = list(hard)
        for j, p in enumerate(places):
            word[p - 1] ^= pattern >> j & 1
        s = syndrome(word)
        fixed = list(word)
        if s:
            fixed[s - 1] ^= 1
        cost = sum(r for r, a, b in zip(rel, fixed, hard) if a != b)
        found.append((cost, "".join(map(str, fixed))))
        show(f"trial {k + 1}, pattern, syndrome, corrected place, discrepancy", f"{bits(pattern, 2)} {s} {s} {cost}", line)
    show("candidates", " ".join(w for _, w in found), "0010110 0110011 0110011 0110011")
    show("clocks, 7 to receive and 4 to test", 7 + 4, 11)


def layer(network, n):
    level = [0] * n
    for a, b in network:
        level[a] = level[b] = max(level[a], level[b]) + 1
    return max(level)


def tournament(n, p):
    network = []
    for first in range(p):
        alive = list(range(first, n))
        while len(alive) > 1:
            following = []
            for k in range(0, len(alive) - 1, 2):
                network.append((alive[k], alive[k + 1]))
                following.append(alive[k])
            if len(alive) % 2:
                following.append(alive[-1])
            alive = following
    return network


def batcher_merge(lines):
    if len(lines) == 2:
        return [(lines[0], lines[1])]
    half = batcher_merge(lines[0::2]) + batcher_merge(lines[1::2])
    return half + [(lines[k], lines[k + 1]) for k in range(1, len(lines) - 1, 2)]


def batcher(lines):
    if len(lines) == 1:
        return []
    middle = len(lines) // 2
    return batcher(lines[:middle]) + batcher(lines[middle:]) + batcher_merge(lines)


def prune(network, p):
    needed = set(range(p))
    kept = []
    for a, b in reversed(network):
        if a in needed or b in needed:
            needed |= {a, b}
            kept.append((a, b))
    return kept[::-1]


def selects(network, n, p):
    """All vectors of zeros and ones: the first p lines hold the p smallest."""
    everything = (1 << (1 << n)) - 1
    lines = []
    for k in range(n):
        block = 1 << k
        pattern = ((1 << block) - 1) << block
        size = 2 * block
        while size < 1 << n:
            pattern |= pattern << size
            size *= 2
        lines.append(pattern)
    ones = [everything] + [0] * p     # ones[z]: vectors with exactly z zeros so far, the last one saturates
    for x in lines:
        zero = everything ^ x
        fresh = [ones[0] & x]
        for z in range(1, p):
            fresh.append((ones[z] & x) | (ones[z - 1] & zero))
        fresh.append(ones[p] | (ones[p - 1] & zero))
        ones = fresh
    for a, b in network:
        lines[a], lines[b] = lines[a] & lines[b], lines[a] | lines[b]
    for j in range(p):
        few = 0                       # at most j zeros
        for z in range(j + 1):
            few |= ones[z]
        if lines[j] != few:
            return False
    return True


def networks():
    small = tournament(7, 2)
    show("n = 7, p = 2, comparators and levels", f"{len(small)} {layer(small, 7)}", "11 6")
    for n, stated in [(8, "22 12 19 6 18 6"), (16, "54 16 63 10 50 10"),
                      (32, "118 20 191 15 136 15"), (64, "246 24 543 21 368 21")]:
        first = tournament(n, 4)
        full = batcher(list(range(n)))
        cut = prune(full, 4)
        formula = sum(n - j for j in range(1, 5))
        if formula != len(first):
            sys.exit("the comparator formula fails")
        show(f"n = {n}, p = 4, tournament, sorting network, its pruned form",
             f"{len(first)} {layer(first, n)} {len(full)} {layer(full, n)} {len(cut)} {layer(cut, n)}", stated)
    ok = selects(tournament(16, 4), 16, 4) and selects(prune(batcher(list(range(16))), 4), 16, 4)
    show("both n = 16 networks on 65536 vectors of zeros and ones", "pass" if ok else "fail", "pass")
    show("n = 128, p = 4, comparators and levels", f"{sum(128 - j for j in range(1, 5))} {sum(log2_up(129 - j) for j in range(1, 5))}", "502 28")


def patterns():
    gray = [k ^ (k >> 1) for k in range(8)]
    show("Gray order, p = 3", " ".join(bits(g, 3) for g in gray), "000 001 011 010 110 111 101 100")
    for p, stated in [(2, "4 3"), (3, "11 7"), (4, "26 15"), (5, "57 31")]:
        counting = sum(bin(k ^ (k - 1)).count("1") for k in range(1, 2 ** p))
        steps = sum(bin(k ^ (k >> 1) ^ (k - 1) ^ ((k - 1) >> 1)).count("1") for k in range(1, 2 ** p))
        show(f"p = {p}, columns added in counting and in Gray order", f"{counting} {steps}", stated)


def sharing():
    for s, stated in [(1, "128 1"), (8, "16 1"), (16, "8 2"), (64, "2 8")]:
        window = -(-128 // s)
        copies = 1
        while -(-16 // copies) > window:
            copies += 1
        show(f"{s} values per clock, clocks per word and decoders", f"{window} {copies}", stated)
    show("16 trials, 3 clocks of delay, 1 and 4 decoders", f"{3 + 16 - 1} {3 + 4 - 1}", "18 6")
    show("32 trials, a word every 16 clocks, decoders for an interval of 1 and of 3", f"{-(-32 // 16)} {-(-32 * 3 // 16)}", "2 6")


def banks():
    rows = [" ".join(str((i + j) % 4) for j in range(4)) for i in range(4)]
    show("banks of a 4 by 4 array", " / ".join(rows), "0 1 2 3 / 1 2 3 0 / 2 3 0 1 / 3 0 1 2")
    column = 1
    reads = [(b, (b - column) % 4) for b in range(4)]
    show("column 1, address in banks 0 to 3", " ".join(str(a) for _, a in reads), "3 0 1 2")
    good = True
    n, b = 16, 4
    for i in range(n):
        for q in range(n // b):
            row = {((i + j) % b) for j in range(q * b, q * b + b)}
            col = {((j + i) % b) for j in range(q * b, q * b + b)}
            good = good and len(row) == b and len(col) == b
    places = {((i + j) % b, i * (n // b) + j // b) for i in range(n) for j in range(n)}
    good = good and len(places) == n * n and all(a < n * n // b for _, a in places)
    show("16 by 16 array in 4 banks without a conflict", "yes" if good else "no", "yes")
    show("multiplexers of one rotator, 8 lanes of 5 bits", 8 * log2_up(8) * 5, 120)


def schedule():
    n, lanes, delay, passes, arrive = 128, 16, 20, 8, 8
    one = n * n // lanes + delay
    total = passes * one
    gap = n * n // arrive
    engines = -(-total // gap)
    memories = -(-(2 * gap + total) // gap)
    show("clocks of a pass, of eight passes, between blocks", f"{one} {total} {gap}", "1044 8352 2048")
    show("pass engines and array memories", f"{engines} {memories}", "5 7")
    show("bits of the array memories, 5 bits a value", memories * n * n * 5, 573440)
    show("n = 32, 32 lanes, delay 4, 6 passes, 16 arrive: pass, passes, gap, engines, memories",
         f"{32 + 4} {6 * 36} {1024 // 16} {-(-216 // 64)} {-(-(128 + 216) // 64)}", "36 216 64 4 6")
    show("seven passes, engines and memories", f"{7 * one} {-(-7 * one // gap)} {-(-(2 * gap + 7 * one) // gap)}", "7308 4 6")
    show("waiting time in percent, n = 32 and n = 128", f"{(200 * 4 + 36) // 72} {(200 * delay + one) // (2 * one)}", "11 2")


def product_trace():
    errors = {(2, 3), (2, 6), (5, 3)}
    rows, columns = [0] * 8, [0] * 8
    for i, j in errors:
        rows[i] ^= j
        columns[j] ^= i
    show("row syndromes", " ".join(map(str, rows[1:])), "0 5 0 0 3 0 0")
    show("column syndromes", " ".join(map(str, columns[1:])), "0 0 7 0 0 2 0")
    wrong = set(errors)
    flips = 0
    for i in range(1, 8):
        if rows[i]:
            j = rows[i]
            rows[i] = 0
            columns[j] ^= i
            wrong ^= {(i, j)}
            flips += 1
    show("column syndromes after the rows", " ".join(map(str, columns[1:])), "0 0 2 0 2 2 0")
    show("wrong places after the rows", " ".join(f"({i},{j})" for i, j in sorted(wrong)), "(2,3) (2,5) (2,6)")
    for j in range(1, 8):
        if columns[j]:
            i = columns[j]
            columns[j] = 0
            rows[i] ^= j
            wrong ^= {(i, j)}
            flips += 1
    show("row syndromes at the end", " ".join(map(str, rows[1:])), "0 0 0 0 0 0 0")
    show("places flipped, wrong places left", f"{flips} {len(wrong)}", "5 0")
    for n, k, stated in [(15, 7, "240 225 107"), (255, 239, "8160 65025 13")]:
        store = 2 * n * (n - k)
        show(f"n = {n}, k = {k}, syndrome bits, received bits, percent", f"{store} {n * n} {(200 * store + n * n) // (2 * n * n)}", stated)


def staircase():
    b1 = [[1, 1], [0, 0]]
    turned = [[b1[j][i] for j in range(2)] for i in range(2)]
    show("transpose of the first block", " / ".join("".join(map(str, r)) for r in turned), "10 / 10")
    info = [0, 1]
    b2 = [[x, (sum(row) + x) % 2] for x, row in zip(info, turned)]
    show("second block", " / ".join("".join(map(str, r)) for r in b2), "01 / 10")
    b1[0][1] ^= 1                                 # the error, in row 1 and column 2 of the first block
    first = [a + 1 for a in range(2) if sum(b1[a]) % 2]
    second = [a + 1 for a in range(2) if (b1[0][a] + b1[1][a] + sum(b2[a])) % 2]
    show("failing rows of the first and the second pair", f"{first} {second}", "[1] [2]")
    show("syndrome of row 2, first pair, places 10 and 12", 10 ^ 12, 6)
    top = [bits(v, 4) for v in (11, 12, 13, 14)]
    ranks = set()
    for mask in range(1, 16):
        value = 0
        for k in range(4):
            if mask >> k & 1:
                value ^= 11 + k
        ranks.add(value)
    show("columns 11 to 14 are independent", f"{' '.join(top)} {len(ranks)}", "1011 1100 1101 1110 15")
    m, r, window = 510, 32, 7
    show("staircase and product rate in ten-thousandths",
         f"{(2 * 10000 * (m - r) + m) // (2 * m)} {(2 * 10000 * (2 * m - r) ** 2 + (2 * m) ** 2) // (2 * (2 * m) ** 2)}", "9373 9382")
    show("window of 7 blocks, received bits and syndrome bits", f"{window * m * m} {window * m * r}", "1820700 114240")
    words = 8 * window * m
    show("component words per move, clocks per block, decoders", f"{words} {m * m // 510} {-(-words // (m * m // 510))}", "28560 510 56")
    show("smallest stall for three corrected errors", (3 + 1) ** 2, 16)


def clip(value, top):
    return max(-top, min(top, value))


def buffers():
    for copies, stated in [(1, "7 4 4"), (2, "14 5 5"), (3, "21 6 6"), (4, "28 6 6"), (8, "56 7 7")]:
        largest = 7 * copies
        show(f"{copies} copies of 4 bits, largest sum, bits, bound", f"{largest} {1 + log2_up(largest + 1)} {4 + log2_up(copies)}", stated)
    show("9 copies of 4 bits, bits and bound", f"{1 + log2_up(64)} {4 + log2_up(9)}", "7 8")
    for copies in ([7, 7, -7], [7, 7, -7, -1]):
        store = 0
        for x in copies:
            store = clip(store + x, 7)
        show(f"stored in 4 bits {copies}, saturated and true", f"{store} {sum(copies)}", "0 7" if len(copies) == 3 else "-1 6")
    places = 66 * 384
    show("places of one buffer", places, 25344)
    show("one block in 4, 5 and 6 bits", f"{4 * places} {5 * places} {6 * places}", "101376 126720 152064")
    show("eight processes in 5 and 6 bits, and the difference", f"{40 * places} {48 * places} {8 * places}", "1013760 1216512 202752")


def simulated():
    with open(os.path.join(DATA, "simulation.txt"), encoding="utf-8") as handle:
        lines = [x.split() for x in handle if not x.startswith("#")]
    stated = ["0 0 8995 8.995 0", "4 6 9324 9.324 329 43", "4 5 9333 9.333 338 43", "4 4 10722 10.722 1727 63",
              "3 5 10116 10.116 1121 60", "3 4 10118 10.118 1123 60"]
    k = 0
    for x in lines:
        if x[0] == "store":
            wrong, worse, better = int(x[4]), int(x[5]), int(x[6])
            extra = f"{worse - better}" + (f" {int((worse + better) ** 0.5 + 0.5)}" if k else "")
            show("received and stored bits, wrong words, percent, more than the real sum, deviation",
                 f"{x[1]} {x[2]} {wrong} {wrong // 1000}.{wrong % 1000:03d} {extra}", stated[k])
            k += 1
    pairs = [x[1:] for x in lines if x[0] == "pair"]
    for x, want in zip(pairs, ["9 33", "783 608"]):
        a, b = int(x[4]), int(x[5])
        show(f"{x[0]} in {x[1]} bits against {x[2]} in {x[3]}, more wrong words, ten deviations", f"{a - b} {int(10 * (a + b) ** 0.5 + 0.5)}", want)


def gates():
    with open(os.path.join(DATA, "soft_gates.json"), encoding="utf-8") as handle:
        designs = json.load(handle)["designs"]
    stated = {"least_reliable P=2": "122 10 17", "least_reliable P=4": "278 10 35", "least_reliable P=6": "434 10 53",
              "gray_syndrome M=4": "71 7 8", "count_syndrome M=4": "67 6 8",
              "gray_syndrome M=8": "115 7 12", "count_syndrome M=8": "111 6 12",
              "gray_syndrome M=16": "203 7 20", "count_syndrome M=16": "199 6 20",
              "saturating_combiner S=5": "52 14 0", "saturating_combiner S=6": "74 15 0"}
    for name, want in stated.items():
        d = designs[name]
        show(f"{name}, gates, levels, flip-flops", f"{d['two_input']} {d['depth']} {d['flip_flops']}", want)
    with open(os.path.join(DATA, "bench.json"), encoding="utf-8") as handle:
        text = handle.read()
    record = json.loads(text)
    show("bench, sorter clocks, pattern clocks, combiner cases", " ".join(re.findall(r'"(?:sorter_clocks|pattern_clocks|combiner_cases)": (\d+)', text)), "6400 8500 1024")
    show("bench, faults caught", sum(f["count"] > 0 for f in record["faults"]), 9)


def main():
    small_case()
    networks()
    patterns()
    sharing()
    banks()
    schedule()
    product_trace()
    staircase()
    buffers()
    simulated()
    gates()
    print("All chapter 77 numbers reproduced.")


if __name__ == "__main__":
    main()
