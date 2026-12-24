"""Measure the two simulations of chapter 75 of Error Correction Coding.

    python3 python/ch75_simulation.py            # run again and compare with the record
    python3 python/ch75_simulation.py --write    # run and rewrite the record

The first simulation puts a fixed number of errors at random places of the 8 by 8
array of the product of two (8, 4, 4) codes and decodes rows and columns in turn.
The second sends words of the (16, 11, 4) multilevel code through Gaussian noise
and decodes them level by level and jointly. The record is data/ch75/simulation.txt.
The program exits with 0 when a run gives the counts of the record, and 1 when it
does not.
"""

import argparse
import math
import multiprocessing
import os
import random
import sys

from ch75_product_and_concatenated_codes import EXTENDED, LABEL_WORD, swap

HERE = os.path.dirname(os.path.abspath(__file__))
RECORD = os.path.join(HERE, "..", "data", "ch75", "simulation.txt")
SEED = 7500
ERRORS = list(range(4, 17))
PRODUCT_WORDS = 200000
SNRS = [(3.0, 200000), (4.0, 200000), (5.0, 400000), (6.0, 1000000)]
MOST_PASSES = 20


def product_point(errors):
    """Decode PRODUCT_WORDS patterns of the given number of errors.

    An array has settled when two passes in a row change nothing. Returns the
    numbers of words that are wrong after two, three and four passes and at the
    end, which is when the array settles or after MOST_PASSES passes. The words
    wrong at the end are then split into those that settled although some row or
    column still fails, those that settled on a wrong codeword, and those still
    changing."""
    rng = random.Random(SEED + errors)
    wrong = {2: 0, 3: 0, 4: 0}
    settled = stalled = other = moving = 0
    places = range(64)
    for _ in range(PRODUCT_WORDS):
        lines = [0] * 8
        for p in rng.sample(places, errors):
            lines[p >> 3] |= 1 << (p & 7)
        quiet = passes = 0
        bad = {}
        while quiet < 2 and passes < MOST_PASSES:
            fixed = [EXTENDED[v] for v in lines]
            quiet = quiet + 1 if fixed == lines else 0
            lines = swap(fixed)
            passes += 1
            if passes in wrong:
                bad[passes] = any(lines)
        for k in wrong:
            wrong[k] += bad.get(k, any(lines))
        if any(lines):
            settled += 1
            if quiet < 2:
                moving += 1
            elif all(EXTENDED[v] == v and v in CODEWORDS for v in lines + swap(lines)):
                other += 1
            else:
                stalled += 1
    return ("product", errors, PRODUCT_WORDS, wrong[2], wrong[3], wrong[4], settled, stalled, other, moving)


def codewords():
    """The words that the row decoder returns for a word within one place of a codeword."""
    return {EXTENDED[v] for v in range(256) if bin(v).count("1") % 2 == 1}


CODEWORDS = codewords()


def decide(values):
    """The two decisions of the (16, 11, 4) code for 16 received values.

    A cost is the sum of the magnitudes that disagree with the block. Each result
    is a pair, the parity label a and the four second labels."""
    table = []
    for j in range(4):
        y = values[4 * j:4 * j + 4]
        base = sum(-v for v in y if v < 0)
        cost = {}
        for a in range(2):
            for b in range(4):
                best = math.inf
                for c in range(2):
                    word = LABEL_WORD[a, b, c]
                    total = base
                    for i in range(4):
                        if word[i]:
                            total += y[i]
                    best = min(best, total)
                cost[a, b] = best
        table.append(cost)
    result = []
    for a in range(2):
        state = [0.0, math.inf, math.inf, math.inf]
        for j in range(4):
            state = [min(state[s ^ b] + table[j][a, b] for b in range(4)) for s in range(4)]
        result.append(state[0])
    free = [sum(min(table[j][a, b] for b in range(4)) for j in range(4)) for a in range(2)]
    stage = 0 if free[0] <= free[1] else 1
    joint = 0 if result[0] <= result[1] else 1
    return stage, joint, table


def second(table, a):
    """The second labels of the least total cost whose sum is 0, once a is decided."""
    best, found = math.inf, None
    for b1 in range(4):
        for b2 in range(4):
            part = table[0][a, b1] + table[1][a, b2]
            if part >= best:
                continue
            for b3 in range(4):
                total = part + table[2][a, b3] + table[3][a, b1 ^ b2 ^ b3]
                if total < best:
                    best, found = total, (b1, b2, b3, b1 ^ b2 ^ b3)
    return found


def third(values, a, b):
    """The third label of each block, once the first two are decided."""
    out = []
    for j in range(4):
        y = values[4 * j:4 * j + 4]
        score = [sum(-y[i] if LABEL_WORD[a, b[j], c][i] else y[i] for i in range(4)) for c in range(2)]
        out.append(0 if score[0] >= score[1] else 1)
    return tuple(out)


def multilevel_chunk(args):
    snr, words, chunk = args
    rng = random.Random(SEED * 1000 + round(10 * snr) * 100 + chunk)
    sigma = math.sqrt(1 / (2 * 11 / 16 * 10 ** (snr / 10)))
    stage_wrong = joint_wrong = 0
    for _ in range(words):
        a = rng.getrandbits(1)
        b = [rng.getrandbits(2) for _ in range(3)]
        b.append(b[0] ^ b[1] ^ b[2])
        c = tuple(rng.getrandbits(1) for _ in range(4))
        sent = (a, tuple(b), c)
        values = [(1 - 2 * bit) + rng.gauss(0, sigma) for j in range(4) for bit in LABEL_WORD[a, b[j], c[j]]]
        stage, joint, table = decide(values)
        labels = second(table, stage)
        right = (stage, labels, third(values, stage, labels)) == sent
        stage_wrong += not right
        if joint != stage:
            labels = second(table, joint)
            right = (joint, labels, third(values, joint, labels)) == sent
        joint_wrong += not right
    return snr, words, stage_wrong, joint_wrong


def measure():
    chunks = [(snr, 20000, k) for snr, words in SNRS for k in range(words // 20000)]
    with multiprocessing.Pool() as pool:
        product = pool.map(product_point, ERRORS)
        parts = pool.map(multilevel_chunk, chunks, chunksize=1)
    lines = [" ".join(str(v) for v in row) for row in product]
    for snr, _ in SNRS:
        mine = [p for p in parts if p[0] == snr]
        lines.append(f"multilevel {snr:g} {sum(p[1] for p in mine)} {sum(p[2] for p in mine)} {sum(p[3] for p in mine)}")
    return lines


HEADER = """# Chapter 75, two simulations. Written by python/ch75_simulation.py --write.
# product: errors, words, wrong after 2, 3 and 4 passes, wrong at the end,
#          and of the last: stalled, settled on a wrong codeword, still changing
# multilevel: Eb/N0 in dB, words, wrong level by level, wrong jointly
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="rewrite the record")
    args = parser.parse_args()
    lines = measure()
    print("\n".join(lines))
    words = sum(int(line.split()[2]) for line in lines)
    print(f"total: {len(lines)} points, {words} words")
    if args.write:
        os.makedirs(os.path.dirname(RECORD), exist_ok=True)
        with open(RECORD, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(HEADER + "\n".join(lines) + "\n")
        print("record written")
        return
    with open(RECORD, encoding="utf-8") as handle:
        kept = [s.strip() for s in handle if s.startswith(("product ", "multilevel "))]
    if kept != lines:
        print("the counts differ from the record")
        sys.exit(1)
    print("the counts equal the record")


if __name__ == "__main__":
    main()
