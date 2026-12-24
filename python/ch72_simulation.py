"""Chapter 72: word error rates of four decoders of the (15,7) BCH code on the Gaussian channel.

Random codewords of the double-error-correcting (15,7) code are sent as +1 and -1, Gaussian noise is
added, and the same received word is given to four decoders:

  hard     bounded-distance decoding of the hard decisions, up to two errors
  chase2   Chase's algorithm 2, four test patterns on the two least reliable positions
  osd1     ordered-statistics decoding of order 1, eight candidates
  ml       maximum-likelihood decoding by a search through all 128 codewords

A word counts as a failure when the decoded word differs from the sent one. A hard-decision decoding
failure counts as a failure too. The record also holds the number of words on which chase2 and osd1
gave a less likely word than ml, and the number on which the order-0 candidate already passed the
stopping test of the chapter.

    python3 python/ch72_simulation.py            # repeat the run, compare with data/ch72/simulation.txt
    python3 python/ch72_simulation.py --write    # repeat the run and replace the record
    python3 python/ch72_simulation.py --words N  # a shorter trial run, printed and compared with nothing

The full run took about a minute with six processes on an Apple M5 Pro. Exit status is 0 when the counts equal the record, 1 when they do not.
"""

import argparse
import math
import multiprocessing
import os
import random
import sys
from operator import mul

HERE = os.path.dirname(os.path.abspath(__file__))
RECORD = os.path.join(HERE, "..", "data", "ch72", "simulation.txt")
POINTS = (0, 1, 2, 3, 4, 5)
WORDS = 1_000_000
SEED = 7200
N, K, D = 15, 7, 5
GENERATOR = 0b111010001
FIELDS = ("db", "words", "hard", "chase2", "osd1", "ml", "chase2_worse", "osd1_worse", "stop0")


def codewords():
    words = [0]
    for i in range(K):
        words += [w ^ (GENERATOR << i) for w in words]
    return words


CODE = codewords()
SIGNS = [tuple(-1.0 if w >> i & 1 else 1.0 for i in range(N)) for w in CODE]


def hard_table():
    """Received word to codeword for every word within two errors of a codeword, and -1 elsewhere."""
    patterns = [0] + [1 << i for i in range(N)]
    patterns += [1 << i | 1 << j for i in range(N) for j in range(i)]
    table = [-1] * (1 << N)
    for w in CODE:
        for e in patterns:
            table[w ^ e] = w
    return table


HARD = hard_table()


def discrepancy(diff, rel):
    """The sum of the reliabilities over the positions set in diff."""
    total = 0.0
    while diff:
        low = diff & -diff
        total += rel[low.bit_length() - 1]
        diff ^= low
    return total


def chase2(z, rel, order):
    """order lists the positions from the least reliable to the most reliable."""
    a, b = 1 << order[0], 1 << order[1]
    best, least = z, math.inf
    for test in (0, a, b, a | b):
        word = HARD[z ^ test]
        if word >= 0:
            value = discrepancy(word ^ z, rel)
            if value < least:
                best, least = word, value
    return best


def basis(order):
    """The most reliable independent positions, and for each the codeword with a single 1 among them."""
    rows = [GENERATOR << i for i in range(K)]
    chosen = []
    for p in reversed(order):
        r = len(chosen)
        pivot = next((j for j in range(r, K) if rows[j] >> p & 1), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        for j in range(K):
            if j != r and rows[j] >> p & 1:
                rows[j] ^= rows[r]
        chosen.append(p)
        if len(chosen) == K:
            break
    return chosen, rows


def passes(word, z, rel, order):
    """The stopping test: discrepancy at most the sum of the d - w smallest agreeing reliabilities."""
    diff = word ^ z
    need = D - bin(diff).count("1")
    if need <= 0:
        return diff == 0
    agree = [rel[p] for p in order if not diff >> p & 1][:need]
    return discrepancy(diff, rel) <= sum(agree)


def osd1(z, rel, order):
    chosen, rows = basis(order)
    start = 0
    for p, row in zip(chosen, rows):
        if z >> p & 1:
            start ^= row
    best, least = start, discrepancy(start ^ z, rel)
    for row in rows:
        value = discrepancy(start ^ row ^ z, rel)
        if value < least:
            best, least = start ^ row, value
    return best, passes(start, z, rel, order)


def run_point(job):
    db, words = job
    rng = random.Random(SEED + db)
    sigma = math.sqrt(1 / (2 * (K / N) * 10 ** (db / 10)))
    count = dict.fromkeys(FIELDS, 0)
    count["db"], count["words"] = db, words
    for _ in range(words):
        index = rng.randrange(1 << K)
        sent = CODE[index]
        y = [s + rng.gauss(0.0, sigma) for s in SIGNS[index]]
        z = 0
        for i, v in enumerate(y):
            if v < 0:
                z |= 1 << i
        rel = [abs(v) for v in y]
        order = sorted(range(N), key=rel.__getitem__)
        scores = [sum(map(mul, s, y)) for s in SIGNS]
        ml = CODE[scores.index(max(scores))]
        ch = chase2(z, rel, order)
        os1, stop = osd1(z, rel, order)
        count["hard"] += HARD[z] != sent
        count["chase2"] += ch != sent
        count["osd1"] += os1 != sent
        count["ml"] += ml != sent
        count["chase2_worse"] += ch != ml
        count["osd1_worse"] += os1 != ml
        count["stop0"] += stop
    return [count[f] for f in FIELDS]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--words", type=int, default=0)
    args = parser.parse_args()
    words = args.words or WORDS
    with multiprocessing.Pool(min(len(POINTS), os.cpu_count() or 1)) as pool:
        rows = pool.map(run_point, [(db, words) for db in POINTS])
    lines = ["# (15,7) BCH code, +1/-1 signals, Gaussian noise, written by python/ch72_simulation.py",
             f"# Python random.Random, seed {SEED} plus the Eb/N0 in dB",
             "# " + " ".join(FIELDS)]
    lines += [" ".join(str(v) for v in row) for row in rows]
    found = "\n".join(lines) + "\n"
    print(found, end="")
    print(f"total: {sum(r[1] for r in rows)} words, failures hard {sum(r[2] for r in rows)}, "
          f"chase2 {sum(r[3] for r in rows)}, osd1 {sum(r[4] for r in rows)}, ml {sum(r[5] for r in rows)}")
    if args.words:
        return 0
    if args.write:
        os.makedirs(os.path.dirname(RECORD), exist_ok=True)
        with open(RECORD, "w", encoding="utf-8", newline="\n") as f:
            f.write(found)
        print("record written")
        return 0
    with open(RECORD, encoding="utf-8") as f:
        same = f.read() == found
    print("the counts equal the record" if same else "the counts differ from the record")
    return 0 if same else 1


if __name__ == "__main__":
    sys.exit(main())
