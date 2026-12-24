"""Measure the simulation of chapter 76 of Error Correction Coding.

    python3 python/ch76_simulation.py            # run again and compare with the record
    python3 python/ch76_simulation.py --write    # run and rewrite the record

Each trial sends the first six bits of a word of the (12, 4, 6) code through
Gaussian noise, and then six more bits, either the same six again or the six that
were left out. Four maximum-likelihood decoders see the first six values, the
second six values alone, the two copies added, and all twelve bits of the word.
The record is data/ch76/simulation.txt. The program exits with 0 when a run gives
the counts of the record, and 1 when it does not.
"""

import argparse
import multiprocessing
import os
import random
import sys

from ch76_hybrid_arq import WORDS

HERE = os.path.dirname(os.path.abspath(__file__))
RECORD = os.path.join(HERE, "..", "data", "ch76", "simulation.txt")
SEED = 7600
SNRS = [-2, 0, 2, 4]
WORDS_PER_SNR = 400000
CHUNK = 20000
SIGNS = [[1 - 2 * b for b in w] for w in WORDS]
FIRST = [s[:6] for s in SIGNS]
SECOND = [s[6:] for s in SIGNS]


def scores(table, y):
    a, b, c, d, e, f = y
    return [s[0] * a + s[1] * b + s[2] * c + s[3] * d + s[4] * e + s[5] * f for s in table]


def pick(score):
    return score.index(max(score))


def chunk(job):
    """Counts of wrong words for one block of trials at one SNR a^2/sigma^2 in dB, with a = 1."""
    snr, number = job
    rng = random.Random(f"{SEED} {snr} {number}")
    sigma = 10 ** (-snr / 20)
    counts = [0] * 6
    for _ in range(CHUNK):
        m = rng.randrange(16)
        noise = [rng.gauss(0, sigma) for _ in range(12)]
        one = scores(FIRST, [s + n for s, n in zip(FIRST[m], noise)])
        again = scores(FIRST, [s + n for s, n in zip(FIRST[m], noise[6:])])
        fresh = scores(SECOND, [s + n for s, n in zip(SECOND[m], noise[6:])])
        first = pick(one) != m
        chase = pick([u + v for u, v in zip(one, again)]) != m
        incremental = pick([u + v for u, v in zip(one, fresh)]) != m
        for i, wrong in enumerate((first, pick(fresh) != m, chase, incremental,
                                   first and chase, first and incremental)):
            counts[i] += wrong
    return snr, counts


def measure():
    jobs = [(snr, k) for snr in SNRS for k in range(WORDS_PER_SNR // CHUNK)]
    with multiprocessing.Pool() as pool:
        parts = pool.map(chunk, jobs, chunksize=1)
    lines = []
    for snr in SNRS:
        mine = [c for s, c in parts if s == snr]
        total = [sum(column) for column in zip(*mine)]
        lines.append(f"rounds {snr} {WORDS_PER_SNR} " + " ".join(map(str, total)))
    return lines


HEADER = """# Chapter 76, one simulation, seed 7600. Written by python/ch76_simulation.py --write.
# rounds: a^2/sigma^2 in dB, words, then the words decoded wrongly from
#         the first six bits, the six new bits alone, the first six sent twice,
#         all twelve bits, and wrong both at first and after the repeat,
#         wrong both at first and after the new bits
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
        kept = [s.strip() for s in handle if s.startswith("rounds ")]
    if kept != lines:
        print("the counts differ from the record")
        sys.exit(1)
    print("the counts equal the record")


if __name__ == "__main__":
    main()
