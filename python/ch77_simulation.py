"""Run the simulation of chapter 77, "Soft and Product Decoder Architecture".

    python3 python/ch77_simulation.py            # run and compare with the record
    python3 python/ch77_simulation.py --write    # run and write the record

A word of the Hamming (7, 4) code is sent four times as levels +1 (bit 0) and -1
(bit 1) through Gaussian noise with a^2/sigma^2 = -4 dB in each copy. The receiver
adds the four copies of every bit and chooses the codeword with the largest
correlation, the first one in the order of the messages at a tie. Six receivers
see the same noise. One adds the real numbers. The others round each received
value to a whole number of steps, half a step away from zero, limit it to the
largest magnitude of W bits, and add into a store of S bits that saturates after
every addition.

The record is data/ch77/simulation.txt. The program exits with 0 when a run gives
the counts of the record, and 1 when it does not.
"""

import argparse
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RECORD = os.path.join(HERE, "..", "data", "ch77", "simulation.txt")
SEED, WORDS, COPIES, SNR_DB = 7701, 100000, 4, -4
# W, S, step
STORES = [(4, 6, 0.5), (4, 5, 0.5), (4, 4, 0.5), (3, 5, 1.0), (3, 4, 1.0)]
# two entries of STORES, counted from 1, that are compared word by word
PAIRS = [(2, 1), (4, 2)]


def codewords():
    out = []
    for v in range(16):
        m1, m2, m3, m4 = v >> 3 & 1, v >> 2 & 1, v >> 1 & 1, v & 1
        out.append([m1, m2, m3, m4, m1 ^ m3 ^ m4, m1 ^ m2 ^ m4, m2 ^ m3 ^ m4])
    return out


SIGNS = [[1 - 2 * b for b in word] for word in codewords()]


def decide(sums):
    best, choice = None, 0
    for index, signs in enumerate(SIGNS):
        value = 0
        for s, x in zip(signs, sums):
            value += s * x
        if best is None or value > best:
            best, choice = value, index
    return choice


def quantize(y, step, top):
    q = math.floor(abs(y) / step + 0.5)
    q = min(q, top)
    return q if y >= 0 else -q


def simulate():
    rng = random.Random(SEED)
    sigma = 10 ** (-SNR_DB / 20)
    wrong = [0] * (1 + len(STORES))
    worse = [0] * (1 + len(STORES))    # wrong where the real numbers are right
    better = [0] * (1 + len(STORES))   # right where the real numbers are wrong
    pairs = [[0, 0] for _ in PAIRS]
    for _ in range(WORDS):
        sent = rng.randrange(16)
        copies = [[s + rng.gauss(0, sigma) for s in SIGNS[sent]] for _ in range(COPIES)]
        choices = [decide([sum(column) for column in zip(*copies)])]
        for w, s, step in STORES:
            top, limit = 2 ** (w - 1) - 1, 2 ** (s - 1) - 1
            sums = [0] * 7
            for copy in copies:
                sums = [max(-limit, min(limit, a + quantize(y, step, top))) for a, y in zip(sums, copy)]
            choices.append(decide(sums))
        for k, choice in enumerate(choices):
            wrong[k] += choice != sent
            worse[k] += choice != sent and choices[0] == sent
            better[k] += choice == sent and choices[0] != sent
        for row, (a, b) in enumerate(PAIRS):
            pairs[row][0] += choices[a] != sent and choices[b] == sent
            pairs[row][1] += choices[a] == sent and choices[b] != sent
    return wrong, worse, better, pairs


def render(result):
    wrong, worse, better, pairs = result
    lines = [f"# Chapter 77, one simulation, seed {SEED}. Written by python/ch77_simulation.py --write.",
             f"# {WORDS} words, {COPIES} copies, {SNR_DB} dB per copy.",
             "# store: bits of a received value, bits of a stored sum, step, wrong words,",
             "#        wrong only here, wrong only with real numbers. 0 0 0 is the real sum.",
             f"store 0 0 0 {wrong[0]} 0 0"]
    for k, (w, s, step) in enumerate(STORES, 1):
        lines.append(f"store {w} {s} {step} {wrong[k]} {worse[k]} {better[k]}")
    lines.append("# pair: received and stored bits of two receivers, wrong only in the first,")
    lines.append("#       wrong only in the second")
    for (a, b), (first, second) in zip(PAIRS, pairs):
        lines.append(f"pair {STORES[a - 1][0]} {STORES[a - 1][1]} {STORES[b - 1][0]} {STORES[b - 1][1]} {first} {second}")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch77/simulation.txt")
    write = parser.parse_args().write
    text = render(simulate())
    print(text, end="")
    if write:
        os.makedirs(os.path.dirname(RECORD), exist_ok=True)
        with open(RECORD, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(text)
        print("wrote data/ch77/simulation.txt")
        return
    with open(RECORD, encoding="utf-8") as handle:
        if handle.read() != text:
            print("data/ch77/simulation.txt DIFFERS")
            sys.exit(1)
    print("data/ch77/simulation.txt agrees")


if __name__ == "__main__":
    main()
