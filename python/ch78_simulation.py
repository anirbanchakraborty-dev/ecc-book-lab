"""Simulated counts for the chapter "Case Study: Concatenated Systems".

Random information bits pass through the rate 1/2, constraint length 7
convolutional encoder of CCSDS 131.0-B-5, with connection vectors 171 and 133 octal
and the second output inverted. The channel bits are sent as +1 for a zero and -1 for
a one, Gaussian noise is added, and a Viterbi decoder works on the unquantized
received values. The decoded bits are then cut into 8-bit symbols and the wrong
symbols are dealt to Reed-Solomon words of 255 symbols at several interleaving
depths. No Reed-Solomon decoder is run: a word is counted as failed when more than
E of its symbols are wrong.

Conventions:
  - Eb/N0 is the ratio at the inner code, so each channel bit has energy Eb/2 and,
    at amplitude 1, noise of variance 1 / (Eb/N0). The outer rate is not included.
  - A path wins a comparison only with a strictly larger metric, so a tie goes to the
    lower numbered state. Metrics are doubles.
  - A decision is released after at least TRACE further steps, by a trace from the
    state with the largest metric, the lowest numbered one at a tie.
  - An error burst begins and ends with a wrong bit and holds no run of six or more
    correct bits, which is the definition of CCSDS 130.1-G-3, section 6.2.

Usage:
    python3 python/ch78_simulation.py           run it and compare with the record
    python3 python/ch78_simulation.py --write   run it and write the record
"""

import argparse
import math
import random
import sys
from multiprocessing import Pool
from pathlib import Path

SEED = 78
RATIOS = (1.5, 2.0, 2.5)             # Eb/N0 of the inner code, dB
BLOCKS = 20                          # independent runs at each ratio
WORDS = 240                          # words of 255 symbols in one run, a multiple of every depth
DEPTHS = (1, 2, 3, 4, 5, 8, 16)
LIMITS = (16, 8)                     # E of the two Reed-Solomon codes
G1, G2 = 0o171, 0o133                # newest bit in the most significant place
CHUNK, TRACE = 2048, 128             # bits released at a time, and least decision delay
RECORD = Path(__file__).resolve().parent.parent / "data" / "ch78" / "simulation.txt"


def parity(v: int) -> int:
    return bin(v).count("1") & 1


def encode(bits: list) -> list:
    """Channel bits C1(1), C2(1) inverted, C1(2), and so on, from the all-zero state."""
    out, state = [], 0
    for u in bits:
        word = (u << 6) | state
        out += [parity(word & G1), parity(word & G2) ^ 1]
        state = word >> 1
    return out


def viterbi(received: list, n: int) -> list:
    """The n information bits of the likeliest path, from the all-zero state."""
    # State j or j + 32 is entered from states 2j and 2j + 1. Both connection vectors
    # use the newest and the oldest bit, so the four branches of a butterfly carry
    # one pair of channel bits and its complement.
    pair = [2 * parity(2 * j & G1) + (parity(2 * j & G2) ^ 1) for j in range(32)]
    metric = [0.0] + [-1e9] * 63
    choices, out = [], []

    def release(count: int) -> None:
        state = metric.index(max(metric))
        path = []
        for row in reversed(choices):
            path.append(state >> 5)
            state = 2 * (state & 31) + row[state]
        path.reverse()
        out.extend(path[:count])
        del choices[:count]

    for i in range(n):
        a, b = received[2 * i], received[2 * i + 1]
        gain = (a + b, a - b, b - a, -a - b)
        low, high, row_low, row_high = [], [], [], []
        for even, odd, c in zip(metric[::2], metric[1::2], pair):
            g = gain[c]
            x, y = even + g, odd - g
            if y > x:
                low.append(y)
                row_low.append(1)
            else:
                low.append(x)
                row_low.append(0)
            x, y = even - g, odd + g
            if y > x:
                high.append(y)
                row_high.append(1)
            else:
                high.append(x)
                row_high.append(0)
        metric = low + high
        choices.append(row_low + row_high)
        if len(choices) == CHUNK + TRACE:
            release(CHUNK)
    release(len(choices))
    return out


def bursts(wrong: list) -> list:
    """(first, last) of every burst in a sorted list of wrong bit positions."""
    found = []
    for at in wrong:
        if found and at - found[-1][1] <= 6:
            found[-1][1] = at
        else:
            found.append([at, at])
    return found


def run(task: tuple) -> tuple:
    """Counts of one run at one ratio."""
    ratio, block = task
    rng = random.Random(f"{SEED}/{ratio}/{block}")
    n = WORDS * 255 * 8
    sigma = math.sqrt(1 / 10 ** (ratio / 10))
    bits = [rng.getrandbits(1) for _ in range(n)]
    received = [1 - 2 * c + sigma * rng.gauss(0, 1) for c in encode(bits)]
    decoded = viterbi(received, n)
    wrong = [i for i in range(n) if bits[i] != decoded[i]]
    symbols = sorted({i // 8 for i in wrong})
    found = bursts(wrong)
    touched = [last // 8 - first // 8 + 1 for first, last in found]
    failed = {}
    for depth in DEPTHS:
        tally = [0] * WORDS
        for s in symbols:
            tally[s // (255 * depth) * depth + s % depth] += 1
        for limit in LIMITS:
            failed[limit, depth] = sum(1 for v in tally if v > limit)
    sliced = sum(1 for c, v in zip(encode(bits), received) if (v < 0) != (c == 1))
    return (ratio, len(wrong), len(symbols), [b - a + 1 for a, b in found], touched, failed, sliced)


def render() -> str:
    tasks = [(ratio, block) for ratio in RATIOS for block in range(BLOCKS)]
    with Pool() as pool:
        results = pool.map(run, tasks, chunksize=1)
    n = BLOCKS * WORDS * 255 * 8
    out = ["# Simulated counts for \"Case Study: Concatenated Systems\", written by ch78_simulation.py",
           f"# seed {SEED}, {BLOCKS} runs of {WORDS} words of 255 symbols at each ratio, unquantized decisions",
           "# ratio: inner Eb/N0 in dB, information bits, wrong channel bits if sliced, wrong decoded bits,",
           "#        wrong symbols, bursts, bits spanned by the bursts, longest burst, symbols touched by bursts"]
    for ratio in RATIOS:
        part = [v for v in results if v[0] == ratio]
        lengths = [v for p in part for v in p[3]]
        touched = [v for p in part for v in p[4]]
        out.append(f"ratio {ratio} {n} {sum(p[6] for p in part)} {sum(p[1] for p in part)} "
                   f"{sum(p[2] for p in part)} {len(lengths)} {sum(lengths)} {max(lengths)} {sum(touched)}")
    out.append("# lengths: inner Eb/N0, then the number of bursts of 1 to 8 bits, 9 to 16 bits, and so on")
    for ratio in RATIOS:
        lengths = [v for p in results if p[0] == ratio for v in p[3]]
        table = [0] * ((max(lengths) - 1) // 8 + 1)
        for v in lengths:
            table[(v - 1) // 8] += 1
        out.append(f"lengths {ratio} " + " ".join(str(v) for v in table))
    out.append("# failed: E, inner Eb/N0, depth, words with more than E wrong symbols, and the")
    out.append("#         sum over the runs of the squares of their failed words")
    for limit in LIMITS:
        for ratio in RATIOS:
            for depth in DEPTHS:
                counts = [p[5][limit, depth] for p in results if p[0] == ratio]
                out.append(f"failed {limit} {ratio} {depth} {sum(counts)} {sum(v * v for v in counts)}")
    return "\n".join(out) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write the record")
    text = render() if (args := parser.parse_args()) else ""
    if args.write:
        RECORD.parent.mkdir(parents=True, exist_ok=True)
        RECORD.write_text(text, encoding="utf-8")
        print(f"wrote data/ch78/{RECORD.name}")
        return 0
    if not RECORD.exists() or RECORD.read_text(encoding="utf-8") != text:
        print(f"data/ch78/{RECORD.name} differs from this run")
        return 1
    print(f"data/ch78/{RECORD.name} agrees")
    return 0


if __name__ == "__main__":
    sys.exit(main())
