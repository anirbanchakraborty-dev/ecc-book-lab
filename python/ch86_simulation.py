"""Repeat the simulations of chapter 86 of Error Correction Coding, "Viterbi Decoder Architecture".

It compiles ch86_simulation.c, which holds the link, the quantizers and the decoder, and makes two
records for the code with generators 171 and 133 and messages of 1,000 bits. The first, steps.txt,
holds one row for each quantizer and step at 3 dB, and all its rows meet the same noise. The second,
loss.txt, holds four decoders over a range of Eb/N0 with the steps that the chapter chooses. Its
points are divided into blocks of 100,000 messages with their own fixed seeds, and the four decoders
of a block meet the same noise.

Without options it compares the counts with the records in data/ch86/ and exits with an error if
they differ. With --write it rewrites the records. It needs Python 3.10 or later, its standard
library, and a C compiler called cc. The noise uses the C library's log and sqrt, so a library
that rounds a logarithm differently could change a count.
"""

import argparse
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch86"
SOURCE = Path(__file__).resolve().with_name("ch86_simulation.c")
CODE = ("171", "133", "6", "1000")
BLOCK = 100000

# A quantizer is its top level and its step. A negative top stands for the odd levels.
STEP_DECIBELS, STEP_BLOCKS, STEP_SEED = 3, 2, 8600
STEPS = ([(3, round(0.05 * i, 2)) for i in range(5, 14)]
         + [(-4, round(0.05 * i, 2)) for i in range(5, 14)]
         + [(7, round(0.03 * i, 2)) for i in range(4, 13)])
CHOSEN = ((3, 0.45), (-4, 0.4), (7, 0.24))
LOSS_SEED = 8700
LOSS = ((2, 1), (2.5, 1), (3, 3), (3.5, 5), (4, 10), (4.5, 20))

STEPS_HEADER = ("# top step words, then wrong messages, bits, squares, products of the unrounded"
                " decoder and of the quantized one")
LOSS_HEADER = ("# decibels words, then wrong messages, bits, squares, products of the unrounded decoder"
               " and of the quantizers " + ", ".join(f"{top}:{step}" for top, step in CHOSEN))


def counts(program, decibels, seed, quantizers):
    pairs = [str(x) for quantizer in quantizers for x in quantizer]
    done = subprocess.run([program, *CODE, str(BLOCK), str(decibels), str(seed), *pairs],
                          capture_output=True, text=True, check=True)
    return [int(x) for x in done.stdout.split()]


def added(jobs):
    return " ".join(str(sum(column)) for column in zip(*(job.result() for job in jobs)))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="rewrite the records")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        program = os.path.join(folder, "ch86_simulation")
        subprocess.run(["cc", "-O3", "-ffp-contract=off", "-o", program, str(SOURCE), "-lm"],
                       check=True)
        with ThreadPoolExecutor(os.cpu_count()) as pool:
            steps = [[pool.submit(counts, program, STEP_DECIBELS, STEP_SEED + b, [quantizer])
                      for b in range(STEP_BLOCKS)] for quantizer in STEPS]
            loss = []
            for i, (decibels, blocks) in enumerate(LOSS):
                loss.append([pool.submit(counts, program, decibels, LOSS_SEED + 100 * i + b, CHOSEN)
                             for b in range(blocks)])
            records = {
                "steps": "\n".join([STEPS_HEADER] + [
                    f"{top} {step} {STEP_BLOCKS * BLOCK} {added(jobs)}"
                    for (top, step), jobs in zip(STEPS, steps)]) + "\n",
                "loss": "\n".join([LOSS_HEADER] + [
                    f"{decibels} {blocks * BLOCK} {added(jobs)}"
                    for (decibels, blocks), jobs in zip(LOSS, loss)]) + "\n",
            }
    different = False
    for name, text in records.items():
        path = DATA / f"{name}.txt"
        if options.write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
            print(f"wrote data/ch86/{name}.txt")
        elif path.exists() and path.read_text(encoding="utf-8") == text:
            print(f"data/ch86/{name}.txt agrees")
        else:
            print(f"data/ch86/{name}.txt DIFFERS")
            different = True
    print(f"steps: {STEP_BLOCKS * BLOCK:,} messages for each of {len(STEPS)} quantizers")
    print(f"loss: {sum(b for _, b in LOSS) * BLOCK:,} messages over {len(LOSS)} points, "
          f"each decoded {len(CHOSEN) + 1} times")
    if different:
        sys.exit(1)


if __name__ == "__main__":
    main()
