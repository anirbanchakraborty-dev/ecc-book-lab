"""Run the simulation of chapter 79, "Project: A Chase Decoder".

    python3 python/ch79_simulation.py            # run and compare with the record
    python3 python/ch79_simulation.py --write    # run and write the record

Random codewords of the extended (32, 21) code are sent as levels +a (bit 0) and -a
(bit 1) through Gaussian noise. The ratio E_b/N_0 is 4 dB per data bit, so the
variance is a^2 / (2 R E_b/N_0) with R = 21/32. Three receivers see the same noise:

    hard     the hard decoder for two errors on the signs of the received numbers
    chase    Chase-II decoding with p = 3 on the received numbers themselves
    built    the same on 5-bit values, a = 8 steps, rounded half a step away from
             zero and limited to -15 ... 15, which is what the circuit decodes

A receiver that finds no codeword keeps its hard decisions. The decoders are those
of tb/chase/chase_model.py, which the bench compares with the circuit.

The record is data/ch79/simulation.txt. The program exits with 0 when a run gives
the counts of the record, and 1 when it does not.
"""

import argparse
import math
import random
import sys
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(LAB / "tb" / "chase"))
import chase_model as model  # noqa: E402

RECORD = LAB / "data" / "ch79" / "simulation.txt"
SEED = 7900
WORDS = 200000
DECIBELS = 4
P = 3
STEPS = 8


def quantize(y):
    v = math.floor(abs(y) * STEPS + 0.5)
    v = min(v, model.LIMIT)
    return -v if y < 0 else v


def simulate():
    rng = random.Random(SEED)
    sigma = math.sqrt(1 / (2 * model.K / model.N * 10 ** (DECIBELS / 10)))
    count = dict.fromkeys(["hard_wrong", "chase_wrong", "built_wrong", "hard_only", "built_only",
                           "chase_not_built", "built_not_chase", "hard_none", "built_none",
                           "channel_errors"], 0)
    for _ in range(WORDS):
        sent = model.encode(rng.getrandbits(model.K))
        y = [(-1 if b else 1) + rng.gauss(0, sigma) for b in sent]
        z = [int(v < 0) for v in y]
        count["channel_errors"] += sum(a != b for a, b in zip(z, sent))
        hard, found = model.hard_decode(z)
        count["hard_none"] += not found
        chase, _ = model.decode(z, [abs(v) for v in y], P)
        built, found = model.decode(*model.split([quantize(v) for v in y]), P)
        count["built_none"] += not found
        a, b, c = hard != sent, chase != sent, built != sent
        count["hard_wrong"] += a
        count["chase_wrong"] += b
        count["built_wrong"] += c
        count["hard_only"] += a and not c
        count["built_only"] += c and not a
        count["chase_not_built"] += b and not c
        count["built_not_chase"] += c and not b
    lines = [f"seed {SEED}", f"words {WORDS}", f"decibels {DECIBELS}"]
    return "\n".join(lines + [f"{k} {v}" for k, v in count.items()]) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch79/simulation.txt")
    write = parser.parse_args().write
    text = simulate()
    print(text, end="")
    if write:
        RECORD.parent.mkdir(parents=True, exist_ok=True)
        RECORD.write_text(text, encoding="utf-8")
        print("wrote data/ch79/simulation.txt")
        return
    if RECORD.read_text(encoding="utf-8") != text:
        print("data/ch79/simulation.txt DIFFERS")
        sys.exit(1)
    print("data/ch79/simulation.txt agrees")


if __name__ == "__main__":
    main()
