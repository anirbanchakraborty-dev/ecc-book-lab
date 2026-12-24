"""Send frames over a channel that flips bits, and count the errors a CRC misses.

The chapter is "Lab: CRC Throughput and Coverage" in Error Correction Coding.
Every frame is sent in full: random message bits, the check bits found by dividing
them by g(x), an error of either value on each bit with probability p, and the
division again on what arrives. A frame counts as undetected when at least one of
its bits is wrong and the check bits still agree. The initial value and the final
XOR of a published CRC are left out, because they add the same constant to the
check bits at both ends and cancel.

One Python integer holds one bit position of 65,536 frames, so one XOR works on
65,536 frames at once. The error rate is a power of one half, 2^-m, because the
AND of m random words is one with exactly that probability.

    python3 synth/coverage_crc.py            measure and compare with the data file
    python3 synth/coverage_crc.py --write    measure and rewrite the data file

The data file is data/ch58/coverage.json. The seeds are fixed, so a fresh run
gives the same counts, and exit status 1 means that it did not. Nothing beyond
the standard library is needed.
"""

import argparse
import concurrent.futures
import json
import random
import subprocess
import sys
import time
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch58" / "coverage.json"
LANES = 1 << 16
CODES = {                      # r, poly, message bits
    "usb5": (5, 0x05, 11),
    "parity5": (5, 0x0B, 11),
    "crc8_07": (8, 0x07, 64),
    "crc8_1d": (8, 0x1D, 64),
    "crc8_07_long": (8, 0x07, 128),
    "crc16_t10dif": (16, 0x8BB7, 4096),
    "crc32": (32, 0x04C11DB7, 1024),
}
RUNS = [(code, m, log) for code, plan in (
    ("usb5", ((3, 24), (5, 24), (7, 26), (10, 26))),
    ("parity5", ((3, 24), (5, 24), (7, 26), (10, 26))),
    ("crc8_07", ((1, 24), (3, 24), (5, 24), (6, 26), (7, 26), (8, 28), (10, 26))),
    ("crc8_1d", ((1, 24), (3, 24), (5, 24), (6, 26), (7, 26), (8, 28), (10, 26))),
    ("crc8_07_long", ((5, 24), (7, 24), (8, 26), (10, 26))),
    ("crc16_t10dif", ((8, 24), (12, 24))),
    ("crc32", ((7, 24),)),
) for m, log in plan]


def divide(bits, r, poly):
    """The remainder of x^r M(x), one integer for each check bit, for all frames at once."""
    taps = [i for i in range(1, r) if poly >> i & 1]
    s = [0] * r
    for b in bits:
        back = s[-1] ^ b
        s = [back] + s[:-1]
        for i in taps:
            s[i] ^= back
    return s


def campaign(index):
    """One code at one error rate: frames sent, frames damaged, frames damaged and accepted."""
    code, m, log = RUNS[index]
    r, poly, k = CODES[code]
    draw = random.Random(5800 + index).getrandbits
    damaged = missed = 0
    for _ in range((1 << log) // LANES):
        sent = [draw(LANES) for _ in range(k)]
        sent += reversed(divide(sent, r, poly))        # the check bits, highest power first
        got, hit = [], 0
        for bit in sent:
            e = draw(LANES)
            for _ in range(m - 1):
                e &= draw(LANES)
            hit |= e
            got.append(bit ^ e)
        alarm = 0
        for a, b in zip(reversed(divide(got[:k], r, poly)), got[k:]):
            alarm |= a ^ b
        if alarm & ~hit:
            raise SystemExit("a frame that arrived whole was refused")
        damaged += hit.bit_count()
        missed += (hit & ~alarm).bit_count()
    return {"code": code, "r": r, "poly": f"0x{poly:0{(r + 3) // 4}X}", "message_bits": k, "p": f"2^-{m}", "m": m,
            "seed": 5800 + index, "frames": 1 << log, "damaged": damaged, "undetected": missed}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true", help="rewrite data/ch58/coverage.json")
    ap.add_argument("--run", type=int, help=argparse.SUPPRESS)
    args = ap.parse_args()
    if args.run is not None:
        print(json.dumps(campaign(args.run)))
        return 0
    start = time.time()

    def child(i):
        r = subprocess.run([sys.executable, __file__, "--run", str(i)], capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(r.stderr[-1000:])
        return json.loads(r.stdout)

    with concurrent.futures.ThreadPoolExecutor(8) as pool:
        runs = list(pool.map(child, range(len(RUNS))))
    for row in runs:
        print(f"  {row['code']:<13} {row['message_bits']:>5} bits, p = {row['p']:<6} {row['frames']:>12,} frames "
              f"{row['damaged']:>12,} damaged {row['undetected']:>10,} undetected")
    print(f"{sum(r['frames'] for r in runs):,} frames, {time.time() - start:.0f} s")
    data = {"lanes": LANES, "runs": runs}
    if args.write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
        print(f"wrote {DATA.relative_to(LAB)}")
        return 0
    if json.loads(DATA.read_text(encoding="utf-8")) != data:
        print(f"the measurement differs from {DATA.relative_to(LAB)}")
        return 1
    print(f"the measurement matches {DATA.relative_to(LAB)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
