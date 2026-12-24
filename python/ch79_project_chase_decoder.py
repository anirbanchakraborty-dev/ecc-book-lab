"""Recompute the numbers of chapter 79 of Error Correction Coding, "Project: A
Chase Decoder".

    python3 python/ch79_project_chase_decoder.py

The numbers of the text, the tables and the worked examples are computed again and
printed beside the values in the text. The program stops with exit code 1 at the
first one that differs. The simulated counts are read from data/ch79/simulation.txt,
which ch79_simulation.py writes and checks, the gate counts from
data/ch79/chase_gates.json, which synth/synth_chase.py writes and checks, and the
totals of the bench from data/ch79/bench.json, which tb/chase/run_chase.py writes
and checks.

A field element is the integer whose bits are its coordinates, the coordinate of 1
in the lowest bit. GF(8) uses a^3 = a + 1 and GF(32) uses a^5 = a^2 + 1.
"""

import json
import math
import sys
from itertools import combinations, permutations
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data" / "ch79"


def show(label, value, stated):
    good = str(value) == str(stated)
    print(f"{label}: {value} (chapter: {stated}) {'ok' if good else 'DIFFERS'}")
    if not good:
        sys.exit(1)


def words(values):
    return " ".join(str(v) for v in values)


# GF(32)

def product(a, b):
    out = 0
    for k in range(5):
        if b >> k & 1:
            out ^= a << k
    for k in range(8, 4, -1):
        if out >> k & 1:
            out ^= 0b100101 << (k - 5)
    return out


def power(a, n):
    out = 1
    for _ in range(n):
        out = product(out, a)
    return out


LABELS = [power(2, 30 - i) for i in range(31)] + [0]
CUBE = [power(x, 3) for x in range(32)]
COLUMN = [1 << 10 | x << 5 | CUBE[x] for x in range(32)]      # {1, X, X^3} at the label X


def closed_form(syndrome):
    """The decoder of the text: a sorted list of labels, or None for a failure."""
    parity, s1, s3 = syndrome >> 10, syndrome >> 5 & 31, syndrome & 31
    excess = s3 ^ CUBE[s1]
    if parity:
        return [s1] if excess == 0 else None
    if s1 == 0:
        return [] if s3 == 0 else None
    k, y, trace = quadratic(s1, s3)
    if trace:
        return None
    return sorted([product(s1, y), product(s1, y) ^ s1])


def quadratic(s1, s3):
    k = product(s3 ^ CUBE[s1], power(CUBE[s1], 30))
    y = k ^ power(k, 4) ^ power(k, 16)
    return k, y, y ^ power(k, 2) ^ power(k, 8)


def table():
    out = {}
    for weight in range(3):
        for places in combinations(range(32), weight):
            s = 0
            for x in places:
                s ^= COLUMN[x]
            if s in out:
                return None
            out[s] = list(places)
    return out


def hand_example():
    labels = [5, 7, 6, 3, 4, 2, 1, 0]
    values = [-6, -2, 5, 1, 7, 4, 3, 6]
    z = [int(v < 0) for v in values]
    r = [abs(v) for v in values]
    show("hand: decisions", words(z), "1 1 0 0 0 0 0 0")
    horner, trail = 0, []
    cells, rows = [], []
    for i in range(8):
        if i < 7:
            horner = horner << 1
            horner = (horner ^ 0b1011 if horner & 8 else horner) ^ z[i]
        trail.append(horner)
        cells = sorted(cells + [(r[i], i)])[:2]
        rows.append("/".join(str(labels[j]) for _, j in cells))
    show("hand: Horner", words(trail), "1 3 6 7 5 1 2 2")
    show("hand: labels in the cells", words(rows), "5 7/5 7/6 3/7 3/7 3/7 3/7 3/7")
    show("hand: parity", sum(z) % 2, 0)
    tested = [j for _, j in cells]
    out = []
    for k in range(4):
        g = k ^ k >> 1
        flips = {tested[j] for j in range(2) if g >> j & 1}
        s, parity = horner, len(flips) % 2
        for j in flips:
            s ^= labels[j]
        if parity:
            flips = flips ^ {labels.index(s)}
            out.append("+".join(str(labels[j]) for j in sorted(flips)) + "=" + str(sum(r[j] for j in flips)))
        else:
            out.append("none" if s else "-")
    show("hand: candidates", words(out), "none 3+1=4 none 5+7=8")
    # the word of the second pass: the winner of the first with a wrong bit at the label 7
    show("hand: decided word", words(b ^ (x in (3, 1)) for b, x in zip(z, labels)), "1 1 0 1 0 0 1 0")
    show("hand: patterns {}, {3}, {3, 7}, {7} when the syndrome is 1, 7",
         words([7, 7 ^ 3, 7 ^ 3 ^ 7, 7 ^ 7]), "7 4 3 0")


def labels_and_cases():
    x, seen = 18, []
    for _ in range(32):
        seen.append(x)
        x = 0 if x == 1 else x >> 1 ^ (18 if x & 1 else 0)
    show("labels by the shift", "same" if seen == LABELS else "different", "same")
    show("first labels", words(LABELS[:6]), "18 9 22 11 23 25")
    show("last labels", words(LABELS[-6:]), "16 8 4 2 1 0")
    known = table()
    show("patterns of at most two errors", 1 + 32 + math.comb(32, 2), 529)
    show("their syndromes, all different", len(known), 529)
    show("syndromes", 1 << 11, 2048)
    show("syndromes without a codeword within distance 2", 2048 - len(known), 1519)
    show("closed form against the table, syndromes that differ",
         sum(closed_form(s) != known.get(s) for s in range(2048)), 0)
    six = [18, 9, 22, 11, 21, 19]
    show("six labels, sum", x_sum(six), 0)
    show("six labels, sum of cubes", x_sum(CUBE[x] for x in six), 0)

    # the inner decoder on 31 positions, completed by the parity bit
    inner = {}
    for weight in range(3):
        for places in combinations(range(1, 32), weight):
            inner[x_sum(COLUMN[x] & 1023 for x in places)] = list(places)
    different = accepted = 0
    for s in range(2048):
        found = inner.get(s & 1023)
        if found is not None:
            accepted += 1
            found = sorted(found + [0] * ((len(found) + (s >> 10)) % 2))
            if len(found) > 2:
                found = None
        different += found != known.get(s)
    show("inner decoder with the plausibility test, syndromes that differ", different, 0)
    show("syndromes accepted without the test", accepted, 994)
    show("of these with three flips", accepted - 529, 465)


def x_sum(values):
    out = 0
    for v in values:
        out ^= v
    return out


def examples():
    s1, s3 = 18 ^ 5, CUBE[18] ^ CUBE[5]
    show("example: S1 and S3", words([s1, s3]), "23 9")
    show("example: cube, excess, inverse", words([CUBE[s1], s3 ^ CUBE[s1], power(CUBE[s1], 30)]), "27 18 31")
    k, y, trace = quadratic(s1, s3)
    show("example: k and its powers 4 and 16", words([k, power(k, 4), power(k, 16)]), "29 25 20")
    show("example: half-trace, trace", words([y, trace]), "16 0")
    show("example: labels", words([product(s1, y), product(s1, y) ^ s1]), "18 5")
    k, y, trace = quadratic(1, 2)
    show("failure: k, powers 4 and 16, half-trace, trace",
         words([k, power(k, 4), power(k, 16), y, trace]), "3 17 26 8 1")
    show("power 28 against the inverse of the cube",
         sum(power(s, 28) != power(CUBE[s], 30) for s in range(1, 32)), 0)
    show("three labels 1, 4 and 8: S1 and S3", words([1 ^ 4 ^ 8, CUBE[1] ^ CUBE[4] ^ CUBE[8]]), "13 17")
    k, y, trace = quadratic(13, 17)
    show("the same without the parity: k, half-trace, trace", words([k, y, trace]), "18 6 0")
    show("its two labels", words([product(13, y), product(13, y) ^ 13]), "11 6")


def restored():
    """Every candidate with a restored bit has come before without one."""
    small = {1 << 3 | x: [x] for x in range(8)}
    small[0] = []
    show("extended (8, 4) code: cases with a restored bit, not seen before",
         words(repeats(small, lambda x: 8 | x, 16, permutations(range(8), 3))), "4032 0")
    cells = [(18, 9, 22, 11), (0, 1, 2, 3), (5, 0, 31, 17), (30, 7, 12, 21)]
    show("extended (32, 21) code: the same", words(repeats(table(), lambda x: COLUMN[x], 2048, cells)), "4000 0")


def repeats(known, column, syndromes, choices):
    count = unseen = 0
    for cells in choices:
        for s in range(syndromes):
            clean = set()
            for k in range(1 << len(cells)):
                g = k ^ k >> 1
                tested = {x for j, x in enumerate(cells) if g >> j & 1}
                found = known.get(s ^ x_sum(column(x) for x in tested))
                if found is None:
                    continue
                flips = frozenset(tested ^ set(found))
                if tested & set(found):
                    count += 1
                    unseen += flips not in clean
                else:
                    clean.add(flips)
    return count, unseen


def timing():
    ps = range(1, 5)
    show("largest weight for p = 1 to 4", words((p + 2) * 15 for p in ps), "45 60 75 90")
    show("its bits", words(((p + 2) * 15).bit_length() for p in ps), "6 6 7 7")
    show("first bit out", words(38 + 2 ** p for p in ps), "40 42 46 54")
    show("last bit out", words(69 + 2 ** p for p in ps), "71 73 77 85")
    show("copy of the winner", words(36 + 2 ** p for p in ps), "38 40 44 52")
    show("the same for p = 5", 36 + 2 ** 5, 68)
    show("field multipliers for p = 3: columns, decoder, inverter", words([3, 3, 2, 3 + 3 + 2]), "3 3 2 8")


def wilson(k, n, z=1.96):
    q, d = k / n, 1 + z * z / n
    middle = (q + z * z / (2 * n)) / d
    half = z * math.sqrt(q * (1 - q) / n + z * z / (4 * n * n)) / d
    return middle - half, middle + half


def simulated():
    lines = (DATA / "simulation.txt").read_text().splitlines()
    c = {name: int(value) for name, value in (line.split() for line in lines)}
    n = c["words"]
    show("simulated words", n, 200000)
    ratio = 10 ** (c["decibels"] / 10)
    show("noise deviation in units of a", f"{math.sqrt(1 / (2 * 21 / 32 * ratio)):.4f}", "0.5507")
    show("the same in steps", f"{8 * math.sqrt(1 / (2 * 21 / 32 * ratio)):.2f}", "4.41")
    q = 0.5 * math.erfc(math.sqrt(21 / 32 * ratio))
    show("channel bit error rate, formula", f"{q:.4f}", "0.0347")
    right = sum(math.comb(32, j) * q ** j * (1 - q) ** (32 - j) for j in range(3))
    show("more than two errors in 32, formula", f"{1 - right:.4f}", "0.0985")
    for name, count, rate, low_high in (
            ("hard", 19664, "0.0983", "0.0970 0.0996"),
            ("chase", 1974, "0.0099", "0.0094 0.0103"),
            ("built", 2123, "0.0106", "0.0102 0.0111")):
        k = c[name + "_wrong"]
        show(f"{name}: wrong words", k, count)
        show(f"{name}: rate", f"{k / n:.4f}", rate)
        show(f"{name}: interval", words(f"{v:.4f}" for v in wilson(k, n)), low_high)
    low, high = wilson(c["hard_wrong"], n), wilson(c["built_wrong"], n)
    show("hard over built", f"{c['hard_wrong'] / c['built_wrong']:.1f}", "9.3")
    show("the same from the ends of the intervals", f"{low[0] / high[1]:.1f} {low[1] / high[0]:.1f}", "8.8 9.8")
    show("wrong with hard only, with built only", words([c["hard_only"], c["built_only"]]), "17592 51")
    show("wrong with built and not with real numbers, and the reverse",
         words([c["built_not_chase"], c["chase_not_built"]]), "483 334")
    more, fewer = c["built_not_chase"], c["chase_not_built"]
    half = 1.96 * math.sqrt(more + fewer - (more - fewer) ** 2 / n) / n
    show("difference of the two rates and half its interval, in units of 0.0001",
         f"{(more - fewer) / n * 1e4:.2f} {half * 1e4:.2f}", "7.45 2.80")
    show("words without a codeword: hard, built", words([c["hard_none"], c["built_none"]]), "17992 157")


def gates():
    d = json.loads((DATA / "chase_gates.json").read_text())["designs"]
    for label, stated in (
            ("chase_decoder P=2", "1096 106 188 20 320"),
            ("chase_decoder P=3", "1342 136 220 20 320"),
            ("chase_decoder P=4", "1575 146 250 20 320"),
            ("least_reliable P=3 RW=4 IW=5", "215 28 29 10 0"),
            ("gray_syndrome P=3 M=11", "114 26 14 6 0"),
            ("two_error_decoder", "321 33 26 20 0"),
            ("flip_weight P=3", "107 18 0 17 0"),
            ("syndrome_extended", "46 2 11 4 0"),
            ("locator_sequence", "24 6 6 5 0")):
        row = d[label]
        show(label + ": gates, inverters, flip-flops, depth, memory bits",
             words([row["two_input"], row["not"], row["flip_flops"], row["depth"], row["memory_bits"]]), stated)
    count = [d[f"chase_decoder P={p}"]["two_input"] for p in (2, 3, 4)]
    show("gates for one more position", words([count[1] - count[0], count[2] - count[1]]), "246 233")
    parts = [d["least_reliable P=3 RW=4 IW=5"], d["gray_syndrome P=3 M=11"], d["two_error_decoder"],
             d["flip_weight P=3"], d["syndrome_extended"], d["locator_sequence"], d["locator_sequence"]]
    show("gates of the parts, two label sequences", sum(p["two_input"] for p in parts), 851)


def bench():
    record = json.loads((DATA / "bench.json").read_text())
    totals = record["totals"]
    show("bench: syndromes", totals["3"]["result"]["syndromes"], 2048)
    show("bench: words for p = 1 to 4", words(t["result"]["words"] for t in totals.values()), "3003 3003 3003 3003")
    show("bench: clocks", words(t["result"]["clocks"] for t in totals.values()), "142437 142609 143501 141972")
    show("bench: disagreements",
         sum(v for t in totals.values() for k, v in t["result"].items() if k.startswith("wrong")), 0)
    for key, stated in (("failing", "1302 885 586 501"), ("tied_place", "1970 2030 2080 2091"),
                        ("tied_winner", "0 20 110 200"), ("restored", "532 822 1051 1296"),
                        ("over_half", "57 142 7 8")):
        show(f"bench: {key}", words(t["drawn"][key] for t in totals.values()), stated)
    show("bench: faults planted, faults seen",
         words([len(record["faults"]), sum(f["count"] > 0 for f in record["faults"])]), "14 14")
    show("bench: counts of the faults", words(f["count"] for f in record["faults"]),
         "4230 126 444 808 5107 10574 451 1229 2712 11615 992 496 713 48")


def main():
    hand_example()
    labels_and_cases()
    examples()
    restored()
    timing()
    simulated()
    gates()
    bench()
    print("All chapter 79 numbers reproduced.")


if __name__ == "__main__":
    main()
