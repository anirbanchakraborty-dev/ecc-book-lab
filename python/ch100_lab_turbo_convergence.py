"""Recompute the numbers of chapter 100 of Error Correction Coding, "Lab: Turbo Convergence".

    python3 python/ch100_lab_turbo_convergence.py

Each number is computed again from the records in data/ch100/, which ch100_simulation.py writes, and
compared with the value that data/ch100/stated.txt gives for the chapter. The program prints every line
and exits with 1 if one differs.

A loss is read at one Eb/N0 value. A parabola goes through the logarithms of the reference decoder's
block error rates at the three Eb/N0 values of a run, and the loss is the distance from the value of the
reading back to the place where the parabola has the rate of the other decoder. The 95% interval moves the
logarithm of the ratio of the two rates by 1.96 standard deviations, which come from the blocks that only
one of the two decoders leaves wrong. The parabola is taken as exact.

It needs Python 3.10 or later and its standard library.
"""

import math
import sys
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch100"
sys.path.insert(0, str(LAB / "tb" / "turbo"))
sys.dont_write_bytecode = True

from siso_model import bounds, needed_start  # noqa: E402

STATED, USED, WRONG = {}, set(), []
UNIT, WHOLE = "k32:8:6:8:11", "w:8:6:8:11"
SHORT, LONG = ("sweep", 1024), ("long", 6144)


def show(label, value):
    stated = STATED.get(label, "nothing")
    USED.add(label)
    good = str(value) == stated
    print(f"{label}: {value} (chapter: {stated}) {'ok' if good else 'DIFFERS'}")
    if not good:
        WRONG.append(label)


def head(title):
    print(f"== {title}")


def rows(name):
    return [row.split() for row in (DATA / name).read_text().splitlines() if row[0] != "#"]


def read_records():
    counts, both = {}, {}
    for run, k, ratio, blocks, name, letter, *values in rows("errors.txt"):
        entry = counts.setdefault((run, int(k), float(ratio)), {}).setdefault(name, {"blocks": int(blocks)})
        entry[letter] = [int(v) for v in values]
    for run, k, ratio, name, *values in rows("pairs.txt"):
        key = (run, int(k), float(ratio))
        names = list(counts[key])
        for other, value in zip(names[names.index(name):], values):
            both[key, name, other] = both[key, other, name] = int(value)
    return counts, both


COUNTS, BOTH = read_records()


def wrong(key, name, iteration=None):
    values = COUNTS[key][name]["w"]
    return values[-1 if iteration is None else iteration - 1]


def rate(key, name, iteration=None):
    return wrong(key, name, iteration) / COUNTS[key][name]["blocks"]


def ratio_of(first, second, common):
    """The ratio second/first of two counts on the same blocks, and 1.96 deviations of its logarithm."""
    return second / first, 1.96 * math.sqrt((first + second - 2 * common) / (first * second))


def read_back(run, target, reference, iteration=None):
    """The Eb/N0 at which the reference decoder has the block error rate target, or None."""
    keys = sorted(key for key in COUNTS if key[:2] == run)[:3]
    x = [key[2] for key in keys]
    y = [math.log(rate(key, reference, iteration)) for key in keys]
    d1, d2 = (y[1] - y[0]) / (x[1] - x[0]), (y[2] - y[1]) / (x[2] - x[1])
    bend = (d2 - d1) / (x[2] - x[0])

    def curve(at):
        return y[0] + (at - x[0]) * d1 + (at - x[0]) * (at - x[1]) * bend

    goal, low, high = math.log(target), x[0], x[2]
    if not curve(high) <= goal <= curve(low):
        return None
    for _ in range(60):
        middle = (low + high) / 2
        low, high = (middle, high) if curve(middle) > goal else (low, middle)
    return low


def loss(run, at, name, reference="F"):
    """The loss in dB of a decoder at one Eb/N0 value with the ends of its interval, or None."""
    key = (*run, at)
    ratio, half = ratio_of(wrong(key, reference), wrong(key, name), BOTH[key, reference, name])
    places = [read_back(run, rate(key, reference) * ratio * math.exp(s * half), reference) for s in (0, -1, 1)]
    if None in places:
        return None
    return tuple(at - p for p in places)


def loss_text(run, at, name, reference="F"):
    found = loss(run, at, name, reference)
    if not found:
        return "outside"
    return f"{found[0]:.3f} +- {(found[2] - found[1]) / 2:.3f}"


def curves():
    out = {}
    for ratio, name, x, info, score in rows("curves.txt"):
        out.setdefault((name, float(ratio)), []).append((float(x), float(info), float(score)))
    return out


CURVES = curves()


def after(name, ratio, x):
    """The transfer curve of a decoder, with straight lines between its points."""
    points = CURVES[name, ratio]
    for (x0, y0, _), (x1, y1, _) in zip(points, points[1:]):
        if x <= x1:
            return y0 + (x - x0) / (x1 - x0) * (y1 - y0)
    return points[-1][1]


def smallest_gap(name, ratio):
    return min(y - x for x, y, _ in CURVES[name, ratio] if x <= 0.98)


def threshold(name):
    ratios = sorted(ratio for one, ratio in CURVES if one == name)
    for a, b in zip(ratios, ratios[1:]):
        low, high = smallest_gap(name, a), smallest_gap(name, b)
        if low < 0 <= high:
            return a - low * (b - a) / (high - low)
    return None


def staircase(name, ratio, steps):
    x, out = 0.0, []
    for _ in range(steps):
        x = after(name, ratio, x)
        out.append(x)
    return out


def crossing(name, ratio):
    x = 0.0
    for _ in range(4000):
        x = after(name, ratio, x)
    return x


def paths():
    out = {}
    for k, ratio, name, half, info, score, factor, best in rows("paths.txt"):
        out.setdefault((int(k), name), []).append((float(info), float(score), float(factor), float(best)))
    return out


PATHS = paths()


def values(name, half):
    return {int(j): (int(good), int(bad)) for _, _, one, h, j, good, bad in rows("values.txt")
            if one == name and int(h) == half}


def llr_of_one(k, ratio):
    return 4 * k / (3 * k + 12) * 10 ** (ratio / 10)


def entropy(p):
    return -p * math.log2(p) - (1 - p) * math.log2(1 - p)


def score(good, bad, value):
    """The average score of values that all claim the LLR value and are right good times and wrong bad times."""
    return 1 - (good * math.log2(1 + math.exp(-value)) + bad * math.log2(1 + math.exp(value))) / (good + bad)


def small_examples():
    head("small examples")
    ratio, half = ratio_of(20, 26, 18)
    apart = 1.96 * math.sqrt(1 / 20 + 1 / 26)
    show("two decoders on 1000 blocks, ratio and interval on the same blocks",
         f"{ratio:.2f} {ratio * math.exp(-half):.2f} {ratio * math.exp(half):.2f}")
    show("the interval for two sets of blocks", f"{ratio * math.exp(-apart):.2f} {ratio * math.exp(apart):.2f}")
    show("value 2, right 24 times and wrong 8 times, real LLR", f"{math.log(3):.3f}")
    show("its information, its score, its score as ln 3",
         f"{1 - entropy(0.25):.4f} {score(24, 8, 2):.4f} {score(24, 8, math.log(3)):.4f}")
    claimed = 1 / (1 + math.exp(-2))
    divergence = 0.75 * math.log2(0.75 / claimed) + 0.25 * math.log2(0.25 / (1 - claimed))
    show("the divergence of the two distributions", f"{divergence:.4f}")
    show("value 1 right 6 of 10, value 3 right 9 of 10, information and score",
         f"{1 - (entropy(0.6) + entropy(0.9)) / 2:.4f} {(score(6, 4, 1) + score(9, 1, 3)) / 2:.4f}")
    show("received values 0.62, -1.30, 4.10 and 0.05 in steps of 1/8 within 31",
         " ".join(str(max(-31, min(31, round(8 * y)))) for y in (0.62, -1.3, 4.1, 0.05)))


def setting():
    head("setting")
    show("LLR of a received value of 1 at 0.4 dB, k = 6144", f"{llr_of_one(6144, 0.4):.3f}")
    show("blocks for the error rates", f"{sum(next(iter(d.values()))['blocks'] for d in COUNTS.values()):,}")
    theirs = [r.split() for r in (LAB / "data" / "ch99" / "errors.txt").read_text().splitlines()]
    show("rows of the project's record found again", sum(r in theirs for r in rows("check.txt")))
    places = {}
    for name in ("F", WHOLE, UNIT):
        low, high = (math.log(rate((*SHORT, x), name)) for x in (0.8, 1.0))
        places[name] = 0.8 + 0.2 * (low - math.log(0.01)) / (low - high)
    show("rounding and windows at a block error rate of 0.01, read as in the project",
         f"{places[WHOLE] - places['F']:.3f} {places[UNIT] - places[WHOLE]:.3f}")


def iterations():
    head("iterations")
    for ratio in (0.6, 0.8, 1.0):
        for name in ("F", UNIT):
            key = (*SHORT, ratio)
            show(f"{key[1]} {ratio} {name} rates after iterations 2, 4, 6, 8",
                 " ".join(f"{rate(key, name, i):.2g}" for i in (2, 4, 6, 8)))
    for run, ratios in ((SHORT, (0.6, 0.8, 1.0)), (LONG, (0.4, 0.5))):
        for ratio in ratios:
            for name in ("F", UNIT):
                key = (*run, ratio)
                entry = COUNTS[key][name]
                a, b = entry["w"][7], entry["w"][5]
                factor, half = ratio_of(a, b, b - entry["m"][5])
                show(f"{run[1]} {ratio} {name} blocks wrong after 6 and 8, ratio",
                     f"{b} {a} {factor:.2f} {factor * math.exp(-half):.2f} {factor * math.exp(half):.2f}")
    for name in ("F", UNIT):
        for run, ratio in ((SHORT, 0.8), (LONG, 0.5)):
            at = read_back(run, rate((*run, ratio), name, 6), name)
            show(f"{run[1]} {ratio} {name} loss of 6 against 8 iterations", f"{ratio - at:.3f}" if at else "outside")
    key = ("series", 1024, 0.8)
    show("1024 0.8 wrong blocks of the unit after 8 to 12 iterations", " ".join(str(wrong(key, UNIT, i)) for i in range(8, 13)))
    show("1024 0.8 wrong blocks of F after 8 iterations", wrong(key, "F", 8))
    key = ("series", 6144, 0.5)
    show("6144 0.5 wrong blocks of the unit after 8 to 12 iterations", " ".join(str(wrong(key, UNIT, i)) for i in range(8, 13)))
    show("6144 0.5 wrong blocks of F after 8 iterations", wrong(key, "F", 8))
    for k, ratio in ((1024, 0.8), (1024, 1.0), (6144, 0.5)):
        key = ("series", k, ratio)
        show(f"{k} {ratio} F wrong blocks after 8, 12 and 16", " ".join(str(wrong(key, "F", i)) for i in (8, 12, 16)))
    show("clocks of 8 and 6 iterations, Mbit/s at 500 MHz",
         f"{16 * 1064} {12 * 1064} {1024 * 500 / (16 * 1064):.1f} {1024 * 500 / (12 * 1064):.1f}")


def stopping():
    head("stopping")
    for k, ratios in ((1024, (0.4, 0.6, 0.8, 1.0)), (6144, (0.3, 0.4, 0.5))):
        for ratio in ratios:
            for name in ("F", WHOLE, UNIT):
                entry = COUNTS["series", k, ratio][name]
                blocks = entry["blocks"]
                show(f"{k} {ratio} {name} iterations with agreement and with a perfect check, wrong with agreement and after 16",
                     f"{entry['a'][0] / 2 / blocks:.2f} {entry['i'][0] / 2 / blocks:.2f} {entry['a'][1]} {entry['w'][-1]}")
    entry = COUNTS["series", 1024, 1.0][UNIT]
    show("1024 1.0 unit, wrong with agreement per block", f"{entry['a'][1] / entry['blocks']:.4f}")
    show("1024 1.0 unit, wrong after 8 iterations", entry["w"][7])


def windows():
    head("windows")
    for start in "ket":
        for width in (8, 16, 32, 64, 128):
            name = f"{start}{width}:8:6:8:11"
            if name in COUNTS[*SHORT, 0.8]:
                show(f"1024 0.8 {start}{width} wrong blocks, loss",
                     f"{wrong((*SHORT, 0.8), name)}, {loss_text(SHORT, 0.8, name)}")
            if name in COUNTS[*LONG, 0.5]:
                show(f"6144 0.5 {start}{width} wrong blocks, loss",
                     f"{wrong((*LONG, 0.5), name)}, {loss_text(LONG, 0.5, name)}")
    show("1024 0.8 F and whole", f"{wrong((*SHORT, 0.8), 'F')} {wrong((*SHORT, 0.8), WHOLE)}")
    show("6144 0.5 F and whole", f"{wrong((*LONG, 0.5), 'F')} {wrong((*LONG, 0.5), WHOLE)}")
    show("losses of whole at 1024 0.8 and 6144 0.5", f"{loss_text(SHORT, 0.8, WHOLE)}, {loss_text(LONG, 0.5, WHOLE)}")
    show("1024 0.8 t16 and k32, blocks wrong in both", BOTH[(*SHORT, 0.8), "t16:8:6:8:11", UNIT])
    a, b = wrong((*SHORT, 0.8), UNIT), wrong((*SHORT, 0.8), "t16:8:6:8:11")
    factor, half = ratio_of(a, b, BOTH[(*SHORT, 0.8), "t16:8:6:8:11", UNIT])
    show("1024 0.8 ratio of t16 to k32", f"{factor:.2f} {factor * math.exp(-half):.2f} {factor * math.exp(half):.2f}")
    for run, ratio in ((SHORT, 0.8), (SHORT, 1.0), (LONG, 0.5)):
        key, other = (*run, ratio), "t32:8:6:8:11"
        factor, half = ratio_of(wrong(key, WHOLE), wrong(key, other), BOTH[key, other, WHOLE])
        show(f"{run[1]} {ratio} ratio of t32 to whole",
             f"{factor:.2f} {factor * math.exp(-half):.2f} {factor * math.exp(half):.2f}")
    show("floating-point log-MAP at 6144 0.3, wrong blocks of L and F",
         f"{wrong((*LONG, 0.3), 'L')} {wrong((*LONG, 0.3), 'F')}")
    show("its lead over F", f"{-loss(LONG, 0.3, 'L')[0]:.3f}")


def quantization():
    head("quantization")
    tried = {}
    for bits, gain, count, blocks in rows("steps.txt"):
        tried.setdefault(bits, []).append((gain, int(count)))
    show("blocks of the runs for the steps", blocks)
    for bits in "F6543":
        show(f"steps tried for {bits}", " ".join(f"{gain}:{count}" for gain, count in tried[bits]))
    for name in (WHOLE, "w:8:6:9:12", "w:8:6:11:16", "w:6:5:11:16", "w:3:4:11:16", "w:1.5:3:11:16", "w:8:6:7:11", "w:8:6:6:10",
                 "w:8:6:8:10", "w:8:6:8:9", "w:6:5:7:10", "w:3:4:6:9", UNIT, "k32:6:5:7:10", "k32:4:5:6:10", "k32:3:4:6:9",
                 "k16:6:5:7:10"):
        show(f"1024 0.8 {name} wrong blocks, loss", f"{wrong((*SHORT, 0.8), name)}, {loss_text(SHORT, 0.8, name)}")
    show("1024 1.0 F, whole, 8:6:7:11, 8:6:8:10", " ".join(str(wrong((*SHORT, 1.0), n)) for n in ("F", WHOLE, "w:8:6:7:11", "w:8:6:8:10")))
    show("6144 0.5 k32:6:5:7:10", loss_text(LONG, 0.5, "k32:6:5:7:10"))
    for v, q in ((127, 31), (63, 15), (31, 31), (31, 15), (31, 7), (255, 31), (63, 31), (58, 31)):
        start = needed_start(v, q)[0]
        most = max(x for x in bounds(start, v, q).values() if isinstance(x, int))
        show(f"sums up to {v} and parity values up to {q}, start, largest difference, bits",
             f"{start} {most} {most.bit_length() + 1}")
    first, narrow, window = (loss(SHORT, 0.8, n)[0] for n in (WHOLE, "w:6:5:7:10", UNIT))
    show("sum of the three parts for k32:6:5:7:10", f"{narrow + window - first:.3f}")
    window = loss(SHORT, 0.8, "k16:8:6:8:11")[0]
    show("sum of the three parts for k16:6:5:7:10", f"{narrow + window - first:.3f}")


def chart():
    head("chart")
    for name in ("L", "F", WHOLE, "t32:8:6:8:11", "w:6:5:7:10", "w:3:4:6:9", "e64:8:6:8:11", "e32:8:6:8:11", "e16:8:6:8:11"):
        at = threshold(name)
        show(f"threshold of {name}", f"{at:.3f}" if at is not None else "none up to 0.7")
    base = threshold("F")
    show("shifts from F of L, whole, t32, w:6:5:7:10, w:3:4:6:9",
         " ".join(f"{threshold(n) - base:.3f}" for n in ("L", WHOLE, "t32:8:6:8:11", "w:6:5:7:10", "w:3:4:6:9")))
    show("losses at 1024 0.8 of w:6:5:7:10 and w:3:4:6:9",
         f"{loss_text(SHORT, 0.8, 'w:6:5:7:10')}, {loss_text(SHORT, 0.8, 'w:3:4:6:9')}")
    for name in ("L", "F", WHOLE, "e32:8:6:8:11"):
        points = {x: (y, s) for x, y, s in CURVES[name, 0.4]}
        show(f"0.4 dB {name} information and score at 0, 0.5 and 0.9",
             " ".join(f"{v:.4f}" for x in (0, 0.5, 0.9) for v in points[x]))
    show("0.4 dB, where the curves of e32 and e64 cross the diagonal",
         " ".join(f"{crossing(n, 0.4):.3f}" for n in ("e32:8:6:8:11", "e64:8:6:8:11")))
    show("the loop with e32 after half iterations 8, 14 and 16, k = 6144",
         " ".join(f"{PATHS[6144, 'e32:8:6:8:11'][h - 1][0]:.3f}" for h in (8, 14, 16)))
    for name in ("L", "F", WHOLE):
        stairs = staircase(name, 0.4, 16)
        show(f"0.4 dB stairs of {name}, half iterations 1 to 4, 8, 12, 16",
             " ".join(f"{stairs[h - 1]:.3f}" for h in (1, 2, 3, 4, 8, 12, 16)))
        for k in (6144, 1024):
            loop = [p[0] for p in PATHS[k, name]]
            show(f"0.4 dB loop of {name}, k = {k}, the same half iterations",
                 " ".join(f"{loop[h - 1]:.3f}" for h in (1, 2, 3, 4, 8, 12, 16)))
        show(f"largest distance between stairs and loop of {name}, k = 6144",
             f"{max(abs(a - p[0]) for a, p in zip(stairs, PATHS[6144, name])):.3f}")
    show("0.4 dB loop of the unit, k = 6144", " ".join(f"{PATHS[6144, UNIT][h - 1][0]:.3f}" for h in (1, 2, 3, 4, 8, 12, 16)))


def claims():
    head("claims")
    unit = llr_of_one(6144, 0.4) / 8
    for name, half in (("L", 4), ("F", 1), ("F", 4), (UNIT, 4)):
        table = values(name, half)
        show(f"{name} half iteration {half}, claimed LLR of 8, 16 and 24 eighths and the LLR of the counts",
             " ".join(f"{unit * j:.2f}/{math.log(table[j][0] / table[j][1]):.2f}" for j in (8, 16, 24)))
        show(f"{name} half iteration {half}, 16 eighths right and wrong", f"{table[16][0]} {table[16][1]}")
    for name in ("L", "F", UNIT):
        show(f"{name} factors after half iterations 1, 4, 8, 12 and 16",
             " ".join(f"{PATHS[6144, name][h - 1][2]:.2f}" for h in (1, 4, 8, 12, 16)))
        show(f"{name} information, score and score with the factor after half iteration 1",
             " ".join(f"{PATHS[6144, name][0][c]:.4f}" for c in (0, 1, 3)))
    show("largest excess of a score over the information, all paths",
         f"{max(p[1] - p[0] for path in PATHS.values() for p in path):.5f}")


def exercises():
    head("exercises")
    runs = []
    for row in rows("exercises.txt"):
        if row[0] == ">":
            runs.append([])
        else:
            runs[-1].append(row)
    show("wrong blocks of the four decoders", " ".join(runs[0][4 * i][7] for i in range(4)))
    table = [[int(v) for v in row] for row in runs[0][16:]]
    show("blocks wrong in both, first with each", " ".join(map(str, table[0])))
    show("blocks wrong in both, k32 with k48 and with t24", f"{table[1][1]} {table[1][2]}")
    for label, a, b, c in (("k48", table[1][0], table[2][0], table[1][1]), ("t24", table[1][0], table[3][0], table[1][2])):
        factor, half = ratio_of(a, b, c)
        show(f"ratio of {label} to k32", f"{factor:.2f} {factor * math.exp(-half):.2f} {factor * math.exp(half):.2f}")
    show("information at 0 and 0.5 for F, e32 and t32", " ".join(row[0] for row in runs[1]))
    entry = COUNTS["series", 1024, 0.8][UNIT]
    for label, halves in (("agreement", entry["a"][0]), ("a perfect check", entry["i"][0])):
        clocks = halves / entry["blocks"] * 1064
        show(f"the unit at 0.8 dB, clocks with {label}, Mbit/s at 500 MHz", f"{clocks:.0f} {1024 * 500 / clocks:.1f}")


def main():
    for row in (DATA / "stated.txt").read_text().splitlines():
        if row and row[0] != "#":
            label, value = row.split(": ", 1)
            STATED[label] = value
    small_examples()
    setting()
    iterations()
    stopping()
    windows()
    quantization()
    chart()
    claims()
    exercises()
    for label in STATED:
        if label not in USED:
            print(f"{label}: not computed DIFFERS")
            WRONG.append(label)
    print(f"{len(WRONG)} numbers differ from the chapter." if WRONG else "All chapter 100 numbers reproduced.")
    return 1 if WRONG else 0


if __name__ == "__main__":
    sys.exit(main())
