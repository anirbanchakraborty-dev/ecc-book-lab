"""Recompute the numbers of chapter 88 of Error Correction Coding, "Case Study: Viterbi in Standards
and Read Channels".

The values that the chapter states are in data/ch88/stated.txt. This script computes each one again,
from the generators, patterns, frame sizes and targets that the chapter gives or from the counts that
ch88_simulation.py recorded in data/ch88/, prints both side by side, and stops with an error at the
first difference. It needs Python 3.10 or later and only its standard library.
"""

import math
import sys
from itertools import combinations, product
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data" / "ch88"
STATED = {}
USED = set()


def read_stated():
    """The stated values, one "label: value" to a line. A line that starts with # is a comment."""
    for line in (DATA / "stated.txt").read_text(encoding="utf-8").splitlines():
        if line and not line.startswith("#"):
            label, value = line.split(": ", 1)
            STATED[label] = value


def show(label, value):
    """Print a computed value beside the stated one and stop if they differ."""
    stated = STATED.get(label, "not stated")
    good = stated == value
    print(f"{label}: {value} (chapter: {stated}) {'ok' if good else 'DIFFERS'}")
    USED.add(label)
    if not good:
        sys.exit(1)


def record(name):
    """The lines of a record of ch88_simulation.py, each as a list of words."""
    lines = (DATA / (name + ".txt")).read_text(encoding="utf-8").splitlines()
    return [line.split() for line in lines if not line.startswith("#")]


def q_function(x):
    return math.erfc(x / math.sqrt(2)) / 2


def spread(wrong, squares, blocks, bits):
    """The error rate and half the width of its 95 percent interval, from the counts per block."""
    return wrong / bits, 1.96 * math.sqrt(squares - wrong * wrong / blocks) / bits


def ten(x, digits=2):
    """A number as mantissa and power of ten."""
    return f"{x:.{digits}e}"


# ---- convolutional codes ----

def parity(x):
    return bin(x).count("1") % 2


def encode(message, generators, memory):
    """The outputs of the encoder, one list for each generator. The register holds the newest bit
    first and starts at zero."""
    state, out = 0, [[] for _ in generators]
    for bit in message:
        register = (bit << memory) | state
        for row, g in zip(out, generators):
            row.append(parity(register & g))
        state = register >> 1
    return out


def free_distance(generators, memory, rows):
    """The least number of sent ones on a path that leaves the zero state and returns to it, over
    every place of the pattern at which it can leave."""
    period, states, best = len(rows[0]), 1 << memory, 10**6

    def weight(register, step):
        return sum(parity(register & g) for g, row in zip(generators, rows) if row[step % period])

    for start in range(period):
        reach = [10**6] * states
        reach[states >> 1] = weight(states, start)
        step = start
        while min(reach) < best:
            step += 1
            after = [10**6] * states
            for state in range(1, states):
                if reach[state] < best:
                    for bit in (0, 1):
                        register = (bit << memory) | state
                        sent = reach[state] + weight(register, step)
                        after[register >> 1] = min(after[register >> 1], sent)
            best = min(best, after[0])
            after[0] = 10**6
            reach = after
    return best


def row(text):
    return [int(c) for c in text]


PATTERNS = {"1/2": ("1", "1"), "2/3": ("10", "11"), "3/4": ("101", "110"),
            "5/6": ("10101", "11010"), "7/8": ("1000101", "1111010")}
STATED_RATIO = {"1/2": 4.5, "2/3": 5.0, "3/4": 5.5, "5/6": 6.0, "7/8": 6.4}


def digits(bits):
    return "".join(str(b) for b in bits)


def part_wifi():
    print("-- one code, two orders --")
    message = [1, 0, 1, 1, 0, 0]
    x, y = encode(message, (0o171, 0o133), 6)
    show("X from 171", digits(x))
    show("Y from 133", digits(y))
    first, second = PATTERNS["3/4"]
    dvb, wifi = [], []
    for t in range(6):
        pair = [(first, x), (second, y)]
        dvb += [bits[t] for pattern, bits in pair if pattern[t % 3] == "1"]
        wifi += [bits[t] for pattern, bits in reversed(pair) if pattern[t % 3] == "1"]
    show("DVB sends", digits(dvb))
    show("Wi-Fi sends", digits(wifi))
    show("places that differ", " ".join(str(i + 1) for i in range(8) if dvb[i] != wifi[i]))
    bits = 16 + 8 * 1000 + 6
    symbols = -(-bits // 216)
    show("bits before the padding", str(bits))
    show("OFDM symbols", str(symbols))
    show("padding", str(symbols * 216 - bits))
    show("coded bits", str(symbols * 288))
    taps, state, period = 0, [1] * 7, 0
    while True:
        state = [state[6] ^ state[3]] + state[:6]
        period += 1
        if state == [1] * 7:
            break
    show("scrambler period", str(period))


def part_dvb():
    print("-- the satellite table --")
    show("outer code in decibels", f"{10 * math.log10(204 / 188):.2f}")
    show("rate 3/4 with the outer code", f"{0.75 * 188 / 204:.4f}")
    show("Mbit/s at 27.5 million symbols", f"{2 * 27.5 * 0.75 * 188 / 204:.2f}")
    for words in record("satellite"):
        name, ratio, bits, wrong, squares = words[0], *map(float, words[1:])
        rows = [row(p) for p in PATTERNS[name]]
        show(f"free distance at rate {name}", str(free_distance((0o171, 0o133), 6, rows)))
        show(f"ratio left at rate {name}", f"{STATED_RATIO[name] - 0.8 - 0.36:.2f}")
        assert abs(STATED_RATIO[name] - 1.16 - ratio) < 1e-9 and bits == 8e7
        rate, half = spread(wrong, squares, bits / 4000, bits)
        show(f"wrong bits at rate {name}", f"{wrong:.0f}")
        show(f"error rate at rate {name}", f"{ten(rate)} +- {ten(half)}")


# ---- the speech frame ----

def speech_parity(d):
    """The three parity bits of the first 50 bits: with them the polynomial leaves the remainder
    D^2 + D + 1 when it is divided by D^3 + D + 1."""
    rest = 0
    for bit in d + [0, 0, 0]:
        rest = (rest << 1) | bit
        if rest & 8:
            rest ^= 11
    rest ^= 7
    return [rest >> 2, rest >> 1 & 1, rest & 1]


def part_speech():
    print("-- the speech frame --")
    show("class 1", str(50 + 132))
    show("encoder steps", str(50 + 3 + 132 + 4))
    show("sent bits", str(2 * 189 + 78))
    show("parity of the zero word", digits(speech_parity([0] * 50)))
    show("parity of a one in first place", digits(speech_parity([1] + [0] * 49)))
    show("parity of a one in last place", digits(speech_parity([0] * 49 + [1])))
    single = {tuple(speech_parity([int(i == j) for i in range(50)])) for j in range(50)}
    show("single errors that keep the parity", str(int((1, 1, 1) in single)))
    pairs = 0
    zero = speech_parity([0] * 50)
    marks = [tuple(a ^ b for a, b in zip(zero, speech_parity([int(i == j) for i in range(50)])))
             for j in range(50)]
    for i, j in combinations(range(50), 2):
        pairs += marks[i] == marks[j]
    show("pairs of errors that keep the parity", f"{pairs} of {50 * 49 // 2}")
    place = {}
    for k in range(91):
        place[2 * k], place[2 * k + 1] = k, 184 - k
    show("steps of ranks 0 to 5", " ".join(str(place[k]) for k in range(6)))
    show("ranks 0 to 49 fill steps", f"0 to {place[48]} and {place[49]} to {place[1]}")
    show("steps of ranks 180 and 181", f"{place[180]} {place[181]}")
    spots = {(k % 8, 2 * (49 * k % 57) + k % 8 // 4) for k in range(456)}
    show("places filled by the interleaver", str(len(spots)))
    show("coded bits in one of the eight blocks", str(sum(s[0] == 0 for s in spots)))
    show("place of coded bits 0 to 3", " ".join(f"({k % 8},{2 * (49 * k % 57) + k % 8 // 4})"
                                                for k in range(4)))
    show("free distance of 23 and 33", str(free_distance((0o23, 0o33), 4, [[1], [1]])))
    best = part_patterns()
    show("best free distance with three bits in 22 left out", str(best))
    show("free distance with the pattern used", str(free_distance(
        (0o23, 0o33), 4, [row("11111111111"), row("01010111111")])))
    show("bits left out", f"{24 * 3} of {2 * 264}")


def part_patterns():
    """The largest free distance over every choice of three places in a period of 22 coded bits."""
    best = 0
    for cut in combinations(range(22), 3):
        rows = [[1] * 11, [1] * 11]
        for place in cut:
            rows[place % 2][place // 2] = 0
        best = max(best, free_distance((0o23, 0o33), 4, rows))
    return best


def part_speech_counts():
    print("-- the speech frame on the noisy channel --")
    first = {}
    for words in record("speech"):
        plan, ratio, frames = words[0], words[1], int(words[2])
        counts = list(map(int, words[3:14]))
        name = f"{'classes' if plan == '0' else 'one protection'} at {ratio} dB"
        assert frames == 1000000 and sum(map(int, words[14:])) == counts[6]
        for part, (label, size) in enumerate((("ranks 0 to 49", 50), ("ranks 50 to 181", 132),
                                              ("ranks 182 to 259", 78), ("all ranks", 260))):
            rate, half = spread(counts[2 * part], counts[2 * part + 1], frames, frames * size)
            show(f"{name}, {label}", f"{ten(rate)} +- {ten(half)}")
        first[plan, ratio] = counts[8]
        if ratio == "0" and plan == "0":
            every, missed = counts[6], counts[10] / counts[8]
        if ratio == "0" and plan == "1":
            every /= counts[6]
        show(f"{name}, frames wrong in ranks 0 to 49", str(counts[8]))
        if plan == "0":
            show(f"{name}, frames that fail the check", str(counts[9]))
            show(f"{name}, wrong frames that pass", str(counts[10]))
            wrong = q_function(math.sqrt(2 * 10 ** (float(ratio) / 10)))
            show(f"uncoded error rate at {ratio} dB", ten(wrong))
    for ratio in ("0", "1", "2"):
        show(f"frames wrong in ranks 0 to 49, ratio at {ratio} dB",
             f"{first['1', ratio] / first['0', ratio]:.1f}")
    show("wrong bits of all ranks, classes over one protection at 0 dB", f"{every:.1f}")
    show("share of the wrong frames that pass at 0 dB", f"{100 * missed:.1f} percent")


# ---- IS-95 ----

def part_cdma():
    print("-- the cellular codes --")
    show("free distance of 753 and 561", str(free_distance((0o753, 0o561), 8, [[1], [1]])))
    show("free distance of 557, 663 and 711",
         str(free_distance((0o557, 0o663, 0o711), 8, [[1], [1], [1]])))
    for name, value in (("171 and 133", 10 / 2), ("753 and 561", 12 / 2), ("557, 663 and 711", 18 / 3)):
        show(f"rate times free distance of {name}", f"{value:.0f}, {10 * math.log10(value):.2f} dB")
    for data, check, repeat, speed in ((172, 12, 1, 9600), (80, 8, 2, 4800), (40, 0, 4, 2400),
                                       (16, 0, 8, 1200)):
        bits = data + check + 8
        show(f"frame at {speed} bit/s", f"{bits} bits, {2 * bits} symbols, {2 * bits * repeat} sent")
        show(f"cost of the tail at {speed} bit/s", f"{10 * math.log10(bits / (bits - 8)):.2f} dB")
    show("reverse symbols each second", str(3 * 192 * 50))
    table = {}
    for words in record("memory"):
        name, ratio = words[0], words[1]
        bits, wrong, squares = map(int, words[2:])
        rate, half = spread(wrong, squares, bits / 4000, bits)
        table[name, ratio] = rate
        show(f"{name} at {ratio} dB", f"{wrong} of {bits}, {ten(rate)} +- {ten(half)}")
    for name in ("753,561", "557,663,711"):
        show(f"171,133 over {name} at 2.5 dB", f"{table['171,133', '2.5'] / table[name, '2.5']:.1f}")


# ---- partial response ----

TARGETS = {"1 - D^2": (1, 0, -1), "1 + D - D^2 - D^3": (1, 1, -1, -1),
           "1 + 2D - 2D^3 - D^4": (1, 2, 0, -2, -1)}
TEN_BITS = [1, 0, 0, 1, 1, 0, 0, 1, 1, 0]
TEN_SAMPLES = [1.3, 0.3, -0.3, 1.5, -0.8, -1.1, 0.4, -1.8, 1.7, 0.4]


CROWDED = ((1, 1), (3, -1), (4, 1), (5, -1))


def pulse(t):
    """The read pulse of one transition, two bit times wide at half its height."""
    return 1 / (1 + (2 * t / 2) ** 2)


def read_signal(transitions, t):
    """The sum of the pulses of transitions given as (time, sign)."""
    return sum(sign * pulse(t - at) for at, sign in transitions)


def least_distance(taps):
    """The least squared distance between the noiseless samples of two written sequences that differ
    first at one bit and last at a later or the same one. It is a shortest path through the states
    of m differences of -1, 0 or 1, and such a path visits no state twice."""
    m = len(taps) - 1
    states = list(product((-1, 0, 1), repeat=m))
    zero = (0,) * m
    reach = {s: math.inf for s in states}
    reach[(1,) + (0,) * (m - 1)] = taps[0] ** 2
    best = math.inf
    for _ in range(len(states)):
        after = dict(reach)
        for s in states:
            if s != zero and reach[s] < math.inf:
                for e in (-1, 0, 1):
                    value = taps[0] * e + sum(h * x for h, x in zip(taps[1:], s))
                    to = (e,) + s[:-1]
                    after[to] = min(after[to], reach[s] + value * value)
        reach = after
        best = min(best, reach[zero])
    return 4 * best


def samples(bits, taps):
    """The noiseless samples of a written bit string, with the level -1 before it."""
    level = [-1] * (len(taps) - 1) + [2 * b - 1 for b in bits]
    return [sum(h * level[t + len(taps) - 1 - j] for j, h in enumerate(taps))
            for t in range(len(bits))]


def cost(y, bits, taps):
    return sum((a - b) ** 2 for a, b in zip(y, samples(bits, taps)))


def least(y, taps):
    """The least cost over every written bit string and the strings that reach it."""
    table = [(cost(y, bits, taps), bits) for bits in product((0, 1), repeat=len(y))]
    low = min(c for c, _ in table)
    return low, {bits for c, bits in table if c == low}


def part_targets():
    print("-- the targets --")
    show("pulse at 0 to 4 bit times", " ".join(f"{pulse(t):.2f}" for t in range(5)))
    show("read signal at the four transitions",
         " ".join(f"{read_signal(CROWDED, t):.2f}" for t, _ in CROWDED))
    for name, taps in TARGETS.items():
        energy = sum(h * h for h in taps)
        d = least_distance(taps)
        levels = sorted({value for bits in product((0, 1), repeat=len(taps))
                         for value in samples(bits, taps)[-1:]})
        show(f"levels of {name}", " ".join(map(str, levels)))
        show(f"states of {name}", str(2 ** (len(taps) - 1)))
        show(f"squared distance of {name}", f"{d}, one bit gives {4 * energy}")
    show("loss of the third target", f"{10 * math.log10(40 / 24):.2f} dB")
    event = [1, -1, 1]
    taps = TARGETS["1 + 2D - 2D^3 - D^4"]
    out = [sum(taps[t - i] * event[i] for i in range(3) if 0 <= t - i < 5) for t in range(7)]
    show("response of the third target to +, -, +", " ".join(map(str, out)))
    show("its sum of squares", str(sum(v * v for v in out)))
    tested = 0
    for length in range(1, 9):
        for e in product((-1, 0, 1), repeat=length):
            if e[0] and e[-1]:
                out = [a - b for a, b in zip(e + (0,), (0,) + e)]
                d = 4 * sum(v * v for v in out)
                constant = len(set(e)) == 1
                assert d >= 8 and (d == 8) == constant
                tested += 1
    show("closed differences tested for 1 - D", str(tested))


def part_split():
    print("-- the split into two trellises --")
    tested = ties = 0
    for n in range(1, 9):
        for k in range(1, 41):
            y = [(t * t * k + 3 * k + t) % 9 - 4 for t in range(n)]
            whole, best = least(y, (1, 0, -1))
            even, one = least(y[0::2], (1, -1))
            odd, two = least(y[1::2], (1, -1)) if n > 1 else (0, {()})
            joined = set()
            for a in one:
                for b in two:
                    bits = [0] * n
                    bits[0::2], bits[1::2] = a, b
                    joined.add(tuple(bits))
            assert whole == even + odd and best == joined
            tested += 1
            ties += len(best) > 1
    show("sample strings tested", str(tested))
    show("with more than one best string", str(ties))


def survivors(y):
    """The metrics of the levels -1 and +1 after each sample of 1 - D, and the best bits."""
    metric, paths, out = [0.0, math.inf], [[], []], []
    for value in y:
        new, chosen = [], []
        for bit in (0, 1):
            sums = [metric[old] + (value - 2 * (bit - old)) ** 2 for old in (0, 1)]
            old = int(sums[1] < sums[0])
            new.append(sums[old])
            chosen.append(paths[old] + [bit])
        metric, paths = new, chosen
        out.append(metric)
    return out, paths[int(metric[1] < metric[0])]


def part_detection():
    print("-- ten samples --")
    data, noisy = TEN_BITS, TEN_SAMPLES
    written = []
    for t, d in enumerate(data):
        written.append(d ^ (written[t - 2] if t > 1 else 0))
    show("written bits", digits(written))
    show("noiseless samples", " ".join(map(str, samples(written, (1, 0, -1)))))
    alone = [int(abs(v) > 1) for v in noisy]
    show("data from each sample alone", digits(alone))
    show("samples decided wrongly", " ".join(str(t) for t in range(10) if alone[t] != data[t]))
    found = [0] * 10
    for name, start in (("even", 0), ("odd", 1)):
        steps, bits = survivors(noisy[start::2])
        for i, pair in enumerate(steps):
            show(f"{name} metrics after sample {2 * i + start}",
                 " ".join(f"{v:.2f}" if v < math.inf else "none" for v in pair))
        found[start::2] = bits
    show("bits from the two trellises", digits(found))
    low, best = least(noisy, (1, 0, -1))
    show("least cost over all 1024 strings", f"{low:.2f}")
    assert best == {tuple(found)}
    show("data from the two trellises",
         digits([b ^ (found[t - 2] if t > 1 else 0) for t, b in enumerate(found)]))


def crossing(points, goal):
    """The decibels at which a measured curve crosses an error rate, by a straight line between the
    two neighbouring points on a logarithmic scale."""
    for (a, p), (b, q) in zip(points, points[1:]):
        if p >= goal > q:
            return a + (b - a) * (math.log(p) - math.log(goal)) / (math.log(p) - math.log(q))
    raise ValueError("the curve does not cross the goal")


def part_response():
    print("-- detection on the ideal target --")
    curves = {}
    for words in record("response"):
        name, ratio = words[0], float(words[1])
        bits, alone, alone_sq, joint, joint_sq, differ = map(int, words[2:])
        blocks = bits / 4000
        label = f"{'1 - D^2' if name == 'four' else '1 + D - D^2 - D^3'} at {words[1]} dB"
        p, a = spread(alone, alone_sq, blocks, bits)
        r, b = spread(joint, joint_sq, blocks, bits)
        show(f"{label}, each sample alone", f"{alone} of {bits}, {ten(p)} +- {ten(a)}")
        show(f"{label}, whole sequence", f"{joint} of {bits}, {ten(r)} +- {ten(b)}")
        gamma = 10 ** (ratio / 10)
        if name == "four":
            show(f"{label}, formula for each sample", ten(1.5 * q_function(math.sqrt(gamma))
                                                         - q_function(3 * math.sqrt(gamma)) / 2))
            show(f"{label}, estimate for the sequence", ten(4 * q_function(math.sqrt(2 * gamma))))
            show(f"{label}, bits on which two and four states differ", str(differ))
        curves.setdefault((name, "alone"), []).append((ratio, p))
        curves.setdefault((name, "joint"), []).append((ratio, r))
    at = {}
    for key, goal in ((("four", "alone"), 1e-3), (("four", "joint"), 1e-3),
                      (("extended", "alone"), 1e-2), (("extended", "joint"), 1e-2)):
        at[key] = crossing(curves[key], goal)
        show(f"{key[0]} {key[1]} reaches {goal:g} at", f"{at[key]:.2f} dB")
    show("gain on 1 - D^2", f"{at['four', 'alone'] - at['four', 'joint']:.2f} dB")
    show("gain on 1 + D - D^2 - D^3", f"{at['extended', 'alone'] - at['extended', 'joint']:.2f} dB")
    show("gain in distance on 1 - D^2", f"{10 * math.log10(8 / 4):.2f} dB")
    show("gain in distance on 1 + D - D^2 - D^3", f"{10 * math.log10(16 / 4):.2f} dB")


def main():
    read_stated()
    part_wifi()
    part_dvb()
    part_speech()
    part_speech_counts()
    part_cdma()
    part_targets()
    part_split()
    part_detection()
    part_response()
    left = [label for label in STATED if label not in USED]
    if left:
        print("stated but never computed: " + ", ".join(left))
        sys.exit(1)
    print("All chapter 88 numbers reproduced.")


if __name__ == "__main__":
    main()
