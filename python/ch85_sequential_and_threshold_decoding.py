"""Reproduce the numbers in chapter 85 of Error Correction Coding, "Sequential and Threshold Decoding".

    python3 python/ch85_sequential_and_threshold_decoding.py

It needs Python 3.10 or later and the standard library. Each line prints a computed value beside the
value stated in the chapter, which stands under the same label in data/ch85/stated.txt. The script stops
with a non-zero exit status at the first disagreement, and it fails if a stated value is never computed.

A code of rate 1/2 is a triple (g1, g2, m) of two generators, newest message bit first, and a memory. A
path is a tuple of message bits, and its value adds one entry of (v0, v1, v2) for each branch, for zero,
one or two disagreements with the received pair. The decoders for small codes use the whole values 1, -4
and -9. The threshold decoder works on patterns of channel errors, which decide what it does because the
code is linear. The searches cover the cases that their lines name, and a passing line is no proof. The
simulated results are computed from the counts in data/ch85/, which ch85_simulation.py repeats.
"""

import math
import sys
from itertools import combinations, product
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import head

DATA = Path(__file__).resolve().parent.parent / "data" / "ch85"
SMALL = (0o5, 0o7, 2)
SYSTEMATIC = (0o20, 0o35, 4)
VALUES = (1, -4, -9)
RECEIVED = tuple(int(c) for c in "100100100011")
TAPS = (0, 1, 4, 6)
STATED = {}
USED = set()


def read_stated():
    for line in (DATA / "stated.txt").read_text(encoding="utf-8").splitlines():
        if line and not line.startswith("#"):
            label, value = line.rsplit(": ", 1)
            STATED[label] = value


def show(label, value):
    stated = STATED.get(label, "nothing")
    USED.add(label)
    verdict = "ok" if value == stated else "DIFFERS"
    print(f"{label}: {value} (chapter: {stated}) {verdict}")
    if value != stated:
        sys.exit(1)


def digits(bits):
    return "".join(str(b) for b in bits)


# The code tree and the two decoders that search it


def step(code, state, bit):
    """The two outputs of a branch and the state it reaches."""
    g1, g2, m = code
    window = bit << m | state
    return (window & g1).bit_count() & 1, (window & g2).bit_count() & 1, window >> 1


def ended_word(code, message):
    state, word = 0, []
    for bit in tuple(message) + (0,) * code[2]:
        a, b, state = step(code, state, bit)
        word += [a, b]
    return tuple(word)


def distance(x, y):
    return sum(a != b for a, b in zip(x, y))


def running(word, received, values):
    """The value of a path after each of its branches."""
    total, out = 0, []
    for t in range(0, len(word), 2):
        total += values[distance(word[t : t + 2], received[t : t + 2])]
        out.append(total)
    return out


def stack_decode(code, received, values, record=None):
    """The message, the number of extensions and the value of the path that the stack algorithm returns."""
    m = code[2]
    ticks = len(received) // 2
    stack, entered, steps = [(0, 0, (), 0)], 0, 0
    while True:
        best = max(stack)
        if record is not None:
            record.append([(value, path) for value, _, path, _ in sorted(stack, reverse=True)])
        stack.remove(best)
        value, _, path, state = best
        t = len(path)
        if t == ticks:
            return path[: ticks - m], steps, value
        steps += 1
        for bit in (1, 0) if t < ticks - m else (0,):
            a, b, after = step(code, state, bit)
            entered += 1
            gain = values[(a != received[2 * t]) + (b != received[2 * t + 1])]
            stack.append((value + gain, entered, path + (bit,), after))


def fano_decode(code, received, values, delta, record=None):
    """The message and the number of moves and lowerings of the Fano algorithm with threshold step delta."""
    m = code[2]
    ticks = len(received) // 2
    path, states, totals, ranks = [], [0], [0], []
    threshold, rank, count = 0, 0, 0

    def branches(t):
        out = []
        for bit in (0, 1) if t < ticks - m else (0,):
            a, b, after = step(code, states[t], bit)
            out.append((-values[(a != received[2 * t]) + (b != received[2 * t + 1])], bit, after))
        return sorted(out)

    def note(move):
        if record is not None:
            record.append((move, tuple(path), totals[-1], threshold))

    while True:
        t = len(path)
        options = branches(t)
        count += 1
        if rank < len(options) and totals[t] - options[rank][0] >= threshold:
            loss, bit, after = options[rank]
            path.append(bit)
            states.append(after)
            totals.append(totals[t] - loss)
            ranks.append(rank)
            if totals[t] < threshold + delta:
                while threshold + delta <= totals[-1]:
                    threshold += delta
            note("forward")
            if len(path) == ticks:
                return tuple(path[: ticks - m]), count
            rank = 0
        elif t and totals[t - 1] >= threshold:
            path.pop()
            states.pop()
            totals.pop()
            rank = ranks.pop() + 1
            note("back")
        else:
            threshold -= delta
            rank = 0
            note("lower")


def part_metric():
    head("The Fano metric")
    p, rate = 0.045, 0.5
    agree, differ = 1 - rate + math.log2(1 - p), 1 - rate + math.log2(p)
    pairs = [2 * agree, agree + differ, 2 * differ]
    show("one bit that agrees and one that differs at crossover 0.045", f"{agree:.3f} {differ:.3f}")
    show("pairs with 0, 1 and 2 disagreements", " ".join(f"{x:.3f}" for x in pairs))
    show("the same in units of the first", " ".join(f"{x / pairs[0]:.2f}" for x in pairs))
    show("pairs without the bias", " ".join(f"{x - 2 * (1 - rate):.3f}" for x in pairs))
    show("word sent for 1011", digits(ended_word(SMALL, (1, 0, 1, 1))))
    for message in ((1, 0, 1, 1), (0, 0, 0, 0)):
        values = running(ended_word(SMALL, message), RECEIVED, VALUES)
        show(f"values along {digits(message)}00", " ".join(str(v) for v in values))


def part_stack():
    head("The stack algorithm")
    record = []
    message, steps, value = stack_decode(SMALL, RECEIVED, VALUES, record)
    for i, stack in enumerate(record):
        show(f"stack before step {i + 1}", ", ".join(f"{digits(p) or 'root'} {v}" for v, p in stack))
    show("message, steps and value", f"{digits(message)} {steps} {value}")


def part_fano():
    head("The Fano algorithm")
    record = []
    message, count = fano_decode(SMALL, RECEIVED, VALUES, 5, record)
    for i, (move, path, value, threshold) in enumerate(record):
        show(f"Fano action {i + 1} with step 5", f"{move} {digits(path) or 'root'} {value} {threshold}")
    for delta in (1, 4, 5, 8):
        record = []
        message, count = fano_decode(SMALL, RECEIVED, VALUES, delta, record)
        moves = sum(move != "lower" for move, *_ in record)
        show(f"message, moves and lowerings with step {delta}", f"{digits(message)} {moves} {count - moves}")


def compare(code, k, deltas=()):
    """Counts over every received word: longer distance than the best, broken lowest-value rule, and Fano."""
    words = {u: ended_word(code, u) for u in product((0, 1), repeat=k)}
    length = 2 * (k + code[2])
    worse, broken, fano, first, steps_of = 0, 0, dict.fromkeys(deltas, 0), None, {}
    for y in product((0, 1), repeat=length):
        distances = {u: distance(w, y) for u, w in words.items()}
        best = min(distances.values())
        answer, steps, _ = stack_decode(code, y, VALUES)
        steps_of[y] = steps
        worse += distances[answer] > best
        traces = {u: running(w, y, VALUES) for u, w in words.items()}
        for u in words:
            if u != answer:
                split = next(i for i in range(k) if u[i] != answer[i])
                broken += min(traces[answer][split:]) < min(traces[u][split:])
        for delta in deltas:
            fano[delta] += distances[fano_decode(code, y, VALUES, delta)[0]] > best
    return worse, broken, fano, words, steps_of


def part_compare():
    head("Against maximum likelihood")
    worse, broken, fano, words, steps_of = compare(SMALL, 4, (1, 4, 5, 10))
    show("small code, words with a longer distance than the best, of 4,096", str(worse))
    show("small code, rivals with a higher lowest value", str(broken))
    show("small code, Fano answers that are worse with steps 1, 4, 5 and 10", " ".join(str(n) for n in fano.values()))
    show("small code, fewest and most steps", f"{min(steps_of.values())} {max(steps_of.values())}")
    p, mean, plain, wrong, bits = 0.045, 0.0, 0.0, 0.0, 0.0
    for y, steps in steps_of.items():
        answer = stack_decode(SMALL, y, VALUES)[0]
        steps_plain = stack_decode(SMALL, y, (0, -1, -2))[1]
        for u, w in words.items():
            d = distance(w, y)
            chance = p**d * (1 - p) ** (12 - d) / 16
            mean += chance * steps
            plain += chance * steps_plain
            wrong += chance * (u != answer)
            bits += chance * distance(u, answer)
    show("small code, exact mean steps, word error rate and wrong bits per word", f"{mean:.4f} {wrong:.6f} {bits:.6f}")
    show("small code, exact mean steps with the distance alone", f"{plain:.4f}")
    worse, broken, _, words, _ = compare(SYSTEMATIC, 4)
    show("systematic code, words with a longer distance than the best, of 65,536", str(worse))
    show("systematic code, rivals with a higher lowest value", str(broken))
    y = tuple(int(c) for c in "0001010001000000")
    answer, steps, _ = stack_decode(SYSTEMATIC, y, VALUES)
    best = sorted((distance(w, y), digits(u)) for u, w in words.items())
    show("systematic code, answer and steps for 00 01 01 00 01 00 00 00", f"{digits(answer)} {steps}")
    show("systematic code, two smallest distances", f"{best[0][1]} {best[0][0]} {best[1][1]} {best[1][0]}")
    for u in ((1, 0, 0, 0), (0, 1, 0, 1)):
        show(f"systematic code, word of {digits(u)}", digits(words[u]))
        show(f"systematic code, values along {digits(u)}", " ".join(str(v) for v in running(words[u], y, VALUES)))


# The cutoff rate


def cutoff_hard(p):
    return 1 - math.log2(1 + 2 * math.sqrt(p * (1 - p)))


def cutoff_soft(ratio):
    """Two-level input with Gaussian noise, ratio is the energy per sent bit over N0."""
    return 1 - math.log2(1 + math.exp(-ratio))


def bisect(f, low, high):
    """The point where the increasing function f crosses zero."""
    for _ in range(200):
        middle = (low + high) / 2
        if f(middle) < 0:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def crossover(ratio):
    return 0.5 * math.erfc(math.sqrt(ratio))


def decibels(x):
    return 10 * math.log10(x)


def exponent(p, rate=0.5):
    """The power of the tail, the root of E0(rho) = rho * rate for the binary symmetric channel."""

    def gap(rho):
        s = 1 / (1 + rho)
        return rate - (rho - (1 + rho) * math.log2(p**s + (1 - p) ** s)) / rho

    return bisect(gap, 1e-6, 50)


def bound(p):
    """Factors for one branch of rate 1/2, wrong and right, and the bound on the wrong nodes extended."""
    r0 = cutoff_hard(p)
    right = 2 ** ((1 - 2 * r0) / 2)
    return 2 ** (-(1 + 2 * r0) / 2), right, 0.5 * (right / (1 - right)) ** 2


def union_sum(p, depth):
    """Sum over l up to depth of 2^(l-1) P(value of a wrong node at depth l >= lowest value of the right path)."""
    agree, differ = 0.5 + math.log2(1 - p), 0.5 + math.log2(p)
    law = [(1 - p) ** 2, 2 * p * (1 - p), p * p]

    def reach(level):
        """Chance that the right path falls to the level or below within depth branches."""
        open_, hit = {0: 1.0}, 0.0
        for j in range(1, depth + 1):
            after = {}
            for d, chance in open_.items():
                for e in range(3):
                    after[d + e] = after.get(d + e, 0.0) + chance * law[e]
            open_ = {}
            for d, chance in after.items():
                if (2 * j - d) * agree + d * differ <= level + 1e-9:
                    hit += chance
                else:
                    open_[d] = chance
        return hit

    total = 0.0
    for l in range(1, depth + 1):
        for d in range(2 * l + 1):
            total += 2 ** (l - 1) * math.comb(2 * l, d) / 4**l * reach((2 * l - d) * agree + d * differ)
    return total


def part_cutoff():
    head("The cutoff rate")
    edge = bisect(lambda p: 0.5 - cutoff_hard(p), 1e-6, 0.4)
    show("crossover with cutoff rate one half", f"{edge:.4f}")
    show("cutoff rate at crossover 0.045", f"{cutoff_hard(0.045):.3f}")
    hard = bisect(lambda ratio: cutoff_hard(crossover(ratio)) - 0.5, 0.01, 10)
    soft = bisect(lambda ratio: cutoff_soft(ratio) - 0.5, 0.01, 10)
    show("decibels of Eb/N0 where the cutoff rate is one half, hard and soft", f"{decibels(2 * hard):.2f} {decibels(2 * soft):.2f}")
    show("decibels above the capacity limits 1.77 and 0.19", f"{decibels(2 * hard) - 1.77:.2f} {decibels(2 * soft) - 0.19:.2f}")
    show("exact soft ratio, -ln(sqrt 2 - 1)", f"{-math.log(math.sqrt(2) - 1):.4f} {soft:.4f}")
    for p in (0.01, 0.02):
        r0 = cutoff_hard(p)
        wrong, right, limit = bound(p)
        show(f"cutoff rate, right factor and bound at crossover {p}", f"{r0:.3f} {right:.3f} {limit:.1f}")
        show(f"sum over 24 branches at crossover {p}", f"{union_sum(p, 24):.2f}")
    show("tail exponents at crossover 0.03, 0.045 and 0.06", " ".join(f"{exponent(p):.2f}" for p in (0.03, 0.045, 0.06)))


# Threshold decoding


def syndrome(message_errors, parity_errors, taps, ticks):
    def at(errors, t):
        return errors[t] if 0 <= t < len(errors) else 0

    return [(at(parity_errors, t) + sum(at(message_errors, t - a) for a in taps)) & 1 for t in range(ticks)]


def threshold_decode(message_errors, parity_errors, taps, feedback=True):
    """The message errors left after the votes, and the number of failing checks at each vote."""
    ticks = len(message_errors)
    s = syndrome(message_errors, parity_errors, taps, ticks + max(taps))
    left, failing = list(message_errors), []
    for t in range(ticks):
        count = sum(s[t + a] for a in taps)
        failing.append(count)
        if 2 * count > len(taps):
            left[t] ^= 1
            if feedback:
                for a in taps:
                    s[t + a] ^= 1
    return left, failing


def placed(positions, ticks):
    """Error patterns from positions in the sent stream, message bit t at 2t and parity bit t at 2t + 1."""
    message, parity = [0] * ticks, [0] * ticks
    for i in positions:
        (parity if i & 1 else message)[i // 2] = 1
    return message, parity


def checks_on(taps, feedback):
    """For each check on message bit 0, the set of positions it adds."""
    out = []
    for a in taps:
        places = {2 * (a - b) for b in taps if a >= b or not feedback}
        out.append(places | {2 * a + 1})
    return out


def orthogonal(checks):
    return all(x & y == {0} for x, y in combinations(checks, 2))


def spaced(taps):
    differences = [b - a for a, b in combinations(taps, 2)]
    return len(set(differences)) == len(differences)


def part_threshold():
    head("Threshold decoding")
    show("differences of the taps", " ".join(str(d) for d in sorted(b - a for a, b in combinations(TAPS, 2))))
    sets = [(0,) + c for n in range(1, 9) for c in combinations(range(1, 9), n)]
    good = [t for t in sets if spaced(t)]
    agree = sum(spaced(t) == orthogonal(checks_on(t, f)) for t in sets for f in (True, False))
    show("tap sets up to memory 8, with distinct differences, tests that agree", f"{len(sets)} {len(good)} {agree}")
    show("smallest memory with four taps", str(min(max(t) for t in good if len(t) == 4)))
    sizes = [len(set().union(*checks_on(TAPS, f))) for f in (True, False)]
    show("positions in the checks, with feedback and without", f"{sizes[0]} {sizes[1]}")
    wrong = {}
    for weight in range(4):
        cases = [placed(c, 7) for c in combinations(range(14), weight)]
        wrong[weight] = (sum(threshold_decode(*c, TAPS)[0][0] for c in cases), len(cases))
    show("first bit wrong after 0, 1 or 2 errors, of cases", f"{sum(wrong[w][0] for w in range(3))} {sum(wrong[w][1] for w in range(3))}")
    show("first bit wrong after 3 errors, of cases", f"{wrong[3][0]} {wrong[3][1]}")
    cases = bad = 0
    for weight in range(6):
        for c in combinations(range(24), weight):
            if all(sum(2 * t <= i < 2 * t + 14 for i in c) <= 2 for t in range(12)):
                cases += 1
                bad += any(threshold_decode(*placed(c, 12), TAPS)[0])
    show("patterns on 12 ticks with at most 2 errors in 7 ticks, wrong", f"{cases} {bad}")
    weights = []
    for message in product((0, 1), repeat=9):
        parity = syndrome((1,) + message, (), TAPS, 16)
        weights.append(1 + sum(message) + sum(parity))
    show("smallest weight over 512 messages", str(min(weights)))
    errors = placed((1, 4, 6), 12)
    show("syndrome of the example", digits(syndrome(*errors, TAPS, 12)))
    for name, feedback in (("with", True), ("without", False)):
        left, failing = threshold_decode(*errors, TAPS, feedback)
        show(f"failing checks {name} feedback", " ".join(str(n) for n in failing[:8]))
        show(f"message bits wrong {name} feedback", " ".join(str(t) for t in range(12) if left[t]))


# Bursts


def bursts(length):
    """Every burst of at most the given length, written from its first error."""
    return [(1,) + rest for rest in product((0, 1), repeat=length - 1)]


def two_bursts(spread, guard):
    """The number of pairs of bursts that far apart, and how many of them the spread code decodes wrongly."""
    taps, length = tuple(spread * a for a in TAPS), 2 * spread
    cases = bad = 0
    for phase in (0, 1):
        for x in bursts(length):
            for y in bursts(length):
                stream = (0,) * phase + x[::-1] + (0,) * guard + y
                stream += (0,) * (len(stream) % 2)
                cases += 1
                bad += any(threshold_decode(stream[0::2], stream[1::2], taps)[0])
    return cases, bad


def part_burst():
    head("Bursts")
    for spread in (1, 2, 3):
        guard = 12 * spread
        cases, short = two_bursts(spread, guard - 1)
        wrong = sum(two_bursts(spread, guard + extra)[1] for extra in range(3))
        show(f"spread {spread}, burst, guard, pairs, wrong at the guard or 1 or 2 more, wrong at one less", f"{2 * spread} {guard} {cases} {wrong} {short}")
    for name, rate in (("1/2", 1 / 2), ("3/4", 3 / 4)):
        show(f"smallest guard over burst at rate {name}", f"{(1 + rate) / (1 - rate):.0f}")


# The simulated work


def records(name):
    rows = []
    for line in (DATA / name).read_text(encoding="utf-8").splitlines():
        if line and not line.startswith("#"):
            rows.append(line.split())
    return rows


def part_simulation():
    head("The simulated work")
    ticks, limit = 256 + 31, 100000
    show("states of a memory of 31", f"{2**31:,}")
    show("decibels lost to the tail", f"{decibels(2 * ticks / 512):.2f}")
    for row in records("work.txt"):
        p = float(row[0])
        frames, flips, gave_up, wrong, wrong_bits, steps = (int(x) for x in row[1:7])
        over = [int(x) for x in row[7:]]
        at = dict(zip(LEVELS, over))
        name = f"crossover {p}"
        ratio = bisect(lambda r: p - crossover(r), 0.01, 20)
        show(f"{name}, decibels with the tail", f"{decibels(ratio * 2 * ticks / 256):.2f}")
        show(f"{name}, frames, message bits, given up, wrong", f"{frames:,} {256 * frames:,} {gave_up:,} {wrong}")
        show(f"{name}, measured crossover", f"{flips / (2 * ticks * frames):.4f}")
        show(f"{name}, mean steps per tick, with {limit:,} for a word given up", f"{steps / frames / ticks:.2f}")
        show(f"{name}, share of words over 1,000 and 10,000 steps", f"{at[1000] / frames:.2g} {at[10000] / frames:.2g}")
        slope = math.log(at[2000] / at[20000]) / math.log(10)
        show(f"{name}, slope from 2,000 to 20,000 steps and exponent", f"{slope:.2f} {exponent(p):.2f}")
    for name in ("biased", "unbiased"):
        frames, _, gave_up, wrong, _, steps = (int(x) for x in records(f"{name}.txt")[0][1:7])
        show(f"40 message bits, {name}, words, given up, wrong, mean steps", f"{frames:,} {gave_up:,} {wrong} {steps / frames:,.0f}")
    row = records("small.txt")[0]
    frames, _, gave_up, wrong, wrong_bits, steps = (int(x) for x in row[1:7])
    show("small run, words, given up", f"{frames:,} {gave_up}")
    show("small run, mean steps, word error rate and wrong bits per word", f"{steps / frames:.4f} {wrong / frames:.6f} {wrong_bits / frames:.6f}")


LEVELS = (300, 400, 600, 1000, 1500, 2000, 3000, 5000, 7000, 10000, 15000, 20000, 30000, 50000, 70000, 100000)


def main():
    read_stated()
    part_metric()
    part_stack()
    part_fano()
    part_compare()
    part_cutoff()
    part_threshold()
    part_burst()
    part_simulation()
    unused = sorted(set(STATED) - USED)
    if unused:
        print("stated but never computed: " + ", ".join(unused))
        sys.exit(1)
    print("All chapter 85 numbers reproduced.")


if __name__ == "__main__":
    main()
