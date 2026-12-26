"""Reproduce the numbers in chapter 102 of Error Correction Coding, "Erasure Decoding and Bit Flipping".

    python3 ch102_erasure_decoding_and_bit_flipping.py

Every line prints a computed value beside the one the chapter states, and the script stops with a non-zero exit at the first
difference. The simulated counts are read from data/ch102, which ch102_simulation.py writes. In the short codes a word is an
integer whose lowest bit is bit 1 of the chapter. The decoders are F, which inverts every bit with more than half of its checks odd,
M, which inverts only those with the most odd checks, S, which inverts one such bit at a time, and Gallager's algorithms A and B.
It needs Python 3.10 or later and its standard library only.
"""

import math
from itertools import combinations
from pathlib import Path

from ch80_lab_soft_decision_gain import paired_half, wilson
from ch81_convolutional_encoders_and_trellises import head, show
from ch101_ldpc_codes_and_tanner_graphs import (FANO, HAMMING, SMALL, binary, block_rows, columns, fours, listed, masks, matrix20,
                                                pairs_and_matchings, rank, record, words)
from ch101_ldpc_codes_and_tanner_graphs import recorded as recorded101

DATA = Path(__file__).resolve().parent.parent / "data" / "ch102"


def read(name):
    lines = (DATA / f"{name}.txt").read_text(encoding="utf-8").splitlines()
    return [[int(v) for v in line.split()] for line in lines if not line.startswith("#")]


def ones(v):
    return [j for j in range(v.bit_length()) if v >> j & 1]


def peel(rows, missing):
    """Fill in one bit at a time. Returns the steps (check, bit) and the bits that stay missing."""
    steps = []
    while True:
        for i, row in enumerate(rows):
            if (row & missing).bit_count() == 1:
                bit = row & missing
                steps.append((i, bit.bit_length() - 1))
                missing ^= bit
                break
        else:
            return steps, missing


def is_stopping(rows, bits):
    return all((row & bits).bit_count() != 1 for row in rows)


def unsolved(rows, missing):
    """The missing bits that the equations of the checks leave open."""
    basis = []
    for row in rows:
        v = row & missing
        for p, w in basis:
            if v & p:
                v ^= w
        if v:
            p = v & -v
            basis = [(q, w ^ v if w & p else w) for q, w in basis] + [(p, v)]
    fixed = sum(p for p, w in basis if w == p)
    return missing & ~fixed


def odd_checks(rows, x):
    return [i for i, row in enumerate(rows) if (row & x).bit_count() & 1]


def counts(rows, n, x):
    """For every bit the number of its checks that are odd."""
    odd = [rows[i] for i in odd_checks(rows, x)]
    return [sum(row >> j & 1 for row in odd) for j in range(n)]


def flip_parallel(rows, n, x, most=False, limit=50):
    """Returns the words round by round."""
    degree = [sum(row >> j & 1 for row in rows) for j in range(n)]
    seen = [x]
    for _ in range(limit):
        u = counts(rows, n, x)
        turn = [j for j in range(n) if 2 * u[j] > degree[j]]
        if most and turn:
            turn = [j for j in turn if u[j] == max(u[i] for i in turn)]
        if not turn:
            break
        x ^= sum(1 << j for j in turn)
        seen.append(x)
    return seen


def flip_serial(rows, n, x):
    """The first of the bits with the most odd checks is inverted, one at a time."""
    degree = [sum(row >> j & 1 for row in rows) for j in range(n)]
    seen = [x]
    while True:
        u = counts(rows, n, x)
        turn = [j for j in range(n) if 2 * u[j] > degree[j]]
        if not turn:
            return seen
        x ^= 1 << max(turn, key=lambda j: (u[j], -j))
        seen.append(x)


def messages(rows, n, y, thresholds, limit=50):
    """Gallager's decoder with one threshold for each round, the last one kept. rows lists the bits of each check."""
    cols = columns(rows, n)
    x = y
    if not odd_checks(masks(rows), x):
        return [x]
    to_check = {(i, j): y >> j & 1 for i, row in enumerate(rows) for j in row}
    seen = [x]
    for r in range(limit):
        b = thresholds[min(r, len(thresholds) - 1)]
        to_bit = {(i, j): sum(to_check[i, k] for k in row if k != j) & 1 for i, row in enumerate(rows) for j in row}
        x = sum(1 << j for j in range(n) if 2 * sum(to_bit[i, j] for i in cols[j]) > len(cols[j]))
        for (i, j) in to_check:
            own = y >> j & 1
            to_check[i, j] = own ^ (sum(to_bit[h, j] != own for h in cols[j] if h != i) >= b)
        seen.append(x)
        if not odd_checks(masks(rows), x):
            break
    return seen


def misled(x, row_weight):
    """The probability that a check misleads a bit when each other message is wrong with probability x."""
    return (1 - (1 - 2 * x) ** (row_weight - 1)) / 2


def at_least(b, n, q):
    return sum(math.comb(n, i) * q ** i * (1 - q) ** (n - i) for i in range(b, n + 1))


def step(x, p, column_weight, row_weight, b):
    q = misled(x, row_weight)
    return p * (1 - at_least(b, column_weight - 1, 1 - q)) + (1 - p) * at_least(b, column_weight - 1, q)


def best_threshold(x, p, column_weight, row_weight):
    q = misled(x, row_weight)
    for b in range(column_weight // 2, column_weight - 1):
        if ((1 - q) / q) ** (2 * b - column_weight + 1) >= (1 - p) / p:
            return b
    return column_weight - 1


def schedule(p, column_weight, row_weight, rounds):
    """The best threshold of every round on a tree, and the share of wrong messages before each."""
    x, thresholds, shares = p, [], [p]
    for _ in range(rounds):
        if x > 1e-12:
            b = best_threshold(x, p, column_weight, row_weight)
            x = step(x, p, column_weight, row_weight, b)
        thresholds.append(b)
        shares.append(x)
    while len(thresholds) > 1 and thresholds[-1] == thresholds[-2]:
        thresholds.pop()
    return thresholds, shares


def check(label, value):
    show(label, value, CHAPTER[label])


def listing(bits):
    return "{" + ",".join(str(j + 1) for j in ones(bits)) + "}"


def ends(rows, n):
    """For every set of missing bits, all the sets at which some order of the steps can stop."""
    out = []
    for missing in range(1 << n):
        free = {row & missing for row in rows if (row & missing).bit_count() == 1}
        out.append(frozenset().union(*(out[missing ^ b] for b in free)) if free else frozenset([missing]))
    return out


def largest_inside(rows, n):
    """For every set of bits, the union of the stopping sets inside it."""
    out = []
    for bits in range(1 << n):
        inside = 0
        if is_stopping(rows, bits):
            inside = bits
        else:
            for j in ones(bits):
                inside |= out[bits ^ 1 << j]
        out.append(inside)
    return out


def smallest_stopping(rows, n):
    """The sizes of the nonempty stopping sets: how many, the smallest size, how many of that size."""
    sizes = [bits.bit_count() for bits in range(1, 1 << n) if is_stopping(rows, bits)]
    return len(sizes), min(sizes, default=0), sizes.count(min(sizes, default=0))


def opening():
    head("Filling in")
    sent, missing = 0b110011, 0b010011                          # 110011 is a palindrome, bits 1, 2 and 5
    steps, left = peel(FOUR, missing)
    check("bits 1, 2, 5 missing, steps", " ".join("ABCD"[i] + str(j + 1) for i, j in steps))
    known, values = sent & ~missing, []
    for i, j in steps:
        values.append((FOUR[i] & known).bit_count() & 1)
        known |= values[-1] << j
    check("values filled in", listed(values))
    check("word at the end", binary([known], 6))
    missing = 0b001011
    steps, left = peel(FOUR, missing)
    check("bits 1, 2, 4 missing, steps and rest", f"{len(steps)} {listing(left)}")
    check("missing bits seen by A, B, C, D", listed((row & missing).bit_count() for row in FOUR))
    check("code words that fit", binary(sorted(w for w in words(SMALL, 6) if not (w ^ sent) & ~missing), 6))
    for name, (rows, n) in CODES.items():
        check(f"{name}, erased sets, sets with two ends", f"{1 << n} {sum(len(e) > 1 for e in ends(rows, n))}")


def stopping():
    head("Stopping sets")
    for name, (rows, n) in CODES.items():
        d = min(w.bit_count() for w in words([ones(r) for r in rows], n) if w)
        check(f"{name}, stopping sets, smallest size, of that size, distance", f"{listed(smallest_stopping(rows, n))} {d}")
        rest = [peel(rows, missing)[1] for missing in range(1 << n)]
        check(f"{name}, sets whose rest is not the largest stopping set", str(sum(a != b for a, b in zip(rest, largest_inside(rows, n)))))
    check("four checks, stopping sets of size 3", " ".join(listing(s) for s in range(64) if s.bit_count() == 3 and is_stopping(FOUR, s)))
    small = [sum(is_stopping(TWENTY, sum(1 << j for j in c)) for c in combinations(range(20), size)) for size in range(1, 5)]
    check("length 20, stopping sets of size 1 to 4", listed(small))
    check("length 20, code words of weight 1 to 4", listed(sum(w.bit_count() == s for w in words(matrix20(), 20)) for s in range(1, 5)))


def by_size(rows, n, left):
    out = [0] * (n + 1)
    for missing in range(1 << n):
        out[missing.bit_count()] += left(rows, missing) == 0
    return listed(out)


def equations():
    head("Equations and peeling on the (8, 4) code")
    dual = sorted(w for w in words([ones(r) for r in EIGHT], 8) if w)          # the code is its own dual
    check("words of the code that are not orthogonal to a row", str(sum((w & r).bit_count() & 1 for w in dual for r in EIGHT)))
    check("stopping sets of size 3", " ".join(listing(s) for s in range(256) if s.bit_count() == 3 and is_stopping(EIGHT, s)))
    check("missing 2, 3, 4 as seen by the four rows", listed((r & 0b1110).bit_count() for r in EIGHT))
    check("code words that fit 0???0110", binary([w for w in [0] + dual if not (w ^ 0b01100110) & ~0b1110], 8))
    more = EIGHT + [0b00001111, 0b00110011]
    check("sums of rows added", f"{int(more[4] == EIGHT[0] ^ EIGHT[1])} {int(more[5] == EIGHT[0] ^ EIGHT[2])}")
    check("erased sets of 0 to 8 bits", listed(math.comb(8, s) for s in range(9)))
    check("filled in with four rows", by_size(EIGHT, 8, lambda r, m: peel(r, m)[1]))
    check("filled in with six rows", by_size(more, 8, lambda r, m: peel(r, m)[1]))
    check("solved by the equations", by_size(EIGHT, 8, unsolved))
    three = [s for s in range(256) if s.bit_count() == 3]
    for extra in (1, 2):
        good = sum(not any(is_stopping(EIGHT + list(c), s) for s in three)
                   for c in combinations([w for w in dual if w not in EIGHT], extra))
        check(f"ways of adding {extra}, those without a stopping set of size 3", f"{math.comb(11, extra)} {good}")


def distances():
    head("Every matrix of three rows and five columns")
    above = below = near = whole = 0
    for v in range(1 << 15):
        rows = [v & 31, v >> 5 & 31, v >> 10]
        code = [x for x in range(1, 32) if not odd_checks(rows, x)]
        d = min(x.bit_count() for x in code)
        s = min(x.bit_count() for x in range(1, 32) if is_stopping(rows, x))
        above += s > d
        below += s < d
        near += s != d and d <= 3
        span = {0}
        for r in rows:
            span |= {r ^ w for w in span}
        whole += d != min(x.bit_count() for x in range(1, 32) if is_stopping(sorted(span), x))
    check("matrices", str(1 << 15))
    check("smallest stopping set above the distance, below it", f"{above} {below}")
    check("different at a distance of at most 3", str(near))
    check("different once every sum of rows is a row", str(whole))


def rate(k, n):
    low, high = wilson(k, n)
    return f"{k / n:.5f} ({low:.5f} to {high:.5f})"


def bit_rate(bits, squares, n, length):
    half = 1.96 * math.sqrt((squares - bits * bits / n) / n / n) / length
    return f"{bits / n / length:.2e} +- {half:.1e}"


def erasure_runs():
    head("Peeling against solving, the (3, 6) matrix of length 1008")
    for e, n, peeling, solving, pb, ps, eb, es in read("erasure"):
        check(f"0.{e} erased, words left", f"{peeling} {solving}")
        check(f"0.{e} erased, word rates", f"{rate(peeling, n)}, {rate(solving, n)}")
        check(f"0.{e} erased, only peeling fails, share", f"{(peeling - solving) / n:.4f} +- {paired_half(peeling - solving, 0, n):.4f}")
        check(f"0.{e} erased, bit rates", f"{bit_rate(pb, ps, n, 1008)}, {bit_rate(eb, es, n, 1008)}")


def outcome(rows, x):
    return "right" if x == 0 else "word" if not odd_checks(rows, x) else "none"


def run(name, lists, n, x):
    rows = masks(lists)
    if name == "F":
        return flip_parallel(rows, n, x)
    if name == "M":
        return flip_parallel(rows, n, x, most=True)
    if name == "S":
        return flip_serial(rows, n, x)
    return messages(lists, n, x, [2])


def patterns(n, size):
    return [sum(1 << j for j in c) for c in combinations(range(n), size)]


def flipping():
    head("One wrong bit, by hand")
    got = 0b111011                                                             # 110111, bit 1 on the right
    check("odd checks of 110111", " ".join("ABCD"[i] for i in odd_checks(FOUR, got)))
    check("odd checks at each bit", listed(counts(FOUR, 6, got)))
    check("word after one round", binary([flip_parallel(FOUR, 6, got)[-1]], 6))
    head("One round corrects")
    for name, lists, n, size in ROUND:
        rows = masks(lists)
        tried = [x for s in range(1, size + 1) for x in patterns(n, s)]
        check(f"{name}, patterns, corrected in one round, by M, by S",
              f"{len(tried)} {sum(flip_parallel(rows, n, x)[1:] == [0] for x in tried)} "
              f"{sum(run('M', lists, n, x)[-1] == 0 for x in tried)} {sum(run('S', lists, n, x)[-1] == 0 for x in tried)}")


def wrong():
    head("When flipping goes wrong")
    for name, start in (("F", 0b11), ("M", 0b11), ("S", 0b11), ("A", 0b11)):
        seen = run(name, PAIRS, 15, start)
        check(f"pairs and matchings, bits 1 and 2 wrong, {name}", " ".join(listing(x) for x in seen[:6]))
    seen = run("S", PAIRS, 15, 0b11)
    check("odd checks after each step of S", listed(len(odd_checks(masks(PAIRS), x)) for x in seen))
    for start in (0b1, 0b1000):
        check(f"(7, 4), bit {ones(start)[0] + 1} wrong, F", " ".join(listing(x) for x in run("F", HAMMING, 7, start)[:5]))
    check("(7, 4), one wrong bit, corrected by F, M, S",
          listed(sum(run(name, HAMMING, 7, 1 << j)[-1] == 0 for j in range(7)) for name in "FMS"))
    for size in (2, 3):
        for name in "FMSA":
            got = [outcome(masks(PAIRS), run(name, PAIRS, 15, x)[-1]) for x in patterns(15, size)]
            check(f"{size} wrong bits, {name}, right, wrong code word, no code word",
                  listed(got.count(k) for k in ("right", "word", "none")))
    rises = sum(len(odd_checks(masks(PAIRS), b)) >= len(odd_checks(masks(PAIRS), a))
                for size in (1, 2, 3) for x in patterns(15, size) for a, b in zip(run("S", PAIRS, 15, x), run("S", PAIRS, 15, x)[1:]))
    check("steps of S that do not lower the number of odd checks", str(rises))
    code = words(PAIRS, 15)
    tries = [x for size in (1, 2) for x in patterns(15, size)]
    differ = sum(run(name, PAIRS, 15, x ^ c)[-1] != run(name, PAIRS, 15, x)[-1] ^ c for name in "FMSA" for x in tries for c in code)
    check("code words, patterns, results that depend on the word sent", f"{len(code)} {len(tries)} {differ}")


def thresholds():
    head("How many checks must agree")
    worse = tried = 0
    for wc in range(3, 9):
        for wr in (wc + 1, 2 * wc):
            for p in (0.001, 0.01, 0.03, 0.1, 0.3):
                for x in (p, p / 3, p / 50):
                    values = [step(x, p, wc, wr, b) for b in range(wc)]
                    worse += values[best_threshold(x, p, wc, wr)] > min(values) * (1 + 1e-9)
                    tried += 1
    check("cases, cases where another threshold does better", f"{tried} {worse}")
    p = 0.1
    share = sum(math.prod(p if v >> i & 1 else 1 - p for i in range(5))
                for v in range(32) if (v & 1) + ((v >> 1 ^ v >> 2) & 1) + ((v >> 3 ^ v >> 4) & 1) >= 2)
    check("weights 3 and 3, p 0.1, wrong after one round, by the 32 cases, by the formula", f"{share:.6f} {step(p, p, 3, 3, 2):.6f}")
    q = misled(0.03, 6)
    x = step(0.03, 0.03, 3, 6, 2)
    check("weights 3 and 6, p 0.03, misled, wrong after one round", f"{q:.4f} {x:.5f}")
    x = 1e-6
    check("the factor for small shares, 2 x 5 x 0.03", f"{step(x, 0.03, 3, 6, 2) / x:.4f}")
    for p in (0.02, 0.025, 0.03, 0.035, 0.04):
        check(f"weights 5 and 10, p {p:.3f}, thresholds", listed(schedule(p, 5, 10, 50)[0]))


def only(line, a, b):
    """Words that decoder a alone gets wrong, against decoder b."""
    joint = line[2:]
    a, b = "FMSAB".index(a), "FMSAB".index(b)
    return sum(k for v, k in enumerate(joint) if v >> a & 1 and not v >> b & 1)


def noise_runs():
    head("Five decoders, the same errors")
    joint = {tuple(line[:2]): line for line in read("joint")}
    undetected = 0
    unclear = []
    for line in read("noise"):
        wc, p, n = line[:3]
        length = 1008 if wc == 3 else 1000
        each = {name: line[3 + 6 * i:9 + 6 * i] for i, name in enumerate("FMSAB")}
        undetected += sum(v[1] for v in each.values())
        tag = f"({wc}, {2 * wc}), 0.{p:03d}"
        check(f"{tag}, wrong words F M S A B", listed(v[0] for v in each.values()))
        check(f"{tag}, bit rates F M S A B", ", ".join(bit_rate(v[2], v[3], n, length) for v in each.values()))
        for a, b in combinations("FMSAB", 2):
            more, fewer = only(joint[wc, p], a, b), only(joint[wc, p], b, a)
            if abs(more - fewer) / n <= paired_half(more, fewer, n):
                unclear.append(f"{tag} {a}{b}")
    check("undetected errors at all points", str(undetected))
    check("pairs whose interval holds zero", "; ".join(unclear))
    for wc, pairs in ((3, ("MA", "SA", "MS")), (5, ("MB", "MS", "AB"))):
        for a, b in pairs:
            more, fewer = only(joint[wc, 30], a, b), only(joint[wc, 30], b, a)
            check(f"({wc}, {2 * wc}), 0.030, only {a} wrong, only {b} wrong, difference",
                  f"{more} {fewer} {(more - fewer) / 200000:.4f} +- {paired_half(more, fewer, 200000):.4f}")
    for line in read("noise"):
        if line[1] == 30:
            each = [line[3 + 6 * i:9 + 6 * i] for i in range(5)]
            check(f"({line[0]}, {2 * line[0]}), 0.030, wrong bits in a wrong word F M S A B", " ".join(f"{v[2] / v[0]:.1f}" for v in each))
            check(f"({line[0]}, {2 * line[0]}), 0.030, wrong words that had stopped F M S A B", listed(v[5] for v in each))
            check(f"({line[0]}, {2 * line[0]}), 0.030, mean number of rounds F M S A B", " ".join(f"{v[4] / 200000:.2f}" for v in each))


def gates():
    head("Gates for every edge")
    big = {3: recorded101(record("large")[2], 1008, 6)}
    line = read("matrix")[0][1:]
    big[5] = block_rows([list(range(1000))] + [line[1000 * i:1000 * i + 1000] for i in range(4)], 10)
    for wc, rows in big.items():
        n, wr = max(map(max, rows)) + 1, len(rows[0])
        edges = sum(map(len, rows))
        tag = f"({wc}, {wr})"
        check(f"{tag}, bits, checks, edges, rank, cycles of length 4", f"{n} {len(rows)} {edges} {rank(rows)} {fours(rows)}")
        check(f"{tag}, message wires with 1 bit, with 6 bits", f"{2 * edges} {12 * edges}")
        check(f"{tag}, flipping, XOR gates in the checks, at the bits", f"{len(rows) * (wr - 1)} {n}")
        check(f"{tag}, passing, XOR gates in the check nodes, in the test of the decision",
              f"{len(rows) * (2 * wr - 1)} {len(rows) * (wr - 1)}")
    check("(3, 6), erased share at which capacity is the rate", f"{502 / 1008:.4f}")
    check("(3, 6), majority gates flipping, passing", f"{1008} {1008 * 4}")
    check("(3, 6), flip-flops flipping, passing", f"{1008} {1008 + 3024}")
    m, n = len(big[3]), 1008
    check("(3, 6), XOR gates in all, flipping, passing", f"{5 * m + n} {11 * m + 5 * m}")
    check("(3, 6), signals between the nodes, flipping", str(n + m))
    check("OR tree over 1008 bits, gates, levels", f"{1008 - 1} {math.ceil(math.log2(1008))}")
    bad = 0
    for v in range(8):
        y, a, b = v & 1, v >> 1 & 1, v >> 2
        bad += (y & a | a & b | y & b) != y ^ ((a != y) + (b != y) >= 2)
    check("majority of three against the rule of algorithm A, cases that differ", str(bad))


def examples():
    head("Worked examples")
    steps, left = peel(TWENTY, 0b11111111)
    check("length 20, bits 0 to 7 missing, steps row:bit", " ".join(f"{i + 1}:{j}" for i, j in steps))
    check("length 20, bits 0 to 7 missing, rest", listed(ones(left)))
    check("length 20, the rest is a code word, bits the equations leave open",
          f"{int(not odd_checks(TWENTY, left))} {listed(ones(unsolved(TWENTY, 0b11111111)))}")
    x = 0.03
    for r in range(1, 5):
        b, q = best_threshold(x, 0.03, 5, 10), misled(x, 10)
        check(f"weights 5 and 10, p 0.03, round {r}, share, misled, odds, their square, b, next share",
              f"{x:.5f} {q:.4f} {(1 - q) / q:.3f} {((1 - q) / q) ** 2:.2f} {b} {step(x, 0.03, 5, 10, b):.5f}")
        x = step(x, 0.03, 5, 10, b)
    check("odds that a received bit is right at 0.03", f"{0.97 / 0.03:.2f}")
    bad = next(x for x in patterns(15, 3) if outcome(masks(PAIRS), run("S", PAIRS, 15, x)[-1]) == "word")
    seen = run("S", PAIRS, 15, bad)
    check("three wrong bits that S turns into a wrong code word", " ".join(listing(x) for x in seen))
    check("odd checks on the way", listed(len(odd_checks(masks(PAIRS), x)) for x in seen))
    check("the same by F, M, A", " ".join(outcome(masks(PAIRS), run(name, PAIRS, 15, bad)[-1]) for name in "FMA"))
    line = next(v for v in read("joint") if v[:2] == [3, 30])
    more, fewer = only(line, "M", "A"), only(line, "A", "M")
    both = sum(k for v, k in enumerate(line[2:]) if v & 0b1010 == 0b1010)
    check("(3, 6), 0.030, M and A, both wrong, sum and difference of the two counts", f"{both} {more + fewer} {more - fewer}")
    head("Exercises")
    check("four checks, pairs of missing bits, filled in", f"15 {sum(peel(FOUR, x)[1] == 0 for x in patterns(6, 2))}")
    check("four checks, triples of missing bits, filled in", f"20 {sum(peel(FOUR, x)[1] == 0 for x in patterns(6, 3))}")
    single = [(lists, n) for name, lists, n, size in ROUND if len(columns(lists, n)[0]) >= 3]
    check("one wrong bit, A right after one round, of", f"{sum(messages(lists, n, 1 << j, [len(columns(lists, n)[0]) - 1])[1:] == [0] for lists, n in single for j in range(n))} {sum(n for lists, n in single)}")
    check("weights 4 and 8, p 0.02, misled in the first round", f"{misled(0.02, 8):.4f}")
    check("weights 4 and 8, p 0.02, thresholds", listed(schedule(0.02, 4, 8, 50)[0]))
    check("weights 4 and 8, p 0.02, shares", " ".join(f"{v:.5f}" for v in schedule(0.02, 4, 8, 50)[1][:8]))
    check("row 1,2,5,6 on the missing bits 2, 3, 4", str((0b00110011 & 0b1110).bit_count()))


def main():
    opening()
    stopping()
    equations()
    distances()
    erasure_runs()
    flipping()
    wrong()
    thresholds()
    noise_runs()
    gates()
    examples()
    print("All chapter 102 numbers reproduced.")


FOUR = masks(SMALL)
EIGHT = [0b11111111, 0b11110000, 0b11001100, 0b10101010]        # bit 1 on the right: 11111111 00001111 00110011 01010101
TWENTY = masks(matrix20())
PAIRS = pairs_and_matchings()
THIRTEEN = [sorted((i + s) % 13 for s in (0, 1, 3, 9)) for i in range(13)]
CODES = {"four checks": (FOUR, 6), "(7, 4)": (masks(HAMMING), 7), "seven lines": (masks(FANO), 7), "(8, 4)": (EIGHT, 8),
         "pairs and matchings": (masks(PAIRS), 15)}
ROUND = (("four checks", SMALL, 6, 1), ("seven lines", FANO, 7, 1), ("pairs and matchings", PAIRS, 15, 1),
         ("length 20", matrix20(), 20, 1), ("thirteen lines", THIRTEEN, 13, 2))
CHAPTER = {                                                     # what the chapter states, the Octave script reads the same lines
    "bits 1, 2, 5 missing, steps": "C2 A1 B5",
    "values filled in": "1 1 1",
    "word at the end": "110011",
    "bits 1, 2, 4 missing, steps and rest": "0 {1,2,4}",
    "missing bits seen by A, B, C, D": "2 2 2 0",
    "code words that fit": "110011 000111",
    "four checks, erased sets, sets with two ends": "64 0",
    "(7, 4), erased sets, sets with two ends": "128 0",
    "seven lines, erased sets, sets with two ends": "128 0",
    "(8, 4), erased sets, sets with two ends": "256 0",
    "pairs and matchings, erased sets, sets with two ends": "32768 0",
    "four checks, stopping sets, smallest size, of that size, distance": "14 3 4 3",
    "four checks, sets whose rest is not the largest stopping set": "0",
    "(7, 4), stopping sets, smallest size, of that size, distance": "62 3 10 3",
    "(7, 4), sets whose rest is not the largest stopping set": "0",
    "seven lines, stopping sets, smallest size, of that size, distance": "15 4 7 4",
    "seven lines, sets whose rest is not the largest stopping set": "0",
    "(8, 4), stopping sets, smallest size, of that size, distance": "124 3 10 4",
    "(8, 4), sets whose rest is not the largest stopping set": "0",
    "pairs and matchings, stopping sets, smallest size, of that size, distance": "277 6 10 6",
    "pairs and matchings, sets whose rest is not the largest stopping set": "0",
    "four checks, stopping sets of size 3": "{1,2,4} {1,3,5} {2,3,6} {4,5,6}",
    "length 20, stopping sets of size 1 to 4": "0 0 0 4",
    "length 20, code words of weight 1 to 4": "0 0 0 4",
    "words of the code that are not orthogonal to a row": "0",
    "stopping sets of size 3": "{2,3,4} {2,5,6} {3,5,7} {4,6,7} {4,5,8} {3,6,8} {4,6,8} {2,7,8} {4,7,8} {6,7,8}",
    "missing 2, 3, 4 as seen by the four rows": "3 0 2 2",
    "code words that fit 0???0110": "01100110",
    "sums of rows added": "1 1",
    "erased sets of 0 to 8 bits": "1 8 28 56 70 56 28 8 1",
    "filled in with four rows": "1 8 28 46 25 0 0 0 0",
    "filled in with six rows": "1 8 28 56 52 0 0 0 0",
    "solved by the equations": "1 8 28 56 56 0 0 0 0",
    "ways of adding 1, those without a stopping set of size 3": "11 0",
    "ways of adding 2, those without a stopping set of size 3": "55 6",
    "matrices": "32768",
    "smallest stopping set above the distance, below it": "0 0",
    "different at a distance of at most 3": "0",
    "different once every sum of rows is a row": "0",
    "0.36 erased, words left": "38 0",
    "0.36 erased, word rates": "0.00019 (0.00014 to 0.00026), 0.00000 (0.00000 to 0.00002)",
    "0.36 erased, only peeling fails, share": "0.0002 +- 0.0001",
    "0.36 erased, bit rates": "4.07e-05 +- 1.3e-05, 0.00e+00 +- 0.0e+00",
    "0.38 erased, words left": "1324 0",
    "0.38 erased, word rates": "0.00662 (0.00627 to 0.00699), 0.00000 (0.00000 to 0.00002)",
    "0.38 erased, only peeling fails, share": "0.0066 +- 0.0004",
    "0.38 erased, bit rates": "1.48e-03 +- 8.1e-05, 0.00e+00 +- 0.0e+00",
    "0.40 erased, words left": "18233 0",
    "0.40 erased, word rates": "0.09116 (0.08991 to 0.09243), 0.00000 (0.00000 to 0.00002)",
    "0.40 erased, only peeling fails, share": "0.0912 +- 0.0013",
    "0.40 erased, bit rates": "2.18e-02 +- 3.1e-04, 0.00e+00 +- 0.0e+00",
    "0.42 erased, words left": "85334 8",
    "0.42 erased, word rates": "0.42667 (0.42450 to 0.42884), 0.00004 (0.00002 to 0.00008)",
    "0.42 erased, only peeling fails, share": "0.4266 +- 0.0022",
    "0.42 erased, bit rates": "1.11e-01 +- 5.8e-04, 1.13e-05 +- 8.2e-06",
    "0.44 erased, words left": "166786 589",
    "0.44 erased, word rates": "0.83393 (0.83229 to 0.83555), 0.00295 (0.00272 to 0.00319)",
    "0.44 erased, only peeling fails, share": "0.8310 +- 0.0016",
    "0.44 erased, bit rates": "2.47e-01 +- 5.2e-04, 8.89e-04 +- 7.5e-05",
    "0.46 erased, words left": "196585 13037",
    "0.46 erased, word rates": "0.98293 (0.98235 to 0.98348), 0.06519 (0.06411 to 0.06628)",
    "0.46 erased, only peeling fails, share": "0.9177 +- 0.0012",
    "0.46 erased, bit rates": "3.37e-01 +- 2.7e-04, 2.18e-02 +- 3.8e-04",
    "0.48 erased, words left": "199907 77167",
    "0.48 erased, word rates": "0.99953 (0.99943 to 0.99962), 0.38583 (0.38370 to 0.38797)",
    "0.48 erased, only peeling fails, share": "0.6137 +- 0.0021",
    "0.48 erased, bit rates": "3.89e-01 +- 1.6e-04, 1.45e-01 +- 8.3e-04",
    "odd checks of 110111": "B C",
    "odd checks at each bit": "1 1 0 2 1 1",
    "word after one round": "110011",
    "four checks, patterns, corrected in one round, by M, by S": "6 6 6 6",
    "seven lines, patterns, corrected in one round, by M, by S": "7 7 7 7",
    "pairs and matchings, patterns, corrected in one round, by M, by S": "15 15 15 15",
    "length 20, patterns, corrected in one round, by M, by S": "20 20 20 20",
    "thirteen lines, patterns, corrected in one round, by M, by S": "91 91 91 91",
    "pairs and matchings, bits 1 and 2 wrong, F": "{1,2} {13,14,15} {1,2,6} {13,14,15} {1,2,6} {13,14,15}",
    "pairs and matchings, bits 1 and 2 wrong, M": "{1,2} {}",
    "pairs and matchings, bits 1 and 2 wrong, S": "{1,2} {2} {}",
    "pairs and matchings, bits 1 and 2 wrong, A": "{1,2} {13,14,15} {6} {}",
    "odd checks after each step of S": "6 3 0",
    "(7, 4), bit 1 wrong, F": "{1} {4,5,6} {4,5,6,7}",
    "(7, 4), bit 4 wrong, F": "{4} {1,2,3,5,6,7} {4} {1,2,3,5,6,7} {4}",
    "(7, 4), one wrong bit, corrected by F, M, S": "3 7 7",
    "2 wrong bits, F, right, wrong code word, no code word": "45 0 60",
    "2 wrong bits, M, right, wrong code word, no code word": "105 0 0",
    "2 wrong bits, S, right, wrong code word, no code word": "105 0 0",
    "2 wrong bits, A, right, wrong code word, no code word": "105 0 0",
    "3 wrong bits, F, right, wrong code word, no code word": "15 180 260",
    "3 wrong bits, M, right, wrong code word, no code word": "255 0 200",
    "3 wrong bits, S, right, wrong code word, no code word": "335 120 0",
    "3 wrong bits, A, right, wrong code word, no code word": "195 60 200",
    "steps of S that do not lower the number of odd checks": "0",
    "code words, patterns, results that depend on the word sent": "32 120 0",
    "cases, cases where another threshold does better": "180 0",
    "weights 3 and 3, p 0.1, wrong after one round, by the 32 cases, by the formula": "0.061920 0.061920",
    "weights 3 and 6, p 0.03, misled, wrong after one round": "0.1330 0.02462",
    "the factor for small shares, 2 x 5 x 0.03": "0.3000",
    "weights 5 and 10, p 0.020, thresholds": "4 3",
    "weights 5 and 10, p 0.025, thresholds": "4 3",
    "weights 5 and 10, p 0.030, thresholds": "4 4 3",
    "weights 5 and 10, p 0.035, thresholds": "4 4 4 3",
    "weights 5 and 10, p 0.040, thresholds": "4 4 4 4 4 4 3",
    "(3, 6), 0.010, wrong words F M S A B": "53693 119 1031 2 2",
    "(3, 6), 0.010, bit rates F M S A B": "1.89e-03 +- 9.2e-05, 2.62e-06 +- 4.8e-07, 2.40e-05 +- 1.5e-06, 2.48e-08 +- 3.5e-08, 2.48e-08 +- 3.5e-08",
    "(3, 6), 0.015, wrong words F M S A B": "106167 847 4537 31 31",
    "(3, 6), 0.015, bit rates F M S A B": "3.23e-02 +- 5.1e-04, 1.97e-05 +- 1.4e-06, 1.18e-04 +- 3.7e-06, 2.96e-06 +- 4.8e-06, 2.96e-06 +- 4.8e-06",
    "(3, 6), 0.020, wrong words F M S A B": "156398 3430 13247 83 83",
    "(3, 6), 0.020, bit rates F M S A B": "1.63e-01 +- 1.0e-03, 9.00e-05 +- 3.2e-06, 3.99e-04 +- 7.4e-06, 2.30e-05 +- 1.4e-05, 2.30e-05 +- 1.4e-05",
    "(3, 6), 0.025, wrong words F M S A B": "185714 10646 30390 878 878",
    "(3, 6), 0.025, bit rates F M S A B": "3.41e-01 +- 1.0e-03, 3.33e-04 +- 7.1e-06, 1.11e-03 +- 1.4e-05, 1.67e-03 +- 1.2e-04, 1.67e-03 +- 1.2e-04",
    "(3, 6), 0.030, wrong words F M S A B": "196832 26337 57162 8791 8791",
    "(3, 6), 0.030, bit rates F M S A B": "4.52e-01 +- 6.4e-04, 1.04e-03 +- 1.4e-05, 2.65e-03 +- 2.3e-05, 2.04e-02 +- 4.2e-04, 2.04e-02 +- 4.2e-04",
    "(3, 6), 0.035, wrong words F M S A B": "199475 53751 91440 40458 40458",
    "(3, 6), 0.035, bit rates F M S A B": "4.90e-01 +- 3.1e-04, 2.76e-03 +- 2.6e-05, 5.51e-03 +- 3.6e-05, 9.62e-02 +- 8.4e-04, 9.62e-02 +- 8.4e-04",
    "(5, 10), 0.020, wrong words F M S A B": "122313 37 129 8698 983",
    "(5, 10), 0.020, bit rates F M S A B": "3.05e-01 +- 1.1e-03, 1.13e-06 +- 4.3e-07, 5.57e-06 +- 1.3e-06, 2.18e-04 +- 7.3e-06, 2.46e-03 +- 1.5e-04",
    "(5, 10), 0.025, wrong words F M S A B": "178590 336 915 25745 11853",
    "(5, 10), 0.025, bit rates F M S A B": "4.46e-01 +- 6.8e-04, 2.80e-05 +- 3.7e-06, 8.00e-05 +- 6.2e-06, 1.23e-03 +- 2.5e-05, 2.96e-02 +- 5.2e-04",
    "(5, 10), 0.030, wrong words F M S A B": "196298 2687 5188 56461 23753",
    "(5, 10), 0.030, bit rates F M S A B": "4.91e-01 +- 3.0e-04, 3.15e-04 +- 1.4e-05, 6.24e-04 +- 1.9e-05, 5.07e-03 +- 6.3e-05, 5.94e-02 +- 7.1e-04",
    "(5, 10), 0.035, wrong words F M S A B": "199551 13537 19884 97143 51534",
    "(5, 10), 0.035, bit rates F M S A B": "4.99e-01 +- 1.2e-04, 2.09e-03 +- 3.9e-05, 3.02e-03 +- 4.5e-05, 1.53e-02 +- 1.3e-04, 1.29e-01 +- 9.6e-04",
    "(5, 10), 0.040, wrong words F M S A B": "199965 42284 52785 138465 82592",
    "(5, 10), 0.040, bit rates F M S A B": "5.00e-01 +- 7.5e-05, 8.13e-03 +- 8.0e-05, 9.75e-03 +- 8.2e-05, 3.69e-02 +- 2.2e-04, 2.06e-01 +- 1.1e-03",
    "undetected errors at all points": "0",
    "pairs whose interval holds zero": "(3, 6), 0.010 AB; (3, 6), 0.015 AB; (3, 6), 0.020 AB; (3, 6), 0.025 AB; (3, 6), 0.030 AB; (3, 6), 0.035 AB",
    "(3, 6), 0.030, only M wrong, only A wrong, difference": "21140 3594 0.0877 +- 0.0015",
    "(3, 6), 0.030, only S wrong, only A wrong, difference": "50431 2060 0.2419 +- 0.0020",
    "(3, 6), 0.030, only M wrong, only S wrong, difference": "8396 39221 -0.1541 +- 0.0020",
    "(5, 10), 0.030, only M wrong, only B wrong, difference": "288 21354 -0.1053 +- 0.0014",
    "(5, 10), 0.030, only M wrong, only S wrong, difference": "1306 3807 -0.0125 +- 0.0007",
    "(5, 10), 0.030, only A wrong, only B wrong, difference": "39887 7179 0.1635 +- 0.0020",
    "(3, 6), 0.030, wrong bits in a wrong word F M S A B": "462.7 7.9 9.3 467.3 467.3",
    "(3, 6), 0.030, wrong words that had stopped F M S A B": "239 22327 57162 0 0",
    "(3, 6), 0.030, mean number of rounds F M S A B": "49.38 6.18 31.87 8.19 8.19",
    "(5, 10), 0.030, wrong bits in a wrong word F M S A B": "500.0 23.5 24.1 18.0 500.0",
    "(5, 10), 0.030, wrong words that had stopped F M S A B": "3 2180 5188 0 0",
    "(5, 10), 0.030, mean number of rounds F M S A B": "49.19 6.95 31.44 18.73 10.17",
    "(3, 6), bits, checks, edges, rank, cycles of length 4": "1008 504 3024 502 0",
    "(3, 6), message wires with 1 bit, with 6 bits": "6048 36288",
    "(3, 6), flipping, XOR gates in the checks, at the bits": "2520 1008",
    "(3, 6), passing, XOR gates in the check nodes, in the test of the decision": "5544 2520",
    "(5, 10), bits, checks, edges, rank, cycles of length 4": "1000 500 5000 496 0",
    "(5, 10), message wires with 1 bit, with 6 bits": "10000 60000",
    "(5, 10), flipping, XOR gates in the checks, at the bits": "4500 1000",
    "(5, 10), passing, XOR gates in the check nodes, in the test of the decision": "9500 4500",
    "(3, 6), erased share at which capacity is the rate": "0.4980",
    "(3, 6), majority gates flipping, passing": "1008 4032",
    "(3, 6), flip-flops flipping, passing": "1008 4032",
    "(3, 6), XOR gates in all, flipping, passing": "3528 8064",
    "(3, 6), signals between the nodes, flipping": "1512",
    "OR tree over 1008 bits, gates, levels": "1007 10",
    "majority of three against the rule of algorithm A, cases that differ": "0",
    "length 20, bits 0 to 7 missing, steps row:bit": "7:5 8:2 13:4 6:1",
    "length 20, bits 0 to 7 missing, rest": "0 3 6 7",
    "length 20, the rest is a code word, bits the equations leave open": "1 0 3 6 7",
    "weights 5 and 10, p 0.03, round 1, share, misled, odds, their square, b, next share": "0.03000 0.2135 3.684 13.57 4 0.02054",
    "weights 5 and 10, p 0.03, round 2, share, misled, odds, their square, b, next share": "0.02054 0.1572 5.361 28.74 4 0.01546",
    "weights 5 and 10, p 0.03, round 3, share, misled, odds, their square, b, next share": "0.01546 0.1231 7.124 50.75 3 0.00887",
    "weights 5 and 10, p 0.03, round 4, share, misled, odds, their square, b, next share": "0.00887 0.0744 12.445 154.87 3 0.00241",
    "odds that a received bit is right at 0.03": "32.33",
    "three wrong bits that S turns into a wrong code word": "{1,10,11} {1,5,10,11} {1,5,9,10,11} {1,5,9,10,11,13}",
    "odd checks on the way": "5 4 3 0",
    "the same by F, M, A": "none none none",
    "(3, 6), 0.030, M and A, both wrong, sum and difference of the two counts": "5197 24734 17546",
    "four checks, pairs of missing bits, filled in": "15 15",
    "four checks, triples of missing bits, filled in": "20 16",
    "one wrong bit, A right after one round, of": "55 55",
    "weights 4 and 8, p 0.02, misled in the first round": "0.1243",
    "weights 4 and 8, p 0.02, thresholds": "3 3 3 2",
    "weights 4 and 8, p 0.02, shares": "0.02000 0.00845 0.00336 0.00136 0.00027 0.00001 0.00000 0.00000",
    "row 1,2,5,6 on the missing bits 2, 3, 4": "1",
}

if __name__ == "__main__":
    main()
