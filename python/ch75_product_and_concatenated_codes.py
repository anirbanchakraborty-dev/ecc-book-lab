"""Reproduce the numbers of chapter 75 of Error Correction Coding.

    python3 python/ch75_product_and_concatenated_codes.py

The script recomputes the numbers that the chapter takes from it, prints each one
beside the value the chapter gives, and exits with an error at the first
difference. Error patterns are decoded as they stand, because every decoder here
acts on a codeword plus an error pattern as it acts on the pattern alone.

Part names used below:
  a row or a column of a product array is an integer whose bit i is place i + 1
  a passage over the rows or over the columns is a pass
  GF(4) is {0, 1, 2, 3} with 2 = omega and 3 = omega + 1
  GF(8) uses the powers of alpha with alpha^3 = alpha + 1
"""

import itertools
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def show(label, value, stated):
    ok = value == stated
    print(f"{label}: {value} (chapter: {stated}) {'ok' if ok else 'DIFFERS'}")
    if not ok:
        sys.exit(1)


def head(title):
    print(f"== {title}")


def bits(word):
    return "".join(str(b) for b in word)


def half_up(x, digits):
    """Text of x rounded to the given number of decimals, ties away from zero."""
    scale = pow(10, digits)
    whole = math.floor(x * scale + 0.5)
    if digits == 0:
        return str(whole)
    return f"{whole // scale}.{whole % scale:0{digits}d}"


# The two binary codes. CHECKS holds the check pattern of places 1 to 7 of the
# (7, 4, 3) code, in which c5 = m1+m3+m4, c6 = m1+m2+m4 and c7 = m2+m3+m4.
CHECKS = [0b110, 0b011, 0b101, 0b111, 0b100, 0b010, 0b001]


def syndrome(word):
    s = 0
    for i in range(7):
        if word >> i & 1:
            s ^= CHECKS[i]
    return s


def hamming_line(word):
    """The codeword within one place of a word of 7 bits, which always exists."""
    s = syndrome(word)
    return word ^ (1 << CHECKS.index(s)) if s else word


def extended_line(word):
    """The (8, 4, 4) codeword within one place, or the word unchanged if there is none."""
    if bin(word).count("1") % 2 == 0:
        return word
    s = syndrome(word & 127)
    return word ^ (1 << CHECKS.index(s)) if s else word ^ 128


HAMMING = [hamming_line(w) for w in range(128)]
EXTENDED = [extended_line(w) for w in range(256)]
SPREAD = [sum((w >> i & 1) << (8 * i) for i in range(8)) for w in range(256)]


def swap(lines):
    """Rows to columns, for an array of at most 8 by 8 places."""
    whole = 0
    for i, w in enumerate(lines):
        whole |= SPREAD[w] << i
    return [whole >> (8 * i) & 255 for i in range(len(lines))]


def one_pass(lines, table):
    """Decode every line and turn the array, so that the next pass takes the other lines."""
    return swap([table[w] for w in lines])


def wrong_after(patterns, n, table, passes):
    """How many patterns are not all zero after each number of passes in the list."""
    counts = [0] * len(passes)
    for places in patterns:
        lines = [0] * n
        for p in places:
            lines[p // n] |= 1 << (p % n)
        done = 0
        for k, target in enumerate(passes):
            while done < target:
                lines = one_pass(lines, table)
                done += 1
            counts[k] += any(lines)
    return counts


def array_text(lines, n):
    return "/".join("".join(str(w >> i & 1) for i in range(n)) for w in lines)


# GF(4) and the outer (5, 2, 4) code.
def times4(a, b):
    if a == 0 or b == 0:
        return 0
    return (a - 1 + b - 1) % 3 + 1


def outer5(a, b):
    return [a, a ^ b, a ^ times4(2, b), a ^ times4(3, b), b]


OUTER5 = [outer5(a, b) for a in range(4) for b in range(4)]


def pair_word(s):
    """The inner (3, 2, 2) word of a symbol of GF(4), its two bits and their parity."""
    return [s >> 1, s & 1, (s >> 1) ^ (s & 1)]


def split15(places):
    """The symbols read from five blocks of three bits, and the failed blocks."""
    word = [0] * 15
    for p in places:
        word[p] = 1
    symbols = [2 * word[3 * j] + word[3 * j + 1] for j in range(5)]
    failed = [j for j in range(5) if sum(word[3 * j:3 * j + 3]) % 2]
    return symbols, failed


def plain15(places):
    """Two stages with no erasure. True when the all-zero word comes back."""
    symbols, _ = split15(places)
    return sum(s != 0 for s in symbols) <= 1


def gmd15(places):
    """Trials with three and with one erasure, least reliable blocks first, then lowest place."""
    symbols, failed = split15(places)
    order = failed + [j for j in range(5) if j not in failed]
    for e in (3, 1):
        kept = [j for j in range(5) if j not in order[:e]]
        for c in OUTER5:
            t = sum(symbols[j] != c[j] for j in kept)
            if 2 * t + e < 4:
                total = sum((1 if j in failed else 2 * (symbols[j] != c[j])) for j in range(5))
                if total < 4:
                    return not any(c)
    return False


# GF(8) and the small Justesen code.
POWER8 = [1, 2, 4, 3, 6, 7, 5]


def times8(a, b):
    if a == 0 or b == 0:
        return 0
    return POWER8[(POWER8.index(a) + POWER8.index(b)) % 7]


def weight(x):
    return bin(x).count("1")


def lightest(m, count):
    """The sum of the weights of the lightest `count` words whose two halves of m bits are nonzero."""
    total, j = 0, 2
    while count > 0:
        words = math.comb(2 * m, j) - 2 * math.comb(m, j)
        used = min(count, words)
        total += used * j
        count -= used
        j += 1
    return total


# The chain of the (4, 4, 1), (4, 3, 2) and (4, 1, 4) codes.
def label_word(a, b, c):
    word = 0b0001 * a ^ 0b0011 * (b >> 1) ^ 0b0101 * (b & 1) ^ 0b1111 * c
    return tuple(word >> (3 - i) & 1 for i in range(4))


LABEL_WORD = {(a, b, c): label_word(a, b, c) for a in range(2) for b in range(4) for c in range(2)}
CHAIN = {key: int(bits(w), 2) for key, w in LABEL_WORD.items()}


def multilevel_weights(first, second, third):
    """The weights of the words of a three-level code over the chain, as a count for each weight."""
    counts = [0] * (4 * len(first[0]) + 1)
    for a in first:
        for b in second:
            for c in third:
                counts[sum(weight(CHAIN[x]) for x in zip(a, b, c))] += 1
    return counts


def span(rows):
    """All sums of rows of integers, by exclusive or."""
    words = [[0] * len(rows[0])]
    for row in rows:
        words += [[x ^ y for x, y in zip(w, row)] for w in words]
    return words


EXT_ROWS = [[1, 0, 0, 0, 1, 1, 0, 1], [0, 1, 0, 0, 0, 1, 1, 1], [0, 0, 1, 0, 1, 0, 1, 1], [0, 0, 0, 1, 1, 1, 1, 0]]


def square():
    head("a square of bits")
    table = [[1, 0, 1], [0, 1, 1], [1, 1, 1]]
    full = [row + [sum(row) % 2] for row in table]
    full.append([sum(col) % 2 for col in zip(*full)])
    show("the coded square", "/".join(bits(r) for r in full), "1010/0110/1111/0011")

    def odd(flips):
        work = [row[:] for row in full]
        for i, j in flips:
            work[i - 1][j - 1] ^= 1
        rows = [i + 1 for i in range(4) if sum(work[i]) % 2]
        cols = [j + 1 for j in range(4) if sum(r[j] for r in work) % 2]
        return f"rows {bits(rows) or '-'} columns {bits(cols) or '-'}"

    show("odd parities, one error at row 2, column 3", odd([(2, 3)]), "rows 2 columns 3")
    show("odd parities, errors at columns 1 and 3 of row 2", odd([(2, 1), (2, 3)]), "rows - columns 13")
    show("odd parities, errors at rows 1, 3 and columns 2, 4", odd([(1, 2), (1, 4), (3, 2), (3, 4)]), "rows - columns -")


def product():
    head("row then column decoding of the (49, 16, 9) code")
    start = [3, 3, 0, 0, 0, 0, 0]
    show("four errors", array_text(start, 7), "1100000/1100000/0000000/0000000/0000000/0000000/0000000")
    rows = [HAMMING[w] for w in start]
    show("after the rows", array_text(rows, 7), "1110000/1110000/0000000/0000000/0000000/0000000/0000000")
    cols = swap([HAMMING[w] for w in swap(rows)])
    show("after the columns", array_text(cols, 7), "1110000/1110000/1110000/0000000/0000000/0000000/0000000")
    show("errors now", sum(weight(w) for w in cols), 9)
    show("every line is a codeword", all(HAMMING[w] == w for w in cols + swap(cols)), True)
    show("places changed by the decoder", sum(weight(x ^ y) for x, y in zip(start, cols)), 5)
    for errors, total, stated in ((1, 49, 0), (2, 1176, 0), (3, 18424, 0), (4, 211876, 9261)):
        show(f"patterns of {errors}", math.comb(49, errors), total)
        show("  wrong after two passes", wrong_after(itertools.combinations(range(49), errors), 7, HAMMING, [2])[0], stated)

    show("two rows with two errors each", math.comb(7, 2) * math.comb(7, 2) * math.comb(7, 2), 9261)
    show("percent of the patterns of 4", half_up(100 * 9261 / 211876, 2), "4.37")

    head("passes over the (64, 16, 16) code")
    lines = [0b00000101, 0, 0, 0b00100100, 0, 0, 0, 0]
    show("four errors in rows 1 and 4", array_text(lines, 8)[:35], "10100000/00000000/00000000/00100100")
    seen = []
    for _ in range(4):
        lines = one_pass(lines, EXTENDED)
        seen.append(sum(weight(w) for w in lines))
    show("errors after passes 1 to 4", " ".join(str(v) for v in seen), "4 2 0 0")
    show("patterns of 4", math.comb(64, 4), 635376)
    counts = wrong_after(itertools.combinations(range(64), 4), 8, EXTENDED, [2, 3, 4])
    show("wrong after 2, 3 and 4 passes", " ".join(str(v) for v in counts), "10192 784 784")
    show("two by two squares", math.comb(8, 2) * math.comb(8, 2), 784)
    show("two rows with two errors each that share one column", 28 * 8 * 7 * 6, 9408)
    show("percent wrong after 2 and 3 passes", " ".join(half_up(100 * v / 635376, 2) for v in counts[:2]), "1.60 0.12")


def read_record():
    with open(os.path.join(HERE, "..", "data", "ch75", "simulation.txt"), encoding="utf-8") as handle:
        rows = [s.split() for s in handle if s.startswith(("product ", "multilevel "))]
    return ([[int(v) for v in r[1:]] for r in rows if r[0] == "product"],
            [[int(v) for v in r[1:]] for r in rows if r[0] == "multilevel"])


PRODUCT_STATED = {
    4: "1.59 0.12 0.12 0.12",
    5: "7.31 0.76 0.76 0.76",
    6: "19.11 2.95 2.61 2.61",
    7: "37.01 8.77 6.60 6.60",
    8: "57.82 20.47 14.06 13.93",
    9: "77.13 38.94 26.28 25.51",
    10: "90.34 60.61 43.43 41.08",
    11: "97.13 80.36 63.45 59.03",
    12: "99.43 92.83 81.66 76.53",
    13: "99.88 98.15 93.31 89.46",
    14: "99.98 99.67 98.39 96.76",
    15: "100.00 99.95 99.69 99.31",
    16: "100.00 100.00 99.98 99.92",
}
MULTILEVEL_STATED = {
    3: "200000 9416 7817 1.20",
    4: "200000 2797 2117 1.32",
    5: "400000 1091 710 1.54",
    6: "1000000 332 196 1.69",
}


def record():
    head("random patterns in the (64, 16, 16) code, from the record")
    rows, _ = read_record()
    for r in rows:
        share = " ".join(half_up(100 * v / r[1], 2) for v in r[2:6])
        show(f"{r[0]} errors, percent wrong after 2, 3, 4 passes and at the end", share, PRODUCT_STATED[r[0]])
    show("words for each number of errors", " ".join(str(v) for v in sorted({r[1] for r in rows})), "200000")
    show("8 errors: wrong at the end, stalled, wrong codeword, still changing",
         " ".join(str(v) for v in rows[4][5:9]), "27864 27147 0 717")
    show("12 errors: wrong at the end, stalled, wrong codeword, still changing",
         " ".join(str(v) for v in rows[8][5:9]), "153051 103398 512 49141")


def concatenated():
    head("the (15, 4, 8) concatenated code")
    show("outer word of (1, omega)", bits(outer5(1, 2)), "13202")
    show("its inner words", " ".join(bits(pair_word(s)) for s in outer5(1, 2)), "011 110 101 000 101")
    outer = sorted(sum(s != 0 for s in c) for c in OUTER5)
    show("outer weights", f"{outer[0]} then {outer[1]} to {outer[-1]}", "0 then 4 to 4")
    whole = sorted(sum(sum(pair_word(s)) for s in c) for c in OUTER5)
    show("weights of the whole code", f"{whole[0]} then {whole[1]} to {whole[-1]}", "0 then 8 to 8")
    stated = {1: "15 15 15", 2: "105 65 105", 3: "455 135 455", 4: "1365 155 60", 5: "3003 101 330"}
    for errors in range(1, 6):
        patterns = list(itertools.combinations(range(15), errors))
        plain = sum(plain15(p) for p in patterns)
        gmd = sum(gmd15(p) for p in patterns)
        show(f"{errors} errors: patterns, corrected in two stages, corrected by GMD", f"{len(patterns)} {plain} {gmd}",
             stated[errors])
    show("three errors at places 1, 2 and 4, two stages", plain15((0, 1, 3)), False)
    show("three errors at places 1, 2 and 4, GMD", gmd15((0, 1, 3)), True)


def justesen():
    head("a Justesen code from GF(8)")
    inner = [min(weight(x) + weight(times8(g, x)) for x in range(1, 8)) for g in POWER8]
    show("inner distances for alpha^0 to alpha^6", bits(inner), "2223322")
    met = {}
    for g in POWER8:
        for x in range(1, 8):
            met[x, times8(g, x)] = met.get((x, times8(g, x)), 0) + 1
    show("words met, and the most codes that share one", f"{len(met)} {max(met.values())}", "49 1")
    least = 99
    for message in itertools.product(range(8), repeat=4):
        if not any(message):
            continue
        total = 0
        for g in POWER8:
            value = 0
            for m in reversed(message):
                value = times8(value, g) ^ m
            total += weight(value) + weight(times8(g, value))
        least = min(least, total)
    show("least weight of the (42, 12) code", least, 9)
    stated = {3: "7 42 12 4 8 0.190", 4: "15 120 32 8 16 0.133", 8: "255 4080 1024 128 320 0.078",
              12: "4095 98280 24576 2048 6320 0.064", 16: "65535 2097120 524288 32768 126720 0.060"}
    for m in (3, 4, 8, 12, 16):
        n = 2 ** m - 1
        k = 2 ** (m - 1)
        bound = lightest(m, n - k + 1)
        show(f"m = {m}: N, length, dimension, D, bound, bound over length",
             f"{n} {2 * m * n} {m * k} {n - k + 1} {bound} {half_up(bound / (2 * m * n), 3)}", stated[m])
    low, high = 0.0, 0.5
    for _ in range(60):
        mid = (low + high) / 2
        entropy = -mid * math.log2(mid) - (1 - mid) * math.log2(1 - mid)
        low, high = (mid, high) if entropy < 0.5 else (low, mid)
    show("the fraction whose binary entropy is 1/2", half_up(low, 3), "0.110")


def multilevel():
    head("three levels over the chain (4, 4), (4, 3), (4, 1)")
    show("blocks of labels 0 b 0", " ".join(bits(LABEL_WORD[0, b, 0]) for b in range(4)), "0000 0101 0011 0110")
    show("blocks of labels 1 b 0", " ".join(bits(LABEL_WORD[1, b, 0]) for b in range(4)), "0001 0100 0010 0111")
    first = span([[1, 1, 1, 1]])
    second = [b for b in itertools.product(range(4), repeat=4) if b[0] ^ b[1] ^ b[2] ^ b[3] == 0]
    third = list(itertools.product(range(2), repeat=4))
    counts = multilevel_weights(first, second, third)
    show("words of the (16, 11) code", sum(counts), 2048)
    show("least weight and its words", f"{next(w for w in range(1, 17) if counts[w])} {counts[4]}", "4 140")
    odd = multilevel_weights([[1, 1, 1, 1]], second, third)
    show("of those, with first label 1", odd[4], 64)
    show("four odd blocks of weight 1", 4 ** 4, 256)
    show("neighbors met level by level", 256 + 140 - 64, 332)
    show("332 over 140", half_up(332 / 140, 2), "2.37")

    ext = span(EXT_ROWS)
    pairs = [[2 * x + y for x, y in zip(u, v)] for u in ext for v in ext]
    even = [c for c in itertools.product(range(2), repeat=8) if sum(c) % 2 == 0]
    counts = multilevel_weights(span([[1] * 8]), pairs, even)
    show("words of the (32, 16) code", sum(counts), 65536)
    show("least weight and its words", f"{next(w for w in range(1, 33) if counts[w])} {counts[8]}", "8 620")

    head("one error that passes from level to level")
    values = [1, 1, 1, -0.2] * 3 + [1, 1, -0.2, 1]

    def cost(word):
        return sum(abs(y) for y, c in zip(values, word) if (y < 0) != bool(c))

    best = {}
    for a in first:
        for b in second:
            for c in third:
                word = [x for key in zip(a, b, c) for x in LABEL_WORD[key]]
                key = a[0]
                if key not in best or cost(word) < best[key][0] - 1e-9:
                    best[key] = (cost(word), word)
    free = [sum(min(sum(abs(y) for y, c in zip(values[4 * j:4 * j + 4], LABEL_WORD[a, b, c3]) if (y < 0) != bool(c))
                    for b in range(4) for c3 in range(2)) for j in range(4)) for a in range(2)]
    show("costs of a = 0 and a = 1 at the first level", " ".join(half_up(v, 1) for v in free), "0.8 0.0")
    show("least costs of codewords with a = 0 and a = 1", " ".join(half_up(best[a][0], 1) for a in range(2)), "0.8 1.2")
    show("ones in the best codeword with a = 0", sum(best[0][1]), 0)

    head("eight points on a circle")
    show("squared distances of the subsets", " ".join(half_up(4 * math.sin(math.pi / n) ** 2, 3) for n in (8, 4, 2)),
         "0.586 2.000 4.000")
    show("eight times the first", half_up(8 * 4 * math.sin(math.pi / 8) ** 2, 2), "4.69")
    show("a factor of 2 in decibels", half_up(10 * math.log10(2), 2), "3.01")

    head("level by level against a joint decision, from the record")
    _, rows = read_record()
    for snr, words, stage, joint in rows:
        show(f"{snr} dB: words, wrong by levels, wrong jointly, ratio",
             f"{words} {stage} {joint} {half_up(stage / joint, 2)}", MULTILEVEL_STATED[snr])


def main():
    square()
    product()
    record()
    concatenated()
    justesen()
    multilevel()
    print("All chapter 75 numbers reproduced.")


if __name__ == "__main__":
    main()
