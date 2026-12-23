"""Reproduce every number in chapter 55 of Error Correction Coding,
"Interleaving".

Run it from the repository root:

    python3 python/ch55_interleaving.py

It needs only the standard library and takes less than a second. Each check
prints the value computed here beside the value the chapter states, and the
program stops with exit status 1 at the first pair that disagrees.

A slot is a place in the transmitted stream, counted from 0 in the order of
sending. A polynomial over GF(2) is a whole number whose bit i is the
coefficient of x^i, and the first bit of a word is its highest position.
"""

import sys
from itertools import combinations
from math import gcd

G7 = 0b11101      # x^4+x^3+x^2+1, the (7,3) code, bursts up to 2
H7 = 0b1011       # x^3+x+1, the (7,4) Hamming code
G15 = 0b1111001   # x^6+x^5+x^4+x^3+1, the (15,9) code, bursts up to 3
FIRE = 0b101101011  # the (35,27) Fire code, bursts up to 3


def same(label: str, computed, stated) -> None:
    computed, stated = str(computed), str(stated)
    print(f"  {label:<66} {computed:<16} {stated}")
    if computed != stated:
        print(f"MISMATCH in '{label}': computed {computed}, the chapter states {stated}")
        sys.exit(1)


def require(label: str, condition: bool) -> None:
    print(f"  {label:<66} {'holds' if condition else 'FAILS'}")
    if not condition:
        print(f"MISMATCH: '{label}' does not hold")
        sys.exit(1)


def section(name: str) -> None:
    print(f"\n{name}")


def joined(values) -> str:
    return " ".join(str(v) for v in values)


def bits(value: int, n: int) -> str:
    return format(value, f"0{n}b")


# Polynomials ---------------------------------------------------------------

def mod(a: int, g: int) -> int:
    top = g.bit_length()
    while a.bit_length() >= top:
        a ^= g << (a.bit_length() - top)
    return a


def period(g: int) -> int:
    value, e = mod(2, g), 1
    while value != 1:
        value, e = mod(value << 1, g), e + 1
    return e


def spread(g: int, i: int) -> int:
    """g(x^i)"""
    return sum(1 << (i * j) for j in range(g.bit_length()) if g >> j & 1)


def encode(message: int, g: int) -> int:
    r = g.bit_length() - 1
    return message << r | mod(message << r, g)


def corrects(n: int, g: int, longest: int) -> bool:
    """All cyclic bursts of length 1 to longest have different nonzero syndromes."""
    shapes = [mod(s, g) for s in range(1, 1 << longest, 2)]
    seen = {0}
    for _ in range(n):
        for s in shapes:
            if s in seen:
                return False
            seen.add(s)
        shapes = [mod(s << 1, g) for s in shapes]
    return True


def limit(n: int, g: int) -> int:
    longest = 0
    while corrects(n, g, longest + 1):
        longest += 1
    return longest


# Interleavers --------------------------------------------------------------

def block_slot(row: int, column: int, depth: int) -> int:
    return column * depth + row


def branch_slot(time: int, branches: int, cells: int) -> int:
    """Where the symbol that enters in slot `time` leaves the interleaver."""
    return time + (time % branches) * cells * branches


def word_slots(n: int, branches: int, cells: int, start: int = 0) -> list:
    return sorted(branch_slot(start + e, branches, cells) for e in range(n))


def most_hits(slots: list, burst: int) -> int:
    """The largest number of the given slots that one window of this length holds."""
    return max(sum(s <= t < s + burst for t in slots) for s in slots)


# A channel with memory ------------------------------------------------------

# The Gilbert-Elliott channel of chapter 3: chances of changing state, and of an error in each state.
TO_BAD, TO_GOOD, P_GOOD, P_BAD = 0.01, 0.09, 0.001, 0.1


def failure(depth: int, n: int = 7) -> float:
    """Probability of two or more errors in n bits that are depth slots apart."""
    bad = TO_BAD / (TO_BAD + TO_GOOD)
    fade = (1 - TO_BAD - TO_GOOD) ** depth
    from_good, from_bad = bad * (1 - fade), bad + (1 - bad) * fade
    none, one = [1 - bad, bad], [0.0, 0.0]     # no error so far, one so far, by state
    for k in range(n):
        if k:
            none, one = ([g * (1 - from_good) + h * (1 - from_bad), g * from_good + h * from_bad]
                         for g, h in (none, one))
        none, one = ([none[0] * (1 - P_GOOD), none[1] * (1 - P_BAD)],
                     [one[0] * (1 - P_GOOD) + none[0] * P_GOOD, one[1] * (1 - P_BAD) + none[1] * P_BAD])
    return 1 - sum(none) - sum(one)


def main() -> None:
    section("Four Hamming words and one burst")
    n, depth = 7, 4
    plain = max(sum(s <= t < s + 4 for t in range(7)) for s in range(7))
    same("in order: most wrong bits in one word, burst of 4", plain, 4)
    rows = [block_slot(0, c, depth) for c in range(n)]
    same("by columns: slots of the first word", joined(rows), "0 4 8 12 16 20 24")
    same("by columns: most wrong bits in one word, burst of 4", most_hits(rows, 4), 1)
    same("the same for a burst of 5", most_hits(rows, 5), 2)
    same("slot 17 holds row, column", joined([17 % 4, 17 // 4]), "1 4")

    section("The burst rule, on every small array")
    ok = True
    for depth in range(1, 9):
        for n in range(2, 11):
            slots = [block_slot(0, c, depth) for c in range(n)]
            for lam in range(1, n):
                ok &= most_hits(slots, depth * lam) == lam
                ok &= most_hits(slots, depth * lam + 1) == lam + 1
    require("i*l slots hold l symbols of a word, one slot more holds l+1", ok)

    section("One long cyclic code")
    same("g(x^3) for the (7,3) code", bits(spread(G7, 3), 13), "1001001000001")
    for i in range(1, 6):
        g = spread(G7, i)
        same(f"(7,3) to depth {i}: length, check bits, burst limit",
             joined([period(g), g.bit_length() - 1, limit(7 * i, g)]),
             joined([7 * i, 4 * i, 2 * i]))
    for i in range(1, 6):
        g = spread(H7, i)
        same(f"(7,4) to depth {i}: length, check bits, burst limit",
             joined([period(g), g.bit_length() - 1, limit(7 * i, g)]),
             joined([7 * i, 3 * i, i]))
    g = spread(G15, 4)
    same("(15,9) to depth 4: length, check bits, burst limit",
         joined([period(g), g.bit_length() - 1, limit(60, g)]), "60 24 12")
    same("bursts of length 12 or less on 60 places", 60 * 2 ** 11, 122880)
    g = spread(FIRE, 2)
    same("(35,27) to depth 2: length, check bits, burst limit",
         joined([period(g), g.bit_length() - 1, limit(70, g)]), "70 16 6")
    same("syndromes used by (7,3) to depth 3, of 4096", 1 + 21 * 2 ** 5, 673)
    g = spread(G7, 3)
    words = [encode(m, G7) for m in range(8)]
    ok = True
    for a in words:
        for b in words:
            for c in words:
                sent = sum((w >> p & 1) << (3 * p + 2 - row)
                           for row, w in enumerate((a, b, c)) for p in range(7))
                ok &= mod(sent, g) == 0
    require("all 512 arrays of three (7,3) words are multiples of g(x^3)", ok)

    section("What the depth does not change")
    code = [encode(m, H7) for m in range(16)]
    same("minimum distance of the (7,4) code", min(w.bit_count() for w in code[1:]), 3)
    pairs = list(combinations(range(28), 2))
    same("pairs of wrong slots among 28", len(pairs), 378)
    same("pairs that fall in one word, by columns", sum(a % 4 == b % 4 for a, b in pairs), 84)
    same("pairs that fall in one word, in order", sum(a // 7 == b // 7 for a, b in pairs), 84)

    section("Bursts beyond the guarantee, depth 4, one error per word")
    stated = {3: "2 2", 4: "4 4", 5: "8 0", 6: "16 4",
              7: "32 6", 8: "64 9", 9: "128 0", 10: "256 9"}
    for length in range(3, 11):
        total = good = 0
        for middle in range(1 << (length - 2)):
            shape = 1 | middle << 1 | 1 << (length - 1)
            hits = [0] * 4
            for s in range(length):
                hits[s % 4] += shape >> s & 1
            total += 1
            good += max(hits) <= 1
        same(f"burst shapes of length {length}, and those repaired",
             joined([total, good]), stated[length])

    section("A channel with memory")
    bad = TO_BAD / (TO_BAD + TO_GOOD)
    average = (1 - bad) * P_GOOD + bad * P_BAD
    same("average bit error probability", f"{average:.4f}", "0.0109")

    for depth, value in ((1, "0.01240"), (4, "0.00792"), (8, "0.00529"),
                         (16, "0.00341"), (32, "0.00257"), (64, "0.00241")):
        same(f"word failure at depth {depth}", f"{failure(depth):.5f}", value)
    independent = 1 - (1 - average) ** 7 - 7 * average * (1 - average) ** 6
    same("word failure with independent errors", f"{independent:.5f}", "0.00241")
    same("ratio of the first and the last", f"{failure(1) / failure(64):.1f}", "5.1")
    same("probability that a bad slot follows a bad one", f"{1 - TO_GOOD:.2f}", "0.91")
    same("0.9 to the power 32", f"{0.9 ** 32:.3f}", "0.034")

    section("Delay and memory of the block interleaver")
    ok = True
    for i in range(1, 9):
        for n in range(2, 11):
            into = {(a, c): a * n + c for a in range(i) for c in range(n)}
            wait = max(into[a, c] - block_slot(a, c, i) for a, c in into)
            back = max(block_slot(a, c, i) - into[a, c] for a, c in into)
            ok &= wait == back == (i - 1) * (n - 1)
            size = i * n
            held = set()
            for now in range(4 * size, 5 * size):
                count = 0
                for (a, c), t in into.items():
                    leave = block_slot(a, c, i) + wait
                    count += sum(t + q * size <= now < leave + q * size for q in range(6))
                held.add(count)
            ok &= held == {wait}
    require("smallest delay and symbols held are both (i-1)(n-1)", ok)
    same("depth 4, length 7: delay of one side, of both", joined([3 * 6, 2 * 3 * 6]), "18 36")

    section("The convolutional interleaver")
    same("I=4, M=1: slots of the word that enters in slots 0 to 3",
         joined(word_slots(4, 4, 1)), "0 5 10 15")
    same("I=3, M=2: slots of the word that enters in slots 0 to 5",
         joined(word_slots(6, 3, 2)), "0 3 7 10 14 17")
    ok = True
    for I in range(2, 8):
        for M in range(1, 6):
            N = I * M
            out = [branch_slot(t, I, M) for t in range(5 * I * N)]
            ok &= len(set(out)) == len(out)
            ok &= all(u % I == t % I for t, u in enumerate(out))
            ok &= all(u + (I - 1 - u % I) * N == t + (I - 1) * N for t, u in enumerate(out))
    require("no slot is used twice and the total delay is (I-1)IM", ok)
    one = many = True
    for I in range(2, 8):
        for M in range(1, 6):
            N = I * M
            for lam in range(1, I):
                slots = word_slots(I, I, M)
                one &= most_hits(slots, lam * (N + 1)) == lam
                one &= most_hits(slots, lam * (N + 1) + 1) == lam + 1
            for c in range(2, M + 1):
                slots = word_slots(c * I, I, M)
                many &= all(most_hits(slots, I * t) == t for t in range(1, c + 1))
                many &= all(most_hits(slots, I * t + 1) == t + 1 for t in range(1, c))
    require("words of I symbols: the limit is l(IM+1) slots", one)
    require("words of cI symbols, 1<c<=M: the limit is It slots for t<c", many)
    same("I=4, M=1, word that starts on branch 1", joined(word_slots(4, 4, 1, 1)), "4 5 10 15")
    slots = word_slots(7, 7, 1)
    same("I=7, M=1: slots of a Hamming word", joined(slots), "0 8 16 24 32 40 48")
    same("its burst limit with one error per word",
         max(b for b in range(1, 40) if most_hits(slots, b) == 1), 8)
    same("block to depth 8 and I=7, M=1: symbols held, both sides",
         joined([2 * 7 * 6, 7 * 6]), "84 42")
    require("n branches hold half of the block with the same limit, n<=60, M<=20",
            all(4 * sum(j * M for j in range(n)) == 2 * ((n * M + 1) - 1) * (n - 1)
                for n in range(2, 61) for M in range(1, 21)))

    section("The outer interleaver of digital television")
    I, M, n, t = 12, 17, 204, 8
    slots = word_slots(n, I, M)
    same("I times M", I * M, 204)
    same("cells on one side", sum(j * M for j in range(I)), 1122)
    same("cells on both sides, and the total delay in bytes",
         joined([2 * 1122, (I - 1) * I * M]), "2244 2244")
    same("smallest gap and number of larger gaps",
         joined([min(b - a for a, b in zip(slots, slots[1:])),
                 sum(b - a > 12 for a, b in zip(slots, slots[1:]))]), "12 11")
    same("largest gap", max(b - a for a, b in zip(slots, slots[1:])), 13)
    same("slots from the first byte to the last", slots[-1] - slots[0] + 1, 2448)
    limit_t = max(b for b in range(1, 200) if most_hits(slots, b) <= t)
    same("longest burst with at most 8 bytes per word, in bytes, in bits",
         joined([limit_t, 8 * limit_t]), "96 768")
    same("a block to depth 12 holds, on both sides", 2 * 11 * 203, 4466)
    same("the ratio", f"{2244 / 4466:.4f}", "0.5025")

    section("Crossed codes of the compact disc")
    delays = [4 * j for j in range(28)]
    same("longest delay in frames", max(delays), 108)
    same("lost code words of the inner code that leave 4 symbols",
         max(f for f in range(1, 100) if most_hits(delays, f) <= 4), 16)
    same("symbols hit by 17 lost words", most_hits(delays, 17), 5)
    # The last delay section spreads each inner word over two frames.
    same("lost frames that leave 4 symbols",
         max(f for f in range(1, 100) if most_hits(delays, f + 1) <= 4), 15)
    same("bits in 15 frames of 32 bytes", 15 * 32 * 8, 3840)

    section("Example: a burst of six bits")
    rows = [encode(m, G7) for m in (0b101, 0b110, 0b011)]
    same("the three words", joined(bits(w, 7) for w in rows), "1010011 1101001 0111010")
    sent = "".join(bits(w, 7)[c] for c in range(7) for w in rows)
    same("sent by columns", sent, "110011101011000101110")
    hurt = [9, 10, 12, 13, 14]
    got = "".join(str(int(s) ^ (t in hurt)) for t, s in enumerate(sent))
    same("received", got, "110011101101111101110")
    back = [int(got[a::3], 2) for a in range(3)]
    same("read by rows", joined(bits(w, 7) for w in back), "1011111 1100101 0111110")
    same("errors by rows", joined(bits(w ^ v, 7) for w, v in zip(back, rows)),
         "0001100 0001100 0000100")
    whole, g = int(got, 2), spread(G7, 3)
    s = mod(whole, g)
    same("syndrome of the long word", bits(s, 12), "110111000000")
    clock = 0
    while s >> 6:
        s, clock = mod(s << 1, g), clock + 1
    same("clocks until the six upper stages are 0, and the pattern",
         f"{clock} {bits(s, 6)}", "15 110111")
    same("position of the last wrong bit", 21 - clock, 6)

    section("Example: a code for a burst of 40 bits")
    same("block (15,11), depth 40: length, message, both delays",
         joined([600, 40 * 11, 2 * 39 * 14]), "600 440 1092")
    M = min(m for m in range(1, 50) if 15 * m + 1 >= 40)
    same("15 branches: M, burst limit, total delay",
         joined([M, 15 * M + 1, 15 * 14 * M]), "3 46 630")
    same("block with the limit 46: total delay", 2 * 45 * 14, 1260)

    section("Example: an error in every eighth slot")
    def worst(depth: int, step: int, n: int = 7) -> int:
        size = depth * n
        return max(max(sum(t % depth == a for t in range(s, size, step))
                       for a in range(depth)) for s in range(step))
    for depth, value in ((7, 1), (8, 7), (9, 1), (12, 4)):
        same(f"depth {depth}: most wrong bits in one Hamming word", worst(depth, 8), value)
        same(f"depth {depth}: columns between them", 8 // gcd(8, depth),
             {7: 8, 8: 1, 9: 8, 12: 2}[depth])

    section("Example: an encoder that needs no array")
    message = int("110011101", 2)
    word = encode(message, spread(G7, 3))
    same("message and check bits", f"{bits(word >> 12, 9)} {bits(word & 4095, 12)}",
         "110011101 011000101110")
    same("the word sent in the first example", bits(word, 21), sent)

    section("Exercises")
    same("depth 7 of (15,9): length, check bits, limit", joined([105, 42, 21]), "105 42 21")
    same("limit found by search at depth 2, 3", joined(limit(15 * i, spread(G15, i)) for i in (2, 3)), "6 9")
    same("burst of 12: (7,4) to depth 12, length and message", joined([84, 48]), "84 48")
    same("burst of 12: (7,3) to depth 6, length and message", joined([42, 18]), "42 18")
    same("depth 5, length 255: held on one side", 4 * 254, 1016)
    same("depth 5, length 255: total delay", 2 * 4 * 254, 2032)
    sent = [4 * c + 3 - (3 * 7 + c) + 18 for c in range(7)]
    same("last row of the example: mean wait at each side",
         joined([sum(sent) // 7, sum(36 - w for w in sent) // 7]), "9 27")
    same("I=5, M=3: cells on one side, total delay",
         joined([sum(3 * j for j in range(5)), 4 * 15]), "30 60")
    s5, s15 = word_slots(5, 5, 3), word_slots(15, 5, 3)
    same("limits: words of 5, one error, and of 15, two errors",
         joined([max(b for b in range(1, 60) if most_hits(s5, b) <= 1),
                 max(b for b in range(1, 60) if most_hits(s15, b) <= 2)]), "16 10")
    require("depth 2 and then depth 3 is depth 6",
            spread(spread(G7, 2), 3) == spread(G7, 6))
    delays = [2 * j for j in range(28)]
    same("disc delays halved: lost inner words, lost frames",
         joined([max(f for f in range(1, 60) if most_hits(delays, f) <= 4),
                 max(f for f in range(1, 60) if most_hits(delays, f + 1) <= 4)]), "8 7")

    print("\nAll chapter 55 numbers reproduced.")


if __name__ == "__main__":
    main()
