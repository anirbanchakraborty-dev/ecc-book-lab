"""Reproduce every number in chapter 48 of Error Correction Coding, "Encoding and Syndrome Circuits".

Needs Python 3.10 or later and nothing beyond the standard library:

    python3 python/ch48_encoding_and_syndrome_circuits.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees. All
the arithmetic is on whole numbers, so every comparison is exact.

A binary word of length n and a polynomial over GF(2) of degree below n are the
same whole number: bit i is the coefficient of x^i, so the leftmost printed bit
is the coefficient of x^(n-1). A register is a whole number in the same way,
with stage i holding bit i, so its printed state shows the highest stage first.

The circuits are run one clock at a time, by the function `clock`, and never by
a formula. The formulas of the chapter are then compared with what the circuits
did. Every count of trapped patterns comes from listing the patterns.

The module also holds the data that ch48_charts.py draws, so the charts and this
check share one source.
"""

import sys
from itertools import combinations


def same(label: str, computed, stated) -> None:
    print(f"  {label:<62} {str(computed):<16} {stated}")
    if str(computed) != str(stated):
        print(f"MISMATCH in '{label}': computed {computed}, the chapter states {stated}")
        sys.exit(1)


def require(label: str, condition: bool) -> None:
    print(f"  {label:<62} {'holds' if condition else 'FAILS'}")
    if not condition:
        print(f"MISMATCH: '{label}' does not hold")
        sys.exit(1)


def section(name: str) -> None:
    print(f"\n{name}")


# Binary polynomials and words ---------------------------------------------------------------------

def degree(a: int) -> int:
    return a.bit_length() - 1


def clmul(a: int, b: int) -> int:
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def divmod2(a: int, g: int) -> tuple:
    q = 0
    while a and degree(a) >= degree(g):
        s = degree(a) - degree(g)
        q ^= 1 << s
        a ^= g << s
    return q, a


def rem(a: int, g: int) -> int:
    return divmod2(a, g)[1]


def bits(a: int, width: int) -> str:
    return format(a, f"0{width}b")


def joined(values) -> str:
    return " ".join(str(v) for v in values)


def states(values, width: int) -> str:
    return joined(bits(v, width) for v in values)


def weight(a: int) -> int:
    return bin(a).count("1")


def rotate(c: int, n: int, j: int = 1) -> int:
    for _ in range(j):
        c = ((c << 1) & ((1 << n) - 1)) | (c >> (n - 1))
    return c


def word(positions) -> int:
    return sum(1 << p for p in positions)


def patterns(n: int, t: int):
    """Every set of at most t of the n positions, the empty set first."""
    for w in range(t + 1):
        yield from combinations(range(n), w)


# Circuits, one clock at a time --------------------------------------------------------------------

def clock(state: int, b: int, g: int, entry: str, feedback: bool = True) -> int:
    """One clock of the dividing register for g. The input bit b joins stage 0 when entry is
    "low" and the feedback wire when entry is "high"."""
    r = degree(g)
    f = (state >> (r - 1)) & 1
    if entry == "high":
        f ^= b
    if not feedback:
        f = 0
    new = 0
    for i in range(r):
        below = (state >> (i - 1)) & 1 if i else (b if entry == "low" else 0)
        new |= (below ^ (f & (g >> i) & 1)) << i
    return new


def load(y: int, n: int, g: int, entry: str) -> list:
    """The states after each of the n clocks that shift y in, leftmost bit first."""
    s, out = 0, []
    for i in range(n - 1, -1, -1):
        s = clock(s, (y >> i) & 1, g, entry)
        out.append(s)
    return out


def encode(m: int, k: int, g: int) -> tuple:
    """The systematic encoder: k clocks with the feedback on, then r with it off.
    Returns the transmitted word and the state after each clock."""
    r, s, sent, trace = degree(g), 0, 0, []
    for i in range(k - 1, -1, -1):
        b = (m >> i) & 1
        sent = (sent << 1) | b
        s = clock(s, b, g, "high")
        trace.append(s)
    for _ in range(r):
        sent = (sent << 1) | (s >> (r - 1))
        s = clock(s, 0, g, "high", feedback=False)
        trace.append(s)
    return sent, trace


def encode_h(m: int, k: int, n: int, h: int) -> tuple:
    """The k-stage encoder. The register holds the last k bits sent, the oldest in stage k - 1,
    and each new bit is the sum of the stages that h taps."""
    s, trace = m, [m]
    sent = 0
    for _ in range(n):
        sent = (sent << 1) | (s >> (k - 1))
        new = 0
        for j in range(k):
            new ^= ((h >> j) & 1) & (s >> (k - 1 - j))
        s = ((s << 1) & ((1 << k) - 1)) | (new & 1)
        trace.append(s)
    return sent, trace


def detector(n: int, g: int, t: int, entry: str) -> set:
    """The states the detector answers: one for each pattern of at most t errors that has an
    error in position n - 1."""
    return {load(word(p), n, g, entry)[-1] for p in patterns(n, t) if n - 1 in p}


def meggitt(y: int, n: int, g: int, fires: set, entry: str) -> tuple:
    """Load y in n clocks, then correct in n more. Returns the word left in the buffer, the
    final register, and one (state, fired) pair per correcting clock."""
    s, trace = load(y, n, g, entry)[-1], []
    for _ in range(n):
        hit = int(s in fires)
        trace.append((s, hit))
        y = rotate(y ^ (hit << (n - 1)), n)
        s = clock(s, hit, g, entry)
    return y, s, trace


def meggitt_ungated(y: int, n: int, g: int, fires: set) -> tuple:
    """The low-end decoder without the gate that holds the detector at 0 while y is loaded."""
    s = 0
    for i in range(n - 1, -1, -1):
        s = clock(s, ((y >> i) & 1) ^ int(s in fires), g, "low")
    for _ in range(n):
        hit = int(s in fires)
        y = rotate(y ^ (hit << (n - 1)), n)
        s = clock(s, hit, g, "low")
    return y, s


def trap_low(y: int, n: int, g: int, t: int) -> tuple:
    """Error trapping with the low-end register. Returns the corrected word, or None on failure,
    the number of rotations before the trap, the clocks used after loading, and the states."""
    r = degree(g)
    s, i, seen = load(y, n, g, "low")[-1], 0, []
    seen.append(s)
    while weight(s) > t:
        if i == n - 1:
            return None, n, n, seen
        s, y, i = clock(s, 0, g, "low"), rotate(y, n), i + 1
        seen.append(s)
    clocks = i
    for _ in range(n - r):
        y, clocks = rotate(y, n), clocks + 1
    for _ in range(r):
        y = rotate(y ^ ((s >> (r - 1)) << (n - 1)), n)
        s, clocks = clock(s, 0, g, "low", feedback=False), clocks + 1
    for _ in range(n - i):
        y, clocks = rotate(y, n), clocks + 1
    return y, i, clocks, seen


def trap_high(y: int, n: int, g: int, t: int) -> tuple:
    """Error trapping with the high-end register, which catches the errors in the r positions
    about to leave the buffer."""
    r = degree(g)
    s, i = load(y, n, g, "high")[-1], 0
    while weight(s) > t:
        if i == n - 1:
            return None, n, n
        s, y, i = clock(s, 0, g, "high"), rotate(y, n), i + 1
    clocks = i
    for _ in range(r):
        y = rotate(y ^ ((s >> (r - 1)) << (n - 1)), n)
        s, clocks = clock(s, 0, g, "high", feedback=False), clocks + 1
    while clocks % n:
        y, clocks = rotate(y, n), clocks + 1
    return y, i, clocks


# Trapping by enumeration --------------------------------------------------------------------------

def zero_run(positions, n: int) -> int:
    """The longest cyclic run of positions that hold no error."""
    p = sorted(positions)
    if not p:
        return n
    return max((p[(i + 1) % len(p)] - p[i] - 1) % n for i in range(len(p)))


def trapped(e: int, n: int, g: int, t: int) -> list:
    """The rotations i in 0..n-1 at which the syndrome of the rotated error has weight at most t."""
    s, out = rem(e, g), []
    for i in range(n):
        if weight(s) <= t:
            out.append(i)
        s = clock(s, 0, g, "low")
    return out


def trap_census(n: int, g: int, t: int) -> tuple:
    """(patterns of at most t errors, trapped ones, whether they are exactly the ones with a run
    of k error-free positions, whether the syndrome is then the rotated error, whether all the
    syndromes differ)."""
    k = n - degree(g)
    total = caught = 0
    run_rule = equal = True
    seen = set()
    for p in patterns(n, t):
        e = word(p)
        total += 1
        seen.add(rem(e, g))
        hits = trapped(e, n, g, t)
        caught += bool(hits)
        run_rule &= bool(hits) == (zero_run(p, n) >= k)
        equal &= all(rem(rotate(e, n, i), g) == rotate(e, n, i) for i in hits)
    return total, caught, run_rule, equal, len(seen) == total


def covered(e: int, n: int, g: int, t: int, guesses: tuple) -> bool:
    """Trapping with guesses: some rotation has a syndrome of weight at most t, or one of weight
    at most t - 1 after the syndrome of one guessed position is added."""
    s = rem(e, g)
    for _ in range(n):
        if weight(s) <= t or any(weight(s ^ rem(1 << j, g)) <= t - 1 for j in guesses):
            return True
        s = clock(s, 0, g, "low")
    return False


HAMMING = 0b1011
G15_11 = 0b10011
G15_7 = 0b111010001
G15_5 = 0b10100110111
GOLAY = 0b101011100011
G31_21 = 0b11101101001

CODES = [(7, HAMMING, 1), (15, G15_11, 1), (15, G15_7, 2), (15, G15_5, 3), (23, GOLAY, 3),
         (31, G31_21, 2)]


def main() -> None:
    print(f"  {'quantity':<62} {'computed':<16} stated")

    section("An encoder that sends while it divides")
    sent, trace = encode(0b1101, 4, HAMMING)
    same("states after each clock, message 1101", states(trace, 3), "011 101 001 001 010 100 000")
    same("word sent", bits(sent, 7), "1101001")
    same("remainder of x^3 m(x)", bits(rem(0b1101000, HAMMING), 3), "001")
    sent, trace = encode(0b1010, 4, HAMMING)
    same("states after each clock, message 1010", states(trace, 3), "011 110 100 011 110 100 000")
    same("word sent", bits(sent, 7), "1010011")
    require("all 16 messages: the word sent is a systematic codeword",
            all(rem(encode(m, 4, HAMMING)[0], HAMMING) == 0 and encode(m, 4, HAMMING)[0] >> 3 == m
                for m in range(16)))
    sent, trace = encode(0b10010110100, 11, G15_11)
    same("(15,11), message 10010110100, state after 11 clocks", bits(trace[10], 4), "0100")
    same("word sent", bits(sent, 15), "100101101000100")
    rows = [sum((rem(1 << (4 + j), G15_11) >> i) & 1 for j in range(11)) for i in range(4)]
    same("(15,11) XOR gates of the encoder with one gate tree per parity bit", sum(v - 1 for v in rows), 24)
    same("(15,11) XOR gates of the dividing encoder", weight(G15_11) - 1, 2)
    require("the register is empty after n clocks, all 16 messages of the (7,4) code",
            all(encode(m, 4, HAMMING)[1][-1] == 0 for m in range(16)))

    section("An encoder built from the check polynomial")
    h = divmod2((1 << 7) | 1, HAMMING)[0]
    same("check polynomial of the (7,4) code", bits(h, 5), "10111")
    sent, trace = encode_h(0b1101, 4, 7, h)
    same("states, message 1101", states(trace, 4), "1101 1010 0100 1001 0011 0111 1110 1101")
    same("word sent", bits(sent, 7), "1101001")
    require("all 16 messages: both encoders send the same word",
            all(encode(m, 4, HAMMING)[0] == encode_h(m, 4, 7, h)[0] for m in range(16)))
    h5 = divmod2((1 << 15) | 1, G15_5)[0]
    same("check polynomial of the (15,5) code", bits(h5, 6), "101011")
    require("all 32 messages of the (15,5) code: both encoders agree",
            all(encode(m, 5, G15_5)[0] == encode_h(m, 5, 15, h5)[0] for m in range(32)))
    same("(15,5) two-input XORs, division encoder", weight(G15_5) - 1, 6)
    same("(15,5) two-input XORs, check-polynomial encoder", weight(h5) - 2, 2)

    section("The syndrome register")
    y = 0b1111001
    same("low-end states, 1111001", states(load(y, 7, HAMMING, "low"), 3), "001 011 111 100 011 110 110")
    same("high-end states, 1111001", states(load(y, 7, HAMMING, "high"), 3), "011 101 010 111 101 001 001")
    same("y mod g", bits(rem(y, HAMMING), 3), "110")
    same("x^3 y mod g", bits(rem(y << 3, HAMMING), 3), "001")
    for name, n, g in (("(7,4)", 7, HAMMING), ("(15,7)", 15, G15_7)):
        r = degree(g)
        ok_low = all(load(1 << i, n, g, "low")[-1] == rem(1 << i, g) for i in range(n))
        ok_high = all(load(1 << i, n, g, "high")[-1] == rem(1 << (i + r), g) for i in range(n))
        require(f"{name} low end leaves y mod g, every single position", ok_low)
        require(f"{name} high end leaves x^r y mod g, every single position", ok_high)
    require("(7,4) both formulas, all 128 words",
            all(load(v, 7, HAMMING, "low")[-1] == rem(v, HAMMING)
                and load(v, 7, HAMMING, "high")[-1] == rem(v << 3, HAMMING) for v in range(128)))
    same("low-end states for one error at x^0 .. x^6",
         states([load(1 << i, 7, HAMMING, "low")[-1] for i in range(7)], 3), "001 010 100 011 110 111 101")
    same("high-end states for one error at x^0 .. x^6",
         states([load(1 << i, 7, HAMMING, "high")[-1] for i in range(7)], 3), "011 110 111 101 001 010 100")

    section("One clock for one rotation")
    s, seen = rem(y, HAMMING), []
    for i in range(7):
        seen.append(s)
        s = clock(s, 0, HAMMING, "low")
    same("syndromes of the rotations of 1111001", states(seen, 3), "110 111 101 001 010 100 011")
    require("the clock agrees with dividing each rotated word",
            seen == [rem(rotate(y, 7, i), HAMMING) for i in range(7)])
    require("(7,4) all 128 words, both ends", all(
        clock(load(v, 7, HAMMING, e)[-1], 0, HAMMING, e) == load(rotate(v, 7), 7, HAMMING, e)[-1]
        for v in range(128) for e in ("low", "high")))

    section("The Meggitt decoder")
    for e, want, run in (("low", "101", "110 111 101 000 000 000 000"),
                         ("high", "100", "001 010 100 000 000 000 000")):
        fires = detector(7, HAMMING, 1, e)
        same(f"(7,4) state that fires, {e} end", states(sorted(fires), 3), want)
        out, last, tr = meggitt(y, 7, HAMMING, fires, e)
        same(f"states before each correcting clock, {e} end", states([a for a, _ in tr], 3), run)
        same("detector output", joined(b for _, b in tr), "0 0 1 0 0 0 0")
        same("word left in the buffer and final register", bits(out, 7) + " " + bits(last, 3), "1101001 000")
        require(f"{e} end: all 16 codewords with 0 or 1 error decode", all(
            meggitt(encode(m, 4, HAMMING)[0] ^ err, 7, HAMMING, fires, e)[:2]
            == (encode(m, 4, HAMMING)[0], 0)
            for m in range(16) for err in [0] + [1 << i for i in range(7)]))
    fires = detector(7, HAMMING, 1, "low")
    same("(7,4) double errors that end in a wrong codeword",
         sum(meggitt(word(p), 7, HAMMING, fires, "low")[1] == 0 for p in combinations(range(7), 2)), 21)
    same("(7,4) state after 3 loading clocks of 1011001", bits(load(0b1011001, 7, HAMMING, "low")[2], 3), "101")
    same("(7,4) 1011001 decoded without the loading gate",
         bits(meggitt_ungated(0b1011001, 7, HAMMING, fires)[0], 7), "1011011")
    for k, g in ((4, HAMMING), (7, G15_7)):
        n, t = k + degree(g), 1 if k == 4 else 2
        words = [encode(m, k, g)[0] for m in range(2 ** k)]
        held = detector(n, g, t, "low")
        same(f"({n},{k}) codewords damaged without the loading gate",
             sum(meggitt_ungated(c, n, g, held)[0] != c for c in words), 15 if k == 4 else 127)
        same(f"({n},{k}) codewords damaged with it",
             sum(meggitt(c, n, g, held, "low")[0] != c for c in words), 0)

    n, g, k = 15, G15_7, 7
    require("111010001 divides x^15 + 1", rem((1 << 15) | 1, g) == 0)
    same("111010001 factors as 10011 times 11111", bits(clmul(0b10011, 0b11111), 9), "111010001")
    c, _ = encode(0b1011001, k, g)
    same("(15,7) codeword of the message 1011001", bits(c, n), "101100100011110")
    err = word((13, 4))
    y15 = c ^ err
    same("received with errors at x^13 and x^4", bits(y15, n), "111100100001110")
    same("its syndrome", bits(rem(y15, g), 8), "01100100")
    fires = detector(n, g, 2, "low")
    same("(15,7) states that fire", len(fires), 15)
    out, last, tr = meggitt(y15, n, g, fires, "low")
    same("clocks at which the detector fires, counted from 0", joined(i for i, (_, b) in enumerate(tr) if b),
         "1 10")
    same("the two states", states([a for a, b in tr if b], 8), "11001000 11101000")
    require("the buffer holds the codeword and the register is empty", (out, last) == (c, 0))
    ends = [meggitt(s, n, g, fires, "low") for s in range(256)]
    same("(15,7) syndromes that end with an empty register", sum(e[1] == 0 for e in ends), 121)
    same("(15,7) syndromes that end with a nonzero register", sum(e[1] != 0 for e in ends), 135)
    require("the detector never fires in the second group",
            all(not any(b for _, b in e[2]) for e in ends if e[1]))
    triples = [rem(word(p), g) for p in combinations(range(n), 3)]
    same("(15,7) triple errors", len(triples), 455)
    same("  corrected to a wrong codeword", sum(ends[s][1] == 0 for s in triples), 180)
    same("  reported as failures", sum(ends[s][1] != 0 for s in triples), 275)
    for (n, g, t), want in zip(CODES, (1, 1, 15, 106, 254, 31)):
        same(f"({n},{n - degree(g)}) t = {t}, states that fire", len(detector(n, g, t, "low")), want)

    section("Error trapping")
    n, g = 15, G15_7
    out, i, clocks, seen = trap_low(y15, n, g, 2)
    same("(15,7) states until the trap", states(seen, 8), "01100100 11001000 01000001")
    same("rotations before the trap", i, 2)
    same("rotated error", bits(rotate(err, n, 2), n), "000000001000001")
    require("the decoder returns the codeword", out == c)
    same("clocks after loading, low end", clocks, 30)
    out, i, clocks = trap_high(y15, n, g, 2)
    same("rotations before the trap, high end", i, 9)
    same("clocks after loading, high end", clocks, 30)
    require("the high end returns the codeword too", out == c)
    low = [trap_low(c ^ word(p), n, g, 2) for p in patterns(n, 2)]
    high = [trap_high(c ^ word(p), n, g, 2) for p in patterns(n, 2)]
    same("(15,7) patterns of at most 2 errors that both versions correct",
         sum(a[0] == c and b[0] == c for a, b in zip(low, high)), 121)
    same("  of them finished in 15 clocks by the high end", sum(b[2] == 15 for b in high), 93)
    same("  most clocks, high end", max(b[2] for b in high), 30)
    want = ["8 8", "16 16", "121 121", "576 571", "2048 1289", "497 311"]
    for (n, g, t), w in zip(CODES, want):
        k = n - degree(g)
        total, caught, rule, equal, distinct = trap_census(n, g, t)
        same(f"({n},{k}) t = {t}, patterns and trapped ones", f"{total} {caught}", w)
        require("  n > tk exactly when every pattern is trapped", (n > t * k) == (total == caught))
        require("  trapped exactly when k positions in a row are clean", rule)
        require("  the syndrome is then the rotated error", equal)
        require("  no two patterns share a syndrome", distinct)
    e5 = word((10, 5, 0))
    s, ws = rem(e5, G15_5), []
    for _ in range(15):
        ws.append(weight(s))
        s = clock(s, 0, G15_5, "low")
    same("(15,5) errors at 10, 5, 0: syndrome weights", joined(ws), "4 4 7 7 4 4 4 7 7 4 4 4 7 7 4")
    same("(15,5) patterns missed",
         joined("-".join(map(str, reversed(p))) for p in patterns(15, 3) if not trapped(word(p), 15, G15_5, 3)),
         "10-5-0 11-6-1 12-7-2 13-8-3 14-9-4")

    section("Guessing one error outside the trap")
    g = GOLAY
    same("x^16 mod g", bits(rem(1 << 16, g), 11), "00110011011")
    same("x^17 mod g", bits(rem(1 << 17, g), 11), "01100110110")
    require("guesses 16 and 17 catch all 2048 patterns",
            all(covered(word(p), 23, g, 3, (16, 17)) for p in patterns(23, 3)))
    single = [j for j in range(11, 23) if all(covered(word(p), 23, g, 3, (j,)) for p in patterns(23, 3))]
    same("single guesses that catch all of them", len(single), 0)
    same("caught with the guess 16 alone",
         sum(covered(word(p), 23, g, 3, (16,)) for p in patterns(23, 3)), "2025")
    s, first = rem(word((16, 8, 0)), g), "none"
    for i in range(23):
        if weight(s) <= 3:
            first = "plain"
            break
        if any(weight(s ^ rem(1 << j, g)) <= 2 for j in (16, 17)):
            first = f"{i} {bits(s, 11)}"
            break
        s = clock(s, 0, g, "low")
    same("errors at 16, 8, 0: rotation and state at the catch", first, "0 00010011010")

    section("Worked examples and exercises")
    worked_examples()

    print("\nAll chapter 48 numbers reproduced.")


def worked_examples() -> None:
    sent, trace = encode(0b0110, 4, HAMMING)
    same("message 0110: states", states(trace, 3), "000 011 101 001 010 100 000")
    same("message 0110: word", bits(sent, 7), "0110001")
    g = 0b1101
    sent, trace = encode(0b1001, 4, g)
    same("g = 1101, message 1001: states", states(trace, 3), "101 111 011 011 110 100 000")
    same("g = 1101, message 1001: word", bits(sent, 7), "1001011")
    same("g = 1101: state that fires, low end", states(detector(7, g, 1, "low"), 3), 110)
    same("g = 1101: state that fires, high end", states(detector(7, g, 1, "high"), 3), "100")
    y = 0b1011001
    same("received 1011001, g = 1011: low-end states", states(load(y, 7, HAMMING, "low"), 3), "001 010 101 000 000 000 001")
    out, _, tr = meggitt(y, 7, HAMMING, detector(7, HAMMING, 1, "low"), "low")
    same("  correcting states", states([a for a, _ in tr], 3), "001 010 100 011 110 111 101")
    same("  corrected word", bits(out, 7), "1011000")
    y = 0b100101101000100 ^ (1 << 9)
    same("(15,11) received with an error at x^9", bits(y, 15), "100100101000100")
    same("  low-end syndrome", bits(load(y, 15, G15_11, "low")[-1], 4), "1010")
    fires = detector(15, G15_11, 1, "low")
    same("  state that fires", states(fires, 4), "1001")
    out, _, tr = meggitt(y, 15, G15_11, fires, "low")
    same("  clock at which it fires", joined(i for i, (_, b) in enumerate(tr) if b), 5)
    require("  the codeword returns", out == 0b100101101000100)
    c = encode(0b0000001, 7, G15_7)[0]
    same("(15,7) codeword of 0000001", bits(c, 15), "000000111010001")
    y = c ^ word((9, 1))
    out, i, _, seen = trap_low(y, 15, G15_7, 2)
    same("  errors at 9 and 1: states until the trap", states(seen, 8), "01110001 11100010 00010101 00101010 01010100 10101000 10000001")
    same("  rotations", i, 6)
    require("  the codeword returns", out == c)
    same("(17,9) with g = 100111001, t = 2: patterns and trapped ones",
         joined(trap_census(17, 0b100111001, 2)[:2]), "154 137")


if __name__ == "__main__":
    main()
