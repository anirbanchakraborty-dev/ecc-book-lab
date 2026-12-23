"""Reproduce every number in chapter 54 of Error Correction Coding,
"Burst Errors and Fire Codes".

Run it from the repository root:

    python3 python/ch54_burst_errors_and_fire_codes.py

It needs only the standard library and takes about two seconds. Each check
prints the value computed here beside the value the chapter states, and the
program stops with exit status 1 at the first pair that disagrees.

A polynomial over GF(2) is a whole number whose bit i is the coefficient of
x^i, and a word of n bits is such a number too, so its leftmost symbol is bit
n - 1. A burst is a pattern B with constant term 1, moved up i places around the
circle of n positions. The syndrome is the remainder modulo g, which is what a
register with low-end entry holds. Every claim that a small code corrects its
bursts is checked over all of them.
"""

import sys
from math import comb, gcd

G7, G15, G35 = 0b11101, 0b1111001, 0b101101011
GSM = ((1 << 23) | 1, (1 << 17) | (1 << 3) | 1)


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


def bits(v: int, n: int) -> str:
    return format(v, f"0{n}b")


def degree(v: int) -> int:
    return v.bit_length() - 1


def times(a: int, b: int) -> int:
    out = 0
    while b:
        if b & 1:
            out ^= a
        a, b = a << 1, b >> 1
    return out


def mod(a: int, g: int) -> int:
    while a.bit_length() >= g.bit_length():
        a ^= g << (a.bit_length() - g.bit_length())
    return a


def period(g: int) -> int:
    """The smallest e >= 1 with x^e = 1 modulo g, for g with constant term 1."""
    v, e = mod(2, g), 1
    while v != 1:
        v, e = mod(v << 1, g), e + 1
    return e


def lcm(a: int, b: int) -> int:
    return a * b // gcd(a, b)


def rotate(v: int, i: int, n: int) -> int:
    i %= n
    return ((v << i) | (v >> (n - i))) & ((1 << n) - 1)


def shapes(length: int) -> list:
    """Every burst pattern of exactly this length, constant term 1."""
    return [b for b in range(1, 1 << length, 2) if b.bit_length() == length]


def bursts(n: int, longest: int) -> list:
    return [rotate(b, i, n) for b in range(1, 1 << longest, 2) for i in range(n)]


def corrects(n: int, g: int, longest: int) -> bool:
    """True when 0 and every burst up to this length, end-around ones included, have different syndromes."""
    found = [mod(e, g) for e in bursts(n, longest)]
    return 0 not in found and len(set(found)) == len(found)


def trap(s: int, n: int, g: int, b: int):
    """Clock the syndrome until its top r - b stages are 0: the clocks spent and the pattern, or None."""
    for i in range(n):
        if s >> b == 0:
            return i, s
        s = mod(s << 1, g)
    return None


def outcomes(n: int, g: int, b: int, length: int) -> str:
    """Bursts of one length sent to a decoder for bursts up to b: corrected rightly, wrongly, flagged, missed."""
    right = wrong = flagged = missed = 0
    for shape in shapes(length):
        for i in range(n):
            e = rotate(shape, i, n)
            s = mod(e, g)
            hit = trap(s, n, g, b)
            if s == 0:
                missed += 1
            elif hit is None:
                flagged += 1
            elif rotate(hit[1], n - hit[0], n) == e:
                right += 1
            else:
                wrong += 1
    return joined((right, wrong, flagged, missed))


def two_registers(e: int, c: int, p: int, b: int):
    """The Fire decoder with one register modulo x^c + 1 and one modulo p: clocks of each, pattern, place."""
    ring, small, period_p = mod(e, (1 << c) | 1), mod(e, p), period(p)
    for t in range(c):
        if ring & 1 and ring >> b == 0:
            break
        ring = mod(ring << 1, (1 << c) | 1)
    else:
        return None
    for u in range(period_p):
        if small == ring:
            break
        small = mod(small << 1, p)
    else:
        return None
    place = [j for j in range(lcm(c, period_p)) if (j + t) % c == 0 and (j + u) % period_p == 0]
    return (t, u, bits(ring, b), place[0]) if place else None


def main() -> None:
    section("A burst, and one that runs around the end")
    word = 0b1010011
    e = 0b0011000
    same("the codeword of (7,3) for the message 101", bits((0b101 << 4) ^ mod(0b101 << 4, G7), 7), "1010011")
    same("sent 1010011 with positions 4 and 3 wrong", bits(word ^ e, 7), "1001011")
    same("weights of the seven nonzero codewords of (7,3)",
         joined(bin(times(m, G7)).count("1") for m in range(1, 8)), "4 4 4 4 4 4 4")
    same("burst patterns of length 1 to 5", joined(len(shapes(b)) for b in range(1, 6)), "1 1 2 4 8")
    same("bursts of length 3 or less around 15 positions", len(set(bursts(15, 3))), 60)
    same("patterns of 3 or fewer wrong bits in 15, the empty one included", sum(comb(15, t) for t in range(4)), 576)
    same("check bits that count needs: bursts to 3, any 3 bits", joined((60 .bit_length(), 575 .bit_length())), "6 10")
    same("x^14 + 1 as a rotation of 11", bits(rotate(0b11, 14, 15), 15), "100000000000001")
    same("the exercise, 1101 started at place 14", bits(rotate(0b1101, 14, 15), 15), "100000000000110")

    section("The Reiger bound and the count")
    same("2b for b = 2, 3, 4, 5, 12", joined(2 * b for b in (2, 3, 4, 5, 12)), "4 6 8 10 24")
    same("longest cyclic length the count allows at r = 2b, b = 2, 3, 4",
         joined((4 ** b - 1) // 2 ** (b - 1) for b in (2, 3, 4)), "7 15 31")
    for b, length, found in ((2, 7, "10111 11101"), (3, 15, "1001111 1111001"), (4, 15, "100010111 111010001")):
        best = {}
        for g in range((1 << 2 * b) + 1, 1 << (2 * b + 1), 2):
            n = period(g)
            if n > 2 * b and n * 2 ** (b - 1) + 1 <= 4 ** b and corrects(n, g, b):
                best.setdefault(n, []).append(bits(g, 2 * b + 1))
        same(f"longest cyclic code with b = {b} and r = {2 * b}", max(best), length)
        same("  its generators", joined(best[max(best)]), found)
    same("(x + 1)(x^3 + x + 1)", bits(times(0b11, 0b1011), 5), "11101")
    same("(x^4 + x + 1)(x^2 + x + 1)", bits(times(0b10011, 0b111), 7), "1111001")
    same("(x^4 + x + 1)(x^4 + x^3 + x^2 + x + 1)", bits(times(0b10011, 0b11111), 9), "111010001")
    same("syndromes used by (7,3) and by (15,9), 0 included", joined((7 * 2 + 1, 15 * 4 + 1)), "15 61")
    ends = [1] + [(1 << j) | 1 for j in range(1, 15)]
    pairs = {mod(rotate(x, i, 15), 0b111010001) for x in ends for i in range(15)} | {0}
    same("different syndromes of 2 or fewer wrong bits under 111010001", len(pairs), 1 + 15 + 105)

    same("check bits the count needs at n = 15, 16, 35 for b = 3",
         joined((n * 4).bit_length() for n in (15, 16, 35)), "6 7 8")
    same("  and for n, b = 21, 2, then 105, 4, then 279, 5, then 224, 12",
         joined((n * 2 ** (b - 1)).bit_length() for n, b in ((21, 2), (105, 4), (279, 5), (224, 12))), "6 10 13 19")

    section("Error trapping on the (7,3) code, clock by clock")
    for name, pattern, trace, clocks, held in (
            ("positions 4 and 3 wrong", 0b0011000, "0101 1010 1001 1111 0011", 4, "0011"),
            ("positions 6 and 0 wrong", 0b1000001, "1111 0011", 1, "0011"),
            ("positions 5, 4 and 3 wrong", 0b0111000, "0010", 0, "0010"),
            ("positions 6 and 5 wrong", 0b1100000, "1001 1111 0011", 2, "0011")):
        s, seen = mod(pattern, G7), []
        hit = trap(s, 7, G7, 2)
        for _ in range(hit[0] + 1):
            seen.append(bits(s, 4))
            s = mod(s << 1, G7)
        same(name + ", the register", joined(seen), trace)
        same("  clocks to the trap", hit[0], clocks)
        same("  pattern trapped", bits(hit[1], 4), held)
    same("the exercise's received word", bits(0b0011101 ^ 0b1100000, 7), "1111101")
    same("sent 1010011 with positions 5, 4 and 3 wrong", bits(word ^ 0b0111000, 7), "1101011")
    wrong = word ^ 0b0111000 ^ 0b0000010
    same("what the decoder hands on", bits(wrong, 7), "1101001")
    same("  its syndrome and its distance from the word sent", joined((mod(wrong, G7), bin(wrong ^ word).count("1"))),
         "0 4")
    same("101 at positions 8 to 6 of (15,9): syndrome", bits(mod(0b101 << 6, G15), 6), "101111")
    same("  clocks to the trap and pattern", joined((trap(mod(0b101 << 6, G15), 15, G15, 3)[0],
         bits(trap(mod(0b101 << 6, G15), 15, G15, 3)[1], 6))), "9 000101")
    for n, g, b, count in ((7, G7, 2, 14), (15, G15, 3, 60), (35, G35, 3, 140)):
        good = sum(rotate(h[1], n - h[0], n) == e for e in bursts(n, b) for h in [trap(mod(e, g), n, g, b)])
        same(f"bursts up to {b} put right by trapping in the ({n},{n - degree(g)}) code", good, count)

    section("The Fire code with b = 3")
    c, p = 0b100001, 0b1011
    same("(x^5 + 1)(x^3 + x + 1)", bits(times(c, p), 9), "101101011")
    same("period of x^3 + x + 1, of x^5 + 1 and of g", joined((period(p), period(c), period(G35))), "7 5 35")
    same("length, message bits and check bits", joined((35, 35 - degree(G35), degree(G35))), "35 27 8")
    require("0 and all 140 bursts up to length 3 have different syndromes", corrects(35, G35, 3))
    same("syndromes used, of 256", 35 * 4 + 1, 141)
    e = 0b101 << 17
    same("101 at place 17: remainders modulo x^5 + 1 and p", joined((bits(mod(e, c), 5), bits(mod(e, p), 3))),
         "10100 100")
    ring, small = mod(e, c), mod(e, p)
    seen = [[], []]
    for _ in range(5):
        seen[0].append(bits(ring, 5))
        seen[1].append(bits(small, 3))
        ring, small = mod(ring << 1, c), mod(small << 1, p)
    same("  the ring, clock by clock", joined(seen[0][:4]), "10100 01001 10010 00101")
    same("  the small register, clock by clock", joined(seen[1]), "100 011 110 111 101")
    same("  clocks of each, pattern and place", joined(two_registers(e, 5, p, 3)), "3 4 101 17")
    same("  clocks to trap the same burst with one register", trap(mod(e, G35), 35, G35, 3)[0], 18)
    good = 0
    for shape in range(1, 8, 2):
        for j in range(35):
            t, u, found, place = two_registers(rotate(shape, j, 35), 5, p, 3)
            good += found == bits(shape, 3) and place == j
    same("bursts the two registers put right", good, 140)
    e = 0b11 << 24
    same("the exercise, 11 at place 24: the two remainders", joined((bits(mod(e, c), 5), bits(mod(e, p), 3))),
         "10001 101")
    same("  clocks of each, pattern and place", joined(two_registers(e, 5, p, 3)), "1 4 011 24")

    section("Fire codes for other b")
    for b, p, e, n, r in ((2, 0b1011, 7, 21, 6), (3, 0b1011, 7, 35, 8), (4, 0b10011, 15, 105, 11),
                          (4, 0b11111, 5, 35, 11), (5, 0b100101, 31, 279, 14)):
        g = times((1 << (2 * b - 1)) | 1, p)
        same(f"b = {b} and p = {bits(p, degree(p) + 1)}: e, n, k, r",
             joined((period(p), period(g), period(g) - degree(g), degree(g))), joined((e, n, n - r, r)))
        require("  every burst up to b has its own syndrome", corrects(n, g, b))
    bad = times(0b1001, 0b111)
    same("(x^3 + 1)(x^2 + x + 1) and its period", joined((bits(bad, 6), period(bad))), "111111 6")
    same("period of x^2 + x + 1", period(0b111), 3)
    pair = times(0b11, 0b10011)
    same("(x + 1)(x^4 + x + 1), its period and check bits", joined((bits(pair, 6), period(pair), degree(pair))),
         "110101 15 5")
    require("  corrects every burst of length 1 or 2", corrects(15, pair, 2))

    section("Bursts longer than the design: right, wrong, flagged, missed")
    for n, g, b, table in (
            (7, G7, 2, {3: "0 14 0 0"}),
            (15, G15, 3, {4: "0 60 0 0", 5: "0 105 15 0"}),
            (35, G35, 3, {4: "0 35 105 0", 5: "0 105 175 0", 6: "0 350 210 0", 7: "0 560 560 0",
                          8: "0 1190 1050 0", 9: "0 2520 1925 35"}),
            (35, G35, 2, {2: "35 0 0 0", 3: "0 0 70 0", 4: "0 0 140 0", 5: "0 35 245 0", 6: "0 175 385 0",
                          7: "0 315 805 0", 8: "0 630 1610 0"})):
        for length, stated in table.items():
            same(f"({n},{n - degree(g)}) correcting up to {b}, length {length}", outcomes(n, g, b, length), stated)

    wrong = [bits(s, 4) for s in shapes(4) if trap(mod(s, G35), 35, G35, 3)]
    same("shapes of length 4 that the (35,27) decoder corrects wrongly", joined(wrong), "1001")

    section("The Fire code of the GSM control channel")
    c, p = GSM
    x = 2
    for _ in range(17):
        x = mod(times(x, x), p)
    require("x^(2^17) = x modulo x^17 + x^3 + 1", x == 2)
    require("131071 is prime", all(131071 % d for d in range(2, 363)))
    require("x^17 + x^3 + 1 does not divide x^23 + 1", mod(c, p) != 0)
    same("the length 23 x 131071", lcm(23, 131071), 3014633)
    g = times(c, p)
    same("check bits, and the shortened word", joined((degree(g), 184 + degree(g))), "40 224")
    same("bits set to 0 by the shortening", 3014633 - 224, 3014409)
    found, now = set(), list(range(1, 1 << 12, 2))
    for _ in range(224):
        found.update(now)
        now = [mod(v << 1, g) for v in now]
    same("patterns to length 12 at 224 places, and their syndromes", joined((224 * 2 ** 11, len(found - {0}))),
         "458752 458752")
    same("detected length d = 24 - b for b = 12, 8, 5", joined(24 - b for b in (12, 8, 5)), "12 16 19")

    section("Exercises")
    same("bursts up to 4 around 31 positions, and the check bits", joined((31 * 8, 248 .bit_length())), "248 8")
    same("bursts up to 2 around 15 positions with the empty one", 15 * 2 + 1, 31)
    require("the (15,11) code of x^4 + x + 1 does not correct them", not corrects(15, 0b10011, 2))

    print("\nAll chapter 54 numbers reproduced.")


if __name__ == "__main__":
    main()
