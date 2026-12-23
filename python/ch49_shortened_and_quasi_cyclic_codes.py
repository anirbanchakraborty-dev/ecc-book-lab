"""Reproduce every number in chapter 49 of Error Correction Coding, "Shortened and Quasi-Cyclic Codes".

Needs Python 3.10 or later and nothing beyond the standard library:

    python3 python/ch49_shortened_and_quasi_cyclic_codes.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees. All
the arithmetic is on whole numbers, so every comparison is exact.

A binary word of length n and a polynomial over GF(2) of degree below n are the
same whole number: bit i is the coefficient of x^i, so the leftmost printed bit
is the coefficient of x^(n-1). A register is a whole number in the same way,
with stage i holding bit i, so its printed state shows the highest stage first.

The two circuits that the chapter draws gate by gate, the decoder of the (12,8)
code and the encoder of the (8,4) code, are also run gate by gate, from an empty
register through loading to the last clock. The general decoder is a second
program, and the two are compared on every word.

The module also holds the data that ch49_charts.py draws, so the charts and this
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


def xpow(e, g):
    """x^e modulo g, by e single steps."""
    s = rem(1, g)
    for _ in range(e):
        s = step(s, g)
    return s


# Cyclic and shortened codes


def step(s, g):
    """One clock of the dividing register for g with nothing at the inputs."""
    s <<= 1
    return s ^ g if s >> degree(g) & 1 else s


def enter(y, n, g, a):
    """The states after each clock, when a received 1 is added into the stages of a."""
    s, trace = 0, []
    for i in reversed(range(n)):
        s = step(s, g) ^ (a if y >> i & 1 else 0)
        trace.append(s)
    return trace


def encode(m, k, g):
    """The dividing encoder: the register states over k clocks, and the codeword."""
    r = degree(g)
    trace = enter(m, k, g, g ^ (1 << r))
    return m << r | trace[-1], trace


def codewords(k, g):
    """All multiples of g of degree below k + r."""
    out = [0]
    for i in range(k):
        out += [c ^ (g << i) for c in out]
    return out


def distances(k, g):
    """Entry i is the minimum distance of the code with i + 1 message bits."""
    out, best, space = [], degree(g) + 1, [0]
    for i in range(k):
        new = [c ^ (g << i) for c in space]
        best = min(best, min(weight(c) for c in new))
        out.append(best)
        space += new
    return out


def is_cyclic(n, k, g):
    space = codewords(k, g)
    members = set(space)
    return all(rotate(c, n) in members for c in space)


def detector(n, g, t):
    """The low-end syndromes of the patterns of weight 1 to t with an error at n - 1."""
    return {rem(word(p), g) for p in patterns(n, t) if n - 1 in p}


def decode(y, n, g, fires, a=1, fix=1, idle=0, gated=True):
    """Load n bits through a, wait, then correct for n clocks. fix is added after a hit."""
    s = 0
    for i in reversed(range(n)):
        hit = not gated and s in fires
        s = step(s, g) ^ (a if y >> i & 1 else 0) ^ (fix if hit else 0)
    for _ in range(idle):
        s = step(s, g)
    trace = []
    for i in reversed(range(n)):
        hit = s in fires
        trace.append((s, int(hit)))
        if hit:
            y ^= 1 << i
        s = step(s, g) ^ (fix if hit else 0)
    return y, s, trace


def drawn_decoder(y, with_gate=True):
    """The (12,8) decoder of the chapter, gate by gate, for 12 + 12 clocks."""
    s0 = s1 = s2 = s3 = 0
    buffer = [0] * 12
    out, trace = 0, []
    for clock in range(24):
        correct = int(clock >= 12)
        line = y >> (11 - clock) & 1 if clock < 12 else 0
        detect = s3 & (1 - s2) & (1 - s1) & s0
        hit = detect & correct if with_gate else detect
        leaving = buffer[-1] ^ hit
        if correct:
            out = out << 1 | leaving
        buffer = [line] + buffer[:-1]
        s0, s1, s2, s3 = s3 ^ hit, s0 ^ s3, s1, s2 ^ line
        trace.append((s3 << 3 | s2 << 2 | s1 << 1 | s0, hit))
    return out, trace[-1][0], trace


def pairs(n, full, g):
    """Double errors in the shortened code of length n: all of them, and those pointing outside it."""
    place = {xpow(i, g): i for i in range(full)}
    spots = [place[xpow(i, g) ^ xpow(j, g)] for i, j in combinations(range(n), 2)]
    return len(spots), sum(p >= n for p in spots)


# Circulants and quasi-cyclic codes


def times(a, b, m):
    """The product of a and b modulo x^m + 1."""
    out = 0
    for i in range(m):
        if a >> i & 1:
            out ^= rotate(b, m, i)
    return out


def circulant(a, m):
    """The rows of C(a), for x^(m-1) first."""
    return [rotate(a, m, i) for i in reversed(range(m))]


def reverse(a, m):
    """a(1/x) modulo x^m + 1."""
    return sum(1 << (-i % m) for i in range(m) if a >> i & 1)


def transpose(rows, m):
    return [sum((row >> j & 1) << (m - 1 - i) for i, row in enumerate(rows)) for j in reversed(range(m))]


def rank(rows):
    basis = []
    for row in rows:
        for b in basis:
            row = min(row, row ^ b)
        if row:
            basis.append(row)
    return len(basis)


def gcd2(a, b):
    while b:
        a, b = b, rem(a, b)
    return a


def two_section_distance(a, m):
    """The minimum distance of the code of all (u, u a)."""
    space, best = [0], 2 * m
    for i in range(m):
        new = [v ^ rotate(a, m, i) for v in space]
        best = min(best, min(weight(u + (1 << i)) + weight(v) for u, v in enumerate(new)))
        space += new
    return best


def best_circulant(m):
    """The largest distance, the smallest a that reaches it, and how many classes of rotations do."""
    best, first, count = 0, 0, 0
    for a in range(1, 1 << m):
        if min(rotate(a, m, i) for i in range(m)) != a:
            continue
        d = two_section_distance(a, m)
        if d > best:
            best, first, count = d, a, 0
        count += d == best
    return best, first, count


def interleave(u, v, m):
    """The bits of two sections taken alternately, the highest powers first."""
    return sum((u >> i & 1) << (2 * i + 1) | (v >> i & 1) << (2 * i) for i in range(m))


def drawn_encoder(message):
    """The (8,4) encoder of the chapter, gate by gate, for 4 + 4 clocks."""
    s0 = s1 = s2 = s3 = 0
    sent, trace = 0, []
    for clock in range(8):
        load = int(clock < 4)
        m = message >> (3 - clock) & 1 if load else 0
        parity = s3 ^ s2 ^ s1
        sent = sent << 1 | (m if load else parity)
        s0, s1, s2, s3 = (m if load else s3), s0, s1, s2
        trace.append(s3 << 3 | s2 << 2 | s1 << 1 | s0)
    return sent, trace


def expand(shifts, m):
    """The rows of the array of circulants C(x^s) with the exponents s of the table."""
    rows = []
    for line in shifts:
        blocks = [circulant(1 << s, m) for s in line]
        for i in range(m):
            row = 0
            for block in blocks:
                row = row << m | block[i]
            rows.append(row)
    return rows


G4 = 0b10011            # x^4 + x + 1, the (15,11) code
G3 = 0b1011             # x^3 + x + 1, the (7,4) code
G8 = 0b111010001        # the (15,7) code with d = 5
G10 = 0b11101101001     # the (31,21) code with d = 5
G15 = 0b1000111110101111  # the (31,16) code with d = 7
G6 = 0b1000011          # x^6 + x + 1, the (63,57) code
G7 = 0b10000011         # x^7 + x + 1, the (127,120) code
SHIFTS = [[0, 0, 0], [0, 1, 2]]


def main() -> None:
    print("Reproducing the numbers of chapter 49, Shortened and Quasi-Cyclic Codes")
    print(f"  {'quantity':<62} {'computed':<16} stated")

    section("Leaving Out Message Bits")
    sent, trace = encode(0b10110010, 8, G4)
    same("states while the byte 10110010 enters", states(trace, 4), "0011 0110 1111 1110 1111 1101 1010 0111")
    same("the codeword", bits(sent, 12), "101100100111")
    long, trace15 = encode(0b10110010, 11, G4)
    same("first three states of the full encoder on 00010110010", states(trace15[:3], 4), "0000 0000 0000")
    same("the full codeword", bits(long, 15), "000101100100111")
    require("the other states agree", trace15[3:] == trace)
    full = [c for c in codewords(11, G4) if c < 1 << 12]
    same("codewords of the (15,11) code that start with 000", len(full), 256)
    require("they are the multiples of g of degree below 12", sorted(full) == sorted(codewords(8, G4)))
    require("and the encoder produces exactly these", sorted(encode(m, 8, G4)[0] for m in range(256)) == sorted(full))
    same("n - k for (15,11), (12,8), (71,64)", joined((15 - 11, 12 - 8, 71 - 64)), "4 4 7")

    section("What Shortening Keeps and What It Loses")
    same("distance for 1 to 11 message bits, g = 10011", joined(distances(11, G4)), "3 3 3 3 3 3 3 3 3 3 3")
    same("weight of 10011", weight(G4), 3)
    same("distance for 1 to 7 message bits, g = 111010001", joined(distances(7, G8)), "5 5 5 5 5 5 5")
    same("weight of 111010001", weight(G8), 5)
    require("11101101001 divides x^31 + 1", xpow(31, G10) == 1)
    d10 = distances(21, G10)
    same("distance for 1 to 6 message bits, g = 11101101001", joined(d10[:6]), "7 7 7 5 5 5")
    require("and it is 5 for 4 to 21 message bits", set(d10[3:]) == {5})
    same("weight of 11101101001", weight(G10), 7)
    require("1000111110101111 divides x^31 + 1", xpow(31, G15) == 1)
    d15 = distances(16, G15)
    same("distance for 1 to 6 message bits, g = 1000111110101111", joined(d15[:6]), "11 8 8 8 7 7")
    require("and it is 7 for 5 to 16 message bits", set(d15[4:]) == {7})
    same("weight of 1000111110101111", weight(G15), 11)
    same("the (6,3) code", " ".join(bits(c, 6) for c in sorted(codewords(3, G3))),
         "000000 001011 010110 011101 100111 101100 110001 111010")
    same("101100 rotated once", bits(rotate(0b101100, 6), 6), "011001")
    same("remainder of 011001 by 1011", bits(rem(0b011001, G3), 3), "100")
    same("remainder of x^6 + 1 by x^3 + x + 1", bits(xpow(6, G3) ^ 1, 3), "100")
    for g, n in ((G3, 7), (G4, 15), (0b11111, 15), (G8, 15), (0b101, 14)):
        r = degree(g)
        cyc = [length for length in range(r + 1, n + 1) if is_cyclic(length, length - r, g)]
        require(f"cyclic exactly when g divides x^n' + 1, g = {bits(g, r + 1)}",
                cyc == [length for length in range(r + 1, n + 1) if xpow(length, g) == 1])
        if g == 0b11111:
            same("lengths up to 15 where 11111 gives a cyclic code", joined(cyc), "5 10 15")
        if g in (G3, G4):
            same(f"lengths up to {n} where {bits(g, r + 1)} gives one", joined(cyc), n)

    section("Lining Up the Syndrome Register")
    y = sent ^ 1 << 11
    same("the received word", bits(y, 12), "001100100111")
    fires = detector(15, G4, 1)
    same("the state for which the full decoder waits", states(fires, 4), "1001")
    low = enter(y, 12, G4, 1)
    same("states with low-end entry", states(low, 4),
         "0000 0000 0001 0011 0110 1100 1010 0111 1110 1110 1110 1110")
    same("the last of them", bits(low[-1], 4), "1110")
    same("three more clocks", states([xpow(12, G4), xpow(13, G4), xpow(14, G4)], 4), "1111 1101 1001")
    wrong, end, trace = decode(y, 12, G4, fires)
    same("the unchanged decoder returns", bits(wrong, 12), "001000100111")
    same("its register ends at", bits(end, 4), "0000")
    same("the correcting clock in which it fires", [i + 1 for i, (_, h) in enumerate(trace) if h][0], 4)
    late = [decode(1 << p, 12, G4, fires)[:2] for p in range(12)]
    require("errors at 3 to 11: position p - 3 is flipped and the end is 0",
            all(late[p] == (1 << p | 1 << (p - 3), 0) for p in range(3, 12)))
    require("errors at 0 to 2: nothing is flipped and the end is not 0",
            all(late[p][0] == 1 << p and late[p][1] for p in range(3)))
    same("x^3 modulo g", bits(xpow(3, G4), 4), "1000")
    good = enter(y, 12, G4, 0b1000)
    same("states with entry at stage 3", states(good, 4),
         "0000 0000 1000 1011 0101 1010 1111 1101 1001 1001 1001 1001")
    same("the last of them", bits(good[-1], 4), "1001")
    for a in (1, 0b0011, 0b1000, 0b0101):
        require(f"entry word {bits(a, 4)} leaves a(x) y(x) mod g for all 4096 words",
                all(enter(w, 12, G4, a)[-1] == rem(clmul(a, w), G4) for w in range(4096)))
    rows = []
    for n, g, short in ((15, G4, 3), (63, G6, 25), (127, G7, 56)):
        r = degree(g)
        rows.append((f"({n - short},{n - short - r})", bits(xpow(short, g), r), bits(xpow(n - 1, g), r),
                     bits(xpow(n - short - 1, g), r), bits(xpow(n - short, g), r), bits(xpow(short + r, g), r)))
    stated = (("(12,8)", "1000", "1001", "1110", "1111", "1011"),
              ("(38,32)", "100010", "100001", "101100", "011011", "100101"),
              ("(71,64)", "0000111", "1000001", "0011011", "0110110", "0001001"))
    for computed, claim in zip(rows, stated):
        same(f"{claim[0]}: entry, detector", " ".join(computed[1:3]), " ".join(claim[1:3]))
        same(f"{claim[0]}: low-end detector, correction word", " ".join(computed[3:5]), " ".join(claim[3:5]))
        same(f"{claim[0]}: entry word of the high-end form", computed[5], claim[5])

    section("A Meggitt Decoder for the Shortened Word")
    out, end, trace = drawn_decoder(y)
    same("the drawn decoder returns", bits(out, 12), "101100100111")
    same("its register ends at", bits(end, 4), "0000")
    same("clocks in which the correction is 1", joined(i + 1 for i, (_, h) in enumerate(trace) if h), "13")
    same("clocks to load and to correct", 12 + 12, 24)
    agree = all(drawn_decoder(w)[:2] == decode(w, 12, G4, fires, a=0b1000)[:2] for w in range(4096))
    require("the drawn decoder and the general one agree on all 4096 words", agree)
    routes = all(decode(w, 12, G4, fires, a=0b1000)[:2] == decode(w, 12, G4, fires, idle=3)[:2] for w in range(4096))
    require("three idle clocks give the same result on all 4096 words", routes)
    own = {xpow(11, G4)}
    third = all(decode(w, 12, G4, own, fix=0b1111)[0] == decode(w, 12, G4, fires, a=0b1000)[0]
                and (decode(w, 12, G4, own, fix=0b1111)[1] == 0) == (decode(w, 12, G4, fires, a=0b1000)[1] == 0)
                for w in range(4096))
    require("so does the detector 1110 with the correction word 1111", third)
    code = codewords(8, G4)
    near = {c: c for c in code}
    for c in code:
        for p in range(12):
            near[c ^ 1 << p] = c
    same("words within distance 1 of a codeword", len(near), 3328)
    done = [drawn_decoder(w)[:2] for w in range(4096)]
    require("each of them is decoded and ends at 0", all(done[w] == (c, 0) for w, c in near.items()))
    require("each other word ends at a nonzero state", all(done[w][1] for w in range(4096) if w not in near))
    same("words that end at a nonzero state", 4096 - len(near), 768)
    changed = sum(done[w][0] != w for w in range(4096) if w not in near)
    same("of these, words that were altered on the way", changed, 0)
    ungated = sum(drawn_decoder(c, with_gate=False)[:2] == (c, 0) for c in code)
    same("error-free codewords that survive when correct is ignored", ungated, 208)
    out, end, trace = drawn_decoder(0b000011100001, with_gate=False)
    require("000011100001 is a codeword", rem(0b000011100001, G4) == 0)
    same("with correct ignored it becomes, with the final state", f"{bits(out, 12)} {bits(end, 4)}", "000011100000 0000")
    same("clocks in which the detector fires", joined(i + 1 for i, (_, h) in enumerate(trace) if h), "9 24")
    fires2 = detector(15, G8, 2)
    same("states on the list of the (15,7) decoder", len(fires2), 15)
    a2 = xpow(3, G8)
    same("x^3 modulo 111010001", bits(a2, 8), "00001000")
    same("distance of the (12,4) code", distances(4, G8)[-1], 5)
    code2 = codewords(4, G8)
    near2 = {c ^ word(p): c for c in code2 for p in patterns(12, 2)}
    done2 = [decode(w, 12, G8, fires2, a=a2) for w in range(4096)]
    same("words within distance 2 of a codeword of the (12,4) code", len(near2), 1264)
    require("each is decoded and ends at 0", all(done2[w][:2] == (c, 0) for w, c in near2.items()))
    far = [w for w in range(4096) if w not in near2]
    require("each other word ends at a nonzero state", all(done2[w][1] for w in far))
    same("words farther away", len(far), 2832)
    same("of these, words altered before the failure shows", sum(done2[w][0] != w for w in far), 576)
    out, end, _ = decode(0b111, 12, G8, fires2, a=a2)
    same("three errors 000000000111: output and final state", f"{bits(out, 12)} {bits(end, 8)}", "001000000111 01110100")
    same("double errors in 12 places, and those pointing outside", joined(pairs(12, 15, G4)), "66 15")
    same("double errors that end in a wrong codeword", 66 - 15, 51)
    require("the drawn decoder agrees",
            sum(done[word(p)][1] != 0 for p in combinations(range(12), 2)) == 15)
    counts = [pairs(n, 15, G4) for n in range(5, 16)]
    same("double errors for lengths 5 to 15", joined(c[0] for c in counts), "10 15 21 28 36 45 55 66 78 91 105")
    same("of these, reported as failures", joined(c[1] for c in counts), "7 9 12 16 18 18 16 15 12 7 0")
    same("double errors in the (71,64) code, and those reported", joined(pairs(71, 127, G7)), "2485 1090")

    section("Rotating by Several Places")
    code63 = [(u, times(u, 0b011, 3)) for u in range(8)]
    same("parity of 100, 010 and 001", " ".join(bits(times(u, 0b011, 3), 3) for u in (4, 2, 1)), "101 110 011")
    same("the eight codewords", " ".join(bits(u << 3 | v, 6) for u, v in code63),
         "000000 001011 010110 011101 100101 101110 110011 111000")
    same("minimum distance", two_section_distance(0b011, 3), 3)
    require("rotating both sections gives a codeword again",
            all((rotate(u, 3), rotate(v, 3)) in code63 for u, v in code63))
    mixed = {interleave(u, v, 3) for u, v in code63}
    same("100 101 interleaved", bits(interleave(4, 5, 3), 6), "110001")
    same("rotated by two places", bits(rotate(0b110001, 6, 2), 6), "000111")
    same("001 011 interleaved", bits(interleave(1, 3, 3), 6), "000111")
    same("rotated by one place", bits(rotate(0b110001, 6), 6), "100011")
    require("the interleaved code is closed under two places", all(rotate(c, 6, 2) in mixed for c in mixed))
    require("and 100011 is not in it", 0b100011 not in mixed)

    section("Circulant Matrices Are Polynomials")
    same("rows of C(x + 1) for m = 3", " ".join(bits(row, 3) for row in circulant(0b011, 3)), "101 110 011")
    same("rows of C(x^2 + x + 1) for m = 4", " ".join(bits(row, 4) for row in circulant(0b0111, 4)), "1011 1101 1110 0111")
    ok = True
    for m in range(1, 7):
        for a in range(1 << m):
            ca = circulant(a, m)
            ok &= transpose(ca, m) == circulant(reverse(a, m), m)
            ok &= rank(ca) == m - degree(gcd2(1 << m | 1, a))
            for b in range(1 << m):
                rows = [times(row, b, m) for row in ca]
                ok &= rows == circulant(times(a, b, m), m) == [times(row, a, m) for row in circulant(b, m)]
    require("product, transpose and rank for all circulants with m up to 6", ok)
    same("gcd of x^3 + 1 and x + 1, and the rank of C(x + 1)", f"{bits(gcd2(0b1001, 0b11), 2)} {rank(circulant(3, 3))}", "11 2")
    same("(x^2 + x + 1)^2 modulo x^4 + 1", bits(times(7, 7, 4), 4), "0100")
    same("the inverse of x^2 + x + 1 modulo x^4 + 1", bits(next(b for b in range(16) if times(7, b, 4) == 1), 4), "1101")
    same("a(1/x) for x^2 + x + 1 and m = 4", bits(reverse(7, 4), 4), "1101")
    ok = all(two_check(a, m) for m in range(1, 7) for a in range(1 << m))
    require("[C(a)^T I] checks every codeword of [I C(a)], m up to 6", ok)
    same("rank of [C(x+1) C(x+1)] and the dimension, m = 3",
         joined((rank([row << 3 | row for row in circulant(3, 3)]), 6 - rank([row << 3 | row for row in circulant(3, 3)]))), "2 4")

    section("How Far Apart the Codewords Are")
    table = [best_circulant(m) for m in range(2, 13)]
    same("best distance for m = 2 to 12", joined(b[0] for b in table), "2 3 4 4 4 4 5 6 6 7 8")
    for m, claim in ((3, "011 1"), (4, "0111 1"), (8, "00010111 4"), (11, "00010110111 2"), (12, "000101111011 2")):
        d, a, count = table[m - 2]
        same(f"m = {m}: first a, and the number of classes that reach it", f"{bits(a, m)} {count}", claim)
    same("rank of C(a) for that a with m = 12", rank(circulant(0b000101111011, 12)), 12)

    section("Encoding with Circulants")
    sent, trace = drawn_encoder(0b1011)
    same("codeword of 1011", bits(sent, 8), "10110010")
    same("states over the eight clocks", states(trace, 4), "0001 0010 0101 1011 0111 1110 1101 1011")
    require("the drawn encoder gives (u, u a) for all 16 messages",
            all(drawn_encoder(u)[0] == u << 4 | times(u, 7, 4) for u in range(16)))
    require("and the register ends with the message", all(drawn_encoder(u)[1][-1] == u for u in range(16)))
    ok = all(times(rotate(u, 4), 7, 4) ^ rotate(v, 4) == rotate(times(u, 7, 4) ^ v, 4) for u in range(16) for v in range(16))
    require("rotating the sections rotates the syndrome, all 256 words", ok)

    section("A Large Matrix from a Small Table")
    big = expand(SHIFTS, 5)
    same("rows, columns and ones", joined((len(big), 15, sum(weight(row) for row in big))), "10 15 30")
    same("ones in each row", joined(sorted({weight(row) for row in big})), "3")
    same("ones in each column", joined(sorted({sum(row >> j & 1 for row in big) for j in range(15)})), "2")
    same("rank, and the dimension of the code", joined((rank(big), 15 - rank(big))), "9 6")
    same("rows and columns for 46 by 68 blocks of size 384", joined((46 * 384, 68 * 384)), "17664 26112")

    worked_examples()
    print("\nAll chapter 49 numbers reproduced.")


def two_check(a, m):
    checks = [row << m | 1 << (m - 1 - i) for i, row in enumerate(transpose(circulant(a, m), m))]
    return rank(checks) == m and all(weight((u << m | times(u, a, m)) & h) % 2 == 0 for u in range(1 << m) for h in checks)


def worked_examples() -> None:
    section("Worked Examples")
    sent, trace = encode(0b01010111, 8, G4)
    same("states while the byte 01010111 enters", states(trace, 4), "0000 0011 0110 1111 1101 1010 0100 1011")
    same("the codeword", bits(sent, 12), "010101111011")
    y = sent ^ 1 << 5
    out, end, trace = drawn_decoder(y)
    same("received with an error at x^5", bits(y, 12), "010101011011")
    same("states while it loads", states([s for s, _ in trace[:12]], 4),
         "0000 1000 0011 1110 1111 0101 1010 1111 0101 1010 1111 0101")
    same("states while it is corrected", states([s for s, _ in trace[12:]], 4),
         "1010 0111 1110 1111 1101 1001 0000 0000 0000 0000 0000 0000")
    same("the clock of the correction, the output and the final state",
         f"{[i + 1 for i, (_, h) in enumerate(trace) if h][0]} {bits(out, 12)} {bits(end, 4)}", "19 010101111011 0000")
    same("x^6, x^12, x^24, x^25 modulo x^6 + x + 1", states([xpow(e, G6) for e in (6, 12, 24, 25)], 6),
         "000011 000101 010001 100010")
    same("x^62 modulo x^6 + x + 1", bits(xpow(62, G6), 6), "100001")
    y = 0b101100100111 ^ word((11, 0))
    out, end, trace = drawn_decoder(y)
    same("errors at x^11 and x^0: register before correction", bits(trace[11][0], 4), "0001")
    same("output and final state", f"{bits(out, 12)} {bits(end, 4)}", "001100100110 1111")
    require("x^11 + x^0 leaves the remainder of x^12", xpow(11, G4) ^ 1 == xpow(12, G4))
    y = 0b101100100111 ^ word((11, 9))
    out, end, trace = drawn_decoder(y)
    same("errors at x^11 and x^9: register before correction", bits(trace[11][0], 4), "0110")
    same("output and final state", f"{bits(out, 12)} {bits(end, 4)}", "000100100011 0000")
    require("x^11 + x^9 leaves the remainder of x^2", xpow(11, G4) ^ xpow(9, G4) == xpow(2, G4))
    s = times(0b1001, 7, 4) ^ 0b0010
    same("syndrome of 1001 0010 in the (8,4) code, and its rotations", states([s, rotate(s, 4), rotate(s, 4, 2)], 4), "1110 1101 1011")
    same("syndrome of an error at x^3 of the first section", bits(times(8, 7, 4), 4), "1011")

    section("Exercises")
    same("(8,4) shortened from (15,11): distance, x^7 modulo g", f"{distances(4, G4)[-1]} {bits(xpow(7, G4), 4)}", "3 1011")
    same("x^14 + 1 modulo x^4 + x + 1", bits(xpow(14, G4) ^ 1, 4), "1000")
    same("distance of the cyclic (10,6) code of 11111", distances(6, 0b11111)[-1], 2)
    out, end, trace = decode(0b001100100111, 12, G4, {0b1110}, fix=0b1111)
    same("with the detector 1110: output, final state, clock", f"{bits(out, 12)} {bits(end, 4)} {[i + 1 for i, (_, h) in enumerate(trace) if h][0]}",
         "101100100111 0000 1")
    same("1110 shifted once", bits(step(0b1110, G4), 4), "1111")
    sent, trace = drawn_encoder(0b1101)
    same("codeword of 1101 and the states", f"{bits(sent, 8)} {states(trace, 4)}", "11010001 0001 0011 0110 1101 1011 0111 1110 1101")
    same("gcd of x^6 + 1 and x^2 + x + 1, and the rank of the circulant", f"{bits(gcd2(65, 7), 3)} {rank(circulant(7, 6))}", "111 4")
    double = [row << 6 | row for row in circulant(7, 6)]
    same("dimension of the code with two such blocks", 12 - rank(double), 8)
    same("distance for m = 5 and a = 00111, 01011, 01111, 11111",
         joined(two_section_distance(a, 5) for a in (0b00111, 0b01011, 0b01111, 0b11111)), "4 4 4 2")


if __name__ == "__main__":
    main()
