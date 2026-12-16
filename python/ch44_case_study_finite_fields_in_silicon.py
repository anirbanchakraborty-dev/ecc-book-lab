"""Recompute every number in chapter 44 of Error Correction Coding, Case Study: Finite Fields in Silicon.

    python3 python/ch44_case_study_finite_fields_in_silicon.py

The chapter finds the finite-field arithmetic of Part III in three places. RAID-6 keeps two parity bytes
per stripe in GF(256) reduced by x^8 + x^4 + x^3 + x^2 + 1 (0x11D) with generator 0x02, after Anvin's
"The mathematics of RAID-6", and the chapter encodes the stripe 52 41 49 44 and repairs it after two
different double failures. Ethernet's Clause 91 forward error correction uses the Reed-Solomon codes
RS(528,514) and RS(544,514) over GF(1024) reduced by x^10 + x^3 + 1 (0x409), and the chapter rebuilds
the generator polynomial and the example codeword that Langhammer's May 2012 IEEE P802.3bj slides give,
then counts the symbols per clock and the constant multipliers of a parallel encoder and syndrome bank.
AES builds its S-box from the inverse in GF(256) reduced by x^8 + x^4 + x^3 + x + 1 (0x11B) followed
by an affine map, and its MixColumns from multiplication by 0x02 and 0x03; the chapter checks both
against the worked values of FIPS 197, then does the arithmetic on the S-box gate counts that Canright
publishes. Every number the chapter states is recomputed here from the definitions and printed beside
the value the chapter gives, and the script stops with a non-zero exit status at the first
disagreement. A field element is held as an integer whose bit k is the coefficient of x^k. The gate
count of a constant multiplier is the XOR count of its bit matrix with no sharing between rows: an
output bit that is the sum of w input bits costs w - 1 two-input XOR gates.

Python 3.10 or later, standard library only.
"""

import sys
from fractions import Fraction

P_RAID = 0x11D                 # x^8 + x^4 + x^3 + x^2 + 1, generator 0x02
P_AES = 0x11B                  # x^8 + x^4 + x^3 + x + 1
P_FEC = 0x409                  # x^10 + x^3 + 1, the Clause 91 field, alpha = x

# The RS(528,514) generator polynomial coefficients g_0, g_1, ..., g_14 as Langhammer's slides list them.
LANGHAMMER_G = [432, 290, 945, 265, 592, 391, 614, 900, 925, 656, 32, 701, 6, 904, 1]
# The 14 check symbols of the slides' example codeword, in the order the slides list them.
LANGHAMMER_PARITY = [451, 952, 674, 140, 539, 287, 460, 438, 559, 883, 542, 885, 930, 191]
# FIPS 197 Appendix B, round 1: the state columns before and after MixColumns.
MIX_IN = [[0xD4, 0xBF, 0x5D, 0x30], [0xE0, 0xB4, 0x52, 0xAE], [0xB8, 0x41, 0x11, 0xF1], [0x1E, 0x27, 0x98, 0xE5]]
MIX_OUT = [[0x04, 0x66, 0x81, 0xE5], [0xE0, 0xCB, 0x19, 0x9A], [0x48, 0xF8, 0xD3, 0x7A], [0x28, 0x06, 0x26, 0x4C]]


def same(label: str, computed, stated) -> None:
    print(f"  {label:<62} {str(computed):<16} {stated}")
    if computed != stated:
        print(f"MISMATCH in '{label}': computed {computed!r}, the chapter states {stated!r}")
        sys.exit(1)


def require(label: str, condition: bool) -> None:
    print(f"  {label:<62} {'holds' if condition else 'FAILS'}")
    if not condition:
        print(f"MISMATCH: '{label}' does not hold")
        sys.exit(1)


def section(title: str) -> None:
    print(f"\n{title}")


def hx(v: int) -> str:
    return f"0x{v:02X}"


def hexes(vs) -> str:
    return " ".join(f"{v:02X}" for v in vs)


def ints(vs) -> str:
    return " ".join(str(v) for v in vs)


def dec(v, places: int = 5) -> str:
    """A number as a decimal with at most `places` digits after the point and no trailing zeros."""
    s = f"{float(v):.{places}f}"
    return s.rstrip("0").rstrip(".") if "." in s else s


def deg(p: int) -> int:
    return p.bit_length() - 1


def clmul(a: int, b: int) -> int:
    """The product of two polynomials over GF(2), with no reduction."""
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def polymod(a: int, p: int) -> int:
    d = deg(p)
    while a and deg(a) >= d:
        a ^= p << (deg(a) - d)
    return a


def mulmod(a: int, b: int, p: int) -> int:
    return polymod(clmul(a, b), p)


def power(a: int, e: int, p: int) -> int:
    r = 1
    for _ in range(e):
        r = mulmod(r, a, p)
    return r


def order(a: int, p: int) -> int:
    k, v = 1, a
    while v != 1:
        v = mulmod(v, a, p)
        k += 1
    return k


def inverse(a: int, p: int) -> int:
    """a^(2^m - 2), which is a^-1 for a nonzero a and 0 for a = 0."""
    return power(a, (1 << deg(p)) - 2, p)


def constant_xor(c: int, p: int) -> int:
    """XOR gates of the multiplier by the constant c, from its bit matrix with no shared sums."""
    m = deg(p)
    cols = [mulmod(c, 1 << j, p) for j in range(m)]
    total = 0
    for i in range(m):
        w = sum(1 for col in cols if col >> i & 1)
        total += max(w - 1, 0)
    return total


def mastrovito(p: int) -> tuple:
    """AND and XOR gates of the general Mastrovito multiplier, chapter 41: m^2 AND gates and
    (m - 1)(m + w - 2) XOR gates, where m is the degree of p and w its number of terms."""
    m, w = deg(p), bin(p).count("1")
    return m * m, (m - 1) * (m + w - 2)


def times2_raid_bits(v: int) -> int:
    """Multiply by 0x02 in the RAID field bit by bit, as Anvin writes it out."""
    b = [v >> k & 1 for k in range(8)]
    out = [b[7], b[0], b[1] ^ b[7], b[2] ^ b[7], b[3] ^ b[7], b[4], b[5], b[6]]
    return sum(bit << k for k, bit in enumerate(out))


def xtime(v: int) -> int:
    """FIPS 197 XTIMES: multiply by 0x02 in the AES field."""
    v <<= 1
    return (v ^ 0x11B) if v & 0x100 else v


def affine(b: int) -> int:
    """The SubBytes affine map of FIPS 197: bit i of the result is b_i + b_(i+4) + b_(i+5) + b_(i+6) +
    b_(i+7) + c_i, indices mod 8, with c = 0x63."""
    out = 0
    for i in range(8):
        bit = 0
        for k in (0, 4, 5, 6, 7):
            bit ^= b >> ((i + k) % 8) & 1
        out |= (bit ^ (0x63 >> i & 1)) << i
    return out


def sbox(x: int) -> int:
    return affine(inverse(x, P_AES))


# ----------------------------------------------------------------------------------------------------
# RAID-6
# ----------------------------------------------------------------------------------------------------

def pq(data: list) -> tuple:
    """P = D_0 + D_1 + ... and Q = g^0 D_0 + g^1 D_1 + ..., Anvin's equations (1) and (2)."""
    p, q = 0, 0
    for i, d in enumerate(data):
        p ^= d
        q ^= mulmod(power(2, i, P_RAID), d, P_RAID)
    return p, q


def q_horner(data: list) -> int:
    """Anvin's equation (21): Q = ((D_(n-1) g + D_(n-2)) g + ... ) g + D_0, multiplying only by 0x02."""
    q = 0
    for d in reversed(data):
        q = mulmod(q, 2, P_RAID) ^ d
    return q


def ab(x: int, y: int) -> tuple:
    """Anvin's equations (17) and (18): A = g^(y-x) (g^(y-x) + 1)^-1 and B = g^-x (g^(y-x) + 1)^-1."""
    gyx = power(2, y - x, P_RAID)
    den = inverse(gyx ^ 1, P_RAID)
    a = mulmod(gyx, den, P_RAID)
    b = mulmod(power(2, (255 - x) % 255, P_RAID), den, P_RAID)
    return a, b


def recover_two(data: list, p: int, q: int, x: int, y: int) -> tuple:
    """Rebuild D_x and D_y from P, Q and the surviving disks, Anvin's equations (19) and (20)."""
    z = list(data)
    z[x] = 0
    z[y] = 0
    pxy, qxy = pq(z)
    a, b = ab(x, y)
    dx = mulmod(a, p ^ pxy, P_RAID) ^ mulmod(b, q ^ qxy, P_RAID)
    return dx, p ^ pxy ^ dx


def check_raid_field() -> None:
    section("The RAID-6 field, 0x11D with g = 0x02")
    same("order of 0x02 in the RAID field", order(2, P_RAID), 255)
    require("Anvin's bitwise times-0x02 equals the field product, all 256 bytes",
            all(times2_raid_bits(v) == mulmod(v, 2, P_RAID) for v in range(256)))
    same("XOR gates in the times-0x02 circuit, RAID field", constant_xor(2, P_RAID), 3)
    same("0x02 to the 8th, RAID field", hx(power(2, 8, P_RAID)), "0x1D")
    same("0x02^7 + 0x02^3 + 0x02^2 + 0x01",
         hx(power(2, 7, P_RAID) ^ power(2, 3, P_RAID) ^ power(2, 2, P_RAID) ^ 1), "0x8D")
    chain = []
    for a in range(256):
        t = a
        for _ in range(4):
            t = mulmod(t, 2, P_RAID)
        t = mulmod(t ^ a, 2, P_RAID)
        t = mulmod(mulmod(t ^ a, 2, P_RAID), 2, P_RAID) ^ a
        chain.append(t == mulmod(a, 0x8D, P_RAID))
    require("(((A 02^4 + A) 02 + A) 02^2 + A) = A 0x8D, all 256 bytes", all(chain))
    same("XOR gates of the chain: 7 doublings and 3 byte additions", 7 * 3 + 3 * 8, 45)
    same("XOR gates of the times-0x8D bit matrix", constant_xor(0x8D, P_RAID), 20)
    and_g, xor_g = mastrovito(P_RAID)
    same("general multiplier for 0x11D, chapter 41", f"{and_g} AND {xor_g} XOR", "64 AND 77 XOR")
    same("gates in the general multiplier", and_g + xor_g, 141)


def check_raid6() -> None:
    section("RAID-6 on the stripe 52 41 49 44")
    data = [ord(ch) for ch in "RAID"]
    same("the stripe D_0 D_1 D_2 D_3", hexes(data), "52 41 49 44")
    p, q = pq(data)
    same("P = D_0 + D_1 + D_2 + D_3", hx(p), "0x1E")
    same("Q = D_0 + g D_1 + g^2 D_2 + g^3 D_3", hx(q), "0xF3")
    same("Q by Horner's rule", hx(q_horner(data)), "0xF3")
    same("g^1, g^2, g^3", hexes([power(2, i, P_RAID) for i in (1, 2, 3)]), "02 04 08")
    terms = [mulmod(power(2, i, P_RAID), d, P_RAID) for i, d in enumerate(data)]
    same("the four terms g^i D_i", hexes(terms), "52 82 39 1A")
    horner = []
    acc = 0
    for d in reversed(data):
        acc = mulmod(acc, 2, P_RAID) ^ d
        horner.append(acc)
    same("the Q register after D_3, D_2, D_1, D_0", hexes(horner), "44 C1 DE F3")

    # D_2 and P lost: Anvin's equations (3) to (5).
    z = list(data)
    z[2] = 0
    _, qx = pq(z)
    same("Q_x, Q recomputed with D_2 = 0", hx(qx), "0xCA")
    same("Q + Q_x", hx(q ^ qx), "0x39")
    gm2 = power(2, 253, P_RAID)
    same("g^-2 = g^253", hx(gm2), "0x47")
    require("g^2 g^253 = 1", mulmod(power(2, 2, P_RAID), gm2, P_RAID) == 1)
    d2 = mulmod(q ^ qx, gm2, P_RAID)
    same("D_2 = (Q + Q_x) g^-2", hx(d2), "0x49")
    z[2] = d2
    same("P rebuilt from the repaired stripe", hx(pq(z)[0]), "0x1E")

    # D_0 and D_2 lost: Anvin's equations (6) to (20).
    z = list(data)
    z[0] = 0
    z[2] = 0
    pxy, qxy = pq(z)
    same("P_xy, P with D_0 = D_2 = 0", hx(pxy), "0x05")
    same("Q_xy, Q with D_0 = D_2 = 0", hx(qxy), "0x98")
    same("P + P_xy", hx(p ^ pxy), "0x1B")
    same("Q + Q_xy", hx(q ^ qxy), "0x6B")
    g2 = power(2, 2, P_RAID)
    same("g^(y-x) = g^2", hx(g2), "0x04")
    same("g^(y-x) + 1", hx(g2 ^ 1), "0x05")
    same("(g^(y-x) + 1)^-1", hx(inverse(g2 ^ 1, P_RAID)), "0xA7")
    a, b = ab(0, 2)
    same("A for x = 0, y = 2", hx(a), "0xA6")
    same("B for x = 0, y = 2", hx(b), "0xA7")
    same("A (P + P_xy)", hx(mulmod(a, p ^ pxy, P_RAID)), "0x1C")
    same("B (Q + Q_xy)", hx(mulmod(b, q ^ qxy, P_RAID)), "0x4E")
    dx, dy = recover_two(data, p, q, 0, 2)
    same("D_0 = A (P + P_xy) + B (Q + Q_xy)", hx(dx), "0x52")
    same("D_2 = (P + P_xy) + D_0", hx(dy), "0x49")
    a13, b13 = ab(1, 3)
    same("A for x = 1, y = 3, chapter 43", hx(a13), "0xA6")
    same("B for x = 1, y = 3, chapter 43", hx(b13), "0xDD")
    same("XOR gates of the times-A and times-B multipliers",
         f"{constant_xor(a, P_RAID)} {constant_xor(b, P_RAID)}", "26 24")
    ok = True
    for x in range(4):
        for y in range(x + 1, 4):
            ok = ok and recover_two(data, p, q, x, y) == (data[x], data[y])
    require("every pair of lost data disks of the stripe is rebuilt", ok)
    require("g^(y-x) + 1 is nonzero for every pair 0 <= x < y <= 254",
            all(power(2, k, P_RAID) != 1 for k in range(1, 255)))


# ----------------------------------------------------------------------------------------------------
# Ethernet RS-FEC
# ----------------------------------------------------------------------------------------------------

def generator(nroots: int) -> list:
    """(x - alpha^0)(x - alpha^1)...(x - alpha^(nroots - 1)) in GF(1024), coefficients low to high."""
    g = [1]
    for i in range(nroots):
        r = power(2, i, P_FEC)
        ng = [0] * (len(g) + 1)
        for k, c in enumerate(g):
            ng[k + 1] ^= c
            ng[k] ^= mulmod(c, r, P_FEC)
        g = ng
    return g


def encode(msg_high_first: list, g: list) -> list:
    """Systematic encoding by the LFSR divider: the remainder of m(x) x^(n-k) by g(x), high degree first."""
    nk = len(g) - 1
    reg = [0] * nk
    for s in msg_high_first:
        fb = s ^ reg[nk - 1]
        for k in range(nk - 1, 0, -1):
            reg[k] = reg[k - 1] ^ mulmod(fb, g[k], P_FEC)
        reg[0] = mulmod(fb, g[0], P_FEC)
    return list(reversed(reg))


def syndrome(word_high_first: list, j: int) -> int:
    """S_j = c(alpha^j), by Horner's rule over the symbols from the highest degree down."""
    a = power(2, j, P_FEC)
    s = 0
    for c in word_high_first:
        s = mulmod(s, a, P_FEC) ^ c
    return s


def check_fec_field() -> None:
    section("The Clause 91 field, x^10 + x^3 + 1")
    same("the field polynomial", hx(P_FEC), "0x409")
    same("order of alpha = x", order(2, P_FEC), 1023)
    same("XOR gates in the times-alpha circuit", constant_xor(2, P_FEC), 1)
    and_g, xor_g = mastrovito(P_FEC)
    same("general GF(1024) multiplier, chapter 41", f"{and_g} AND {xor_g} XOR", "100 AND 99 XOR")


def check_fec_codes() -> None:
    section("RS(528,514) and RS(544,514)")
    g14 = generator(14)
    same("degree of the RS(528,514) generator", len(g14) - 1, 14)
    same("g_0 ... g_14, low degree first", ints(g14), ints(LANGHAMMER_G))
    same("g_0 in hexadecimal", f"0x{g14[0]:03X}", "0x1B0")
    same("g_10 = alpha^5", g14[10], power(2, 5, P_FEC))
    msg = list(range(1023, 509, -1))
    same("message symbols, 1023 down to 510", len(msg), 514)
    parity = encode(msg, g14)
    same("the 14 check symbols", ints(parity), ints(LANGHAMMER_PARITY))
    word = msg + parity
    same("codeword length", len(word), 528)
    require("S_0 ... S_13 of the example codeword are all zero",
            all(syndrome(word, j) == 0 for j in range(14)))
    bad = list(word)
    bad[0] ^= 1
    same("S_0 after flipping one bit of the first symbol", syndrome(bad, 0), 1)
    g30 = generator(30)
    same("degree of the RS(544,514) generator", len(g30) - 1, 30)
    same("g_0 and g_29 of the RS(544,514) generator", f"{g30[0]} {g30[29]}", "523 575")

    xors = [constant_xor(c, P_FEC) for c in g14[:14]]
    same("XOR gates of the constant multipliers g_0 ... g_13", ints(xors),
         "35 7 48 32 29 27 31 37 50 34 5 48 13 60")
    same("their total", sum(xors), 456)
    same("fewest and most among them", f"{min(xors)} {max(xors)}", "5 60")
    same("total for the 30 multipliers of RS(544,514)", sum(constant_xor(c, P_FEC) for c in g30[:30]), 1160)
    allx = [constant_xor(c, P_FEC) for c in range(1, 1024)]
    same("mean XOR gates over all 1,023 nonzero constants", dec(Fraction(sum(allx), 1023), 2), "40.05")
    same("most XOR gates of any constant", max(allx), 69)
    and_g, xor_g = mastrovito(P_FEC)
    same("14 general multipliers instead", f"{14 * and_g} AND {14 * xor_g} XOR", "1400 AND 1386 XOR")


def check_fec_rates() -> None:
    section("Lane rates and symbols per clock")
    r528 = Fraction(257, 256) * Fraction(528, 514)
    same("257/256 x 528/514", dec(r528), "1.03125")
    require("257/256 x 528/514 = 66/64", r528 == Fraction(66, 64))
    same("100 Gb/s x 1.03125 over 4 lanes, Gb/s", dec(100 * r528 / 4), "25.78125")
    same("bits in one FEC frame of 20 transcoded blocks", 20 * 257, 5140)
    same("message symbols of 10 bits in 5,140 bits", 5140 // 10, 514)
    same("bits in an RS(528,514) codeword", 528 * 10, 5280)
    same("bits of 80 64b/66b blocks", 80 * 66, 5280)
    same("64-bit words carried by 20 transcoded blocks", 20 * 4, 80)
    same("check bits of RS(528,514)", 14 * 10, 140)
    r544 = Fraction(257, 256) * Fraction(544, 514)
    same("257/256 x 544/514", dec(r544), "1.0625")
    same("bits in an RS(544,514) codeword", 544 * 10, 5440)
    same("check bits of RS(544,514)", 30 * 10, 300)
    same("100 Gb/s x 1.0625 over 4 lanes, Gb/s", dec(100 * r544 / 4), "26.5625")
    same("25.78125 x 544/528", dec(Fraction(2578125, 100000) * Fraction(544, 528)), "26.5625")
    same("400 Gb/s x 1.0625 over 8 lanes, Gb/s", dec(400 * r544 / 8), "53.125")
    same("PAM4 symbol rate of a 53.125 Gb/s lane, GBd", dec(Fraction(53125, 1000) / 2), "26.5625")
    same("t for RS(528,514) and RS(544,514)", f"{(528 - 514) // 2} {(544 - 514) // 2}", "7 15")
    same("minimum distance n - k + 1", f"{528 - 514 + 1} {544 - 514 + 1}", "15 31")
    line = 100 * r528
    same("100GBASE-R line rate after FEC, Gb/s", dec(line), "103.125")
    sym = line / 10
    same("10-bit symbols per second, in billions", dec(sym), "10.3125")
    clock = Fraction(64453125, 100000)
    same("symbols per clock at 644.53125 MHz", sym * 1000 / clock, 16)
    same("constant multipliers, 14 syndromes at 16 symbols per clock", 14 * 16, 224)
    same("constant multipliers, 30 syndromes at 16 symbols per clock", 30 * 16, 480)
    same("constant multipliers, 14 check symbols at 16 per clock", 14 * 16, 224)
    line400 = 400 * r544
    same("400GBASE-R line rate after FEC, Gb/s", dec(line400), "425")
    same("symbols per clock at 664.0625 MHz", (line400 / 10) * 1000 / Fraction(6640625, 10000), 64)
    same("symbols per clock for each of two interleaved codewords", 64 // 2, 32)
    same("syndrome multipliers for two codewords at 32 per clock", 2 * 30 * 32, 1920)


# ----------------------------------------------------------------------------------------------------
# AES
# ----------------------------------------------------------------------------------------------------

def mix_direct(col: list) -> list:
    """FIPS 197 equation (5.7): each output byte is 02 a_i + 03 a_(i+1) + a_(i+2) + a_(i+3)."""
    out = []
    for i in range(4):
        a0, a1, a2, a3 = (col[(i + k) % 4] for k in range(4))
        out.append(xtime(a0) ^ xtime(a1) ^ a1 ^ a2 ^ a3)
    return out


def mix_shared(col: list) -> list:
    """The same product written to share one sum: t = a_0 + a_1 + a_2 + a_3 and
    b_i = a_i + t + 02 (a_i + a_(i+1))."""
    t = col[0] ^ col[1] ^ col[2] ^ col[3]
    return [col[i] ^ t ^ xtime(col[i] ^ col[(i + 1) % 4]) for i in range(4)]


def check_aes() -> None:
    section("The AES S-box and MixColumns, 0x11B")
    same("order of 0x02 in the AES field", order(2, P_AES), 51)
    same("order of 0x03 in the AES field", order(3, P_AES), 255)
    same("inverse of 0x53", hx(inverse(0x53, P_AES)), "0xCA")
    same("affine map of 0xCA", hx(affine(0xCA)), "0xED")
    same("S(0x53)", hx(sbox(0x53)), "0xED")
    same("S(0x00) and S(0x01)", hexes([sbox(0), sbox(1)]), "63 7C")
    require("the S-box is a permutation of the 256 bytes", sorted(sbox(x) for x in range(256)) == list(range(256)))
    same("SubBytes of the column 19 3D E3 BE", hexes([sbox(x) for x in (0x19, 0x3D, 0xE3, 0xBE)]), "D4 27 11 AE")
    chain = [0x57]
    for _ in range(7):
        chain.append(xtime(chain[-1]))
    same("0x57 times 01, 02, 04, ..., 80", hexes(chain), "57 AE 47 8E 07 0E 1C 38")
    same("0x57 times 0x13 = 57 + AE + 07", hx(0x57 ^ chain[1] ^ chain[4]), "0xFE")
    same("0x57 times 0x13, field product", hx(mulmod(0x57, 0x13, P_AES)), "0xFE")
    same("XOR gates of xtime, AES field", constant_xor(2, P_AES), 3)
    same("XOR gates of times 0x03, AES field", constant_xor(3, P_AES), 11)
    for col, want in zip(MIX_IN, MIX_OUT):
        same(f"MixColumns of {hexes(col)}", hexes(mix_direct(col)), hexes(want))
    basis_ok = True
    for bit in range(32):
        col = [(1 << bit) >> (8 * k) & 0xFF for k in range(4)]
        basis_ok = basis_ok and mix_direct(col) == mix_shared(col)
    require("the shared-sum form equals equation (5.7) on all 32 unit columns", basis_ok)
    require("so on every column, since both are linear over GF(2)", basis_ok)
    direct = 4 * 3 + 4 * 4 * 8
    same("XOR gates per column, direct: 4 xtimes and 16 byte additions", direct, 140)
    shared = 3 * 8 + 4 * 8 + 4 * 3 + 4 * 2 * 8
    same("XOR gates per column, shared sum", shared, 132)
    same("XOR gates for the four columns of a round, shared sum", 4 * shared, 528)
    a0, a1, a2, a3 = MIX_IN[0]
    t = a0 ^ a1 ^ a2 ^ a3
    same("column sum t of D4 BF 5D 30", hx(t), "0x06")
    same("pair sum a0 + a1", hx(a0 ^ a1), "0x6B")
    same("xtime(a0 + a1)", hx(xtime(a0 ^ a1)), "0xD6")
    same("b0 = xtime(a0 + a1) + t + a0", hx(xtime(a0 ^ a1) ^ t ^ a0), "0x04")
    same("xtime(D4), xtime(BF) and their sum", f"{hx(xtime(a0))} {hx(xtime(a1))} {hx(xtime(a0) ^ xtime(a1))}",
         "0xB3 0x65 0xD6")


def check_gate_counts() -> None:
    section("S-box gate counts")
    xor_w, nand_w, nor_w, not_w, mux_w = Fraction(7, 4), 1, 1, Fraction(3, 4), Fraction(7, 4)
    merged = 94 * xor_w + 34 * nand_w + 6 * nor_w + 2 * not_w + 16 * mux_w
    same("Canright, merged S-box and inverse, NAND equivalents", dec(merged), "234")
    same("saving, per cent", dec(100 * Fraction(294 - 234, 294), 1), "20.4")
    same("Canright, S-box alone: 80 XOR + 34 NAND + 6 NOR", dec(80 * xor_w + 34 + 6), "180")
    same("Canright, inverse S-box alone: 81 XOR + 34 NAND + 6 NOR", dec(81 * xor_w + 34 + 6), "181.75")
    same("Canright, inverter at gate level: 56 XOR + 34 NAND + 6 NOR", dec(56 * xor_w + 34 + 6), "138")
    same("chapter 42, direct S-box gates: 394 XOR + 256 AND", 394 + 256, 650)
    same("chapter 42, composite S-box gates: 119 XOR + 80 AND", 119 + 80, 199)
    same("ratio of the two", dec(Fraction(650, 199), 2), "3.27")
    and_g, xor_g = mastrovito(P_AES)
    same("general GF(256) multiplier for 0x11B, chapter 41", f"{and_g} AND {xor_g} XOR", "64 AND 77 XOR")
    same("gates of a general GF(256) multiplier per xtime gate", dec(Fraction(and_g + xor_g, 3), 0), "47")


def main() -> None:
    check_raid_field()
    check_raid6()
    check_fec_field()
    check_fec_codes()
    check_fec_rates()
    check_aes()
    check_gate_counts()
    print("\nAll chapter 44 numbers reproduced.")


if __name__ == "__main__":
    main()
