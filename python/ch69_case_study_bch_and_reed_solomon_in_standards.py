"""Reproduce the numbers in chapter 69 of Error Correction Coding,
"Case Study: BCH and Reed-Solomon in Standards".

    python3 python/ch69_case_study_bch_and_reed_solomon_in_standards.py

It needs only the Python standard library, 3.10 or later. The generators of the standards
are built from their fields and first exponents and compared with the coefficients or test
words that a standard, a task force slide or an open-source reader prints. One decoder for
errors and erasures corrects a word of each family. The bursts are counted by moving a
burst over every starting position of one period of the interleaver. The program prints
each number beside the one the chapter states and stops at the first that disagrees.
"""

import math
import sys


def jn(v) -> str:
    if isinstance(v, str):
        return v
    if isinstance(v, (list, tuple)):
        return " ".join(str(x) for x in v) if v else "none"
    return str(v)


def same(label: str, computed, stated) -> None:
    c, s = jn(computed), jn(stated)
    print(f"  {label:<66} {c:<16} {s}")
    if c != s:
        print(f"MISMATCH in '{label}': computed {c}, the chapter states {s}")
        sys.exit(1)


def require(label: str, condition: bool) -> None:
    print(f"  {label:<66} {'holds' if condition else 'FAILS'}")
    if not condition:
        print(f"MISMATCH: '{label}' does not hold")
        sys.exit(1)


def section(title: str) -> None:
    print(f"\n{title}")


# ------------------------------------------------------------------ fields and codes

class Field:
    """GF(2^m) with powers taken of beta = alpha^step, alpha a root of the modulus."""

    def __init__(self, m: int, modulus: int, step: int = 1):
        self.q = 1 << m
        n = self.q - 1
        alpha = [1]
        for _ in range(n - 1):
            x = alpha[-1] << 1
            alpha.append(x ^ modulus if x >= self.q else x)
        self.alpha = alpha
        self.exp = [alpha[(i * step) % n] for i in range(n)]
        self.log = [0] * self.q
        for i, x in enumerate(self.exp):
            self.log[x] = i
        self.n = n
        self.primitive = len(set(alpha)) == n and len(set(self.exp)) == n

    def mul(self, a: int, b: int) -> int:
        return 0 if a == 0 or b == 0 else self.exp[(self.log[a] + self.log[b]) % self.n]

    def power(self, i: int) -> int:
        return self.exp[i % self.n]

    def value(self, p: list, i: int) -> int:
        """Value of p, lowest coefficient first, at beta^i."""
        out = 0
        for k, c in enumerate(p):
            if c:
                out ^= self.exp[(self.log[c] + i * k) % self.n]
        return out

    def times(self, p: list, q: list) -> list:
        out = [0] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                out[i + j] ^= self.mul(a, b)
        return out


def generator(f: Field, b: int, r: int) -> list:
    """Product of x - beta^j for j = b, ..., b + r - 1, lowest coefficient first."""
    g = [1]
    for j in range(b, b + r):
        g = f.times(g, [f.power(j), 1])
    return g


def encode(f: Field, g: list, message: list) -> list:
    """Message followed by the check symbols, in the order of transmission."""
    r = len(g) - 1
    reg = [0] * r                    # reg[0] is the highest coefficient of the remainder
    top = g[::-1][1:]
    for s in message:
        fb = s ^ reg[0]
        reg = [x ^ f.mul(fb, c) for x, c in zip(reg[1:] + [0], top)]
    return list(message) + reg


def syndromes(f: Field, word: list, b: int, r: int) -> list:
    return [f.value(word[::-1], j) for j in range(b, b + r)]


def decode(f: Field, word: list, b: int, r: int, erased=()):
    """Correct errors and erasures, or return None. Positions count from the first symbol sent."""
    n = len(word)
    s = syndromes(f, word, b, r)
    if not any(s):
        return list(word)
    gamma = [1]
    for i in erased:
        gamma = f.times(gamma, [1, f.power(n - 1 - i)])
    tau = f.times(s, gamma)[:r][len(erased):]
    lam, prev, length, gap, last = [1], [1], 0, 1, 1
    for k in range(len(tau)):
        d = 0
        for i in range(min(length, len(lam) - 1) + 1):
            d ^= f.mul(lam[i], tau[k - i])
        if d == 0:
            gap += 1
            continue
        factor = f.power(f.log[d] - f.log[last])
        new = lam + [0] * max(0, len(prev) + gap - len(lam))
        for i, c in enumerate(prev):
            new[i + gap] ^= f.mul(factor, c)
        if 2 * length <= k:
            prev, last, length, gap = lam, d, k + 1 - length, 1
        else:
            gap += 1
        lam = new
    if 2 * length > len(tau):
        return None
    psi = f.times(lam, gamma)
    while psi[-1] == 0:
        psi.pop()
    omega = f.times(s, psi)[:r]
    slope = [c if k % 2 else 0 for k, c in enumerate(psi)][1:]
    out, found = list(word), 0
    for i in range(n):
        e = n - 1 - i
        if f.value(psi, -e) == 0:
            found += 1
            y = f.mul(f.value(omega, -e), f.power(-f.log[f.value(slope, -e)]))
            out[i] ^= f.mul(y, f.power(e * (1 - b)))
    if found != len(psi) - 1 or any(syndromes(f, out, b, r)):
        return None
    return out


def stream(count: int, size: int, seed: int) -> list:
    """Test symbols from the congruential generator x -> 75 x + 74 modulo 65537."""
    out, x = [], seed
    for _ in range(count):
        x = (75 * x + 74) % 65537
        out.append(x % size)
    return out


def spoil(word: list, places: list, size: int, seed: int) -> list:
    """Change the symbol at every listed place."""
    out = list(word)
    for i, v in zip(places, stream(len(places), size - 1, seed)):
        out[i] ^= v + 1
    return out


BYTE = Field(8, 0x11D)          # compact disc, DVD, QR, G.709 and G.975
SPACE = Field(8, 0x187, 11)     # CCSDS, powers of alpha^11
ETHER = Field(10, 0x409)        # Ethernet


# ------------------------------------------------------------------ compact disc

def offsets() -> list:
    """Frame that carries byte j of an outer word, counted from frame 0."""
    return [4 * j + (1 - j % 2) for j in range(28)]


def most(places: list, run: int) -> int:
    return max(sum(s <= x < s + run for x in places) for s in range(-run, places[-1] + 1))


def disc() -> None:
    section("The compact disc")
    require("0x11d is primitive", BYTE.primitive)
    off = offsets()
    same("frames of the first eight bytes of an outer word", off[:8], [1, 4, 9, 12, 17, 20, 25, 28])
    same("frame of the last byte", off[-1], 108)
    same("bytes lost with frames 4 to 19", [j for j, x in enumerate(off) if 4 <= x <= 19], [1, 2, 3, 4])
    same("bytes lost with frames 4 to 20", [j for j, x in enumerate(off) if 4 <= x <= 20], [1, 2, 3, 4, 5])
    direct = [most(off, b) for b in range(1, 21)]
    same("longest run of lost frames that hits at most 1, 2, 3, 4 bytes",
         [max(b for b in range(1, 21) if direct[b - 1] <= v) for v in (1, 2, 3, 4)], [3, 8, 11, 16])
    inner = [4 * j for j in range(28)]
    flagged = [most(inner, b + 1) for b in range(1, 21)]
    same("the same when inner words are declared",
         [max(b for b in range(1, 21) if flagged[b - 1] <= v) for v in (1, 2, 3, 4)], [3, 7, 11, 15])
    same("bytes in 15 frames", 15 * 32, 480)
    same("milliseconds of 15 frames at 7350 frames a second", f"{15 / 7.35:.2f}", "2.04")
    same("millimetres at 1.2 and 1.4 metres a second",
         [f"{15 / 7.35 * v:.2f}" for v in (1.2, 1.4)], ["2.45", "2.86"])

    section("Dividing the work between the two decoders")
    balls = [sum(math.comb(32, i) * 255 ** i for i in range(t + 1)) for t in range(3)]
    same("syndromes accepted when the inner decoder corrects 0, 1, 2 bytes", balls, [1, 8161, 32260561])
    same("as a share of 256^4", [f"{x / 256 ** 4:.2e}" for x in balls], ["2.33e-10", "1.90e-06", "7.51e-03"])
    same("chance that one of four random words is accepted",
         [f"{1 - (1 - x / 256 ** 4) ** 4:.2e}" for x in balls[1:]], ["7.60e-06", "2.97e-02"])
    same("damaged inner words allowed with 0, 1, 2 undeclared ones", [4 * (4 - e) for e in range(3)], [16, 12, 8])
    same("lost frames allowed", [4 * (4 - e) - 1 for e in range(3)], [15, 11, 7])

    g = generator(BYTE, 0, 4)
    same("exponents of the generator of both codes", [BYTE.log[c] for c in g], [6, 78, 249, 75, 0])
    word = encode(BYTE, g, stream(24, 256, 1))
    require("28 bytes with bytes 1 to 4 erased are recovered",
            decode(BYTE, spoil(word, [1, 2, 3, 4], 256, 2), 0, 4, [1, 2, 3, 4]) == word)
    require("two erasures and one error are recovered",
            decode(BYTE, spoil(word, [1, 2, 20], 256, 3), 0, 4, [1, 2]) == word)
    same("rate of the pair", f"{24 / 32:.4f}", "0.7500")


# ------------------------------------------------------------------ DVD

def flagged_rows(start: int, length: int) -> int:
    count, at, end = 0, start, start + length
    while at < end:
        stop = min(end, (at // 182 + 1) * 182)
        count += stop - at > 5
        at = stop
    return count


def dvd() -> None:
    section("The DVD block")
    same("bytes of data, of the block", [172 * 192, 182 * 208], [33024, 37856])
    same("rate", f"{172 * 192 / (182 * 208):.4f}", "0.8724")
    same("burst always corrected, in bytes", 15 * 182 + 2 * 5 + 1, 2741)
    same("most rows declared, 2741 bytes, 182 starts", max(flagged_rows(s, 2741) for s in range(182)), 16)
    same("most rows declared, 2742 bytes, 182 starts", max(flagged_rows(s, 2742) for s in range(182)), 17)
    same("bytes with errors only", 8 * 182, 1456)
    same("channel bits in the row of 182 bytes, sync codes included", 2 * (32 + 1456), 2976)
    same("millimetres of track", f"{2741 / 182 * 2976 * 133.3e-6:.2f}", "5.97")
    share = sum(math.comb(182, i) * 255 ** i for i in range(6)) / 256 ** 10
    same("share of random rows that the inner decoder accepts", f"{share:.2e}", "1.40e-03")
    g = generator(BYTE, 0, 16)
    word = encode(BYTE, g, stream(192, 256, 4))
    places = list(range(100, 116))
    require("a column with 16 erased rows is recovered",
            decode(BYTE, spoil(word, places, 256, 5), 0, 16, places) == word)


# ------------------------------------------------------------------ QR

def qr() -> None:
    section("QR symbols")
    data = [32, 65, 205, 69, 41, 220, 46, 128, 236]
    checks = [42, 159, 74, 221, 244, 169, 239, 150, 138, 70, 237, 85, 224, 96, 74, 219, 61]
    word = encode(BYTE, generator(BYTE, 0, 17), data)
    same("check bytes for the nine data bytes", word[9:], checks)
    second = [67, 70, 22, 38, 54, 70, 86, 102, 118, 134, 150, 166, 182, 198, 214]
    same("check bytes for the block of 15 data bytes", encode(BYTE, generator(BYTE, 0, 18), second)[15:],
         [175, 80, 155, 64, 178, 45, 214, 233, 65, 209, 12, 155, 117, 31, 140, 214, 27, 187])
    require("first exponent 1 gives other check bytes", encode(BYTE, generator(BYTE, 1, 17), data) != word)
    places = [0, 3, 4, 9, 10, 17, 21, 25]
    require("eight wrong codewords of 26 are corrected",
            decode(BYTE, spoil(word, places, 256, 6), 0, 17) == word)
    same("codewords, correctable, per cent", [26, 8, f"{800 / 26:.1f}"], [26, 8, "30.8"])
    same("version 5-Q, codewords in all and correctable", [2 * 33 + 2 * 34, 4 * 9], [134, 36])


# ------------------------------------------------------------------ interleaved rows

def worst(depth: int, m: int, bits: int) -> int:
    """Most symbols of one codeword that a burst of the given bits touches, over all starts."""
    top = 0
    for start in range(depth * m):
        count = [0] * depth
        for s in range(start // m, (start + bits - 1) // m + 1):
            count[s % depth] += 1
        top = max(top, max(count))
    return top


def rows() -> None:
    section("Interleaved rows")
    for name, depth, t, m, limit in (("G.709, 16 sub-rows", 16, 8, 8, 1017), ("CCSDS, E = 16, I = 1", 1, 16, 8, 121),
                                     ("CCSDS, E = 16, I = 5", 5, 16, 8, 633), ("RS(528,514)", 1, 7, 10, 61),
                                     ("RS(544,514)", 1, 15, 10, 141), ("RS(544,514), two words", 2, 15, 10, 291)):
        same(f"{name}: burst always corrected, in bits", (depth * t - 1) * m + 1, limit)
        same(f"{name}: symbols of a word touched, there and one bit on",
             [worst(depth, m, limit), worst(depth, m, limit + 1)], [t, t + 1])
    count = [0] * 16
    for s in range(1024 // 8 + 1):
        count[s % 16] += 1
    same("G.709: bytes per sub-row for 1024 bits begun inside a byte", max(count), 9)


# ------------------------------------------------------------------ CCSDS

CCSDS16 = [0, 249, 59, 66, 4, 43, 126, 251, 97, 30, 3, 213, 50, 66, 170, 5, 24]
CCSDS8 = [0, 30, 230, 49, 235, 129, 81, 76, 173]
T = ["10001101", "11101111", "11101100", "10000110", "11111010", "10011001", "10101111", "01111011"]


def dual(u: int) -> int:
    """Eight transmitted bits, z0 first, of the element u."""
    out = 0
    for k in range(8):
        if u >> k & 1:
            out ^= int(T[7 - k], 2)
    return out


def trace(f: Field, x: int) -> int:
    total = 0
    for _ in range(8):
        total ^= x
        x = f.mul(x, x)
    return total


def space() -> None:
    section("CCSDS")
    f = SPACE
    require("0x187 is primitive, and alpha^11 too", f.primitive)
    alog = {x: i for i, x in enumerate(f.alpha)}
    g16, g8 = generator(f, 112, 32), generator(f, 120, 16)
    require("E = 16: all 33 coefficients agree with the printed ones",
            [alog[c] for c in g16] == CCSDS16 + CCSDS16[15::-1])
    require("E = 8: all 17 coefficients agree with the printed ones",
            [alog[c] for c in g8] == CCSDS8 + CCSDS8[7::-1])
    table = [dual(u) for u in range(256)]
    same("different bytes in the table of the dual basis", len(set(table)), 256)
    require("bit z_i of u is the trace of u alpha^(117 i)",
            all((table[u] >> (7 - i) & 1) == trace(f, f.mul(u, f.alpha[117 * i % 255]))
                for u in range(256) for i in range(8)))
    word = encode(f, g16, stream(223, 256, 7))
    sent = [table[u] for u in word]
    zero = sum(s == 0 for s in syndromes(f, sent, 112, 32))
    require("a word sent in the dual basis fails the check when read as it stands", zero < 32)
    back = {z: u for u, z in enumerate(table)}
    places = [15 * i + 3 for i in range(16)]
    got = [back[z] for z in spoil(sent, places, 256, 8)]
    require("16 wrong bytes are corrected after the change back", decode(f, got, 112, 32) == word)
    same("bits in a codeblock of depth 5", 5 * 255 * 8, 10200)
    same("rate", f"{223 / 255:.4f}", "0.8745")


# ------------------------------------------------------------------ optical transport

def tail(n: int, t: int, p: float, weighted: bool = False) -> float:
    """Sum of C(n,i) p^i (1-p)^(n-i) for i > t, each term times i/n when weighted."""
    i = t + 1
    term = 1.0
    for k in range(1, i + 1):
        term *= (n - i + k) / k * p
    term *= math.exp((n - i) * math.log1p(-p))
    total = 0.0
    while i <= n:
        total += term * (i / n if weighted else 1.0)
        term *= (n - i) / (i + 1) * p / (1 - p)
        i += 1
    return total


def optical() -> None:
    section("The optical transport row")
    same("bytes in a row, check bytes in a row", [16 * 255, 16 * 16], [4080, 256])
    f, g = BYTE, generator(BYTE, 0, 16)
    data = stream(16 * 239, 256, 9)
    words = [encode(f, g, data[x::16]) for x in range(16)]
    row = [words[i % 16][i // 16] for i in range(4080)]
    require("the data bytes keep their places in the row", row[:3824] == data)
    bad = spoil(row, list(range(1001, 1129)), 256, 10)
    require("a row with 128 wrong bytes in a run is corrected",
            all(decode(f, bad[x::16], 0, 16) == words[x] for x in range(16)))
    out = []
    for p in (1e-4, 1e-5, 1e-6):
        symbol = -math.expm1(8 * math.log1p(-p))
        out.append(f"{-math.expm1(math.log1p(-tail(255, 8, symbol, True)) / 8):.1e}")
    same("bit error rate after decoding at 1e-4, 1e-5, 1e-6", out, ["5.4e-15","6.3e-24", "6.4e-33"])
    same("rate", f"{239 / 255:.4f}", "0.9373")


# ------------------------------------------------------------------ Ethernet

def ethernet() -> None:
    section("Ethernet")
    f = ETHER
    require("0x409 is primitive", f.primitive)
    g = generator(f, 0, 14)
    same("RS(528,514): g_0 to g_6", g[:7], [432, 290, 945, 265, 592, 391, 614])
    same("RS(528,514): g_7 to g_13", g[7:14], [900, 925, 656, 32, 701, 6, 904])
    checks = encode(f, g, list(range(1023, 509, -1)))[514:]
    same("check symbols of the example message, first seven", checks[:7], [451, 952, 674, 140, 539, 287, 460])
    same("check symbols of the example message, last seven", checks[7:], [438, 559, 883, 542, 885, 930, 191])
    word = encode(f, generator(f, 0, 30), stream(514, 1024, 11))
    places = [36 * i + 5 for i in range(15)]
    require("RS(544,514): 15 wrong symbols are corrected",
            decode(f, spoil(word, places, 1024, 12), 0, 30) == word)
    same("symbols dropped from length 1023", [1023 - 528, 1023 - 544], [495, 479])
    same("bits in the words", [5280, 5440], [528 * 10, 544 * 10])
    same("rates", [f"{514 / 528:.4f}", f"{514 / 544:.4f}"], ["0.9735", "0.9449"])


# ------------------------------------------------------------------ DVB-S2

NORMAL = [[0, 2, 3, 5, 16], [0, 1, 4, 5, 6, 8, 16], [0, 2, 3, 4, 5, 7, 8, 9, 10, 11, 16],
          [0, 2, 4, 6, 9, 11, 12, 14, 16], [0, 1, 2, 3, 5, 8, 9, 10, 11, 12, 16],
          [0, 2, 4, 5, 7, 8, 9, 10, 12, 13, 14, 15, 16], [0, 2, 5, 6, 8, 9, 10, 11, 13, 15, 16],
          [0, 1, 2, 5, 6, 8, 9, 12, 13, 14, 16], [0, 5, 7, 9, 10, 11, 16],
          [0, 1, 2, 5, 7, 8, 10, 12, 13, 14, 16], [0, 2, 3, 5, 9, 11, 12, 13, 16],
          [0, 1, 5, 6, 7, 9, 11, 12, 16]]
SHORT = [[0, 1, 3, 5, 14], [0, 6, 8, 11, 14], [0, 1, 2, 6, 9, 10, 14], [0, 4, 7, 8, 10, 12, 14],
         [0, 2, 4, 6, 8, 9, 11, 13, 14], [0, 3, 7, 8, 9, 13, 14], [0, 2, 5, 6, 7, 10, 11, 13, 14],
         [0, 5, 8, 9, 10, 11, 14], [0, 1, 2, 3, 9, 10, 14], [0, 3, 6, 9, 11, 12, 14], [0, 4, 11, 12, 14],
         [0, 1, 2, 3, 5, 6, 7, 8, 10, 13, 14]]


def satellite() -> None:
    section("DVB-S2")
    kept = None
    for name, m, table in (("normal", 16, NORMAL), ("short", 14, SHORT)):
        f = Field(m, sum(1 << e for e in table[0]))
        require(f"{name} frame: g_1 is primitive", f.primitive)
        ok = True
        for i, exps in enumerate(table, 1):
            v = 0
            for e in exps:
                v ^= f.power((2 * i - 1) * e)
            ok = ok and v == 0
        require(f"{name} frame: g_i has the zero alpha^(2i-1), i = 1 to 12", ok)
        kept = f
    same("check bits, normal frame, t = 8, 10, 12", [16 * t for t in (8, 10, 12)], [128, 160, 192])
    same("from the table: 58320 - 58192 and 16200 - 16008", [58320 - 58192, 16200 - 16008], [128, 192])
    same("check bits, short frame, t = 12, and 3240 - 3072", [14 * 12, 3240 - 3072], [168, 168])
    same("positions dropped, (3240,3072) and (58320,58192)", [16383 - 3240, 65535 - 58320], [13143, 7215])
    g = [1]
    for exps in SHORT:
        g = kept.times(g, [int(e in exps) for e in range(15)])
    same("degree of the generator of the short frame", len(g) - 1, 168)
    word = encode(kept, g, stream(3072, 2, 13))
    bad = list(word)
    for i in range(12):
        bad[270 * i + 7] ^= 1
    require("(3240,3072): 12 wrong bits are corrected", decode(kept, bad, 1, 24) == word)
    same("rates of (3240,3072) and (58320,58192)", [f"{3072 / 3240:.4f}", f"{58192 / 58320:.4f}"], ["0.9481", "0.9978"])


# ------------------------------------------------------------------ failure probability

CODES = (("CD inner (32,28), t = 2", 32, 2, ["3.99e-03", "4.85e-06"]),
         ("DVD inner (182,172), t = 5", 182, 5, ["1.05e-02", "3.99e-08"]),
         ("DVD outer (208,192), t = 8", 208, 8, ["2.84e-04", "1.41e-12"]),
         ("QR version 1-H (26,9), t = 8", 26, 8, ["2.68e-12", "3.08e-21"]),
         ("CCSDS (255,223), t = 16", 255, 16, ["1.40e-09", "1.06e-25"]),
         ("G.709 (255,239), t = 8", 255, 8, ["1.21e-03", "8.73e-12"]),
         ("Ethernet (528,514), t = 7", 528, 7, ["1.63e-01", "8.96e-08"]),
         ("Ethernet (544,514), t = 15", 544, 15, ["1.61e-04", "1.37e-18"]))


def chances() -> None:
    section("Chance of more errors than t at symbol error rates 0.01 and 0.001")
    for name, n, t, stated in CODES:
        same(name, [f"{tail(n, t, p):.2e}" for p in (1e-2, 1e-3)], stated)
    same("DVB-S2 (3240,3072), t = 12, at bit error rate 1e-3 and 1e-4",
         [f"{tail(3240, 12, p):.2e}" for p in (1e-3, 1e-4)], ["3.48e-05", "5.04e-17"])


def main() -> None:
    disc()
    dvd()
    qr()
    rows()
    space()
    optical()
    ethernet()
    satellite()
    chances()
    print("\nAll chapter 69 numbers reproduced.")


if __name__ == "__main__":
    main()
