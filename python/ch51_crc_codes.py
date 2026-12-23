"""Reproduce every number in chapter 51 of Error Correction Coding,
"CRC Codes".

Run it from the repository root:

    python3 python/ch51_crc_codes.py

It needs only the standard library and takes about ten seconds, nearly all of
it in the searches over words of weight four in frames thousands of bits long.
Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees.

A polynomial over GF(2) is a whole number whose bit i is the coefficient of
x^i, so CRC-32's generator is 0x104C11DB7 with its top bit written out. The
syndrome of a single error at position i is x^i mod g, and a pattern of errors
goes undetected exactly when the syndromes of its positions add to zero. Every
Hamming-distance breakpoint below is found from a table of those syndromes,
without trying any message.
"""

import sys
import zlib
from itertools import combinations
from math import comb


def same(label, computed, stated):
    computed, stated = str(computed), str(stated)
    print(f"  {label:<66} {computed:<16} {stated}")
    if computed != stated:
        print(f"MISMATCH in '{label}': computed {computed}, the chapter states {stated}")
        sys.exit(1)


def require(label, condition):
    print(f"  {label:<66} {'holds' if condition else 'FAILS'}")
    if not condition:
        print(f"MISMATCH: '{label}' does not hold")
        sys.exit(1)


def section(name):
    print(f"\n{name}")


def joined(values):
    return " ".join(str(v) for v in values)


# Polynomials over GF(2).


def degree(a):
    return a.bit_length() - 1


def weight(a):
    return bin(a).count("1")


def clmul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def polydiv(a, g):
    """Quotient and remainder of a divided by g."""
    q = 0
    while degree(a) >= degree(g):
        shift = degree(a) - degree(g)
        q |= 1 << shift
        a ^= g << shift
    return q, a


def polymod(a, g):
    return polydiv(a, g)[1]


def powmod(e, g):
    """x^e mod g, by repeated squaring."""
    out = 1
    for bit in bin(e)[2:]:
        out = polymod(clmul(out, out), g)
        if bit == "1":
            out = polymod(out << 1, g)
    return out


def prime_factors(n):
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    return out + ([n] if n > 1 else [])


def order(g, multiple):
    """The least e > 0 with x^e = 1 mod g, given a multiple of it."""
    if powmod(multiple, g) != 1:
        return None
    e = multiple
    for p in prime_factors(multiple):
        while e % p == 0 and powmod(e // p, g) == 1:
            e //= p
    return e


def primitive(g):
    """Order 2^r - 1 means the powers of x fill every nonzero remainder, which
    makes g primitive."""
    top = (1 << degree(g)) - 1
    return order(g, top) == top


def order_by_steps(g):
    s, e = polymod(2, g), 1
    while s != 1:
        s = polymod(s << 1, g)
        e += 1
    return e


def reflect(value, width):
    out = 0
    for i in range(width):
        if value >> i & 1:
            out |= 1 << (width - 1 - i)
    return out


def koopman(g):
    """Koopman's hex: the top coefficient written, the constant 1 left out."""
    return g >> 1


def syndromes(g, n):
    """x^0, x^1, ..., x^(n-1) mod g."""
    r, s, out = degree(g), 1, []
    for _ in range(n):
        out.append(s)
        s <<= 1
        if s >> r:
            s ^= g
    return out


# Hamming distance against length.


def shortest(g, w, limit):
    """The least codeword length holding a word of weight w, or of weight w - 2,
    w - 4 and so on, searched up to limit. None when there is none.

    A word of least span has errors at 0 and at c = length - 1, so its other
    w - 2 positions lie between them. They are split in two halves, and the
    sums of one half are looked up among the sums of the other."""
    s = syndromes(g, limit)
    half, rest = (w - 1) // 2, (w - 2) // 2
    if w == 2:
        return next((c + 1 for c in range(1, limit) if s[c] == 1), None)
    sums = [{0}] + [set() for _ in range(half)]
    lists = [[0]] + [[] for _ in range(half)]
    for c in range(1, limit):
        target = 1 ^ s[c]
        if not sums[half].isdisjoint(map(target.__xor__, lists[rest])):
            return c + 1
        for size in range(half, 0, -1):
            new = [s[c] ^ v for v in lists[size - 1]]
            sums[size].update(new)
            lists[size].extend(new)
    return None


def profile(g, limits, period=None):
    """The longest data words with distance at least 3, 4, 5 and so on. limits
    gives the search bound for weights 3, 4, 5 and so on. A word of weight two
    first fits when the length passes the period, the order of x."""
    r, best = degree(g), (period or order_by_steps(g)) + 1
    out = [best - 1 - r]
    for w, limit in enumerate(limits, start=3):
        first = shortest(g, w, min(limit, best))
        best = min(best, first) if first else best
        out.append(max(best - 1 - r, 0))
    return out


def full_profile(g):
    """The same list for a short generator, up to the weight of g itself."""
    return profile(g, [1 << 17] * (weight(g) - 3))


def weight_four_words(g, n):
    """The number of codewords of weight four and length n."""
    s, seen, total = syndromes(g, n), set(), 0
    for c in range(1, n):
        target = 1 ^ s[c]
        hits = len(seen.intersection(map(target.__xor__, s[1:c])))
        total += hits // 2 * (n - c)
        seen.add(s[c])
    return total


def weights(g, k):
    """The weight distribution of the 2^k codewords with k data bits."""
    out = {}
    for q in range(1 << k):
        w = weight(clmul(q, g))
        out[w] = out.get(w, 0) + 1
    return dict(sorted(out.items()))


def words_of_weight(g, n, w):
    """Codewords of weight w and length n, counted from the syndromes."""
    s, tally = syndromes(g, n), 0
    for positions in combinations(s, w):
        total = 0
        for v in positions:
            total ^= v
        tally += total == 0
    return tally


def escaping_bursts(g, b):
    """How many bursts of length b, starting at one fixed place, g divides."""
    if b == 1:
        return 0
    ends = 1 | 1 << (b - 1)
    return sum(polymod(ends | m << 1, g) == 0 for m in range(1 << (b - 2)))


# The CRC as standards state it.


class Crc:
    """width, poly, init, refin, refout and xorout, as the published lists give them."""

    def __init__(self, width, poly, init, refin, refout, xorout):
        self.width, self.poly, self.init = width, poly, init
        self.refin, self.refout, self.xorout = refin, refout, xorout
        self.g = 1 << width | poly

    def bits(self, data):
        for byte in data:
            for i in range(8):
                yield byte >> (i if self.refin else 7 - i) & 1

    def register(self, bits, start=None):
        """The dividing encoder with high-end entry, one bit a clock."""
        reg = self.init if start is None else start
        top, mask = self.width - 1, (1 << self.width) - 1
        for bit in bits:
            feedback = (reg >> top & 1) ^ bit
            reg = (reg << 1) & mask
            if feedback:
                reg ^= self.poly
        return reg

    def finish(self, reg):
        return (reflect(reg, self.width) if self.refout else reg) ^ self.xorout

    def of_bits(self, bits):
        return self.finish(self.register(bits))

    def __call__(self, data):
        return self.of_bits(self.bits(data))

    def check_bits(self, c):
        """The bits of the CRC c in the order they are sent."""
        places = range(self.width) if self.refout else range(self.width - 1, -1, -1)
        return [c >> i & 1 for i in places]

    def frame(self, data):
        return list(self.bits(data)) + self.check_bits(self(data))

    def residue(self, data=b"123456789"):
        """The register after a good frame, reflected when refout is true."""
        reg = self.register(self.frame(data))
        return reflect(reg, self.width) if self.refout else reg


ONES = 0xFFFFFFFF
CRC32 = Crc(32, 0x04C11DB7, ONES, True, True, ONES)
CRC32C = Crc(32, 0x1EDC6F41, ONES, True, True, ONES)
BZIP2 = Crc(32, 0x04C11DB7, ONES, False, False, ONES)
MPEG2 = Crc(32, 0x04C11DB7, ONES, False, False, 0)
USB5 = Crc(5, 0x05, 0x1F, True, True, 0x1F)
USB16 = Crc(16, 0x8005, 0xFFFF, True, True, 0xFFFF)
MODBUS = Crc(16, 0x8005, 0xFFFF, True, True, 0)
ARC = Crc(16, 0x8005, 0, True, True, 0)
X25 = Crc(16, 0x1021, 0xFFFF, True, True, 0xFFFF)
XMODEM = Crc(16, 0x1021, 0, False, False, 0)
IBM3740 = Crc(16, 0x1021, 0xFFFF, False, False, 0)
SMBUS = Crc(8, 0x07, 0, False, False, 0)
MAXIM = Crc(8, 0x31, 0, True, True, 0)
J1850 = Crc(8, 0x1D, 0xFF, False, False, 0xFF)
AUTOSAR = Crc(8, 0x2F, 0xFF, False, False, 0xFF)
I432 = Crc(8, 0x07, 0, False, False, 0x55)
TEXT = b"123456789"

K61 = 0xBA0DC66B << 1 | 1
MTU = 12112


def table_entry_step(reflected, value):
    """One right shift, adding the reflected polynomial when a 1 falls out."""
    return value >> 1 ^ (reflected if value & 1 else 0)


def table_entry(reflected, index):
    """Eight right shifts of the reflected register, starting from one byte."""
    for _ in range(8):
        index = table_entry_step(reflected, index)
    return index


def byte_steps(crc, data=TEXT):
    """(byte, index, table entry, register after) for a reflected 32-bit CRC."""
    rev, reg, rows = reflect(crc.poly, 32), ONES, []
    for byte in data:
        index = (reg ^ byte) & 0xFF
        entry = table_entry(rev, index)
        reg = reg >> 8 ^ entry
        rows.append((byte, index, entry, reg))
    return rows


def remainder(message, g):
    """The check bits of a message with no initial value and no final XOR."""
    return polymod(message << degree(g), g)


def word(bits):
    return "".join(str(b) for b in bits)


def undetected(distribution, n, p):
    """P_ud on a binary symmetric channel, from the weights of the codewords."""
    return sum(a * p**w * (1 - p) ** (n - w) for w, a in distribution.items() if w)


def lists(name, g, limits, period, stated):
    same(f"{name}: longest data words for HD 3, 4, 5, ...", joined(profile(g, limits, period)), stated)


def main():
    print("Chapter 51, CRC Codes")
    print(f"  {'':<66} {'computed':<16} chapter")

    section("A sixteen-bit frame")
    token = 0b10100001000
    frame = token << 5 | remainder(token, 0x25)
    same("check bits of 10100001000 from x^5 + x^2 + 1", f"{remainder(token, 0x25):05b}", "01110")
    require("the 16-bit frame is a multiple of the generator", polymod(frame, 0x25) == 0)
    same("order of x modulo x^5 + x^2 + 1", order_by_steps(0x25), "31")
    same("order of x modulo x^5 + x^3 + x + 1", order_by_steps(0x2B), "15")
    same("remainders of x^15 + 1 by the two generators", joined([polymod(1 << 15 | 1, 0x25), polymod(1 << 15 | 1, 0x2B)]), "30 0")
    usb, itu = weights(0x25, 11), weights(0x2B, 11)
    same("CRC-5-USB, 11 data bits: words of weight 2, 3 and 4", joined(usb.get(w, 0) for w in (2, 3, 4)), "0 19 60")
    same("CRC-5 0x0B, 11 data bits: words of weight 2, 3 and 4", joined(itu.get(w, 0) for w in (2, 3, 4)), "1 0 133")
    same("P_ud at bit error rate 0.001, CRC-5-USB", f"{undetected(usb, 16, 1e-3):.2e}", "1.88e-08")
    same("P_ud at bit error rate 0.001, CRC-5 0x0B", f"{undetected(itu, 16, 1e-3):.2e}", "9.86e-07")

    section("Bursts")
    for name, g in (("x^8 + x^2 + x + 1", 0x107), ("x^8 + x^4 + x^3 + x^2 + 1", 0x11D)):
        same(f"{name}: escaping bursts, lengths 1 to 8", joined(escaping_bursts(g, b) for b in range(1, 9)), "0 0 0 0 0 0 0 0")
        same(f"{name}: escaping bursts, lengths 9 to 14", joined(escaping_bursts(g, b) for b in range(9, 15)), "1 1 2 4 8 16")
    same("bursts of length 9 and 10 with a fixed start", joined([1 << 7, 1 << 8]), "128 256")
    same("one burst of 33 bits in so many escapes a 32-bit CRC", 1 << 31, "2147483648")
    same("one longer burst in so many", 1 << 32, "4294967296")

    section("Primitive, or x + 1 times primitive")
    require("x^32 + x^26 + ... + x + 1 (CRC-32) is primitive", primitive(CRC32.g))
    quotient, rest = polydiv(CRC32C.g, 3)
    same("CRC-32C's generator over x + 1: quotient and remainder", f"{quotient:X} {rest}", "F5B4253F 0")
    require("that quotient is primitive of degree 31", primitive(quotient) and degree(quotient) == 31)
    same("order of x modulo CRC-32's generator", order(CRC32.g, 2**32 - 1), "4294967295")
    same("order of x modulo CRC-32C's generator", order(CRC32C.g, 2**31 - 1), "2147483647")
    for name, g in (("0x07", 0x107), ("0x2F", 0x12F), ("0x31", 0x131), ("0x8005", 0x18005), ("0x1021", 0x11021), ("0x0B, degree 5,", 0x2B)):
        q, rest = polydiv(g, 3)
        require(f"{name} is x + 1 times a primitive polynomial", rest == 0 and primitive(q))
    require("0x1D and 0x05, of degrees 8 and 5, are primitive", primitive(0x11D) and primitive(0x25))
    same("0x1D, 64 data bits: words of weight 2, 3 and 4", joined(words_of_weight(0x11D, 72, w) for w in (2, 3, 4)), "0 274 3997")
    same("0x07, 64 data bits: words of weight 2, 3 and 4", joined(words_of_weight(0x107, 72, w) for w in (2, 3, 4)), "0 0 8224")
    same("0x2F, 64 data bits: words of weight 2, 3 and 4", joined(words_of_weight(0x12F, 72, w) for w in (2, 3, 4)), "0 0 8210")
    same("patterns of three and of four errors in 72 bits", joined([comb(72, 3), comb(72, 4)]), "59640 1028790")
    same("0x1D: one pattern of four errors in so many", f"{comb(72, 4) / 3997:.0f}", "257")
    same("0x07: one pattern of four errors in so many", f"{comb(72, 4) / 8224:.0f}", "125")

    section("Koopman's notation")
    for name, crc, stated in (("CRC-32", CRC32, "82608EDB EDB88320"), ("CRC-32C", CRC32C, "8F6E37A0 82F63B78")):
        same(f"{name}: Koopman's hex and the reflected hex", f"{koopman(crc.g):08X} {reflect(crc.poly, 32):08X}", stated)
    for name, crc, stated in (("0x2F", AUTOSAR, "97 F4"), ("0x07", SMBUS, "83 E0"), ("0x1D", J1850, "8E B8"), ("0x31", MAXIM, "98 8C")):
        same(f"{name}: Koopman's hex and the reflected hex", f"{koopman(crc.g):02X} {reflect(crc.poly, 8):02X}", stated)
    for name, crc, stated in (("0x8005", ARC, "C002 A001"), ("0x1021", XMODEM, "8810 8408")):
        same(f"{name}: Koopman's hex and the reflected hex", f"{koopman(crc.g):04X} {reflect(crc.poly, 16):04X}", stated)
    same("0x05 of width 5: Koopman's hex and the reflected hex", f"{koopman(0x25):02X} {reflect(5, 5):02X}", "12 14")

    section("Hamming distance against length")
    lists("CRC-32", CRC32.g, [100000, 4000, 400, 300, 200], 2**32 - 1, "4294967263 91607 2974 268 171 91")
    lists("CRC-32C", CRC32C.g, [1000, 6000, 400, 300, 240], 2**31 - 1, "2147483615 2147483615 5243 5243 177 177")
    lists("0xBA0DC66B", K61, [1000, 17000, 400, 300, 200], None, "114663 114663 16360 16360 152 152")
    for name, g, stated in (
        ("CRC-5-USB", 0x25, "26"),
        ("CRC-5 0x0B", 0x2B, "10 10"),
        ("CRC-8 0x07", 0x107, "119 119"),
        ("CRC-8 0x1D", 0x11D, "247 13 6"),
        ("CRC-8 0x2F", 0x12F, "119 119 3 3"),
        ("CRC-8 0x31", 0x131, "119 119"),
        ("CRC-8 0xD5", 0x1D5, "85 85 2 2"),
        ("CRC-16 0x8005", 0x18005, "32751 32751"),
        ("CRC-16 0x1021", 0x11021, "32751 32751"),
    ):
        same(f"{name}: longest data words for HD 3, 4, 5, ...", joined(full_profile(g)), stated)
    same("order of x modulo the generator 0xBA0DC66B", order_by_steps(K61), "114695")
    s = syndromes(0x12F, 12)
    same("x^8, x^9, x^10 and x^11 modulo 0x12F", " ".join(f"{v:08b}" for v in s[8:]), "00101111 01011110 10111100 01010111")
    found = [p for p in combinations(range(1, 12), 3) if s[p[0]] ^ s[p[1]] ^ s[p[2]] == 1]
    same("the only word of weight four and length 12 with an error at 0", "; ".join(joined(p) for p in found), "3 9 11")
    for name, crc, stated in (("CRC-32", CRC32, "223059"), ("CRC-32C", CRC32C, "312496")):
        same(f"{name}: words of weight four with {MTU} data bits", weight_four_words(crc.g, MTU + 32), stated)
    four = comb(MTU + 32, 4)
    same("patterns of four errors in that frame", f"{four:.3e}", "9.058e+14")
    same("one in so many escapes CRC-32, and CRC-32C", f"{four / 223059:.2e} {four / 312496:.2e}", "4.06e+09 2.90e+09")
    same("undetected four-bit errors at bit error rate 1e-6, CRC-32", f"{223059 * 1e-24:.2e}", "2.23e-19")

    section("Bit order, initial value and final XOR")
    bits = [int(c) for c in "10100001000"]
    tail = USB5.check_bits(USB5.of_bits(bits))
    same("CRC-5-USB of 10100001000: register, then the bits sent", f"{USB5.register(bits):05b} {word(tail)}", "11001 00110")
    same("the register after the whole frame", f"{USB5.register(bits + tail):05b}", "01100")
    lead, tail = b"\0" + TEXT, [0] * 8
    same("0x07 with no init or XOR: check value, zero byte in front", f"{SMBUS(TEXT):02X} {SMBUS(lead):02X}", "F4 F4")
    same("0x07: register after the frame, and after a zero byte behind", f"{SMBUS.register(SMBUS.frame(TEXT)):02X} {SMBUS.register(SMBUS.frame(TEXT) + tail):02X}", "00 00")
    same("CRC-16/MODBUS: check value, and with a zero byte in front", f"{MODBUS(TEXT):04X} {MODBUS(lead):04X}", "4B37 BC4D")
    same("CRC-16/MODBUS: register after the frame, and a zero byte behind", f"{MODBUS.register(MODBUS.frame(TEXT)):04X} {MODBUS.register(MODBUS.frame(TEXT) + tail):04X}", "0000 0000")
    same("CRC-32: check value, and with a zero byte in front", f"{CRC32(TEXT):08X} {CRC32(lead):08X}", "CBF43926 CE7745FE")
    same("CRC-32: register after the frame, and a zero byte behind", f"{CRC32.register(CRC32.frame(TEXT)):08X} {CRC32.register(CRC32.frame(TEXT) + tail):08X}", "C704DD7B 4710BB9C")
    same("x^32 times thirty-two ones, modulo CRC-32's generator", f"{polymod(ONES << 32, CRC32.g):08X}", "C704DD7B")
    plain = Crc(32, 0x04C11DB7, 0, True, True, ONES)
    flipped = bytes(b ^ 0xFF for b in TEXT[:4]) + TEXT[4:]
    same("CRC-32 with init 0 of the text with four bytes inverted", f"{plain(flipped):08X}", "CBF43926")
    fewest = [next(d for d in range(1, 300) if polymod(clmul(c.init, powmod(d, c.g) ^ 1), c.g) == 0) for c in (J1850, AUTOSAR, USB5)]
    same("fewest zeros in front that escape: 0x1D, 0x2F, CRC-5-USB", joined(fewest), "255 127 31")

    section("CRC-32 and CRC-32C")
    require("CRC-32 of 123456789 is the catalogue value", CRC32(TEXT) == zlib.crc32(TEXT) == 0xCBF43926)
    value, steps = 0xCE, []
    for _ in range(8):
        value = table_entry_step(0xEDB88320, value)
        steps.append(f"{value:08X}")
    same("table entry CE of CRC-32, shifts 1 to 4", " ".join(steps[:4]), "00000067 EDB88313 9B64C2A9 A00AE274")
    same("table entry CE of CRC-32, shifts 5 to 8", " ".join(steps[4:]), "5005713A 2802B89D F9B9DF6E 7CDCEFB7")
    stated = {
        "CRC-32": ["CE 7C231048", "7A B0ACBB32", "01 77B79C2D", "19 641C1F5C", "69 340AC5E3", "D5 F68D2C9E", "A9 AFFC9660", "58 651F2550", "69 340BC6D9"],
        "CRC-32C": ["CE 6F0A661C", "2E 8CAA3B9F", "AC EF84D04D", "79 09C50B11", "24 E72EDCCA", "FC BECA8E79", "4E EDBD6815", "2D 9F787F65", "5C 1CF96D7C"],
    }
    for name, crc in (("CRC-32", CRC32), ("CRC-32C", CRC32C)):
        for (byte, index, _, reg), want in zip(byte_steps(crc), stated[name]):
            same(f"{name} after byte {byte:02X}: table index and register", f"{index:02X} {reg:08X}", want)
    same("check values of CRC-32 and CRC-32C", f"{CRC32(TEXT):08X} {CRC32C(TEXT):08X}", "CBF43926 E3069283")
    same("residues of CRC-32 and CRC-32C, reflected", f"{CRC32.residue():08X} {CRC32C.residue():08X}", "DEBB20E3 B798B438")
    same("CRC-32C of thirty-two zero bytes", f"{CRC32C(bytes(32)):08X}", "8A9136AA")
    same("0x04C11DB7 unreflected: with the final XOR, and without", f"{BZIP2(TEXT):08X} {MPEG2(TEXT):08X}", "FC891918 0376E6E7")

    section("Short CRCs")
    for name, crc, value in (
        ("CRC-5/USB", USB5, "19"),
        ("CRC-8/SMBUS", SMBUS, "F4"),
        ("CRC-8/I-432-1", I432, "A1"),
        ("CRC-8/SAE-J1850", J1850, "4B"),
        ("CRC-8/AUTOSAR", AUTOSAR, "DF"),
        ("CRC-8/MAXIM-DOW", MAXIM, "A1"),
        ("CRC-16/USB", USB16, "B4C8"),
        ("CRC-16/MODBUS", MODBUS, "4B37"),
        ("CRC-16/ARC", ARC, "BB3D"),
        ("CRC-16/IBM-SDLC", X25, "906E"),
        ("CRC-16/XMODEM", XMODEM, "31C3"),
        ("CRC-16/IBM-3740", IBM3740, "29B1"),
    ):
        same(f"{name}: check value", f"{crc(TEXT):0{(crc.width + 3) // 4}X}", value)
    same("residues of CRC-5/USB, CRC-16/USB and CRC-16/IBM-SDLC", f"{USB5.residue():02X} {USB16.residue():04X} {X25.residue():04X}", "06 B001 F0B8")

    section("Worked examples and exercises")
    a, rest1 = polydiv(0x1D5, 3)
    b, rest2 = polydiv(a, 7)
    same("0x1D5 over x + 1, then over x^2 + x + 1", f"{b:06b} {rest1} {rest2}", "111101 0 0")
    require("x^5 + x^4 + x^3 + x^2 + 1 is primitive", primitive(b))
    same("order of x modulo 0x1D5", order_by_steps(0x1D5), "93")
    same("order of x modulo (x + 1)^2 (x^14 + x^5 + x^3 + x + 1)", order_by_steps(0x14087), "32766")
    same("0x9B in Koopman's hex: the usual hex, and the lengths", f"{(0x9B << 1 | 1) & 0xFF:02X} {joined(full_profile(0x9B << 1 | 1))}", "37 118 118 4 4")
    same("CRC-8/SMBUS of the one byte 31", f"{SMBUS(b'1'):02X}", "97")
    same("CRC-8/I-432-1: register after a good frame", f"{I432.residue():02X}", "AC")
    same("shortest frame with an undetected four-bit error, CRC-32", shortest(CRC32.g, 4, 4000), "3007")
    same("words of weight four, 2974 and 2975 data bits", joined(weight_four_words(CRC32.g, n + 32) for n in (2974, 2975)), "0 1")

    print("\nAll chapter 51 numbers reproduced.")


if __name__ == "__main__":
    main()
