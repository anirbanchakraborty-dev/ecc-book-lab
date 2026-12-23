"""Reproduce every number in chapter 53 of Error Correction Coding,
"Parallel CRC Architectures".

Run it from the repository root:

    python3 python/ch53_parallel_crc_architectures.py

It needs only the standard library and takes about two seconds. Each check
prints the value computed here beside the value the chapter states, and the
program stops with exit status 1 at the first pair that disagrees.

A polynomial over GF(2) is a whole number whose bit i is the coefficient of
x^i. A matrix is a list of its columns, each column such a number, so column j
of the register matrix for W clocks is x^(W+j) mod g and column j of the data
matrix is x^(r+j) mod g. A register of r bits shifts left, a data word of W bits
has its first bit on the wire in bit W - 1, and a reflected register or word is
the same bits read from the other end. The parallel engines below are checked
against zlib.crc32 and against the published check values of chapter 51.
"""

import sys
import zlib
from random import Random

CRC32, CRC32C = 0x104C11DB7, 0x11EDC6F41
USB5 = 0b100101
ONES = 0xFFFFFFFF
TEXT = b"123456789"
EIGHT = b"12345678"

# Name, width, poly without its top bit, init, reflected, xorout, check value.
CATALOG = [
    ("CRC-5/USB", 5, 0x05, 0x1F, True, 0x1F, 0x19),
    ("CRC-8/SMBUS", 8, 0x07, 0x00, False, 0x00, 0xF4),
    ("CRC-8/I-432-1", 8, 0x07, 0x00, False, 0x55, 0xA1),
    ("CRC-8/SAE-J1850", 8, 0x1D, 0xFF, False, 0xFF, 0x4B),
    ("CRC-8/AUTOSAR", 8, 0x2F, 0xFF, False, 0xFF, 0xDF),
    ("CRC-8/MAXIM-DOW", 8, 0x31, 0x00, True, 0x00, 0xA1),
    ("CRC-16/USB", 16, 0x8005, 0xFFFF, True, 0xFFFF, 0xB4C8),
    ("CRC-16/MODBUS", 16, 0x8005, 0xFFFF, True, 0x0000, 0x4B37),
    ("CRC-16/ARC", 16, 0x8005, 0x0000, True, 0x0000, 0xBB3D),
    ("CRC-16/IBM-SDLC", 16, 0x1021, 0xFFFF, True, 0xFFFF, 0x906E),
    ("CRC-16/XMODEM", 16, 0x1021, 0x0000, False, 0x0000, 0x31C3),
    ("CRC-16/IBM-3740", 16, 0x1021, 0xFFFF, False, 0x0000, 0x29B1),
    ("CRC-32", 32, 0x04C11DB7, ONES, True, ONES, 0xCBF43926),
    ("CRC-32C", 32, 0x1EDC6F41, ONES, True, ONES, 0xE3069283),
]
MODBUS = CATALOG[7]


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


def bits(v, n):
    return format(v, f"0{n}b")


def word_list(values, n):
    return joined(bits(v, n) for v in values)


# Polynomials over GF(2).


def degree(a):
    return a.bit_length() - 1


def weight(a):
    return bin(a).count("1")


def reflect(v, n):
    return int(bits(v, n)[::-1], 2)


def timesx(v, g):
    v <<= 1
    return v ^ g if v >> degree(g) else v


def mulmod(a, b, g):
    out = 0
    for i in range(degree(b), -1, -1):
        out = timesx(out, g)
        if b >> i & 1:
            out ^= a
    return out


def xpow(e, g):
    """x^e mod g for any whole e, with (g + 1)/x as the inverse of x."""
    base, out = (2 if e >= 0 else g >> 1), 1
    e = abs(e)
    while e:
        if e & 1:
            out = mulmod(out, base, g)
        base = mulmod(base, base, g)
        e >>= 1
    return out


# Matrices as lists of columns.


def columns(first, count, g):
    """The columns x^first, x^(first+1), ... mod g."""
    out = [xpow(first, g)]
    while len(out) < count:
        out.append(timesx(out[-1], g))
    return out


def apply(cols, v):
    out = 0
    for i, c in enumerate(cols):
        if v >> i & 1:
            out ^= c
    return out


def multiplier(p, g):
    """The matrix that multiplies the register by the polynomial p."""
    return [mulmod(p, 1 << j, g) for j in range(degree(g))]


def row_weights(cols, r):
    return [sum(c >> i & 1 for c in cols) for i in range(r)]


def ones(cols):
    return sum(weight(c) for c in cols)


def levels(leaves):
    """The least depth of a tree of two-input gates with this many inputs."""
    return (leaves - 1).bit_length()


def inverse(cols, r):
    """The inverse matrix by row reduction, or None when there is none."""
    rows = [sum((cols[j] >> i & 1) << j for j in range(r)) | 1 << (r + i) for i in range(r)]
    for c in range(r):
        p = next((k for k in range(c, r) if rows[k] >> c & 1), None)
        if p is None:
            return None
        rows[c], rows[p] = rows[p], rows[c]
        for k in range(r):
            if k != c and rows[k] >> c & 1:
                rows[k] ^= rows[c]
    return [sum((rows[i] >> (r + j) & 1) << i for i in range(r)) for j in range(r)]


def new_basis(width, g):
    """The matrix T whose columns are 1, x^W, x^2W, ... mod g."""
    return [xpow(width * j, g) for j in range(degree(g))]


# One clock of a parallel engine.


def merged(s, d, width, r):
    """The word with the register added to its first bits, and the register bits left over."""
    if width >= r:
        return d ^ s << (width - r), 0
    return d ^ s >> (r - width), s & (1 << (r - width)) - 1


def word_step(s, d, width, g):
    r = degree(g)
    e, low = merged(s, d, width, r)
    return apply(columns(r, width, g), e) ^ low << width


def bit_step(s, bit, g):
    return timesx(s, g) ^ (g ^ 1 << degree(g) if bit else 0)


def run_bits(s, message, g):
    """The register after each bit of a string of 0s and 1s."""
    trace = []
    for b in message:
        s = bit_step(s, int(b), g)
        trace.append(s)
    return trace


def run_words(s, words, width, g):
    trace = []
    for d in words:
        s = word_step(s, d, width, g)
        trace.append(s)
    return trace


def wire(chunk, reflected):
    """The bytes as one number whose highest bit is the first on the wire."""
    return int.from_bytes(bytes(reflect(b, 8) for b in chunk) if reflected else chunk, "big")


def engine(entry, data, width):
    """Any CRC of the catalog, a word at a time. An incomplete last word is
    filled with zero bytes behind the data, and x^(-8p) removes them."""
    _, r, poly, init, refl, xorout, _ = entry
    g, size, s = poly | 1 << r, width // 8, reflect(init, r) if refl else init
    m = columns(r, width, g)
    pad = -len(data) % size
    data = data + bytes(pad)
    for i in range(0, len(data), size):
        e, low = merged(s, wire(data[i:i + size], refl), width, r)
        s = apply(m, e) ^ low << width
    s = mulmod(s, xpow(-8 * pad, g), g)
    return (reflect(s, r) if refl else s) ^ xorout


def mirrored_engine(data, width):
    """CRC-32 in a right-shifting register, words loaded lowest byte first."""
    size = width // 8
    m = [reflect(c, 32) for c in reversed(columns(32, width, CRC32))]
    pad = -len(data) % size
    data, t = data + bytes(pad), ONES
    for i in range(0, len(data), size):
        t = apply(m, t ^ int.from_bytes(data[i:i + size], "little")) ^ t >> width
    return reflect(mulmod(reflect(t, 32), xpow(-8 * pad, CRC32), CRC32), 32) ^ ONES


def changed_basis_engine(data, width):
    """CRC-32 with the loop of the bit-serial register, in the basis T."""
    size, r, g = width // 8, 32, CRC32
    t_cols = new_basis(width, g)
    inv = inverse(t_cols, r)
    v_cols = [apply(inv, c) for c in columns(r, width, g)]
    pad = -len(data) % size
    data, t = data + bytes(pad), apply(inv, ONES)
    for i in range(0, len(data), size):
        t = timesx(t, g) ^ apply(v_cols, wire(data[i:i + size], True))
    return reflect(mulmod(apply(t_cols, t), xpow(-8 * pad, g), g), 32) ^ ONES


def wrong_engine(data, mistake):
    """CRC-32 at 64 bits per clock with one mistake in it."""
    m = [reflect(c, 32) for c in reversed(columns(32, 64, CRC32))]
    if mistake == "columns":
        m = m[::-1]
    t = ONES
    for i in range(0, len(data), 8):
        chunk = data[i:i + 8]
        if mistake == "bits":
            chunk = bytes(reflect(b, 8) for b in chunk)
        d = int.from_bytes(chunk, "big" if mistake == "bytes" else "little")
        t = apply(m, d ^ (t << 32 if mistake == "half" else t))
    return (reflect(t, 32) if mistake == "output" else t) ^ ONES


# Gate counts. A gate is a two-input XOR and wires cost nothing.


def update_columns(g, width):
    """The columns seen by the XOR trees: the merged word, then any register bits left over."""
    r = degree(g)
    return columns(r, width, g) + [1 << j for j in range(width, r)]


def register_columns(g, width):
    return columns(width, degree(g), g)


def separate_cost(g, width):
    """Gates with every row built alone, the largest row, and the depth."""
    r = degree(g)
    rows = row_weights(update_columns(g, width), r)
    both = row_weights(columns(r, width, g) + register_columns(g, width), r)
    return min(r, width) + sum(w - 1 for w in rows), max(rows), levels(max(both))


def shared_cost(g, width):
    """Gates and depth after the greedy pass: build the pair of signals that
    occurs in the most rows, count it as a new signal, stop when no pair occurs twice."""
    r = degree(g)
    cols = update_columns(g, width)
    late = [1 if width - r <= i < width else 0 for i in range(len(cols))]
    count = [[weight(cols[i] & cols[j]) for j in range(i)] for i in range(len(cols))]
    built = 0
    while True:
        best = [max(c, default=0) for c in count]
        top = max(best)
        if top < 2:
            break
        i, j = min((count[j].index(top), j) for j in range(len(cols)) if best[j] == top)
        both = cols[i] & cols[j]
        cols[i] ^= both
        cols[j] ^= both
        cols.append(both)
        late.append(max(late[i], late[j]) + 1)
        count.append([0] * (len(cols) - 1))
        built += 1
        for k in (i, j, len(cols) - 1):
            for q in range(len(cols)):
                if q != k:
                    count[max(k, q)][min(k, q)] = weight(cols[k] & cols[q])
    depth = max(levels(sum(1 << late[k] for k, c in enumerate(cols) if c >> i & 1)) for i in range(r))
    return min(r, width) + built + sum(w - 1 for w in row_weights(cols, r)), depth


def trim_cost(p, g):
    """Gates and depth of the multiplier by x^(-8p), every row built alone."""
    m = multiplier(xpow(-8 * p, g), g)
    return ones(m) - degree(g), levels(max(row_weights(m, degree(g))))


# Software tables for CRC-32.


def slicing_tables(count, poly=0xEDB88320):
    first = []
    for v in range(256):
        for _ in range(8):
            v = v >> 1 ^ (poly if v & 1 else 0)
        first.append(v)
    tables = [first]
    while len(tables) < count:
        tables.append([first[v & 255] ^ v >> 8 for v in tables[-1]])
    return tables


def slicing_steps(data, tables):
    """Slicing by len(tables) bytes, returning each word, its entries and the register."""
    n, t, steps = len(tables), ONES, []
    for i in range(0, len(data), n):
        e = int.from_bytes(data[i:i + n], "little") ^ t
        entries = [tables[n - 1 - k][e >> 8 * k & 255] for k in range(n)]
        t = 0
        for v in entries:
            t ^= v
        steps.append((e, entries, t))
    return steps


def sliced_crc(data, tables):
    n = len(tables)
    whole = len(data) - len(data) % n
    steps = slicing_steps(data[:whole], tables)
    t = steps[-1][2] if steps else ONES
    for byte in data[whole:]:
        t = tables[0][(t ^ byte) & 255] ^ t >> 8
    return t ^ ONES


def mirrored_mul(c, p, g=CRC32):
    """Multiply a reflected register by the polynomial p."""
    r = degree(g)
    return reflect(mulmod(reflect(c, r), p, g), r)


def hex8(v):
    return format(v, "08X")


# The checks.


def opening():
    section("The token of eleven bits, four bits per clock")
    trace = run_bits(0, "10100001000", USB5)
    same("one bit per clock, clocks", len(trace), 11)
    same("register after bits 1 to 6", word_list(trace[:6], 5), "00101 01010 10001 00111 01110 11100")
    same("register after bits 7 to 11", word_list(trace[6:], 5), "11101 11010 10001 00111 01110")
    same("register after each word", word_list(run_words(0, [0b0101, 0b0000, 0b1000], 4, USB5), 5), "10001 11101 01110")
    same("clock rate for 100 Gbit/s at 512 bits per clock, MHz", 100e9 / 512 / 1e6, "195.3125")


def matrices():
    section("The matrix of the token CRC at four bits per clock")
    same("x^4 to x^8 mod g", word_list(columns(4, 5, USB5), 5), "10000 00101 01010 10100 01101")
    same("ones in rows 0 to 4 of the update", joined(row_weights(update_columns(USB5, 4), 5)), "2 1 3 2 2")
    cost, _, depth = separate_cost(USB5, 4)
    same("gates, every row alone, and depth", joined([cost, depth]), "9 3")
    same("gates and depth with the shared pair", joined(shared_cost(USB5, 4)), "8 3")
    good = all(run_words(s, [d], 4, USB5)[-1] == run_bits(s, bits(d, 4), USB5)[-1] for s in range(32) for d in range(16))
    require("all 512 pairs of state and word agree with four single clocks", good)
    section("CRC-8/SMBUS, one byte per clock")
    m = columns(8, 8, 0x107)
    same("x^8 to x^11 mod g", word_list(m[:4], 8), "00000111 00001110 00011100 00111000")
    same("x^12 to x^15 mod g", word_list(m[4:], 8), "01110000 11100000 11000111 10001001")
    same("the byte 31", format(apply(m, 0x31), "02X"), "97")


def orders():
    section("Bit order")
    same("CRC-32 of 12345678", hex8(zlib.crc32(EIGHT)), "9AE0DAAF")
    same("64-bit engine, no mistake", hex8(wrong_engine(EIGHT, "")), "9AE0DAAF")
    for mistake, value in (("bytes", "00E6BF4F"), ("bits", "20BC386D"), ("columns", "CE223A0D"),
                           ("half", "DE86DADA"), ("output", "F55B0759")):
        same(f"64-bit engine, wrong {mistake}", hex8(wrong_engine(EIGHT, mistake)), value)
    same("CRC-32 of 87654321", hex8(zlib.crc32(EIGHT[::-1])), "00E6BF4F")


def engines():
    section("Every engine against the published values and zlib")
    for entry in CATALOG:
        digits = (entry[1] + 3) // 4
        found = {engine(entry, TEXT, w) for w in (8, 16, 32, 64, 128)}
        same(f"{entry[0]}, 8 to 128 bits per clock", joined(format(v, f"0{digits}X") for v in found),
             format(entry[6], f"0{digits}X"))
    rng = Random(53)
    messages = [bytes(rng.getrandbits(8) for _ in range(rng.getrandbits(6) + 1)) for _ in range(200)]
    same("random messages, seed 53", len(messages), 200)
    same("shortest and longest, bytes", joined([min(map(len, messages)), max(map(len, messages))]), "1 64")
    for width in (8, 32, 64, 256, 512):
        good = all(engine(CATALOG[12], m, width) == mirrored_engine(m, width) == zlib.crc32(m) for m in messages)
        require(f"both engines give zlib's CRC-32 on all of them, {width} bits", good)
    for width in (64, 512):
        good = all(changed_basis_engine(m, width) == zlib.crc32(m) for m in messages[:50])
        require(f"the engine in the new basis does on the first 50, {width} bits", good)


WIDTHS = (8, 16, 32, 64, 128, 256, 512)
SEPARATE = {8: "114 7 4", 16: "215 10 5", 32: "452 17 6", 64: "937 34 6", 128: "1995 69 7", 256: "3976 138 8",
            512: "7989 271 9"}
SHARED = {8: "71 5", 16: "125 6", 32: "254 6", 64: "452 7", 128: "839 9"}
LOOP = {8: 7, 16: 10, 32: 17, 64: 19, 128: 20, 256: 21, 512: 21}


def gates():
    section("XOR gates for CRC-32")
    for width in WIDTHS:
        same(f"{width} bits, gates alone, largest row, depth", joined(separate_cost(CRC32, width)), SEPARATE[width])
    for width, stated in SHARED.items():
        same(f"{width} bits, gates and depth after sharing", joined(shared_cost(CRC32, width)), stated)
    for width in WIDTHS:
        same(f"{width} bits, register bits in the largest row", max(row_weights(register_columns(CRC32, width), 32)),
             LOOP[width])
    same("average ones in a row at 512 bits", f"{ones(columns(32, 512, CRC32)) / 32:.1f}", "249.7")


def tables():
    section("Slicing")
    t = slicing_tables(16)
    same("the entry of index 01 in tables 0 to 3", joined(hex8(t[k][1]) for k in range(4)),
         "77073096 191B3141 01C26A37 B8BC6765")
    good = all(t[k][b] == reflect(mulmod(xpow(32 + 8 * k, CRC32), reflect(b, 8), CRC32), 32)
               for k in range(16) for b in range(256))
    require("entry b of table k is b times x^(32+8k)", good)
    stated = [("CBCCCDCE", "96929935 99770513 674F9842 0CB61B38", "641C1F5C"),
              ("5C2B2969", "462EB889 379C7D6F 7670FD69 62DD1DDF", "651F2550")]
    for number, (e, entries, reg) in enumerate(slicing_steps(EIGHT, t[:4])):
        same(f"word {number}, register plus word", hex8(e), stated[number][0])
        same(f"word {number}, the four entries", joined(map(hex8, entries)), stated[number][1])
        same(f"word {number}, register after it", hex8(reg), stated[number][2])
    same("inverted", hex8(sliced_crc(EIGHT, t[:4])), "9AE0DAAF")
    require("slicing by 4, 8 and 16 gives CBF43926", all(sliced_crc(TEXT, t[:n]) == 0xCBF43926 for n in (4, 8, 16)))
    same("bytes in 1, 4, 8 and 16 tables", joined(1024 * n for n in (1, 4, 8, 16)), "1024 4096 8192 16384")
    same("KiB in one table indexed by 16 bits", 2 ** 18 // 2 ** 10, 256)
    same("GiB in one table indexed by 32 bits", 2 ** 34 // 2 ** 30, 16)
    same("cycles per byte, 6.55 over 2.15", f"{6.55 / 2.15:.2f}", "3.05")


def pieces():
    section("Combining pieces")
    a, b = zlib.crc32(b"1234"), zlib.crc32(b"56789")
    same("CRC-32 of 1234 and of 56789", joined([hex8(a), hex8(b)]), "9BE3E0A3 131DA070")
    same("x^40 mod g", hex8(xpow(40, CRC32)), "D219C1DC")
    same("x^40 times the first", hex8(mirrored_mul(a, xpow(40, CRC32))), "D8E99956")
    same("the sum", hex8(mirrored_mul(a, xpow(40, CRC32)) ^ b), "CBF43926")
    g = 0x18005
    a, b = engine(MODBUS, b"1234", 8), engine(MODBUS, b"56789", 8)
    same("MODBUS of 1234 and of 56789", f"{a:04X} {b:04X}", "30BA 90C5")
    plain = mirrored_mul(a, xpow(40, g), g) ^ b
    fixed = mirrored_mul(a ^ 0xFFFF, xpow(40, g), g) ^ b
    same("without and with the constant", f"{plain:04X} {fixed:04X}", "4B13 4B37")
    change = mirrored_mul(0x03, xpow(40, CRC32))
    same("the change of 35 to 36 with four bytes behind it", hex8(change), "47A07AD0")
    same("CRC-32 of 123466789", hex8(zlib.crc32(b"123466789")), "8C5443F6")
    require("the two agree", change ^ 0xCBF43926 == zlib.crc32(b"123466789"))
    same("squarings for a piece of 2^20 bytes", degree(8 * 2 ** 20), 23)
    text = b"123456789ABCDEF0"
    m = columns(32, 32, CRC32)
    lanes = [0, 0]
    for i in range(4):
        d = wire(text[4 * i:4 * i + 4], True) ^ (ONES if i == 0 else 0)
        lanes[i % 2] = mulmod(lanes[i % 2], xpow(64, CRC32), CRC32) ^ apply(m, d)
    total = mulmod(lanes[0], xpow(32, CRC32), CRC32) ^ lanes[1]
    require("two interleaved engines give CRC-32 of 123456789ABCDEF0", reflect(total, 32) ^ ONES == zlib.crc32(text))


def partial():
    section("An incomplete last word")
    one_over = xpow(-1, USB5)
    same("one over x for the token generator", bits(one_over, 5), "10010")
    start = mulmod(0b11111, one_over, USB5)
    same("the start 11111 divided by x", bits(start, 5), "11101")
    same("zero in front, from 11101", word_list(run_words(start, [0b0101, 0, 0b1000], 4, USB5), 5), "10010 01000 11001")
    trace = run_words(0b11111, [0b1010, 0b0001, 0b0000], 4, USB5)
    same("zero behind, from 11111", word_list(trace, 5), "00001 10101 10111")
    same("one bit per clock from 11111", bits(run_bits(0b11111, "10100001000", USB5)[-1], 5), "11001")
    last = mulmod(trace[-1], one_over, USB5)
    same("the last one divided by x, then inverted", word_list([last, last ^ 31], 5), "11001 00110")
    raw = zlib.crc32(TEXT + bytes(3)) ^ ONES
    same("the register after 123456789 and three zero bytes", hex8(raw), "882AA7CB")
    same("times x^(-24)", hex8(mirrored_mul(raw, xpow(-24, CRC32))), "340BC6D9")
    same("inverted", hex8(mirrored_mul(raw, xpow(-24, CRC32)) ^ ONES), "CBF43926")
    for count, alone, stages in ((8, "7 2610", "3 825"), (16, "15 6327", "4 1309"), (32, "31 13848", "5 1784"),
                                 (64, "63 29099", "6 2245")):
        same(f"{8 * count} bits, one multiplier for each count, gates",
             joined([count - 1, sum(trim_cost(p, CRC32)[0] for p in range(1, count))]), alone)
        steps = [2 ** k for k in range(degree(count))]
        same(f"{8 * count} bits, stages in a row, gates",
             joined([len(steps), sum(trim_cost(p, CRC32)[0] for p in steps)]), stages)
    same("gates for x^-8, x^-16 and x^-32", joined(trim_cost(p, CRC32)[0] for p in (1, 2, 4)), "128 242 455")
    same("their depths", joined(trim_cost(p, CRC32)[1] for p in (1, 2, 4)), "4 4 5")


def basis_facts(width, g=CRC32):
    r = degree(g)
    t_cols = new_basis(width, g)
    inv = inverse(t_cols, r)
    loop = [apply(inv, apply(register_columns(g, width), c)) for c in t_cols]
    v_cols = [apply(inv, c) for c in columns(r, width, g)]
    return t_cols, inv, loop, v_cols


def pipelines():
    section("Pipelining")
    t, inv, loop, v = basis_facts(4, USB5)
    same("T for the token CRC, columns 0 to 4", word_list(t, 5), "00001 10000 01101 01110 11011")
    same("its inverse", word_list(inv, 5), "00001 01101 11011 11110 00010")
    same("the new data matrix, columns 0 to 3", word_list(v, 5), "11010 10011 11001 00100")
    same("the new loop, columns 0 to 4", word_list(loop, 5), "00010 00100 01000 10000 00101")
    reg, states = 0, []
    for d in (0b0101, 0, 0b1000):
        reg = timesx(reg, USB5) ^ apply(v, d)
        states.append(reg)
    same("the token words in the new register", word_list(states, 5), "00011 00110 01000")
    same("and back in the old basis", bits(apply(t, reg), 5), "01110")
    stated = {32: "5 5 2 5 5", 64: "5 6 2 6 5", 128: "5 7 2 7 5", 256: "5 8 2 8 5", 512: "5 9 2 9 5"}
    for width, value in stated.items():
        t, inv, loop, v = basis_facts(width)
        require(f"{width} bits, the loop is the bit-serial register", loop == columns(1, 32, CRC32))
        plain = levels(max(row_weights(register_columns(CRC32, width), 32)) + 1)
        data = levels(max(row_weights(columns(32, width, CRC32), 32)))
        new = levels(max(row_weights(loop, 32)) + 1)
        same(f"{width} bits, levels of loop, data, new loop, new data, output",
             joined([plain, data, new, levels(max(row_weights(v, 32))), levels(max(row_weights(t, 32)))]), value)
    t, inv, loop, v = basis_facts(512)
    same("512 bits, ones in the data matrix, before and after", joined([ones(columns(32, 512, CRC32)), ones(v)]),
         "7989 8296")
    same("512 bits, ones in the loop, before and after", joined([ones(register_columns(CRC32, 512)), ones(loop)]),
         "523 45")
    same("512 bits, ones in the output matrix", ones(t), 503)
    require("CRC-32C has the same property at every one of these widths",
            all(basis_facts(w, CRC32C)[2] == columns(1, 32, CRC32C) for w in stated))
    require("(x + 1)^2 has no such basis at two bits per clock", inverse(new_basis(2, 0b101), 2) is None)


def repeated_factor(g):
    """Whether some a(x) of degree 1 or more has a square that divides g(x)."""
    a, b = g, g >> 1 & 0x5555
    while b:
        while a and degree(a) >= degree(b):
            a ^= b << (degree(a) - degree(b))
        a, b = b, a
    return a != 1


def exercises():
    section("Small generators and the exercises")
    small = [g for r in range(2, 9) for g in range(1 << r | 1, 2 << r, 2)]
    plain = [g for g in small if not repeated_factor(g)]
    same("generators of degree 2 to 8, and those with no repeated factor", joined([len(small), len(plain)]), "254 169")
    good = all((inverse(new_basis(w, g), degree(g)) is not None) == (g in plain) for g in small for w in (2, 4, 8))
    require("the new basis exists exactly for those, at 2, 4 and 8 bits", good)
    same("the token in two clocks of eight bits", word_list(run_words(0, [0b00000101, 0b00001000], 8, USB5), 5),
         "10001 01110")
    same("x^5 to x^9 mod g for the token", word_list(columns(5, 5, USB5), 5), "00101 01010 10100 01101 11010")
    same("clock rate for 400 Gbit/s at 1024 bits per clock, MHz", 400e9 / 1024 / 1e6, "390.625")
    same("entry 96 of table 0", hex8(slicing_tables(1)[0][0x96]), "196C3671")
    same("MODBUS, x^40 times FFFF", f"{mirrored_mul(0xFFFF, xpow(40, 0x18005), 0x18005):04X}", "0024")


def main():
    opening()
    matrices()
    orders()
    engines()
    gates()
    tables()
    pieces()
    partial()
    pipelines()
    exercises()
    print("\nAll chapter 53 numbers reproduced.")


if __name__ == "__main__":
    main()
