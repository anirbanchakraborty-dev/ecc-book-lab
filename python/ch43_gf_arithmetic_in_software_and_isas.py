"""Recompute every number in chapter 43 of Error Correction Coding, GF Arithmetic in Software and ISAs.

    python3 python/ch43_gf_arithmetic_in_software_and_isas.py

The chapter multiplies bytes of GF(256) through log and antilog tables and through split 4-bit tables
looked up by a byte shuffle, encodes and repairs a small RAID-6 stripe, multiplies without carries as
the PCLMULQDQ, PMULL and Zbc instructions do, reduces a carry-less product by folding and by Barrett's
method, multiplies in the GF(2^128) of GCM with and without bit reflection, and builds the 8x8 bit
matrices that the GFNI instructions GF2P8AFFINEQB and GF2P8AFFINEINVQB take as a 64-bit word. Every
number the chapter states is recomputed here from the definitions and printed beside the value the
chapter gives, and the script stops with a non-zero exit status at the first disagreement. A field
element is held as an integer whose bit k is the coefficient of x^k. The RAID field is reduced by
x^8 + x^4 + x^3 + x^2 + 1 (0x11D), the AES field by x^8 + x^4 + x^3 + x + 1 (0x11B), and GF(2^128) by
x^128 + x^7 + x^2 + x + 1. The instructions are modelled from their published semantics only, so
nothing here depends on a particular processor. Every exhaustive check runs over all elements or all
pairs of elements, so nothing here is sampled.

Python 3.10 or later, standard library only.
"""

import sys

P_RAID = 0x11D                 # x^8 + x^4 + x^3 + x^2 + 1, generator 0x02
P_AES = 0x11B                  # x^8 + x^4 + x^3 + x + 1, generator 0x03
G128 = (1 << 128) | 0x87       # x^128 + x^7 + x^2 + x + 1, the GCM polynomial

# The PCLMULQDQ test vectors of Gueron and Kounavis, Intel white paper 323640.
XMM1 = 0x7b5b54657374566563746f725d53475d
XMM2 = 0x48692853686179295b477565726f6e5d
# The GCM test vector of the same paper, written in GCM's reflected bit order.
GCM_A = 0x952b2a56a5604ac0b32b6656a05b40b6
GCM_B = 0xdfa6bf4ded81db03ffcaff95f830f061

DATA = [0x53, 0xCA, 0x8E, 0x35]   # the four data bytes of the RAID-6 stripe
BUFFER = [0x53, 0xCA, 0x8E, 0x35, 0xB7, 0x5E, 0xA0, 0xF3, 0x9C, 0x4B, 0x00, 0x01, 0x02, 0x80, 0xFF, 0x7F]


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


def qw(v: int) -> str:
    return f"0x{v:016X}"


def h128(v: int) -> str:
    return f"{v:032x}"


def h64(v: int) -> str:
    return f"{v:016x}"


def row(values: list) -> str:
    return " ".join(f"{v:02X}" for v in values)


# Polynomials over GF(2) as integers: bit k is the coefficient of x^k ------------------------------------

def deg(a: int) -> int:
    return a.bit_length() - 1


def clmul(a: int, b: int) -> int:
    """The carry-less product: the shifted copies of a selected by the bits of b, added by XOR."""
    r, i = 0, 0
    while b >> i:
        if (b >> i) & 1:
            r ^= a << i
        i += 1
    return r


def polydivmod(a: int, p: int) -> tuple:
    q, d = 0, deg(p)
    while a and deg(a) >= d:
        s = deg(a) - d
        q |= 1 << s
        a ^= p << s
    return q, a


def polymod(a: int, p: int) -> int:
    return polydivmod(a, p)[1]


def mulmod(a: int, b: int, p: int) -> int:
    return polymod(clmul(a, b), p)


def rev(v: int, n: int) -> int:
    """Reverse the order of the n low bits of v."""
    r = 0
    for i in range(n):
        if (v >> i) & 1:
            r |= 1 << (n - 1 - i)
    return r


def order(a: int, p: int) -> int:
    x, k = a, 1
    while x != 1:
        x, k = mulmod(x, a, p), k + 1
    return k


def log_tables(p: int, g: int) -> tuple:
    """The antilog table holds g^k for k = 0..254, and the log table the exponent of each nonzero byte."""
    exp_, log_ = [0] * 255, [None] * 256
    x = 1
    for k in range(255):
        exp_[k], log_[x] = x, k
        x = mulmod(x, g, p)
    return exp_, log_


def inverse(a: int, p: int) -> int:
    """The inverse by Fermat's theorem, a^254, with the convention that 0 maps to 0."""
    r, base, e = 1, a, 254
    while e:
        if e & 1:
            r = mulmod(r, base, p)
        base, e = mulmod(base, base, p), e >> 1
    return r if a else 0


# Instructions, from their published semantics -------------------------------------------------------------

def pshufb(table: list, index: list) -> list:
    """x86 PSHUFB on one 128-bit lane: an index byte with bit 7 set gives 0, otherwise bits 3..0 pick."""
    return [0 if i & 0x80 else table[i & 0x0F] for i in index]


def tbl(table: list, index: list) -> list:
    """Arm TBL with a one-register table: an index of 16 or more gives 0."""
    return [table[i] if i < 16 else 0 for i in index]


def psraw4(buf: list) -> list:
    """x86 PSRAW by 4 on the 16-bit words of a byte buffer, little-endian, returned as bytes again."""
    out = []
    for k in range(0, len(buf), 2):
        w = buf[k] | (buf[k + 1] << 8)
        s = w - 0x10000 if w & 0x8000 else w
        r = (s >> 4) & 0xFFFF
        out += [r & 0xFF, r >> 8]
    return out


def pclmulqdq(src1: int, src2: int, imm8: int) -> int:
    """Bit 0 of imm8 picks the quadword of src1 and bit 4 that of src2; the 128-bit product is returned."""
    m = (1 << 64) - 1
    a = (src1 >> 64) & m if imm8 & 0x01 else src1 & m
    b = (src2 >> 64) & m if imm8 & 0x10 else src2 & m
    return clmul(a, b)


def zbc_clmul(a: int, b: int, xlen: int) -> int:
    return clmul(a, b) & ((1 << xlen) - 1)


def zbc_clmulh(a: int, b: int, xlen: int) -> int:
    """The RISC-V bitmanip pseudocode: for i in 1..xlen-1, if bit i of rs2 is set, out ^= rs1 >> (xlen - i)."""
    out = 0
    for i in range(1, xlen):
        if (b >> i) & 1:
            out ^= a >> (xlen - i)
    return out


def zbc_clmulr(a: int, b: int, xlen: int) -> int:
    """The RISC-V bitmanip pseudocode: for i in 0..xlen-1, if bit i of rs2 is set, out ^= rs1 >> (xlen-i-1)."""
    out = 0
    for i in range(xlen):
        if (b >> i) & 1:
            out ^= a >> (xlen - i - 1)
    return out


def affine(x: int, q: int, b: int) -> int:
    """GF2P8AFFINEQB on one byte: bit i is the parity of (byte 7 - i of q) AND x, XOR bit i of b."""
    r = 0
    for i in range(8):
        rowbyte = (q >> (8 * (7 - i))) & 0xFF
        r |= (bin(rowbyte & x).count("1") & 1) << i
    return r ^ b


def qword_from_columns(cols: list) -> int:
    """Pack the 8x8 matrix whose column j is the byte cols[j] into the word GF2P8AFFINEQB reads, row i
    of the matrix in byte 7 - i."""
    rows = [0] * 8
    for j, c in enumerate(cols):
        for i in range(8):
            if (c >> i) & 1:
                rows[i] |= 1 << j
    q = 0
    for i in range(8):
        q |= rows[i] << (8 * (7 - i))
    return q


def columns_of(f) -> list:
    """The columns of the matrix of a GF(2)-linear map on bytes are the images of 0x01, 0x02, ..., 0x80."""
    return [f(1 << j) for j in range(8)]


def ghash_mul(x: int, y: int) -> int:
    """Algorithm 1 of NIST SP 800-38D: bits are numbered from the left, and R = 11100001 || 0^120."""
    r_, z, v = 0xE1 << 120, 0, y
    for i in range(128):
        if (x >> (127 - i)) & 1:
            z ^= v
        v = (v >> 1) ^ r_ if v & 1 else v >> 1
    return z


def fold_count(n: int, d: int) -> int:
    """Folds that bring a product of degree 2n - 2 below n, for x^n + r(x) with deg r = d."""
    top, k = 2 * n - 2, 0
    while top >= n:
        top, k = max(n - 1, top - n + d), k + 1
    return k


# Log and antilog tables -----------------------------------------------------------------------------------

def check_log_tables() -> None:
    section("Log and antilog tables in the RAID field 0x11D, generator 0x02")
    exp_, log_ = log_tables(P_RAID, 2)
    same("order of 0x02 in the RAID field", order(2, P_RAID), 255)
    same("log of 0x53", log_[0x53], 206)
    same("log of 0xCA", log_[0xCA], 73)
    same("log 0x53 + log 0xCA", log_[0x53] + log_[0xCA], 279)
    same("279 reduced modulo 255", 279 % 255, 24)
    same("antilog of 24", hx(exp_[24]), "0x8F")
    same("0x53 x 0xCA by shift and add", hx(mulmod(0x53, 0xCA, P_RAID)), "0x8F")
    same("log of 0x8E", log_[0x8E], 254)
    same("log of 0x35", log_[0x35], 39)
    same("log 0x8E + log 0x35", log_[0x8E] + log_[0x35], 293)
    same("0x8E x 0x35 through the logs", hx(exp_[293 % 255]), "0x94")
    same("0x8E x 0x35 by shift and add", hx(mulmod(0x8E, 0x35, P_RAID)), "0x94")
    same("293 reduced modulo 255", 293 % 255, 38)
    same("antilog of 38", hx(exp_[38]), "0x94")
    same("log of 0x94", log_[0x94], 38)
    same("log 0x94 - log 0x35 + 255", log_[0x94] - log_[0x35] + 255, 254)
    same("0x94 / 0x35", hx(exp_[(log_[0x94] - log_[0x35] + 255) % 255]), "0x8E")
    same("log 0x8F - log 0xCA + 255", log_[0x8F] - log_[0xCA] + 255, 206)
    same("0x8F / 0xCA", hx(exp_[206]), "0x53")
    same("255 - log 0x53", 255 - log_[0x53], 49)
    same("inverse of 0x53 in the RAID field", hx(exp_[49]), "0x8C")
    same("inverse of 0x53 by Fermat", hx(inverse(0x53, P_RAID)), "0x8C")
    same("log of 0xB7", log_[0xB7], 158)
    same("log of 0x5E", log_[0x5E], 70)
    same("log 0xB7 + log 0x5E", log_[0xB7] + log_[0x5E], 228)
    same("0xB7 x 0x5E", hx(mulmod(0xB7, 0x5E, P_RAID)), "0x3D")
    same("antilog of 158 + 70", hx(exp_[158 + 70]), "0x3D")

    exp2 = [exp_[k % 255] for k in range(510)]
    same("largest sum of two logs", 2 * max(v for v in log_ if v is not None), 508)
    same("entries in the doubled antilog table", len(exp2), 510)
    same("doubled antilog table at 279", hx(exp2[279]), "0x8F")
    same("bytes in the log table", len(log_), 256)
    same("bytes in the log and doubled antilog tables", len(log_) + len(exp2), 766)
    same("bytes in the full product table", 256 * 256, 65536)

    def by_logs(a: int, b: int) -> int:
        return 0 if a == 0 or b == 0 else exp2[log_[a] + log_[b]]

    require("log-table product equals shift and add, all 65,536 pairs",
            all(by_logs(a, b) == mulmod(a, b, P_RAID) for a in range(256) for b in range(256)))

    sentinel = 510
    logz = [sentinel] + [log_[a] for a in range(1, 256)]
    expz = exp2 + [0] * 511
    same("entries in the antilog table with zero sentinel", len(expz), 1021)
    require("sentinel tables multiply with no zero test, all pairs",
            all(expz[logz[a] + logz[b]] == mulmod(a, b, P_RAID) for a in range(256) for b in range(256)))

    section("The AES field 0x11B, where 0x02 is not a generator")
    same("order of 0x02 in the AES field", order(2, P_AES), 51)
    same("order of 0x03 in the AES field", order(3, P_AES), 255)
    e3, l3 = log_tables(P_AES, 3)
    same("log base 0x03 of 0x53", l3[0x53], 48)
    same("log base 0x03 of 0xCA", l3[0xCA], 207)
    same("sum of the two logs", l3[0x53] + l3[0xCA], 255)
    same("0x53 x 0xCA in the AES field", hx(mulmod(0x53, 0xCA, P_AES)), "0x01")
    same("0x57 x 0x83 in the AES field", hx(mulmod(0x57, 0x83, P_AES)), "0xC1")


# Split tables and byte shuffles ---------------------------------------------------------------------------

def split_tables(c: int, p: int) -> tuple:
    lo = [mulmod(c, i, p) for i in range(16)]
    hi = [mulmod(c, i << 4, p) for i in range(16)]
    return lo, hi


def check_split_tables() -> None:
    section("Split tables: a constant times a byte from two 16-entry tables")
    lo, hi = split_tables(0x53, P_RAID)
    same("low table for 0x53", row(lo), "00 53 A6 F5 51 02 F7 A4 A2 F1 04 57 F3 A0 55 06")
    same("high table for 0x53", row(hi), "00 59 B2 EB 79 20 CB 92 F2 AB 40 19 8B D2 39 60")
    same("0xCA as its high and low nibble parts", f"{hx(0xCA & 0xF0)} {hx(0xCA & 0x0F)}", "0xC0 0x0A")
    same("0x53 x 0x0A", hx(mulmod(0x53, 0x0A, P_RAID)), "0x04")
    same("0x53 x 0xC0", hx(mulmod(0x53, 0xC0, P_RAID)), "0x8B")
    same("low table at 0xA", hx(lo[0xA]), "0x04")
    same("high table at 0xC", hx(hi[0xC]), "0x8B")
    same("0x04 XOR 0x8B", hx(lo[0xA] ^ hi[0xC]), "0x8F")
    require("split tables equal shift and add, every constant and byte",
            all(split_tables(c, P_RAID)[0][v & 15] ^ split_tables(c, P_RAID)[1][v >> 4] == mulmod(c, v, P_RAID)
                for c in range(256) for v in range(256)))
    same("bytes in one 256-entry table for a constant", 256, 256)
    same("bytes in the two split tables", len(lo) + len(hi), 32)
    same("bytes in the eight 16-entry tables for w = 16", 4 * 2 * 16, 128)
    same("bytes in a full constant table for w = 16", (1 << 16) * 2, 131072)
    lo2, hi2 = split_tables(0x02, P_RAID)
    same("low table for 0x02 at 0xC", hx(lo2[0xC]), "0x18")
    same("0x02 x 0x90 before reduction", f"0x{clmul(0x02, 0x90):03X}", "0x120")
    same("0x120 + 0x11D", hx(0x120 ^ P_RAID), "0x3D")
    same("high table for 0x02 at 0x9", hx(hi2[0x9]), "0x3D")
    same("0x02 x 0x9C", hx(lo2[0xC] ^ hi2[0x9]), "0x25")
    same("0x9C doubled before reduction", f"0x{0x9C << 1:03X}", "0x138")
    same("0x138 + 0x11D", hx((0x9C << 1) ^ P_RAID), "0x25")

    section("Byte shuffles over a 16-byte buffer")
    same("PSHUFB with index 0x8A", pshufb(lo, [0x8A])[0], 0)
    same("PSHUFB with index 0x0A", hx(pshufb(lo, [0x0A])[0]), "0x04")
    same("TBL with index 0x1A", tbl(lo, [0x1A])[0], 0)
    same("PSRAW by 4 of the word 0xCA53", f"0x{psraw4([0x53, 0xCA])[0] | psraw4([0x53, 0xCA])[1] << 8:04X}",
         "0xFCA5")
    same("PSRAW by 4 of the word 0x8E35", f"0x{psraw4([0x35, 0x8E])[0] | psraw4([0x35, 0x8E])[1] << 8:04X}",
         "0xF8E3")
    w = psraw4([0x53, 0xCA])
    same("low byte of the shifted word 0xFCA5", hx(w[0]), "0xA5")
    same("high byte of the shifted word 0xFCA5", hx(w[1]), "0xFC")
    same("low nibble of 0xA5, the high nibble of 0x53", w[0] & 0x0F, 0x53 >> 4)
    same("low nibble of 0xFC, the high nibble of 0xCA", w[1] & 0x0F, 0xCA >> 4)
    w2 = psraw4([0x35, 0x8E])
    same("0xF8E3 bytes AND 0x0F", f"{hx(w2[0] & 0x0F)} {hx(w2[1] & 0x0F)}", "0x03 0x08")
    shifted = psraw4(BUFFER)
    high_nibbles = [s & 0x0F for s in shifted]
    low_nibbles = [b & 0x0F for b in BUFFER]
    require("PSRAW then AND 0x0F gives every high nibble", high_nibbles == [b >> 4 for b in BUFFER])
    product = [a ^ b for a, b in zip(pshufb(lo, low_nibbles), pshufb(hi, high_nibbles))]
    require("two PSHUFB and a PXOR multiply all 16 bytes by 0x53",
            product == [mulmod(0x53, b, P_RAID) for b in BUFFER])
    require("TBL gives the same 16 products",
            [a ^ b for a, b in zip(tbl(lo, low_nibbles), tbl(hi, [b >> 4 for b in BUFFER]))] == product)
    same("0x53 times the bytes 53 CA 8E 35", row(product[:4]), "D5 8F A7 E9")

    section("Multiplying four packed bytes by 0x02 with a mask")
    v = DATA[0] | DATA[1] << 8 | DATA[2] << 16 | DATA[3] << 24
    m32 = 0xFFFFFFFF
    top = v & 0x80808080
    mask = ((top << 1) - (top >> 7)) & m32
    vv = ((v << 1) & 0xFEFEFEFE) ^ (mask & 0x1D1D1D1D)
    same("the word holding 53 CA 8E 35", f"0x{v:08X}", "0x358ECA53")
    same("v AND 0x80808080", f"0x{top:08X}", "0x00808000")
    same("t << 1", f"0x{top << 1:08X}", "0x01010000")
    same("t >> 7", f"0x{top >> 7:08X}", "0x00010100")
    same("MASK(v)", f"0x{mask:08X}", "0x00FFFF00")
    same("MASK(v) AND 0x1D1D1D1D", f"0x{mask & 0x1D1D1D1D:08X}", "0x001D1D00")
    same("(v << 1) AND 0xFEFEFEFE", f"0x{(v << 1) & 0xFEFEFEFE:08X}", "0x6A1C94A6")
    same("0x02 times the four bytes", f"0x{vv:08X}", "0x6A0189A6")
    require("the mask method equals shift and add, all 2^16 byte pairs",
            all((((((a | b << 8) << 1) & 0xFEFE) ^ ((((((a | b << 8) & 0x8080) << 1) - (((a | b << 8) & 0x8080) >> 7))
                                                     & 0xFFFF) & 0x1D1D)) == (mulmod(2, a, P_RAID) | mulmod(2, b, P_RAID) << 8))
                for a in range(256) for b in range(256)))


# RAID-6 --------------------------------------------------------------------------------------------------

def check_raid6() -> None:
    section("RAID-6 over four data bytes 53 CA 8E 35")
    exp_, log_ = log_tables(P_RAID, 2)
    p = 0
    for d in DATA:
        p ^= d
    terms = [mulmod(exp_[i], d, P_RAID) for i, d in enumerate(DATA)]
    q = 0
    for t in terms:
        q ^= t
    horner = 0
    for d in reversed(DATA):
        horner = mulmod(horner, 2, P_RAID) ^ d
    same("P", hx(p), "0x22")
    same("the terms g^i D_i", row(terms), "53 89 02 B5")
    same("Q", hx(q), "0x6D")
    same("Q by Horner's rule", hx(horner), "0x6D")

    x, y = 1, 3
    gyx = exp_[(y - x) % 255]
    den = inverse(gyx ^ 1, P_RAID)
    a_ = mulmod(gyx, den, P_RAID)
    b_ = mulmod(exp_[(-x) % 255], den, P_RAID)
    pxy = DATA[0] ^ DATA[2]
    qxy = mulmod(exp_[0], DATA[0], P_RAID) ^ mulmod(exp_[2], DATA[2], P_RAID)
    dx = mulmod(a_, p ^ pxy, P_RAID) ^ mulmod(b_, q ^ qxy, P_RAID)
    dy = (p ^ pxy) ^ dx
    same("g^(y - x) for disks 1 and 3", hx(gyx), "0x04")
    same("g^(y - x) + 1", hx(gyx ^ 1), "0x05")
    same("its inverse", hx(den), "0xA7")
    same("g^(-x)", hx(exp_[(-x) % 255]), "0x8E")
    same("A", hx(a_), "0xA6")
    same("B", hx(b_), "0xDD")
    same("P_xy from the surviving disks", hx(pxy), "0xDD")
    same("Q_xy from the surviving disks", hx(qxy), "0x51")
    same("P + P_xy", hx(p ^ pxy), "0xFF")
    same("Q + Q_xy", hx(q ^ qxy), "0x3C")
    same("A (P + P_xy)", hx(mulmod(a_, p ^ pxy, P_RAID)), "0xCC")
    same("B (Q + Q_xy)", hx(mulmod(b_, q ^ qxy, P_RAID)), "0x06")
    same("recovered D_1", hx(dx), "0xCA")
    same("recovered D_3", hx(dy), "0x35")

    def recovers(d1: int, d3: int) -> bool:
        data = [DATA[0], d1, DATA[2], d3]
        pp, qq = 0, 0
        for i, d in enumerate(data):
            pp ^= d
            qq ^= mulmod(exp_[i], d, P_RAID)
        rx = mulmod(a_, pp ^ pxy, P_RAID) ^ mulmod(b_, qq ^ qxy, P_RAID)
        return rx == d1 and (pp ^ pxy ^ rx) == d3

    require("A and B recover every one of the 65,536 lost pairs", all(recovers(u, w) for u in range(256)
                                                                       for w in range(256)))


# Carry-less multiplication ------------------------------------------------------------------------------

def check_clmul() -> None:
    section("Carry-less multiplication")
    partials = [0x53 << i for i in range(8) if (0xCA >> i) & 1]
    same("partial products of 0x53 by 0xCA", " ".join(hx(v) for v in partials), "0xA6 0x298 0x14C0 0x2980")
    same("their XOR, the carry-less product", hx(clmul(0x53, 0xCA)), "0x3F7E")
    same("their integer sum", hx(sum(partials)), "0x417E")
    same("0x53 x 0xCA as integers", 0x53 * 0xCA, 16766)
    same("0x53 and 0xCA in decimal", f"{0x53} {0xCA}", "83 202")
    same("0x417E in decimal", 0x417E, 16766)
    same("degree of 0x3F7E", deg(0x3F7E), 13)
    same("ones in column 7 of the partial products", sum((v >> 7) & 1 for v in partials), 4)
    diff = clmul(0x53, 0xCA) ^ sum(partials)
    same("0x3F7E XOR 0x417E", f"0x{diff:04X}", "0x7E00")
    same("lowest bit where the two sums differ", (diff & -diff).bit_length() - 1, 9)
    same("0x3F7E in 15 bits", f"{0x3F7E:015b}", "011111101111110")
    same("0x417E in 15 bits", f"{0x417E:015b}", "100000101111110")
    require("a product of two bytes fits in 15 bits, all pairs",
            all(clmul(a, b) < (1 << 15) for a in range(256) for b in range(256)))

    section("PCLMULQDQ on the white-paper test vectors")
    same("xmm1", h128(XMM1), "7b5b54657374566563746f725d53475d")
    same("xmm2", h128(XMM2), "48692853686179295b477565726f6e5d")
    same("imm8 = 0x00, xmm1 low times xmm2 low", h128(pclmulqdq(XMM1, XMM2, 0x00)),
         "1d4d84c85c3440c0929633d5d36f0451")
    same("imm8 = 0x01, xmm1 high times xmm2 low", h128(pclmulqdq(XMM1, XMM2, 0x01)),
         "1a2bf6db3a30862fbabf262df4b7d5c9")
    same("imm8 = 0x10, xmm1 low times xmm2 high", h128(pclmulqdq(XMM1, XMM2, 0x10)),
         "1bd17c8d556ab5a17fa540ac2a281315")
    same("imm8 = 0x11, xmm1 high times xmm2 high", h128(pclmulqdq(XMM1, XMM2, 0x11)),
         "1d1e1f2c592e7c45d66ee03e410fd4ed")
    t5 = 1 << 63
    same("x^63 times x^63", h128(pclmulqdq(t5, t5, 0x00)), "40000000000000000000000000000000")
    require("bit 127 of all four products is 0",
            all(pclmulqdq(XMM1, XMM2, imm) >> 127 == 0 for imm in (0x00, 0x01, 0x10, 0x11)))
    p00, p01, p10, p11 = (pclmulqdq(XMM1, XMM2, imm) for imm in (0x00, 0x01, 0x10, 0x11))
    require("the four products combine into the 256-bit product",
            (p11 << 128) ^ ((p01 ^ p10) << 64) ^ p00 == clmul(XMM1, XMM2))
    m64 = (1 << 64) - 1
    mid = clmul((XMM1 & m64) ^ (XMM1 >> 64), (XMM2 & m64) ^ (XMM2 >> 64)) ^ p00 ^ p11
    require("Karatsuba: a third product gives the middle term", mid == p01 ^ p10)

    section("RISC-V Zbc on the two low quadwords, XLEN = 64")
    a, b = XMM1 & ((1 << 64) - 1), XMM2 & ((1 << 64) - 1)
    same("clmul", h64(zbc_clmul(a, b, 64)), "929633d5d36f0451")
    same("clmulh", h64(zbc_clmulh(a, b, 64)), "1d4d84c85c3440c0")
    same("clmulr", h64(zbc_clmulr(a, b, 64)), "3a9b0990b8688181")
    same("clmulr as bits 126 to 63 of the product", h64((clmul(a, b) >> 63) & ((1 << 64) - 1)),
         "3a9b0990b8688181")
    pairs = [(u, w) for u in range(256) for w in range(256)]
    require("clmulh and clmul join into the full product, XLEN = 8",
            all((zbc_clmulh(u, w, 8) << 8 | zbc_clmul(u, w, 8)) == clmul(u, w) for u, w in pairs))
    require("clmulr is clmul of the reversed operands reversed, XLEN = 8",
            all(zbc_clmulr(u, w, 8) == rev(zbc_clmul(rev(u, 8), rev(w, 8), 8), 8) for u, w in pairs))


# Reduction ---------------------------------------------------------------------------------------------

def check_reduction() -> None:
    section("Folding the product 0x3F7E")
    c = clmul(0x53, 0xCA)
    for p, tail, stated in ((P_RAID, 0x1D, ("0x2CB", "0x2B5", "0x3A", "0x8F")),
                            (P_AES, 0x1B, ("0x249", "0x237", "0x36", "0x01"))):
        name = "RAID" if p == P_RAID else "AES"
        h1, l1 = c >> 8, c & 0xFF
        f1 = clmul(h1, tail) ^ l1
        h2, l2 = f1 >> 8, f1 & 0xFF
        f2 = clmul(h2, tail) ^ l2
        same(f"{name}: high and low parts of 0x3F7E", f"{hx(h1)} {hx(l1)}", "0x3F 0x7E")
        same(f"{name}: 0x3F times {hx(tail)}", hx(clmul(h1, tail)), stated[0])
        same(f"{name}: first fold", hx(f1), stated[1])
        same(f"{name}: high and low parts of the first fold", f"{hx(h2)} {hx(l2)}",
             "0x02 0xB5" if p == P_RAID else "0x02 0x37")
        same(f"{name}: 0x02 times {hx(tail)}", hx(clmul(h2, tail)), stated[2])
        same(f"{name}: second fold", hx(f2), stated[3])
        same(f"{name}: remainder by long division", hx(polymod(c, p)), stated[3])
    same("folds for degree 8 with a tail of degree 4", fold_count(8, 4), 2)
    same("folds for degree 64 with a tail of degree 4", fold_count(64, 4), 2)
    same("folds for degree 128 with a tail of degree 7", fold_count(128, 7), 2)
    same("folds for degree 16 with a tail of degree 12", fold_count(16, 12), 4)
    require("folds equal ceil((n - 1) / (n - d)) for n from 2 to 128 and every d < n",
            all(fold_count(n, d) == -(-(n - 1) // (n - d)) for n in range(2, 129) for d in range(n)))

    def fold_ladder(n: int, d: int) -> str:
        top, out = 2 * n - 2, [2 * n - 2]
        while top >= n:
            top = max(n - 1, top - n + d)
            out.append(top)
        return " ".join(str(v) for v in out)

    same("degree bounds, degree 8 with a tail of degree 4", fold_ladder(8, 4), "14 10 7")
    same("degree bounds, degree 64 with a tail of degree 4", fold_ladder(64, 4), "126 66 63")
    same("degree bounds, degree 128 with a tail of degree 7", fold_ladder(128, 7), "254 133 127")
    same("degree bounds, degree 16 with a tail of degree 12", fold_ladder(16, 12), "30 26 22 18 15")

    section("Barrett reduction of 0x3F7E")
    for p, stated in ((P_RAID, ("0x11C", "0x3DF4", "0x3FF1", "0x8F")),
                      (P_AES, ("0x11A", "0x3D76", "0x3F7F", "0x01"))):
        name = "RAID" if p == P_RAID else "AES"
        mu = polydivmod(1 << 16, p)[0]
        ch = c >> 8
        t = clmul(ch, mu) >> 8
        same(f"{name}: mu = floor(x^16 / g)", hx(mu), stated[0])
        same(f"{name}: 0x3F times mu", hx(clmul(ch, mu)), stated[1])
        same(f"{name}: quotient estimate t", hx(t), "0x3D")
        same(f"{name}: true quotient", hx(polydivmod(c, p)[0]), "0x3D")
        same(f"{name}: t times g", hx(clmul(t, p)), stated[2])
        same(f"{name}: remainder", hx(c ^ clmul(t, p)), stated[3])

        def barrett(v: int) -> int:
            return v ^ clmul(clmul(v >> 8, mu) >> 8, p)

        require(f"{name}: Barrett is exact for all 32,768 products", all(barrett(v) == polymod(v, p)
                                                                       for v in range(1 << 15)))

    same("RAID: x^16 mod g", hx(polymod(1 << 16, P_RAID)), "0x4C")
    same("RAID: 0x11C times 0x11D", f"0x{clmul(0x11C, P_RAID):05X}", f"0x{(1 << 16) | 0x4C:05X}")

    section("Reduction modulo the GCM polynomial")
    q, s = polydivmod(1 << 256, G128)
    require("floor(x^256 / g) is g itself", q == G128)
    same("x^256 mod g", f"0x{s:X}", "0x4015")
    full = clmul(XMM1, XMM2)
    h1, l1 = full >> 128, full & ((1 << 128) - 1)
    f1 = clmul(h1, 0x87) ^ l1
    h2, l2 = f1 >> 128, f1 & ((1 << 128) - 1)
    f2 = clmul(h2, 0x87) ^ l2
    same("degree of the product of the two vectors", deg(full), 252)
    same("degree after the first fold", deg(f1), 131)
    same("GFMUL128 of the two vectors, two folds", h128(f2), "040229a09a5ed12e7e4e10da323506d2")
    same("GFMUL128 by long division", h128(polymod(full, G128)), "040229a09a5ed12e7e4e10da323506d2")

    def algorithm4(v: int) -> int:
        """Algorithm 4 of the white paper: reduce [X3:X2:X1:X0] by shifts and XORs only."""
        m64, m128 = (1 << 64) - 1, (1 << 128) - 1
        x3, x2, x1, x0 = ((v >> (64 * k)) & m64 for k in (3, 2, 1, 0))
        d = x2 ^ (x3 >> 63) ^ (x3 >> 62) ^ (x3 >> 57)
        hd = (x3 << 64) | d
        h = hd ^ ((hd << 1) & m128) ^ ((hd << 2) & m128) ^ ((hd << 7) & m128)
        return ((x1 << 64) | x0) ^ h

    same("right shifts 64 - 1, 64 - 2 and 64 - 7", " ".join(str(64 - e) for e in (1, 2, 7)), "63 62 57")
    same("Algorithm 4 on the product of the two vectors", h128(algorithm4(full)),
         "040229a09a5ed12e7e4e10da323506d2")
    require("Algorithm 4 reduces every x^k, k = 0 to 254, so every product",
            all(algorithm4(1 << k) == polymod(1 << k, G128) for k in range(255)))


# GHASH ----------------------------------------------------------------------------------------------------

def check_ghash() -> None:
    section("GHASH multiplication in GCM's reflected bit order")
    same("block A", h128(GCM_A), "952b2a56a5604ac0b32b6656a05b40b6")
    same("block B", h128(GCM_B), "dfa6bf4ded81db03ffcaff95f830f061")
    r_ = 0xE1 << 120
    same("R as a 128-bit block", f"{r_:0128b}", "11100001" + "0" * 120)
    same("the first byte of R reversed, the tail of g", hx(rev(r_ >> 120, 8)), hx(G128 & 0xFF))
    same("the tail of g", "x^0 x^1 x^2 x^7", " ".join(f"x^{k}" for k in range(8) if (0x87 >> k) & 1))
    ra, rb = rev(GCM_A, 128), rev(GCM_B, 128)
    same("Reflect(A)", h128(ra), "6d02da056a66d4cd035206a56a54d4a9")
    same("Reflect(B)", h128(rb), "860f0c1fa9ff53ffc0db81b7b2fd65fb")
    c = mulmod(ra, rb, G128)
    same("C = Reflect(A) Reflect(B) mod g", h128(c), "065b7fc3340123f26ddaa34b50d7ca5b")
    same("Reflect(C)", h128(rev(c, 128)), "da53eb0ad2c55bb64fc4802cc3feda60")
    same("NIST SP 800-38D Algorithm 1 on A and B", h128(ghash_mul(GCM_A, GCM_B)),
         "da53eb0ad2c55bb64fc4802cc3feda60")
    require("clmul(A, B) shifted left once is the reflected product",
            clmul(GCM_A, GCM_B) << 1 == rev(clmul(ra, rb), 256))
    same("bytes in sixteen 256-entry tables of 16 bytes", 16 * 256 * 16, 65536)
    same("bytes in thirty-two 16-entry tables of 16 bytes", 32 * 16 * 16, 8192)


# GFNI ---------------------------------------------------------------------------------------------------

def check_gfni() -> None:
    section("GF2P8MULB and GF2P8AFFINEQB")
    same("GF2P8MULB 0x57 by 0x83", hx(mulmod(0x57, 0x83, P_AES)), "0xC1")
    same("GF2P8MULB 0x53 by 0xCA", hx(mulmod(0x53, 0xCA, P_AES)), "0x01")
    same("byte products in one 512-bit register", 512 // 8, 64)
    ident = qword_from_columns([1 << j for j in range(8)])
    same("the identity matrix as a quadword", qw(ident), "0x0102040810204080")
    require("the identity matrix fixes every byte", all(affine(v, ident, 0) == v for v in range(256)))

    def aes_affine(v: int) -> int:
        r = 0
        for i in range(8):
            bit = 0
            for k in (0, 4, 5, 6, 7):
                bit ^= (v >> ((i + k) % 8)) & 1
            r |= bit << i
        return r

    a_cols = columns_of(aes_affine)
    qa = qword_from_columns(a_cols)
    same("columns of the AES affine matrix", row(a_cols), "1F 3E 7C F8 F1 E3 C7 8F")
    same("the AES affine matrix as a quadword", qw(qa), "0xF1E3C78F1F3E7CF8")
    same("row 0, byte 7, of that quadword", hx(qa >> 56), "0xF1")
    same("bits set in 0xF1", " ".join(str(k) for k in range(8) if (qa >> 56) >> k & 1), "0 4 5 6 7")
    same("GF2P8AFFINEINVQB of 0x53 with 0x63", hx(affine(inverse(0x53, P_AES), qa, 0x63)), "0xED")
    same("GF2P8AFFINEINVQB of 0x00 with 0x63", hx(affine(inverse(0x00, P_AES), qa, 0x63)), "0x63")
    same("GF2P8AFFINEINVQB of 0x01 with 0x63", hx(affine(inverse(0x01, P_AES), qa, 0x63)), "0x7C")
    require("the S-box from the instruction is a permutation",
            len({affine(inverse(v, P_AES), qa, 0x63) for v in range(256)}) == 256)

    section("Moving between the RAID field and the AES field")
    sub = 0
    for k in range(9):
        if (P_RAID >> k) & 1:
            term = 1
            for _ in range(k):
                term = clmul(term, 0b11)
            sub ^= term
    same("0x11D with x replaced by x + 1", hx(sub), "0x11B")
    t_cols = [0] * 8
    t_cols[0] = 1
    for j in range(1, 8):
        t_cols[j] = mulmod(t_cols[j - 1], 3, P_AES)
    qt = qword_from_columns(t_cols)
    same("powers 0x03^j in the AES field", row(t_cols), "01 03 05 0F 11 33 55 FF")
    same("the map T as a quadword", qw(qt), "0xFFAACC88F0A0C080")
    tmap = [affine(v, qt, 0) for v in range(256)]
    require("T is its own inverse", all(tmap[tmap[v]] == v for v in range(256)))
    require("T turns RAID products into AES products, all pairs",
            all(tmap[mulmod(u, w, P_RAID)] == mulmod(tmap[u], tmap[w], P_AES)
                for u in range(256) for w in range(256)))
    def bits_of(v: int) -> str:
        return " ".join(str(k) for k in range(8) if v >> k & 1)

    def picked(v: int) -> str:
        return " ".join(f"{t_cols[k]:02X}" for k in range(8) if v >> k & 1)

    same("set bits of 0x53", bits_of(0x53), "0 1 4 6")
    same("columns of T for 0x53", picked(0x53), "01 03 11 55")
    same("set bits of 0xF7", bits_of(0xF7), "0 1 2 4 5 6 7")
    same("columns of T for 0xF7", picked(0xF7), "01 03 05 11 33 55 FF")
    same("set bits of 0xF5", bits_of(0xF5), "0 2 4 5 6 7")
    same("columns of T for 0xF5", picked(0xF5), "01 05 11 33 55 FF")
    same("T(0x53)", hx(tmap[0x53]), "0x46")
    same("T(0xCA)", hx(tmap[0xCA]), "0xA6")
    same("0x46 x 0xA6 in the AES field", hx(mulmod(0x46, 0xA6, P_AES)), "0xF7")
    same("T(0xF7), the RAID product 0x53 x 0xCA", hx(tmap[0xF7]), "0x8F")
    same("inverse of 0x46 in the AES field", hx(inverse(0x46, P_AES)), "0xF5")
    same("T(0xF5), the RAID inverse of 0x53", hx(tmap[0xF5]), "0x8C")

    section("Multiplying by a constant with one GF2P8AFFINEQB")
    for c, stated in ((0x02, "0x8001828488102040"), (0xA6, "0xAA5501A8FAF5EAD5"), (0xDD, "0x57AE0B41D5AA55AB")):
        same(f"matrix of multiplication by {hx(c)} in the RAID field",
             qw(qword_from_columns(columns_of(lambda v, c=c: mulmod(c, v, P_RAID)))), stated)
    same("columns for 0x02", row(columns_of(lambda v: mulmod(2, v, P_RAID))), "02 04 08 10 20 40 80 1D")
    m2 = qword_from_columns(columns_of(lambda v: mulmod(2, v, P_RAID)))
    same("0x8E through the matrix for 0x02", hx(affine(0x8E, m2, 0)), "0x01")
    require("the matrix for c gives c x v, every c and v in the RAID field",
            all(affine(v, qword_from_columns(columns_of(lambda u, c=c: mulmod(c, u, P_RAID))), 0)
                == mulmod(c, v, P_RAID) for c in range(256) for v in range(256)))

    section("The tower basis change of chapter 42 as a quadword")

    def m16(u: int, w: int) -> int:
        return mulmod(u, w, 0b10011)

    def tower_mul(u: int, w: int) -> int:
        u1, u0, w1, w0 = u >> 4, u & 15, w >> 4, w & 15
        hi_ = m16(u1, w1) ^ m16(u1, w0) ^ m16(u0, w1)
        lo_ = m16(m16(u1, w1), 0b1001) ^ m16(u0, w0)
        return hi_ << 4 | lo_

    rho = [1]
    for _ in range(7):
        rho.append(tower_mul(rho[-1], 0x2E))
    qphi = qword_from_columns(rho)
    same("powers of rho = 0x2E in the tower", row(rho), "01 2E 49 43 35 D0 3D E9")
    same("the map phi as a quadword", qw(qphi), "0xDD0A52C670D2ACA0")
    phimap = [affine(v, qphi, 0) for v in range(256)]
    same("phi(0x53)", hx(phimap[0x53]), "0x27")
    require("phi turns AES products into tower products, all pairs",
            all(phimap[mulmod(u, w, P_AES)] == tower_mul(phimap[u], phimap[w])
                for u in range(256) for w in range(256)))
    phinv = [0] * 256
    for v, w in enumerate(phimap):
        phinv[w] = v
    qout = qword_from_columns([affine(phinv[1 << j], qa, 0) for j in range(8)])
    same("A phi^-1 as a quadword", qw(qout), "0x658F59057B8ED086")
    same("A phi^-1 applied to the tower inverse 0xB9", hx(affine(0xB9, qout, 0)), "0x8E")
    same("the same with the constant 0x63, S(0x53)", hx(affine(0xB9, qout, 0x63)), "0xED")


def main() -> None:
    check_log_tables()
    check_split_tables()
    check_raid6()
    check_clmul()
    check_reduction()
    check_ghash()
    check_gfni()
    print("\nAll chapter 43 numbers reproduced.")


if __name__ == "__main__":
    main()
