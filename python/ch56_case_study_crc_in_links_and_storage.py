"""Recompute every number of chapter 56 of Error Correction Coding.

The chapter "Case Study: CRC in Links and Storage" follows the CRC through
Ethernet, USB, PCI Express, iSCSI and the sector checks of storage. This
script computes the worked frame of each and compares it with the value that
the standard or another public source prints. It finds the Hamming distance
at the lengths the formats use, and it shows what a link check misses when
data changes between two links, and how an address catches a misplaced block.

    python3 python/ch56_case_study_crc_in_links_and_storage.py

Standard library only. Every line prints a value and the value the chapter
states, and the script stops at the first disagreement.
"""

import sys
from itertools import combinations
from math import comb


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


ONES = 0xFFFFFFFF
CRC32 = 0x104C11DB7
CRC32C = 0x11EDC6F41
CRC16_USB = 0x18005
CRC5_USB = 0b100101
CRC16_DLLP = 0x1100B
CRC16_T10 = 0x18BB7


def reflect(value: int, width: int) -> int:
    return int(f"{value:0{width}b}"[::-1], 2)


def crc_right(data: bytes, g: int, init: int, final: int) -> int:
    """The register shifts right, so each byte enters least significant bit first."""
    width = g.bit_length() - 1
    poly = reflect(g & ((1 << width) - 1), width)
    c = init
    for b in data:
        c ^= b
        for _ in range(8):
            c = (c >> 1) ^ poly if c & 1 else c >> 1
    return c ^ final


def crc_left(data: bytes, g: int, init: int, final: int) -> int:
    """The register shifts left, so each byte enters most significant bit first."""
    width = g.bit_length() - 1
    c = init
    for b in data:
        c ^= b << (width - 8)
        for _ in range(8):
            c <<= 1
            if c >> width:
                c ^= g
    return c ^ final


def crc32(data: bytes) -> int:
    return crc_right(data, CRC32, ONES, ONES)


def crc32c(data: bytes) -> int:
    return crc_right(data, CRC32C, ONES, ONES)


def little(value: int, size: int = 4) -> str:
    """The bytes of a register, least significant first, as the wire carries them."""
    return value.to_bytes(size, "little").hex()


def dllp(kind: int, seq: int) -> bytes:
    """An Ack (kind 0x00) or Nak (0x10) of PCI Express with its 16-bit CRC."""
    body = bytes([kind, 0, seq >> 8, seq & 255])
    return body + crc_right(body, CRC16_DLLP, 0xFFFF, 0xFFFF).to_bytes(2, "little")


def bits(value: int, n: int) -> list[int]:
    """The n bits of a USB field in sending order, least significant first."""
    return [value >> i & 1 for i in range(n)]


def string(b) -> str:
    return "".join(str(x) for x in b)


def bit_crc_states(sequence, g: int) -> list[int]:
    """The register after each bit, starting from all ones."""
    width = g.bit_length() - 1
    c, states = (1 << width) - 1, []
    for x in sequence:
        c = c << 1 ^ x << width
        if c >> width:
            c ^= g
        states.append(c)
    return states


def usb_crc(sequence, g: int) -> str:
    width = g.bit_length() - 1
    last = bit_crc_states(sequence, g)[-1]
    return f"{last ^ ((1 << width) - 1):0{width}b}"


def token(address: int, endpoint: int) -> list[int]:
    return bits(address, 7) + bits(endpoint, 4)


def pid_byte(pid: int) -> int:
    return pid | (pid ^ 15) << 4


def syndromes(g: int, n: int) -> list[int]:
    width, s, out = g.bit_length() - 1, 1, []
    for _ in range(n):
        out.append(s)
        s <<= 1
        if s >> width:
            s ^= g
    return out


def polymod(a: int, g: int) -> int:
    while a.bit_length() >= g.bit_length():
        a ^= g << (a.bit_length() - g.bit_length())
    return a


def shortest(g: int, w: int, limit: int):
    """The least codeword length that holds a word of weight w, for w from 2
    to 5, or None below limit. The first and last positions are in error, and
    the sums of the positions between them are looked up."""
    s = syndromes(g, limit)
    seen, pairs = set(), set()
    for c in range(1, limit):
        target = 1 ^ s[c]
        if w == 2:
            hit = target == 0
        elif w == 3:
            hit = target in seen
        elif w == 4:
            hit = any(v ^ target in seen for v in seen)
        else:
            hit = any(v ^ target in pairs for v in seen)
        if hit:
            return c + 1
        if w == 5:
            pairs.update([s[c] ^ v for v in seen])
        seen.add(s[c])
    return None


def words_of_weight_three(g: int, n: int) -> int:
    s = syndromes(g, n)
    at = {v: i for i, v in enumerate(s)}
    return sum(1 for i in range(n) for j in range(i + 1, n)
               if at.get(s[i] ^ s[j], -1) > j)


def internet_checksum(data: bytes) -> int:
    total = sum(int.from_bytes(data[i:i + 2], "big") for i in range(0, len(data), 2))
    while total >> 16:
        total = (total & 0xFFFF) + (total >> 16)
    return total ^ 0xFFFF


# The worked frames.

ARP = bytes.fromhex(
    "ffffffffffff" "0050b607865a" "0806"
    "0001080006040001" "0050b607865a" "c0a86401" "ffffffffffff" "c0a86402"
) + bytes(18)

READ10 = bytes.fromhex(
    "01c00000" "00000000" "00000000" "00000000"
    "14000000" "00000400" "00000014" "00000018"
    "28000000" "00000000" "02000000" "00000000"
)

SECTOR = bytes(range(256)) * 2


def swapped(data: bytes, i: int, j: int, size: int = 1) -> bytes:
    out = bytearray(data)
    out[i:i + size], out[j:j + size] = data[j:j + size], data[i:i + size]
    return bytes(out)


def ethernet() -> None:
    section("The frame check sequence of Ethernet")
    same("bytes covered in the shortest frame, 14 + 46", 14 + 46, 60)
    same("bytes covered in the longest frame, 14 + 1500", 14 + 1500, 1514)
    same("bytes of the ARP request with its padding", len(ARP), 60)
    fcs = crc32(ARP)
    same("CRC-32 of the ARP request", f"{fcs:08X}", "47ED1E58")
    same("frame check sequence on the wire, as published", little(fcs), "581eed47")
    same("bits of the first byte in sending order", string(bits(0x58, 8)), "00011010")
    whole = ARP + fcs.to_bytes(4, "little")
    same("register after the whole frame, no final inversion",
         f"{crc_right(whole, CRC32, ONES, 0):08X}", "DEBB20E3")
    three, four = shortest(CRC32, 3, 92000), shortest(CRC32, 4, 4000)
    same("CRC-32: most data bits at distance 5", four - 1 - 32, 2974)
    same("CRC-32: most whole bytes at distance 5", (four - 33) // 8, 371)
    same("CRC-32: most data bits at distance 4", three - 1 - 32, 91607)
    same("CRC-32: most whole bytes at distance 4", (three - 33) // 8, 11450)
    same("data bits in the shortest and the longest frame",
         f"{60 * 8} {1514 * 8}", "480 12112")


def usb() -> None:
    section("The two CRCs of USB")
    published = [("SETUP, address 15, endpoint E", 0x15, 0xE, "10101000111", "10111"),
                 ("OUT, address 3A, endpoint A", 0x3A, 0xA, "01011100101", "11100"),
                 ("IN, address 70, endpoint 4", 0x70, 0x4, "00001110010", "01110")]
    for name, address, endpoint, sent, check in published:
        t = token(address, endpoint)
        same(f"{name}: bits, then CRC-5", string(t) + " " + usb_crc(t, CRC5_USB),
             sent + " " + check)
    states = bit_crc_states(token(0x70, 4), CRC5_USB)
    same("register after each bit of the IN token, bits 1 to 6",
         " ".join(f"{c:05b}" for c in states[:6]),
         "11011 10011 00011 00110 01001 10111")
    same("register after each bit of the IN token, bits 7 to 11",
         " ".join(f"{c:05b}" for c in states[6:]),
         "01110 11100 11101 11010 10001")
    whole = [int(x) for x in string(token(0x70, 4)) + "01110"]
    same("register after the whole token", f"{bit_crc_states(whole, CRC5_USB)[-1]:05b}",
         "01100")
    sof = bits(0x001, 11)
    same("start of frame 001: bits, then CRC-5",
         string(sof) + " " + usb_crc(sof, CRC5_USB), "10000000000 10111")
    for name, data, check in (("DATA0 00 01 02 03", "00010203", "1111011101011110"),
                              ("DATA1 23 45 67 89", "23456789", "0111000000111000")):
        sequence = [x for b in bytes.fromhex(data) for x in bits(b, 8)]
        same(f"{name}: CRC-16", usb_crc(sequence, CRC16_USB), check)
    value = crc_right(bytes.fromhex("00010203"), CRC16_USB, 0xFFFF, 0xFFFF)
    same("the same CRC-16 as a register and as bytes", f"{value:04X} {little(value, 2)}",
         "7AEF ef7a")
    same("CRC-5: least length with three undetected errors", shortest(CRC5_USB, 3, 40), 6)
    same("CRC-5: least length with two undetected errors", shortest(CRC5_USB, 2, 40), 32)
    s = syndromes(CRC5_USB, 16)
    missed = sum(1 for a, b, c in combinations(s, 3) if a ^ b ^ c == 0)
    same("three-bit patterns missed in a 16-bit token, of all",
         f"{missed} {comb(16, 3)}", "19 560")
    same("CRC-16: least length with two undetected errors",
         shortest(CRC16_USB, 2, 40000), 32768)
    same("CRC-16: least length with four undetected errors",
         shortest(CRC16_USB, 4, 100), 17)
    require("CRC-16 has the factor x + 1", polymod(CRC16_USB, 3) == 0)
    same("data bits in 1,024 bytes", 1024 * 8, 8192)
    valid = [pid_byte(p) for p in range(16)]
    same("least distance between two valid PID bytes",
         min((a ^ b).bit_count() for a, b in combinations(valid, 2)), 2)
    same("DATA0 and DATA1 in sending order",
         string(bits(pid_byte(3), 8)) + " " + string(bits(pid_byte(11), 8)),
         "11000011 11010010")


def pcie() -> None:
    section("The checks of PCI Express")
    nak, ack = dllp(0x10, 5), dllp(0x00, 7)
    same("Nak for sequence number 5", nak.hex(), "100000057d70")
    same("Ack for sequence number 7", ack.hex(), "00000007d420")
    for name, p in (("Nak", nak), ("Ack", ack)):
        same(f"register after the whole {name}",
             f"{crc_right(p, CRC16_DLLP, 0xFFFF, 0):04X}", "556F")
    same("bits in the packet", 8 * len(nak), 48)
    same("least length with two undetected errors", shortest(CRC16_DLLP, 2, 70000), 65536)
    same("least length with three undetected errors", shortest(CRC16_DLLP, 3, 1000), 470)
    same("least length with four undetected errors", shortest(CRC16_DLLP, 4, 200), 70)
    same("least length with five undetected errors", shortest(CRC16_DLLP, 5, 200), 17)
    s = syndromes(CRC16_DLLP, 48)
    at = {}
    for t in combinations(range(48), 2):
        at.setdefault(s[t[0]] ^ s[t[1]], []).append(t)
    five = 0
    for i, j, k in combinations(range(48), 3):
        five += sum(1 for a, _ in at.get(s[i] ^ s[j] ^ s[k], []) if a > k)
    same("five-bit patterns missed in 48 bits, of all", f"{five} {comb(48, 5)}",
         "74 1712304")
    same("sequence numbers of 12 bits", 2 ** 12, 4096)
    log, expected, good = [], 5, None
    for turn in ([(5, True), (6, False), (7, True)], [(6, True), (7, True)]):
        for seq, clean in turn:
            if clean and seq == expected:
                expected, good = expected + 1, seq
                log.append(f"{seq}+")
            else:
                log.append(f"{seq}-")
        log.append(f"({good})")
    same("arrivals, + kept and - dropped, with the number returned", " ".join(log),
         "5+ 6- 7- (5) 6+ 7+ (7)")


def iscsi() -> None:
    section("The digests of iSCSI")
    for name, data, sent in (("32 bytes of 00", bytes(32), "aa36918a"),
                             ("32 bytes of FF", b"\xff" * 32, "43aba862"),
                             ("00 to 1F", bytes(range(32)), "4e79dd46"),
                             ("1F to 00", bytes(range(31, -1, -1)), "5cdb3f11"),
                             ("the Read(10) command header", READ10, "563a96d9")):
        same(f"digest of {name}", little(crc32c(data)), sent)
    same("bytes in the header", len(READ10), 48)
    literal = crc_left(READ10, CRC32C, ONES, ONES)
    same("the same header with the high bit of each byte first", f"{literal:08x}", "1d9d2444")
    zeros = crc_left(bytes(32), CRC32C, ONES, ONES)
    same("32 bytes of 00 with the high bit of each byte first", f"{zeros:08x}", "556c8951")
    same("remainder of header and digest, high bit first",
         f"{crc_left(READ10 + literal.to_bytes(4, 'big'), CRC32C, ONES, 0):08x}", "1c2d19ed")
    right = crc_right(READ10 + crc32c(READ10).to_bytes(4, "little"), CRC32C, ONES, 0)
    same("register of header and digest, low bit first", f"{right:08x}", "b798b438")
    same("the same register read from its other end", f"{reflect(right, 32):08x}", "1c2d19ed")
    four = shortest(CRC32C, 4, 6000)
    require("CRC-32C has the factor x + 1", polymod(CRC32C, 3) == 0)
    same("CRC-32C: most data bits at distance 6", four - 1 - 32, 5243)
    same("CRC-32C: most whole bytes at distance 6", (four - 33) // 8, 655)
    same("CRC-32C: the same in steps of four bytes", (four - 33) // 32 * 4, 652)
    same("data bits in the header and in 8,192 bytes", f"{48 * 8} {8192 * 8}", "384 65536")
    mixed = swapped(READ10, 32, 40, 2)
    same("Internet checksum before and after two words change places",
         f"{internet_checksum(READ10):04x} {internet_checksum(mixed):04x}", "bc13 bc13")
    same("header digest after two words change places", little(crc32c(mixed)), "0fb28840")


def storage() -> None:
    section("The checks of a sector")
    same("CRC-16/T10-DIF of the catalog string 123456789",
         f"{crc_left(b'123456789', CRC16_T10, 0, 0):04X}", "D0DB")
    guard = crc_left(SECTOR, CRC16_T10, 0, 0)
    same("guard of the bytes 00 to FF written twice", f"{guard:04X}", "4F10")
    field = guard.to_bytes(2, "big") + bytes(2) + (1000).to_bytes(4, "big")
    same("protection information of that sector at block 1000", field.hex(),
         "4f100000000003e8")
    same("bytes in the sector with its field", len(SECTOR) + len(field), 520)
    same("guard of a sector of zeros", f"{crc_left(bytes(512), CRC16_T10, 0, 0):04X}", "0000")
    same("8BB7: least length with two undetected errors",
         shortest(CRC16_T10, 2, 70000), 65536)
    three = shortest(CRC16_T10, 3, 1000)
    same("8BB7: least length with three undetected errors", three, 370)
    same("8BB7: most data bits at distance 4", three - 1 - 16, 353)
    n = 4096 + 16
    missed = words_of_weight_three(CRC16_T10, n)
    same("three-bit patterns missed in a sector and its guard", missed, 186104)
    same("one three-bit pattern in this many is missed", round(comb(n, 3) / missed), 62221)
    for name, data, value in (("00", bytes(4096), "98F94189"),
                              ("FF", b"\xff" * 4096, "25C1FE13"),
                              ("00 to FF, repeated", bytes(range(256)) * 16, "9C71FE32"),
                              ("FF to 00, repeated", bytes(range(255, -1, -1)) * 16, "214941A8")):
        same(f"32-bit guard of 4,096 bytes of {name}", f"{crc32c(data):08X}", value)
    same("data bits in 4,096 bytes", 4096 * 8, 32768)


def ends() -> None:
    section("What a link check cannot see")
    same("sender address before and after a byte swap",
         f"{ARP[28:32].hex()} {swapped(ARP, 30, 31)[28:32].hex()}", "c0a86401 c0a80164")
    bad = swapped(ARP, 30, 31)
    same("new frame check sequence, computed after the swap", little(crc32(bad)), "54662fe7")
    whole = bad + crc32(bad).to_bytes(4, "little")
    same("register at the next receiver", f"{crc_right(whole, CRC32, ONES, 0):08X}", "DEBB20E3")
    a, b = ARP[14:42], bad[14:42]
    same("CRC-32C of the 28 bytes at the source and at the end",
         f"{crc32c(a):08X} {crc32c(b):08X}", "AAE58F79 0146E743")
    packet = bytes([0, 6]) + bytes(range(16))
    end = crc32(packet[2:]).to_bytes(4, "little")
    stored = bytearray(packet + end)
    stored[9] ^= 0x10
    link = crc32(bytes(stored))
    whole = bytes(stored) + link.to_bytes(4, "little")
    same("retry buffer, one bit flipped: register of the link check",
         f"{crc_right(whole, CRC32, ONES, 0):08X}", "DEBB20E3")
    require("retry buffer, one bit flipped: the end-to-end check fails",
            crc_right(bytes(stored[2:]), CRC32, ONES, 0) != 0xDEBB20E3)

    section("What an address adds")
    same("block addresses 1000 and 1001 in hexadecimal",
         f"{1000:08x} {1001:08x}", "000003e8 000003e9")
    same("CRC-32C of address 1000 and the sector",
         f"{crc32c((1000).to_bytes(4, 'big') + SECTOR):08X}", "785DDAF0")
    same("CRC-32C of address 1001 and the sector",
         f"{crc32c((1001).to_bytes(4, 'big') + SECTOR):08X}", "015782CB")
    difference = crc32c((1000).to_bytes(4, "big")) ^ crc32c((1001).to_bytes(4, "big"))
    require("one changed address bit changes the CRC-32C", difference != 0)
    same("nonzero 32-bit differences that 8BB7 divides", 2 ** 16 - 1, 65535)
    first = next(d for d in range(1, 2 ** 18) if polymod(d, CRC16_T10) == 0)
    same("the least of them", f"{first:X} {first}", "18BB7 101303")
    wrong = 1000 ^ first
    same("block 1000 and the block that shares its folded guard",
         f"1000 {wrong}", "1000 100447")
    same("guards with those addresses folded in",
         " ".join(f"{crc_left(x.to_bytes(4, 'big') + SECTOR, CRC16_T10, 0, 0):04X}"
                  for x in (1000, wrong)), "945A 945A")
    same("bytes between two sectors with the same 32-bit tag, in TiB",
         2 ** 32 * 512 // 2 ** 40, 2)
    same("the same for blocks of 4,096 bytes", 2 ** 32 * 4096 // 2 ** 40, 16)


def exercises() -> None:
    section("The exercises")
    t = bits(0x710, 11)
    same("start of frame 710: bits, then CRC-5", string(t) + " " + usb_crc(t, CRC5_USB),
         "00001000111 10100")
    same("Ack for sequence number 4095", dllp(0, 4095).hex(), "00000fff25a8")
    same("most bytes of 0x741B8CD7 at distance 6", 16360 // 8, 2045)


def main() -> None:
    ethernet()
    usb()
    pcie()
    iscsi()
    storage()
    ends()
    exercises()
    print("\nAll chapter 56 numbers reproduced.")


if __name__ == "__main__":
    main()
