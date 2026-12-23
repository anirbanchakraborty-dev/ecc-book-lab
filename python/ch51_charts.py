"""Draw the figures of chapter 51 of Error Correction Coding, "CRC Codes".

Needs Python 3.10 or later and nothing beyond the standard library:

    python3 python/ch51_charts.py --out <folder>

Every value drawn comes from ch51_crc_codes.py: the remainders, the burst
counts, the register contents and the Hamming-distance breakpoints are computed
by the same functions that check them.

The fonts and the page's color tokens come from ch40_charts.py, which also stops
the program at any text that overlaps other text or leaves the figure.
"""

import argparse
import os
from math import log2, log10

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dot, line, rect, svg, text
from ch48_charts import heading, strip
from ch51_crc_codes import (AUTOSAR, CRC32, CRC32C, K61, MTU, USB5, escaping_bursts, full_profile, koopman, polymod,
                            profile, reflect, remainder, syndromes)

W = 640


def frame_and_errors() -> str:
    body = heading("Two wrong bits that one generator catches and the other misses",
                   "Eleven data bits, then five check bits. The powers of x run from 15 down to 0.", W)
    x0, cw = 110, 31
    token = 0b10100001000
    frame = token << 5 | remainder(token, 0x25)
    body += [text(x0 + (i + 0.5) * cw, 76, str(15 - i), "middle", fill=TEXT3, mono=True, size=10) for i in range(16)]
    body += strip(x0, 84, cw, "sent", f"{frame:016b}", range(11, 16), GREEN)
    error = 1 << 15 | 1
    body += strip(x0, 124, cw, "errors", f"{error:016b}", (0, 15), RED)
    body += strip(x0, 164, cw, "received", f"{frame ^ error:016b}", (0, 15), RED)
    body += [text(x0 + 5.5 * cw, 206, "data bits", "middle", fill=TEXT3, size=11),
             text(x0 + 13.5 * cw, 206, "check bits", "middle", fill=GREEN, size=11)]
    for y, name, g, word_, colour in ((240, "100101", 0x25, "caught", GREEN), (266, "101011", 0x2B, "missed", RED)):
        body += [text(x0, y, f"errors modulo {name}", size=12), text(x0 + 200, y, f"{polymod(error, g):05b}", mono=True, size=13),
                 text(x0 + 270, y, word_, fill=colour, weight_="600")]
    return svg("Three rows of sixteen bits, the frame sent, the two errors and the frame received, with the two remainders below", 284, body, W)


def burst_escape() -> str:
    body = heading("The fraction of bursts that an 8-bit CRC lets through",
                   "Generator x^8 + x^2 + x + 1, every burst of each length, from one fixed start.", W)
    left, right, top, base = 110, 610, 84, 250
    step = (right - left) / 15

    def y_of(f):
        return top + (-log2(f) - 6) * 44

    for e in (6, 7, 8):
        y = y_of(1 / (1 << e))
        body += [line(left, y, right, y, stroke=TEXT3, width=0.6, dash="3 4"),
                 text(left - 12, y + 4, f"1 in {1 << e}", "end", mono=True, size=11)]
    body += [line(left, base, right, base), text(left - 12, base + 4, "none", "end", mono=True, size=11)]
    for b in range(1, 15):
        x = left + b * step
        count = escaping_bursts(0x107, b)
        total = 1 if b == 1 else 1 << (b - 2)
        y = y_of(count / total) if count else base
        if count:
            body.append(line(x, base, x, y, stroke=ORANGE, width=1.6))
        body += [dot(x, y, fill=ORANGE if count else GREEN, r_=5), text(x, base + 22, str(b), "middle", mono=True, size=11)]
    body += [text((left + right) / 2, base + 44, "length of the burst in bits", "middle", fill=TEXT3, size=11),
             text(left + 4.5 * step, base - 16, "lengths 1 to 8: all caught", "middle", fill=GREEN, size=12),
             text(left + 9 * step, y_of(1 / 128) - 14, "length 9", "middle", fill=ORANGE, size=12),
             text(left + 12.2 * step, y_of(1 / 256) - 14, "length 10 and more", "middle", fill=ORANGE, size=12)]
    return svg("A chart of burst length against the fraction that escapes, zero up to length 8, one in 128 at 9 and one in 256 beyond", 306, body, W)


def three_names() -> str:
    body = heading("One polynomial of degree 8 and its three hexadecimal names",
                   "The filled bits are the ones written down. The dashed bit is left out.", W)
    g, x0, cw = AUTOSAR.g, 176, 38
    cells = f"{g:09b}"
    body += [text(x0 + (i + 0.5) * cw, 80, str(8 - i), "middle", fill=TEXT3, mono=True, size=11) for i in range(9)]
    body.append(text(x0 - 12, 80, "power of x", "end", fill=TEXT3, size=11))
    rows = (("usual", cells, 0, f"{AUTOSAR.poly:02X}", GREEN), ("Koopman", cells, 8, f"{koopman(g):02X}", CYAN),
            ("reflected", cells[::-1], 8, f"{reflect(AUTOSAR.poly, 8):02X}", ORANGE))
    for k, (name, values, skip, value, colour) in enumerate(rows):
        y = 92 + 56 * k + (22 if k == 2 else 0)
        if k == 2:
            body += [text(x0 + (i + 0.5) * cw, y - 10, str(i), "middle", fill=TEXT3, mono=True, size=11) for i in range(9)]
        body.append(text(x0 - 12, y + 20, name, "end", weight_="600"))
        for i, v in enumerate(values):
            out = i == skip
            body += [rect(x0 + i * cw + 1, y, cw - 2, 30, fill="none" if out else BG2, stroke=TEXT3 if out else colour,
                          width=1 if out else 1.4, dash="3 3" if out else ""),
                     text(x0 + (i + 0.5) * cw, y + 20, v, "middle", mono=True, size=13, fill=TEXT3 if out else "")]
        body.append(text(x0 + 9 * cw + 18, y + 21, f"0x{value}", mono=True, size=14, fill=colour, weight_="600"))
    return svg("Three rows of nine coefficient bits of the same polynomial, each with a different bit left out, naming it 2F, 97 and F4", 278, body, W)


def four_that_cancel() -> str:
    body = heading("Four error positions whose syndromes add to zero",
                   "Each row is x to the given power modulo x^8 + x^5 + x^3 + x^2 + x + 1.", W)
    s, x0, cw, y0 = syndromes(0x12F, 12), 210, 32, 66
    chosen = (0, 3, 9, 11)
    for i, v in enumerate(s):
        y = y0 + 27 * i
        body += strip(x0, y, cw, f"position {i}", f"{v:08b}", range(8) if i in chosen else (), ORANGE)
        if i in chosen:
            body.append(text(x0 + 8 * cw + 16, y + 16, "taken", fill=ORANGE, size=11))
    y = y0 + 27 * 12 + 14
    body.append(line(x0, y - 8, x0 + 8 * cw, y - 8, width=1.6))
    total = s[0] ^ s[3] ^ s[9] ^ s[11]
    body += strip(x0, y, cw, "sum of the four", f"{total:08b}", (), GREEN)
    return svg("Twelve rows of eight bits, the syndromes of positions 0 to 11, with rows 0, 3, 9 and 11 marked and their sum of all zeros", 446, body, W)


def distance_at(lengths: list, k: float) -> int:
    return max([2] + [h for h, longest in enumerate(lengths, start=3) if longest >= k])


def distance_profiles() -> str:
    body = heading("Minimum distance against length for three 32-bit generators",
                   "Data bits on a logarithmic scale, with every distance above 8 drawn as 8.", W)
    left, right, base = 70, 610, 346
    lo, hi = 1.7, 10

    def px(k):
        return left + (log10(k) - lo) / (hi - lo) * (right - left)

    def py(h):
        return base - (h - 1.5) * 32

    for h in range(2, 9):
        body += [line(left, py(h), right, py(h), stroke=TEXT3, width=0.5, dash="2 5"),
                 text(left - 12, py(h) + 4, str(h), "end", mono=True, size=11)]
    body.append(line(left, base, right, base))
    for e, name in ((2, "100"), (3, "1000"), (4, "10 000"), (5, "100 000"), (6, "1 million"), (8, "100 million"), (9.6, "4 billion")):
        x = px(10 ** e)
        body += [line(x, base, x, base + 5), text(x, base + 20, name, "middle", mono=True, size=10)]
    body.append(text((left + right) / 2, base + 42, "data bits in the frame", "middle", fill=TEXT3, size=11))
    curves = (("CRC-32", profile(CRC32.g, [100000, 4000, 400, 300, 200], (1 << 32) - 1), ORANGE, "", 3),
              ("CRC-32C", profile(CRC32C.g, [1000, 6000, 400, 300, 240], (1 << 31) - 1), GREEN, "7 3", 0),
              ("0xBA0DC66B (Koopman)", profile(K61, [1000, 17000, 400, 300, 200]), CYAN, "2 3", -3))
    for i, (name, lengths, colour, dash, shift) in enumerate(curves):
        k, points = 10 ** lo, []
        while k < 10 ** hi:
            h = distance_at(lengths, k)
            end = lengths[h - 3] if h > 2 else 10 ** hi
            points.append((px(k), px(min(end, 10 ** hi)), py(h) + shift))
            k = end + 1
        for (a, b, y), later in zip(points, points[1:] + [None]):
            body.append(line(a, y, b, y, stroke=colour, width=2.2, dash=dash))
            if later:
                body.append(line(b, y, b, later[2], stroke=colour, width=2.2, dash=dash))
        yl = 84 + 20 * i
        body += [line(400, yl - 4, 436, yl - 4, stroke=colour, width=2.2, dash=dash), text(444, yl, name, size=11)]
    x = px(MTU)
    body += [line(x, 92, x, base, stroke=TEXT3, width=1), text(x, 84, "Ethernet, 12112", "middle", fill=TEXT3, size=11)]
    return svg("A step chart of minimum distance, falling from 8 to 2 as the frame grows, for three generators", 400, body, W)


def mirrored_registers() -> str:
    body = heading("The same register written in the two directions",
                   "CRC-5 as used by USB, starting from five ones and taking the bits of the frame's data.", W)
    bits = [int(c) for c in "10100001000"]
    xl, xr, cw, y0 = 150, 400, 32, 96
    body += [text(xl + 2.5 * cw, 84, "shifts left, adds 00101", "middle", size=11, fill=GREEN),
             text(xr + 2.5 * cw, 84, "shifts right, adds 10100", "middle", size=11, fill=CYAN),
             text(90, 84, "bit in", "middle", size=11, fill=TEXT3)]
    reg = USB5.init
    for i in range(len(bits) + 1):
        y = y0 + 27 * i
        if i:
            reg = USB5.register([bits[i - 1]], reg)
            body.append(text(90, y + 16, str(bits[i - 1]), "middle", mono=True, size=12))
        else:
            body.append(text(90, y + 16, "start", "middle", size=11, fill=TEXT3))
        body += strip(xl, y, cw, "", f"{reg:05b}", [j for j in range(5) if reg >> (4 - j) & 1], GREEN)
        mirror = reflect(reg, 5)
        body += strip(xr, y, cw, "", f"{mirror:05b}", [j for j in range(5) if mirror >> (4 - j) & 1], CYAN)
    return svg("Two columns of five-bit register contents over eleven steps, each row of one the mirror image of the other", 430, body, W)


def short_crcs() -> str:
    body = heading("How far each short CRC keeps its distance", "Data bits on a logarithmic scale, computed for every length.", W)
    left, right, y0 = 134, 610, 104

    def px(k):
        return left + log10(k) / 5 * (right - left)

    for i, (name, colour) in enumerate((("5 or more", ORANGE), ("4", GREEN), ("3", CYAN))):
        x = left + 130 * i + (30 if i else 0)
        body += [rect(x, 64, 14, 14, fill=colour, stroke=colour), text(x + 20, 76, f"distance {name}", size=11)]
    body += [rect(left + 380, 64, 14, 14, stroke=TEXT3, dash="3 3"), text(left + 400, 76, "2", size=11)]
    rows = (("CRC-5 0x05", 0x25), ("CRC-5 0x0B", 0x2B), ("CRC-8 0x07", 0x107), ("CRC-8 0x1D", 0x11D), ("CRC-8 0x2F", 0x12F),
            ("CRC-8 0xD5", 0x1D5), ("CRC-16 0x8005", 0x18005), ("CRC-16 0x1021", 0x11021))
    for i, (name, g) in enumerate(rows):
        y = y0 + 30 * i
        lengths = full_profile(g)
        body.append(text(left - 10, y + 14, name, "end", mono=True, size=11))
        start = 1
        for h, colour in ((5, ORANGE), (4, GREEN), (3, CYAN)):
            end = lengths[h - 3] if len(lengths) > h - 3 else 0
            if end >= start:
                body.append(rect(px(start), y, px(end + 1) - px(start), 20, fill=colour, stroke=colour))
                start = end + 1
        body += [rect(px(start), y, right - px(start), 20, stroke=TEXT3, width=0.8, dash="3 3"),
                 text(min(px(start) + 8, right - 44), y + 14, str(start - 1), mono=True, size=11)]
    base = y0 + 30 * len(rows) + 4
    body.append(line(left, base, right, base))
    for e, name in enumerate(("1", "10", "100", "1000", "10 000")):
        body += [line(px(10 ** e), base, px(10 ** e), base + 5), text(px(10 ** e), base + 19, name, "middle", mono=True, size=10)]
    body.append(text((left + right) / 2, base + 40, "data bits in the frame", "middle", fill=TEXT3, size=11))
    return svg("Eight bars, one for each short CRC, divided at the lengths where the minimum distance drops", 396, body, W)


CHARTS = {
    "fig-51-1-two-errors.svg": frame_and_errors,
    "fig-51-2-burst-escape.svg": burst_escape,
    "fig-51-3-three-names.svg": three_names,
    "fig-51-4-distance-profiles.svg": distance_profiles,
    "fig-51-5-four-cancel.svg": four_that_cancel,
    "fig-51-6-mirrored-registers.svg": mirrored_registers,
    "fig-51-7-short-crcs.svg": short_crcs,
}


def main() -> None:
    ap = argparse.ArgumentParser(description="Draw the figures of chapter 51.")
    ap.add_argument("--out", default=default_out(), help="folder to write the SVG files into")
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as fh:
            fh.write(draw())
        print(os.path.join(out, name))


if __name__ == "__main__":
    main()
