"""Write the eight figures of chapter 53 of Error Correction Coding as SVG files.

    python3 python/ch53_charts.py
    python3 python/ch53_charts.py --out figures

Every value drawn comes from ch53_parallel_crc_architectures.py: the states of
the token register one bit and four bits per clock, the matrix of CRC-8/SMBUS,
the gate counts and depths for CRC-32, the four table entries of one step of
slicing, the two pieces of 123456789, the two ways of filling an incomplete
word, and the levels of the three loops at 512 bits per clock. The program stops
when one of them no longer agrees with the drawing. The circuits use the
distinctive-shape gates of ANSI/IEEE Std 91-1984, and the drawing functions come
from ch40_charts.py, which also stops the program at any text that overlaps other
text or runs past the edge. Inside the hub that holds both this repository and
the book's website, the default output folder is the site's figure folder for the
book. In a clone of this repository alone it is a folder named figures in the
working directory.
"""

import argparse
import os
import zlib
from math import log2

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dff, dot, line, r, rect, sub, svg, text, wire,
                         xor_left, xor_right)
from ch48_charts import heading, strip
from ch53_parallel_crc_architectures import (CRC32, ONES, USB5, WIDTHS, apply, basis_facts, bits, columns, hex8, levels,
                                             mirrored_mul, mulmod, register_columns, row_weights, run_bits, run_words,
                                             separate_cost, shared_cost, slicing_steps, slicing_tables, update_columns,
                                             xpow)

W = 680
TOKEN = "10100001000"


def expect(what, computed, drawn):
    if computed != drawn:
        raise SystemExit(f"{what} changed: {computed}")


def caption(y, s):
    return text(W / 2, y, s, "middle", size=11, fill=TEXT3)


def block(x, y, w, h, *lines):
    """A module drawn as a rectangle, with its lines of text centred."""
    top = y + h / 2 + 4 - 8 * (len(lines) - 1)
    return [rect(x, y, w, h, fill=BG2, width=1.5, rx=3),
            *(text(x + w / 2, top + 16 * i, s, "middle", size=11) for i, s in enumerate(lines))]


# One bit per clock against four ------------------------------------------------------------------------

def serial_and_words():
    slow, fast = run_bits(0, TOKEN, USB5), run_words(0, [0b0101, 0, 0b1000], 4, USB5)
    expect("the agreement of the two registers", [slow[2], slow[6], slow[10]], fast)
    x0, cw = 174, 44
    body = heading("The same eleven bits, one bit per clock and four bits per clock",
                   r("The register divides by g(x) = x^5 + x^2 + 1 and starts at zero in both cases"))
    body += strip(x0, 66, cw, "clock", list(range(1, 12)))
    body += strip(x0, 98, cw, "message bit", list(TOKEN))
    body += strip(x0, 130, cw, "register after", [bits(s, 5) for s in slow], [2, 6, 10])
    px = x0 - cw
    for k in (2, 6, 10):
        x = x0 + (k + 0.5) * cw
        body.append(line(x, 157, x, 193, stroke=TEXT3, arrow=True))
    body += strip(px, 198, 4 * cw, "register after", [bits(s, 5) for s in fast], range(3))
    body += strip(px, 230, 4 * cw, "message word", ["0101", "0000", "1000"])
    body += strip(px, 262, 4 * cw, "clock", [1, 2, 3])
    body.append(caption(310, "One zero in front of the message fills the first word and does not change a register at zero."))
    return svg("The register states of an eleven-bit division, one bit at a time over eleven clocks and four bits at a time"
               " over three clocks, with equal states at bits 3, 7 and 11", 324, body, W)


# The gates of four bits per clock ----------------------------------------------------------------------

def token_gates():
    rows = [[j for j, c in enumerate(update_columns(USB5, 4)) if c >> i & 1] for i in range(5)]
    expect("the equations of the token register", rows, [[0, 3], [1], [0, 2, 3], [1, 3], [2, 4]])
    expect("the gate count", shared_cost(USB5, 4), (8, 3))
    body = heading("The token register at four bits per clock",
                   "Wires with the same name are connected, and all five flip-flops take the same clock")
    body.append(text(140, 76, "Word plus register", "middle", size=12, weight_="600"))
    body.append(text(470, 76, "The five sums", "middle", size=12, weight_="600"))
    for k, y in zip((3, 2, 1, 0), (120, 190, 260, 330)):
        body += [text(82, y - 4, sub("d", str(k)), "end", mono=True, size=11), line(88, y - 8, 119, y - 8),
                 text(82, y + 12, sub("s", str(k + 1)), "end", mono=True, size=11), line(88, y + 8, 119, y + 8),
                 line(160, y, 200, y), text(206, y + 4, sub("e", str(k)), mono=True, size=11, fill=CYAN)]
        body += xor_right(140, y)
    ys = [110, 172, 234, 296, 358]
    names = [0, 2, 3, 1, 4]
    pairs = {0: ("e0", "e3"), 3: ("e1", "e3"), 4: ("e2", "s0")}
    for y, k in zip(ys, names):
        body += dff(560, y - 12)
        body += [line(604, y, 634, y), text(640, y + 4, sub("s", str(k)), mono=True, size=11)]
        if k in pairs:
            for name, dy in zip(pairs[k], (-8, 8)):
                body += [text(334, y + dy + 4, sub(name[0], name[1]), "end", mono=True, size=11,
                              fill=CYAN if name[0] == "e" else ""), line(340, y + dy, 379, y + dy)]
            body += xor_right(400, y)
            body.append(line(420, y, 560, y))
    y = ys[1]
    body += [dot(440, ys[0]), wire([(440, ys[0]), (440, y - 8), (469, y - 8)]),
             text(334, y + 12, sub("e", "2"), "end", mono=True, size=11, fill=CYAN), line(340, y + 8, 469, y + 8),
             line(510, y, 560, y)]
    body += xor_right(490, y)
    y = ys[3]
    body += [text(334, y + 4, sub("e", "1"), "end", mono=True, size=11, fill=CYAN), line(340, y, 560, y)]
    body.append(caption(418, "Eight XOR gates, and at most three of them between the word and a flip-flop."))
    return svg("Four XOR gates add the word to the top four register bits, and four more form the inputs of five flip-flops,"
               " with the sum of e0 and e3 used twice", 432, body, W)


# The matrix of CRC-8 -------------------------------------------------------------------------------------

def byte_matrix():
    cols, byte = columns(8, 8, 0x107), 0x31
    out = apply(cols, byte)
    expect("the register after the byte 31", out, 0x97)
    x0, y0, cw, ch = 150, 116, 38, 26
    body = heading("One byte per clock for CRC-8/SMBUS",
                   r("Each column is a power of x modulo x^8 + x^2 + x + 1, and the byte 31 selects three of them"))
    body += [text(x0 - 12, 82, "input bit", "end", size=11, fill=TEXT3), text(x0 - 12, 104, "power", "end", size=11, fill=TEXT3)]
    for c in range(8):
        j, x = 7 - c, x0 + c * cw
        on = byte >> j & 1
        body += [text(x + cw / 2, 82, str(byte >> j & 1), "middle", mono=True, size=12, fill=CYAN if on else "",
                      weight_="600" if on else ""),
                 text(x + cw / 2, 104, r(f"x^{8 + j}"), "middle", size=11, fill=CYAN if on else TEXT3)]
        for q in range(8):
            i = 7 - q
            one = cols[j] >> i & 1
            body += [rect(x, y0 + q * ch, cw, ch, fill=BG2 if one else "none", stroke=TEXT3, width=0.8),
                     text(x + cw / 2, y0 + q * ch + 18, str(one), "middle", mono=True, size=12,
                          fill=CYAN if on and one else "" if one else TEXT3, weight_="600" if on and one else "")]
    weights = row_weights(cols, 8)
    body += [text(505, 104, "ones", "middle", size=11, fill=TEXT3), text(590, 104, "new bit", "middle", size=11, fill=TEXT3)]
    for q in range(8):
        i = 7 - q
        y = y0 + q * ch + 18
        body += [text(x0 - 12, y, sub("s", str(i)), "end", mono=True, size=12),
                 text(505, y, str(weights[i]), "middle", mono=True, size=12),
                 text(590, y, str(out >> i & 1), "middle", mono=True, size=12, fill=GREEN, weight_="600")]
    body.append(caption(348, "The new bit of a row is the sum of its three selected entries. The column reads 10010111, or 97."))
    return svg("An eight by eight matrix whose columns are x to the 15 down to x to the 8 modulo the generator, with the"
               " three columns selected by the byte 31 and the resulting register 97", 362, body, W)


# Gates and depth against width -------------------------------------------------------------------------------

def gate_growth():
    alone = {w: separate_cost(CRC32, w) for w in WIDTHS}
    shared = {w: shared_cost(CRC32, w) for w in WIDTHS if w <= 128}
    left, step, top, bottom = 160, 72, 70, 330

    def px(w):
        return left + 40 + (log2(w) - 3) * step

    def py(g):
        return bottom - (log2(g) - 6) / 7 * (bottom - top)

    body = heading("XOR gates for CRC-32 against the word width", "Both scales double at every mark")
    for e in range(6, 14):
        y = py(2 ** e)
        body += [line(left, y, left + 6, y, stroke=TEXT3), text(left - 8, y + 4, str(2 ** e), "end", mono=True, size=11)]
    body += [line(left, top, left, bottom, stroke=TEXT3), line(left, bottom, 654, bottom, stroke=TEXT3),
             text(left - 60, 204, "gates", "end", size=11, fill=TEXT3)]
    for data, colour in ((alone, ORANGE), (shared, GREEN)):
        body.append(wire([(px(w), py(v[0])) for w, v in data.items()], stroke=colour, width=2))
        for w, v in data.items():
            up = data is alone
            body += [dot(px(w), py(v[0]), colour, 3.5),
                     text(px(w) - 8 if up or w == 8 else px(w) + 8, py(v[0]) + (-7 if up else 3 if w == 8 else 12),
                          str(v[0]), "end" if up or w == 8 else "start", mono=True, size=10, fill=colour)]
    body += [text(330, 100, "every row built alone", "end", size=11, fill=ORANGE),
             text(520, 268, "common pairs shared", size=11, fill=GREEN)]
    for y, name in ((352, "bits per clock"), (376, "levels, alone"), (398, "levels, shared")):
        body.append(text(left - 8, y, name, "end", size=11, fill=TEXT3))
    for w in WIDTHS:
        body += [text(px(w), 352, str(w), "middle", mono=True, size=11),
                 text(px(w), 376, str(alone[w][2]), "middle", mono=True, size=11, fill=ORANGE),
                 text(px(w), 398, str(shared[w][1]) if w in shared else "-", "middle", mono=True, size=11, fill=GREEN)]
    return svg("Two rising lines on doubling scales: gates with every row built alone from 114 at 8 bits to 7989 at 512, and"
               " with common pairs shared from 71 at 8 bits to 839 at 128, with the depths below", 414, body, W)


# Slicing by four --------------------------------------------------------------------------------------------

def slicing():
    e, entries, reg = slicing_steps(b"1234", slicing_tables(4))[0]
    expect("the register after 1234", hex8(reg), "641C1F5C")
    body = heading("Slicing by four, on the first four bytes of the text",
                   "Four lookups in four different tables use no result of each other")
    for x, s in ((96, "byte"), (176, "register"), (262, "index"), (366, "table"), (486, "entry")):
        body.append(text(x, 76, s, "middle", size=11, fill=TEXT3))
    ys, cy = [110, 170, 230, 290], 200
    for k, y in enumerate(ys):
        body += [text(96, y + 4, f"{b'1234'[k]:02X}", "middle", mono=True, size=13),
                 text(136, y + 4, "+", "middle", size=13), text(176, y + 4, "FF", "middle", mono=True, size=13),
                 text(219, y + 4, "=", "middle", size=13),
                 text(262, y + 4, f"{e >> 8 * k & 255:02X}", "middle", mono=True, size=13, fill=CYAN, weight_="600"),
                 line(278, y, 316, y, arrow=True), rect(320, y - 20, 92, 40, fill=BG2, width=1.5),
                 text(366, y - 3, sub("T", str(3 - k)), "middle", size=12, weight_="600"),
                 text(366, y + 13, "256 entries", "middle", size=10, fill=TEXT3),
                 text(486, y - 7, hex8(entries[k]), "middle", mono=True, size=12)]
    body += [wire([(412, ys[0]), (548, ys[0]), (548, cy - 12), (568, cy - 12)]),
             wire([(412, ys[1]), (536, ys[1]), (536, cy - 4), (570, cy - 4)]),
             wire([(412, ys[2]), (536, ys[2]), (536, cy + 4), (570, cy + 4)]),
             wire([(412, ys[3]), (548, ys[3]), (548, cy + 12), (568, cy + 12)]),
             line(610, cy, 640, cy, arrow=True), text(628, cy + 38, hex8(reg), "middle", mono=True, size=12, fill=GREEN,
                                                      weight_="600"),
             text(628, cy + 54, "register", "middle", size=11, fill=TEXT3)]
    body += xor_right(590, cy)
    body.append(caption(340, "The first byte has the most bytes behind it, so it uses the table with the highest number."))
    return svg("Four bytes added to the register index four tables of 256 entries, and the four entries are added to give"
               " the register 641C1F5C", 354, body, W)


# Two pieces ---------------------------------------------------------------------------------------------------

def two_pieces():
    a, b = zlib.crc32(b"1234"), zlib.crc32(b"56789")
    moved = mirrored_mul(a, xpow(40, CRC32))
    expect("the combined value", moved ^ b, 0xCBF43926)
    body = heading("The CRC-32 of 123456789 from two pieces",
                   "The two engines run at the same time, and neither one knows the other's data")
    ya, yb = 100, 190
    for y, s, v in ((ya, "1234", a), (yb, "56789", b)):
        body += [text(66, y + 4, s, "middle", mono=True, size=13), line(94, y, 126, y, arrow=True)]
        body += block(130, y - 22, 92, 44, "CRC-32")
        body.append(text(272, y - 8, hex8(v), "middle", mono=True, size=12))
    body += [line(222, ya, 326, ya, arrow=True)]
    body += block(330, ya - 22, 110, 44, r("times x^40"))
    body += [text(490, ya - 8, hex8(moved), "middle", mono=True, size=12),
             wire([(440, ya), (546, ya), (546, 137), (559, 137)]), wire([(222, yb), (546, yb), (546, 153), (559, 153)]),
             line(600, 145, 632, 145, arrow=True),
             text(618, 178, "CBF43926", "middle", mono=True, size=12, fill=GREEN, weight_="600")]
    body += xor_right(580, 145)
    body.append(caption(248, "The second piece is 5 bytes long, so the first value moves up by 40 bits."))
    return svg("Two CRC engines take 1234 and 56789, the first result is multiplied by x to the 40, and the sum is CBF43926",
               262, body, W)


# The incomplete word ----------------------------------------------------------------------------------------------

def incomplete_word():
    start = mulmod(0b11111, xpow(-1, USB5), USB5)
    front = run_words(start, [0b0101, 0, 0b1000], 4, USB5)
    behind = run_words(0b11111, [0b1010, 0b0001, 0], 4, USB5)
    fixed = mulmod(behind[-1], xpow(-1, USB5), USB5)
    expect("the two ways of filling the word", (front[-1], fixed), (0b11001, 0b11001))
    x0, cw = 150, 31
    body = heading("Eleven bits in words of four, with the start value 11111",
                   "The zero that fills the word is drawn in orange")
    for y, title, padded, spot, trace, first in ((76, "Zero in front", "0" + TOKEN, 0, front, bits(start, 5)),
                                                 (196, "Zero behind", TOKEN + "0", 11, behind, "11111")):
        body.append(text(30, y, title, size=12, weight_="600"))
        for i, b in enumerate(padded):
            hot = i == spot
            body += [rect(x0 + i * cw, y + 12, cw, 24, fill=BG2 if hot else "none", stroke=ORANGE if hot else TEXT3,
                          width=1.4 if hot else 0.8),
                     text(x0 + (i + 0.5) * cw, y + 29, b, "middle", mono=True, size=12, fill=ORANGE if hot else "")]
        body += [text(x0 - 12, y + 29, "words", "end", size=11, fill=TEXT3),
                 text(x0 - 12, y + 63, "register", "end", size=11, fill=TEXT3),
                 text(x0 + 4, y + 63, first, "start", mono=True, size=12)]
        for k in range(3):
            xe = x0 + 4 * cw * (k + 1)
            body += [line(xe, y + 8, xe, y + 44, width=1.6),
                     text(xe - 4, y + 63, bits(trace[k], 5), "end", mono=True, size=12,
                          fill=GREEN if k == 2 and spot == 0 else "")]
    body += [line(530, 255, 552, 255, arrow=True), text(596, 240, r("times x^-1"), "middle", size=11, fill=TEXT3),
             text(596, 259, bits(fixed, 5), "middle", mono=True, size=12, fill=GREEN),
             text(530, 139, "no correction", size=11, fill=TEXT3)]
    body.append(caption(296, "Both ways end at 11001, and the xorout 11111 turns it into the CRC 00110."))
    return svg("The eleven-bit token in three words of four with the filling zero in front and behind, the first starting"
               " from 11101 and the second corrected at the end by one over x, and both ending at 11001", 310, body, W)


# Three loops --------------------------------------------------------------------------------------------------------

def loops():
    t, _, loop, v = basis_facts(512)
    expect("the levels at 512 bits",
           [separate_cost(CRC32, 512)[2], levels(max(row_weights(register_columns(CRC32, 512), 32)) + 1),
            levels(max(row_weights(loop, 32)) + 1), levels(max(row_weights(v, 32))), levels(max(row_weights(t, 32)))],
           [9, 5, 2, 9, 5])
    body = heading("Three circuits for CRC-32 at 512 bits per clock",
                   "Vertical bars are pipeline registers, and the levels are XOR gates in series")

    def bars(xs, y):
        return [s for x in xs for s in (rect(x - 6, y - 24, 12, 48, fill=BG2, stroke=CYAN, width=1.5),
                                        wire([(x - 4, y + 24), (x, y + 17), (x + 4, y + 24)], stroke=CYAN, width=1.5))]

    for y, name, note, colour in ((130, "Direct", "9 levels in one clock", ORANGE),
                                  (260, "Data matrix pipelined", "5 levels in one clock", CYAN),
                                  (390, "New basis", "2 levels in one clock", GREEN)):
        body += [text(30, y - 58, name, size=12, weight_="600"), text(650, y - 58, note, "end", size=12, fill=colour),
                 text(34, y - 8, "word", size=11), line(30, y, 86, y, arrow=True)]
        last = name == "New basis"
        if name == "Direct":
            body += block(90, y - 24, 130, 48, "data matrix")
        else:
            body += block(90, y - 24, 130, 48)
            body += bars([116, 142, 168, 194, 220] if last else [162, 220], y)
            body.append(text(155, y + 40, "data matrix, 9 levels", "middle", size=11))
        body.append(line(226 if name != "Direct" else 220, y, 299, y))
        body += xor_right(320, y - 8)
        body += [line(340, y - 8, 380, y - 8), line(424, y - 8, 500, y - 8, arrow=not last), dot(470, y - 8),
                 wire([(470, y - 8), (470, y - 50), (442, y - 50)]), wire([(338, y - 50), (280, y - 50), (280, y - 16), (299, y - 16)])]
        body += dff(380, y - 20)
        body += block(338, y - 62, 104, 24, "bit-serial loop" if last else "loop matrix")
        if last:
            body.append(line(500, y - 8, 514, y - 8))
            body += block(520, y - 32, 104, 48)
            body += bars([520, 555, 590], y - 8)
            body.append(text(572, y + 32, "output matrix, 5 levels", "middle", size=11))
            body.append(line(624, y - 8, 652, y - 8, arrow=True))
        else:
            body.append(text(508, y - 4, "register", size=11))
    return svg("Three block diagrams: a data matrix and a loop matrix that meet at one register, the same with pipeline"
               " registers after the data matrix, and a third with a two-level loop and an output matrix", 446, body, W)


CHARTS = {
    "fig-53-1-bits-and-words.svg": serial_and_words,
    "fig-53-2-token-gates.svg": token_gates,
    "fig-53-3-byte-matrix.svg": byte_matrix,
    "fig-53-4-gate-growth.svg": gate_growth,
    "fig-53-5-slicing.svg": slicing,
    "fig-53-6-two-pieces.svg": two_pieces,
    "fig-53-7-incomplete-word.svg": incomplete_word,
    "fig-53-8-three-loops.svg": loops,
}


def main():
    ap = argparse.ArgumentParser(description="write the figures of chapter 53")
    ap.add_argument("--out", default=default_out())
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as fh:
            fh.write(draw())
        print(os.path.join(out, name))


if __name__ == "__main__":
    main()
