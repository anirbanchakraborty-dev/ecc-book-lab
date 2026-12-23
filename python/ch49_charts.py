"""Draw the figures of chapter 49 of Error Correction Coding, "Shortened and Quasi-Cyclic Codes".

Needs Python 3.10 or later and nothing beyond the standard library:

    python3 python/ch49_charts.py --out <folder>

Every value drawn comes from ch49_shortened_and_quasi_cyclic_codes.py: the
register states are the states of the simulated circuits, the distances and the
double-error counts are the enumerated ones, and the matrices are built by the
same functions that check them.

The logic gates and flip-flops, the fonts and the page's color tokens come from
ch40_charts.py, which also stops the program at any text that overlaps other
text or leaves the figure. The multiplexer is the usual trapezoid with its
select line at the bottom.
"""

import argparse
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dot, fmt, line, r, rect, svg, text,
                         wire, xor_right)
from ch48_charts import and_right, heading, stages, strip
from ch49_shortened_and_quasi_cyclic_codes import (G4, G10, G15, SHIFTS, bits, circulant, detector, distances,
                                                   drawn_decoder, drawn_encoder, encode, enter, expand, interleave,
                                                   pairs, reverse, rotate, times, xpow)

W = 740


def circle(x: float, y: float, rad: float, fill: str, stroke: str = "none") -> str:
    return f'<circle cx="{fmt(x)}" cy="{fmt(y)}" r="{fmt(rad)}" fill="{fill}" stroke="{stroke}" stroke-width="1.4"/>'


def mux(x: float, y: float) -> list:
    """A two-input multiplexer: inputs at (x, y - 10) for select 1 and (x, y + 10) for 0, output at (x + 24, y)."""
    return [f'<path d="M{fmt(x)} {fmt(y - 24)}L{fmt(x + 24)} {fmt(y - 13)}V{fmt(y + 13)}L{fmt(x)} {fmt(y + 24)}z" '
            f'fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>',
            text(x + 4, y - 6, "1", mono=True, size=10), text(x + 4, y + 14, "0", mono=True, size=10),
            line(x + 12, y + 18.5, x + 12, y + 36), text(x + 12, y + 49, "load", "middle", size=11, fill=CYAN)]


def shortening() -> str:
    sent, trace = encode(0b10110010, 8, G4)
    long, _ = encode(0b10110010, 11, G4)
    x0, cw = 150, 38
    body = heading("A byte sent with the check bits of a longer code",
                   "Three message bits fixed at 0 leave the register at 0000, so the encoder skips them and none is sent.", W)
    full, short = list(bits(long, 15)), list(bits(sent, 12))
    body += [text(x0 + 1.5 * cw, 78, "fixed at 0", "middle", size=11, fill=TEXT3),
             text(x0 + 7 * cw, 78, "message byte", "middle", size=11, fill=CYAN),
             text(x0 + 13 * cw, 78, "check bits", "middle", size=11, fill=ORANGE)]
    body += strip(x0, 86, cw, "(15,11) codeword", full, range(3, 11), CYAN)
    body += strip(x0 + 3 * cw, 146, cw, "", short, range(8), CYAN)
    body.append(text(x0 - 10, 162, "(12,8) codeword", "end", size=11, fill=TEXT3))
    for i in (3, 15):
        body.append(line(x0 + i * cw, 113, x0 + i * cw, 142, stroke=TEXT3, dash="3 3"))
    body += strip(x0, 206, cw, "register, 15 bits", ["0000"] * 3 + [bits(s, 4) for s in trace], [10], GREEN)
    body += strip(x0 + 3 * cw, 246, cw, "", [bits(s, 4) for s in trace], [7], GREEN)
    body.append(text(x0 - 10, 262, "register, 12 bits", "end", size=11, fill=TEXT3))
    body.append(text(x0 + 11 * cw + 10, 242, "the check bits", size=11, fill=GREEN))
    return svg("The codeword 000101100100111 above the shortened codeword 101100100111, with the register states of the"
               " encoder for both, which agree from the fourth clock of the longer one", 286, body, W)


def distance() -> str:
    body = heading("Minimum distance as a length-31 code is shortened",
                   "The distance can only stay or rise as message bits are removed, and it stops at the weight of g.", W)
    x0, y0, sx, sy = 80, 330, 29, 22
    for d in range(3, 13, 2):
        y = y0 - (d - 2) * sy
        body += [line(x0, y, x0 + 21.6 * sx, y, stroke=TEXT3, width=0.5, dash="2 4"),
                 text(x0 - 10, y + 4, str(d), "end", mono=True, size=11)]
    body += [line(x0, y0, x0 + 21.6 * sx, y0), line(x0, y0, x0, y0 - 10 * sy)]
    for k in range(1, 22, 2):
        body.append(text(x0 + k * sx, y0 + 18, str(k), "middle", mono=True, size=11))
    body += [text(x0 + 11 * sx, y0 + 40, "message bits kept", "middle", size=12),
             text(x0, 72, "minimum distance", "middle", size=11)]
    for g, k, colour, label, lx, ly in ((G15, 16, ORANGE, "from the (31,16) code, g of weight 11", 6.2, 8.5),
                                        (G10, 21, CYAN, "from the (31,21) code, g of weight 7", 13.2, 4)):
        values = distances(k, g)
        pts = [(x0 + (i + 1) * sx, y0 - (d - 2) * sy) for i, d in enumerate(values)]
        body.append(f'<polyline points="{" ".join(f"{fmt(a)},{fmt(b)}" for a, b in pts)}" fill="none" stroke="{colour}"'
                    f' stroke-width="1.6"/>')
        body += [circle(a, b, 4, colour) if colour == CYAN else rect(a - 4, b - 4, 8, 8, fill=colour, stroke=colour)
                 for a, b in pts]
        body.append(text(x0 + lx * sx, y0 - (ly - 2) * sy, label, size=12, fill=colour))
    return svg("Minimum distance against the number of message bits kept, for shortened codes of a (31,16) code and of a"
               " (31,21) code", 386, body, W)


def timing() -> str:
    y = 0b001100100111
    fires = bits(*detector(15, G4, 1), 4)
    low = [bits(s, 4) for s in enter(y, 12, G4, 1)] + [bits(xpow(e, G4), 4) for e in (12, 13, 14)]
    good = [bits(s, 4) for s in enter(y, 12, G4, xpow(3, G4))]
    if low[14] != fires or good[11] != fires or fires in low[:14]:
        raise SystemExit("the detector state no longer arrives where the figure says")
    x0, cw = 126, 40
    body = heading("The register of the longer code runs three clocks late",
                   f"The first bit of 001100100111 is wrong, and the detector waits for the state {fires}.", W)
    body += strip(x0, 64, cw, "clock", list(range(1, 16)))
    body += strip(x0, 98, cw, "received bit", list(bits(y, 12)), [0], ORANGE)
    body += strip(x0, 146, cw, "entry at stage 0", low, [14], GREEN)
    body += strip(x0, 206, cw, "entry at stage 3", good, [11], GREEN)
    x12 = x0 + 12 * cw
    body += [line(x12, 92, x12, 250, stroke=TEXT3, dash="4 3"),
             text(x12 - 6, 268, "the first bit is about to leave the buffer", "end", size=11, fill=TEXT3),
             text(x0 + 15 * cw, 188, "three clocks too late", "end", size=11, fill=GREEN),
             text(x12 + 8, 222, "on time", size=11, fill=GREEN)]
    return svg("Register states for the received word 001100100111 with the bits entering at stage 0 and at stage 3,"
               " showing the state 1001 after clock 15 and after clock 12", 284, body, W)


def decoder() -> str:
    if drawn_decoder(0b001100100111)[:2] != (0b101100100111, 0):
        raise SystemExit("the drawn decoder no longer corrects the example")
    o = 34
    body = heading("A decoder for the (12,8) code",
                   "load is 1 for the first 12 clocks and correct is 1 for the next 12.", W)
    a, b, c = 60 + o, 202 + o, 275 + o
    body += [text(20, a - 9, "received bits", size=11), line(20, a, 200, a), rect(200, a - 20, 300, 40),
             text(350, a + 4, "buffer, 12 stages", "middle"), line(500, a, 619, a),
             *xor_right(640, a + 8), line(660, a + 8, 728, a + 8, arrow=True),
             text(728, a - 3, "corrected", "end", size=11)]
    body += [dot(140, a), wire([(140, a), (140, 122 + o), (410, 122 + o)]), text(364, 142 + o, "load", "end", size=11, fill=CYAN),
             line(370, 138 + o, 410, 138 + o), and_right(430, 130 + o),
             wire([(450, 130 + o), (465, 130 + o), (465, b - 8), (479, b - 8)])]
    body += [line(125, b, 150, b), wire([(194, b), (204, b), (204, b - 8), (224, b - 8)]), line(265, b, 290, b),
             line(334, b, 380, b), wire([(424, b), (452, b), (452, b + 8), (479, b + 8)]), line(520, b, 560, b),
             wire([(604, b), (628, b), (628, 306 + o), (645, 306 + o)]), dot(628, c),
             wire([(628, c), (68, c), (68, b + 8), (84, b + 8)]), dot(214, c), wire([(214, c), (214, b + 8), (224, b + 8)])]
    body += xor_right(104, b) + xor_right(245, b) + xor_right(500, b) + stages([150, 290, 380, 560], b - 12, "s")
    for x, y, inverted in ((438, 318, True), (357, 330, True), (199, 342, False)):
        end = 638 if inverted else 645
        body += [dot(x, b), wire([(x, b), (x, y + o), (end, y + o)])]
        if inverted:
            body.append(circle(641.5, y + o, 3.5, "none", "currentColor"))
    body += [text(600, 360 + o, "correct", "end", size=11, fill=CYAN), line(606, 354 + o, 645, 354 + o),
             f'<path d="M645 {299 + o}H658A31 31 0 0 1 658 {361 + o}H645z" fill="{BG2}" stroke="currentColor"'
             f' stroke-width="1.5"/>', line(689, 330 + o, 710, 330 + o), dot(710, 330 + o),
             wire([(710, 330 + o), (710, 106 + o), (590, 106 + o), (590, a + 16), (619, a + 16)]),
             wire([(710, 330 + o), (710, 388 + o), (48, 388 + o), (48, b - 8), (84, b - 8)]),
             text(400, 382 + o, "correction h", "middle", size=11, fill=ORANGE)]
    return svg("Gate-level decoder: received bits pass through an AND gate with load into the XOR gate before stage 3, a"
               " five-input AND gate detects the state 1001 while correct is 1, and its output is added to the leaving bit"
               " and to the input of stage 0", 436, body, W)


def double_errors() -> str:
    data = [(n, *pairs(n, 15, G4)) for n in range(5, 16)]
    body = heading("Double errors in the codes shortened from the (15,11) code",
                   "Green pairs leave the register nonzero and are reported. Orange pairs end in a wrong codeword.", W)
    x0, y0, sy, step = 76, 350, 2.4, 58
    for v in (0, 25, 50, 75, 100):
        body += [line(x0, y0 - v * sy, x0 + 11 * step, y0 - v * sy, stroke=TEXT3, width=0.5, dash="2 4" if v else ""),
                 text(x0 - 8, y0 - v * sy + 4, str(v), "end", mono=True, size=11)]
    for i, (n, total, seen) in enumerate(data):
        x = x0 + i * step + 12
        body += [rect(x, y0 - seen * sy, 34, seen * sy, fill=GREEN, stroke=GREEN),
                 rect(x, y0 - total * sy, 34, (total - seen) * sy, fill=BG2, stroke=ORANGE, width=1.4),
                 text(x + 17, y0 - total * sy - 6, str(total), "middle", mono=True, size=11, fill=ORANGE),
                 text(x + 17, y0 + 16, f"{n},{n - 4}", "middle", mono=True, size=11),
                 text(x + 17, y0 + 34, str(seen), "middle", mono=True, size=11, fill=GREEN)]
    body += [text(x0 + 5.5 * step, y0 + 56, "length and message bits, with the number reported below", "middle"),
             text(x0 - 8, 72, "pairs", "end", size=11)]
    return svg("Bar chart of the double errors in the shortened codes of lengths 5 to 15, split into those that end with a"
               " nonzero register and those that end in a wrong codeword", 420, body, W)


def sections() -> str:
    u, v = 0b100, times(0b100, 0b011, 3)
    body = heading("One codeword of the (6,3) code, in two orders",
                   "Rotating each section by one place is the same as rotating the interleaved word by two.", W)
    cw = 40

    def pair(x: float, y: float, a: int, b: int) -> list:
        return (strip(x, y, cw, "", list(bits(a, 3)), range(3), CYAN)
                + strip(x + 3 * cw + 20, y, cw, "", list(bits(b, 3)), range(3), ORANGE))

    def mixed(x: float, y: float, a: int, b: int) -> list:
        out = []
        for i, ch in enumerate(bits(interleave(a, b, 3), 6)):
            out += strip(x + i * cw, y, cw, "", [ch], [0], ORANGE if i % 2 else CYAN)
        return out

    left, right = 50, 440
    a, b = rotate(u, 3), rotate(v, 3)
    body += [text(left + 1.5 * cw, 80, "message section", "middle", size=11, fill=CYAN),
             text(left + 4.5 * cw + 20, 80, "check section", "middle", size=11, fill=ORANGE),
             text(right + 3 * cw, 80, "interleaved", "middle", size=11, fill=TEXT3)]
    body += pair(left, 90, u, v) + mixed(right, 90, u, v) + pair(left, 180, a, b) + mixed(right, 180, a, b)
    body += [line(330, 101.5, 424, 101.5, arrow=True), line(330, 191.5, 424, 191.5, arrow=True),
             line(left + 3 * cw + 10, 120, left + 3 * cw + 10, 174, arrow=True),
             text(left + 3 * cw + 22, 150, "each by one place", size=11),
             line(right + 3 * cw, 120, right + 3 * cw, 174, arrow=True),
             text(right + 3 * cw + 12, 150, "by two places", size=11)]
    return svg("The codeword 100 101 and its interleaved form 110001, above the codeword 001 011 and its interleaved form"
               " 000111", 222, body, W)


def matrix(x0: float, y0: float, blocks: list, cw: float = 34) -> list:
    """A row of 4 by 4 blocks, with the ones of each circulant marked."""
    body = []
    for j, rows in enumerate(blocks):
        x = x0 + j * (4 * cw + 14)
        for i, row in enumerate(rows):
            for k, ch in enumerate(bits(row, 4)):
                on = ch == "1"
                body += [rect(x + k * cw, y0 + i * 28, cw, 28, fill=BG2 if on else "none", stroke=TEXT3, width=0.8),
                         text(x + (k + 0.5) * cw, y0 + i * 28 + 18, ch, "middle", mono=True, size=12,
                              fill=(GREEN if len(set(rows)) and all(bits(q, 4).count("1") == 1 for q in rows) else ORANGE)
                              if on else TEXT3)]
    return body


def circulants() -> str:
    one, a, back = circulant(1, 4), circulant(7, 4), circulant(reverse(7, 4), 4)
    body = heading("Generator and check matrix of the (8,4) code",
                   "Each row of a block is the row above it moved one place to the right.", W)
    body += matrix(50, 86, [one, a]) + matrix(406, 86, [back, one])
    for x, s in ((50 + 68, "identity"), (50 + 218, r("C(x^2 + x + 1)")), (406 + 68, r("C(x^3 + x^2 + 1)")), (406 + 218, "identity")):
        body.append(text(x, 78, s, "middle", size=11, fill=TEXT3))
    body += [text(50 + 143, 222, "generator matrix", "middle"), text(406 + 143, 222, "check matrix", "middle")]
    return svg("Two four by eight matrices, each made of an identity block and a four by four circulant block", 240, body, W)


def encoder() -> str:
    if any(drawn_encoder(u)[0] != u << 4 | times(u, 7, 4) for u in range(16)):
        raise SystemExit("the drawn encoder no longer computes the parity")
    y = 150
    body = heading("An encoder for the (8,4) code",
                   "load is 1 for four clocks, in which the message enters and is sent, and 0 for the four check bits.", W)
    body += [text(20, y - 19, "message", size=11), line(20, y - 10, 110, y - 10), dot(80, y - 10)] + mux(110, y)
    xs = [180, 280, 380, 480]
    body += [line(134, y, 180, y), line(224, y, 280, y), line(324, y, 380, y), line(424, y, 480, y)]
    body += stages(xs, y - 12, "s")
    body += [wire([(524, y), (560, y), (560, 78), (96, 78), (96, y + 10), (110, y + 10)]), dot(542, y),
             wire([(542, y), (542, 252), (569, 252)]), dot(452, y), wire([(452, y), (452, 260), (569, 260)]), dot(352, y),
             wire([(352, y), (352, 268), (569, 268)]), *xor_right(590, 260), text(590, 240, "check", "middle", size=11, fill=ORANGE)]
    body += mux(650, 250) + [wire([(610, 260), (650, 260)]), line(674, 250, 728, 250, arrow=True), text(728, 241, "sent", "end", size=11),
                             wire([(80, y - 10), (80, 316), (632, 316), (632, 240), (650, 240)])]
    return svg("A ring of four flip-flops with a multiplexer at its input and an XOR gate on stages 1, 2 and 3, followed by"
               " an output multiplexer", 336, body, W)


def qc_ldpc() -> str:
    m = 5
    big = expand(SHIFTS, m)
    body = heading("Six numbers stand for a matrix of 150 entries",
                   "Each number s of the table is replaced by the 5 by 5 circulant of the single power x^s.", W)
    for i, row in enumerate(SHIFTS):
        for j, s in enumerate(row):
            body += [rect(50 + j * 44, 130 + i * 44, 44, 44, stroke=TEXT3, width=1),
                     text(72 + j * 44, 157 + i * 44, str(s), "middle", mono=True, size=14, fill=CYAN)]
    body += [text(116, 118, "exponents", "middle", size=11, fill=TEXT3), line(200, 174, 262, 174, arrow=True)]
    x0, y0, c = 284, 70, 21
    for i, row in enumerate(big):
        for j, ch in enumerate(bits(row, 15)):
            x, y = x0 + j * c + j // m * 12, y0 + i * c + i // m * 12
            body.append(circle(x + c / 2, y + c / 2, 6, GREEN) if ch == "1" else circle(x + c / 2, y + c / 2, 1.3, TEXT3))
    for i in range(2):
        for j in range(3):
            body.append(rect(x0 + j * (m * c + 12), y0 + i * (m * c + 12), m * c, m * c, stroke=TEXT3, width=0.8))
    body.append(text(x0 + 169.5, 312, "check matrix, 10 rows and 15 columns", "middle"))
    return svg("A two by three table of exponents and the ten by fifteen check matrix it stands for, with one dot for each of"
               " its 30 ones", 328, body, W)


CHARTS = {
    "fig-49-1-shortening.svg": shortening,
    "fig-49-2-distance.svg": distance,
    "fig-49-3-timing.svg": timing,
    "fig-49-4-decoder.svg": decoder,
    "fig-49-5-double-errors.svg": double_errors,
    "fig-49-6-sections.svg": sections,
    "fig-49-7-circulants.svg": circulants,
    "fig-49-8-encoder.svg": encoder,
    "fig-49-9-exponent-table.svg": qc_ldpc,
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=default_out())
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as fh:
            fh.write(draw())
        print(os.path.join(out, name))


if __name__ == "__main__":
    main()
