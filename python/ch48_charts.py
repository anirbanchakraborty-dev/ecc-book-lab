"""Write the eight figures of chapter 48 of Error Correction Coding as SVG files.

    python3 python/ch48_charts.py
    python3 python/ch48_charts.py --out figures

Every value drawn comes from ch48_encoding_and_syndrome_circuits.py: the states
of the two encoders for the message 1101, the states of the two syndrome
registers for the received word 1111001, the syndromes of the seven single
errors, the search of the error-trapping decoder, and the counts of trapped
patterns. The circuits use the distinctive-shape gates of ANSI/IEEE Std 91-1984,
and every stage is a D flip-flop with a clock wedge. The drawing functions come
from ch40_charts.py, which also stops the program at any text that overlaps other
text or runs past the edge. Inside the hub that holds both this repository and
the book's website, the default output folder is the site's figure folder for the
book. In a clone of this repository alone it is a folder named figures in the
working directory.
"""

import argparse
import math
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, TEXT3, bus_mark, default_out, dff, dot, fmt, line, r, rect, sub, svg,
                         text, wire, xor_left, xor_right)
from ch48_encoding_and_syndrome_circuits import (CODES, G15_7, HAMMING, bits, detector, encode, encode_h, load, rem,
                                                 rotate, trap_census, trap_low, weight, word)

W = 680


def and_left(cx: float, cy: float) -> str:
    """An AND gate pointing left: inputs end at cx + 20, at cy - 8 and cy + 8, output at cx - 20."""
    return (f'<path d="M{fmt(cx + 20)} {fmt(cy - 16)}H{fmt(cx - 4)}A16 16 0 0 0 {fmt(cx - 4)} {fmt(cy + 16)}'
            f'H{fmt(cx + 20)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')


def and_right(cx: float, cy: float) -> str:
    """An AND gate pointing right: inputs end at cx - 20, at cy - 8 and cy + 8, output at cx + 20."""
    return (f'<path d="M{fmt(cx - 20)} {fmt(cy - 16)}H{fmt(cx + 4)}A16 16 0 0 1 {fmt(cx + 4)} {fmt(cy + 16)}'
            f'H{fmt(cx - 20)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')


def heading(title: str, note: str, w: int = W) -> list:
    return [text(w / 2, 24, title, "middle", size=13, weight_="600"),
            text(w / 2, 44, note, "middle", fill=TEXT3, size=12)]


def strip(x0: float, y: float, cw: float, label: str, values: list, marks=(), colour: str = GREEN) -> list:
    """One labelled row of boxes, the marked ones drawn in the given colour."""
    body = [text(x0 - 10, y + 16, label, "end", fill=TEXT3, size=11)]
    for i, v in enumerate(values):
        hot = i in marks
        body += [rect(x0 + i * cw, y, cw, 23, fill=BG2 if hot else "none", stroke=colour if hot else TEXT3,
                      width=1.4 if hot else 0.8),
                 text(x0 + (i + 0.5) * cw, y + 16, str(v), "middle", mono=True, size=11, fill=colour if hot else "")]
    return body


def stages(xs: list, y: float, name: str) -> list:
    body = []
    for k, x in enumerate(xs):
        body += dff(x, y)
        body.append(text(x + 22, y - 8, sub(name, str(k)), "middle", size=12, weight_="600"))
    return body


# The two encoders ----------------------------------------------------------------------------------

def encoder() -> str:
    y, wy = 150, 162
    body = heading(r("The dividing encoder for g(x) = x^3 + x + 1"),
                   "The message enters at the high end, and the switch sends it on at the same time")
    body += [wire([(480, 82), (100, 82), (100, wy), (140, wy)]), dot(215, 82),
             wire([(215, 82), (215, 154), (229, 154)]), wire([(184, wy), (205, wy), (205, 170), (229, 170)]),
             line(270, wy, 300, wy), line(344, wy, 420, wy),
             wire([(464, wy), (600, wy), (600, 98), (581, 98)]), dot(570, wy), line(570, wy, 570, 215),
             line(660, 82, 581, 82), dot(630, 82), line(630, 82, 630, 215),
             line(540, 90, 520, 90), wire([(530, 60), (530, 74), (520, 74)]),
             line(600, 245, 600, 274, arrow=True)]
    body += xor_right(250, wy) + xor_left(560, 90)
    body.append(and_left(500, 82))
    body += stages([140, 300, 420], y, "s")
    body += [f'<path d="M545 215H655L635 245H565z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>',
             text(600, 235, "switch", "middle", size=11), line(520, 230, 555, 230),
             text(514, 234, "send", "end", size=11, fill=CYAN), text(530, 56, "send", "middle", size=11, fill=CYAN),
             text(656, 70, "message", "end", size=11), text(600, 290, "codeword", "middle", size=11),
             text(290, 74, "feedback f", "middle", size=11, fill=TEXT3),
             text(30, 250, "send = 1 for the first 4 clocks: the message goes out and is divided.", size=11, fill=TEXT3),
             text(30, 270, "send = 0 for the last 3 clocks: the register empties into the line.", size=11,
                  fill=TEXT3)]
    return svg("A three-stage encoder in which the message joins the feedback after the last stage, an AND gate can switch"
               " the feedback off, and a multiplexer sends first the message and then the register", 304, body, W)


def encoder_timeline() -> str:
    sent, trace = encode(0b1101, 4, HAMMING)
    out = [int(b) for b in bits(sent, 7)]
    before = [0] + trace[:-1]
    f = [((before[t] >> 2) ^ out[t]) if t < 4 else 0 for t in range(7)]
    if bits(sent, 7) != "1101001":
        raise SystemExit("the encoder's output changed")
    x0, cw = 170, 66
    body = heading("The message 1101 through the encoder, one column for each clock",
                   "Four clocks carry the message and three carry the register, with no clock between them")
    body += strip(x0, 66, cw, "clock", list(range(1, 8)))
    body += strip(x0, 98, cw, "send", [1] * 4 + [0] * 3, range(4), CYAN)
    body += strip(x0, 130, cw, "message bit", out[:4] + ["-"] * 3)
    body += strip(x0, 162, cw, "feedback f", f)
    body += strip(x0, 194, cw, "register before", [bits(s, 3) for s in before], [4])
    body += strip(x0, 226, cw, "register after", [bits(s, 3) for s in trace], [3])
    body += strip(x0, 258, cw, "sent", out, [4, 5, 6])
    body.append(text(W / 2, 306, "After clock 4 the register holds the remainder 001, and clocks 5, 6 and 7 send it.",
                     "middle", size=11, fill=TEXT3))
    return svg("A table of seven clocks showing the message 1101 being sent while the register divides it, then the"
               " remainder 001 being sent from the register", 320, body, W)


def check_encoder() -> str:
    sent, trace = encode_h(0b1101, 4, 7, 0b10111)
    if bits(sent, 7) != "1101001":
        raise SystemExit("the check-polynomial encoder's output changed")
    y, wy = 140, 152
    body = heading(r("The encoder for h(x) = x^4 + x^2 + x + 1"),
                   "The register starts with the message in its stages, and each new bit is a sum of old ones")
    body += [wire([(300, 92), (90, 92), (90, wy), (120, wy)]), line(420, 84, 341, 84),
             line(164, wy, 240, wy), line(284, wy, 360, wy), line(404, wy, 480, wy),
             line(524, wy, 640, wy, arrow=True),
             dot(560, wy), wire([(560, wy), (560, 76), (461, 76)]),
             dot(470, wy), wire([(470, wy), (470, 92), (461, 92)]),
             dot(350, wy), wire([(350, wy), (350, 100), (341, 100)])]
    body += xor_left(440, 84) + xor_left(320, 92)
    for k, x in enumerate([120, 240, 360, 480]):
        body += dff(x, y)
        body.append(text(x + 22, 208, f"stage {k}", "middle", size=11, fill=TEXT3))
    body += [text(612, 143, "codeword", "middle", size=11), text(195, 84, "new bit", "middle", size=11, fill=TEXT3)]
    body += strip(170, 230, 66, "clock", list(range(1, 8)))
    body += strip(170, 262, 66, "register before", [bits(s, 4) for s in trace[:7]], [0])
    body += strip(170, 294, 66, "sent", list(bits(sent, 7)), [4, 5, 6])
    return svg("A four-stage register whose last three stages feed two XOR gates back to stage 0, with its states while it"
               " sends the codeword 1101001", 332, body, W)


# Syndromes -----------------------------------------------------------------------------------------

def syndrome_registers() -> str:
    y7 = 0b1111001
    low, high = (load(y7, 7, HAMMING, e) for e in ("low", "high"))
    if (low[-1], high[-1]) != (rem(y7, HAMMING), rem(y7 << 3, HAMMING)):
        raise SystemExit("a syndrome register no longer agrees with the division")
    body = heading("Two places for the received word to enter the same register",
                   "Both rows of states come from the received word 1111001")
    y, wy, ry = 130, 142, 88
    body += [text(30, 74, "Low-end entry", size=12, weight_="600"),
             line(40, wy + 8, 129, wy + 8), text(40, wy + 0, "received", size=11),
             wire([(524, wy), (560, wy), (560, ry), (110, ry), (110, wy - 8), (129, wy - 8)]),
             line(170, wy, 200, wy), dot(275, ry), wire([(275, ry), (275, wy - 8), (289, wy - 8)]),
             wire([(244, wy), (264, wy), (264, wy + 8), (289, wy + 8)]), line(330, wy, 360, wy),
             line(404, wy, 480, wy)]
    body += xor_right(150, wy) + xor_right(310, wy) + stages([200, 360, 480], y, "s")
    body += strip(170, 200, 60, "after each clock", [bits(s, 3) for s in low], [6])
    body.append(text(600, 216, r("y mod g"), size=11, fill=GREEN))
    y, wy, ry = 320, 332, 278
    body += [line(30, 242, W - 30, 242, stroke=TEXT3, width=0.6), text(30, 264, "High-end entry", size=12, weight_="600"),
             line(650, ry - 8, 561, ry - 8), text(650, ry - 15, "received", "end", size=11),
             wire([(524, wy), (590, wy), (590, ry + 8), (561, ry + 8)]),
             wire([(520, ry), (150, ry), (150, wy), (200, wy)]), dot(275, ry),
             wire([(275, ry), (275, wy - 8), (289, wy - 8)]),
             wire([(244, wy), (264, wy), (264, wy + 8), (289, wy + 8)]), line(330, wy, 360, wy),
             line(404, wy, 480, wy)]
    body += xor_left(540, ry) + xor_right(310, wy) + stages([200, 360, 480], y, "s")
    body += strip(170, 390, 60, "after each clock", [bits(s, 3) for s in high], [6], ORANGE)
    body.append(text(600, 406, r("x^3 y mod g"), size=11, fill=ORANGE))
    return svg("Two three-stage dividing registers, one with the received bits entering an XOR before stage 0 and one with"
               " them entering an XOR after stage 2, with the seven states of each", 428, body, W)


def syndrome_cycle() -> str:
    body = heading("One clock with a zero input moves a syndrome one step around its ring",
                   "Outside each ring stands the position of the single error that has this syndrome")
    for cx, entry, colour in ((180, "low", GREEN), (500, "high", ORANGE)):
        cy, rad, fire = 198, 82, detector(7, HAMMING, 1, entry)
        body.append(f'<circle cx="{cx}" cy="{cy}" r="{rad}" fill="none" stroke="{TEXT3}" stroke-width="1"/>')
        for i in range(7):
            s = load(1 << i, 7, HAMMING, entry)[-1]
            a = -math.pi / 2 + 2 * math.pi * i / 7
            x, yy = cx + rad * math.cos(a), cy + rad * math.sin(a)
            hot = s in fire
            body += [rect(x - 19, yy - 11, 38, 22, fill=BG2, stroke=colour if hot else "currentColor",
                          width=1.8 if hot else 0.8, rx=3),
                     text(x, yy + 4, bits(s, 3), "middle", mono=True, size=12, fill=colour if hot else "",
                          weight_="600" if hot else ""),
                     text(cx + 1.42 * rad * math.cos(a), cy + 1.36 * rad * math.sin(a) + 4, r(f"x^{i}"), "middle",
                          size=12, fill=colour if hot else TEXT3)]
            b = a + math.pi / 7
            tx, ty = -math.sin(b), math.cos(b)
            px, py = cx + rad * math.cos(b), cy + rad * math.sin(b)
            body.append(line(px - 3 * tx, py - 3 * ty, px + 4 * tx, py + 4 * ty, arrow=True))
        body += [text(cx, cy - 2, f"{entry}-end", "middle", size=12, weight_="600"),
                 text(cx, cy + 14, "entry", "middle", size=12, weight_="600"),
                 text(cx, 344, "the decoder acts at " + bits(max(fire), 3), "middle", size=11, fill=colour)]
    return svg("Two rings of the seven nonzero states of the register for x^3 + x + 1, labelled with the error position"
               " each state belongs to, for low-end and for high-end entry", 358, body, W)


# The decoders --------------------------------------------------------------------------------------

def meggitt_blocks() -> str:
    body = heading("The Meggitt decoder", "The detector looks at the syndrome and answers for one position only")
    body += [wire([(30, 100), (200, 100)]), dot(80, 100), wire([(80, 100), (80, 207), (129, 207)]),
             line(170, 215, 200, 215), line(420, 100, 539, 100), line(580, 108, 650, 108, arrow=True),
             line(310, 240, 310, 285), *bus_mark(310, 262, 0)[:1],
             line(420, 299, 440, 299), wire([(430, 338), (430, 315), (440, 315)]),
             wire([(480, 307), (520, 307), (520, 116), (539, 116)]), dot(520, 307),
             wire([(520, 307), (520, 380), (100, 380), (100, 223), (129, 223)])]
    body += xor_right(560, 108) + xor_right(150, 215)
    body.append(and_right(460, 307))
    for y, h, a, b in ((75, 50, "buffer", "n stages, leftmost symbol first out"),
                       (190, 50, "syndrome register", "r stages, divides by g(x)"),
                       (285, 44, "detector", "1 when the syndrome is on the list")):
        body += [rect(200, y, 220, h, fill=BG2, width=1.5, rx=4),
                 text(310, y + h / 2 - 3, a, "middle", size=12, weight_="600"),
                 text(310, y + h / 2 + 13, b, "middle", size=10, fill=TEXT3)]
    body += [text(30, 90, "received", size=11), text(650, 98, "corrected", "end", size=11),
             text(322, 266, "r bits", size=11, fill=TEXT3),
             text(530, 216, "1 = this symbol", size=11, fill=GREEN), text(530, 232, "is wrong", size=11, fill=GREEN),
             text(430, 352, "correct", "middle", size=11, fill=CYAN),
             text(250, 372, "the same 1 removes the error from the syndrome", "middle", size=11, fill=GREEN),
             text(30, 410, "correct = 0 for the first n clocks: the word is loaded and the detector is ignored.", size=11,
                  fill=TEXT3),
             text(30, 430, "correct = 1 for the next n clocks: the word leaves the buffer and is corrected.", size=11,
                  fill=TEXT3)]
    return svg("Block diagram of the Meggitt decoder: a buffer, a syndrome register and a detector whose output, once an AND gate lets it through, corrects"
               " the symbol leaving the buffer and returns to the syndrome register", 444, body, W)


def trapping_window() -> str:
    c = encode(0b1011001, 7, G15_7)[0]
    err = word((13, 4))
    out, i, _, seen = trap_low(c ^ err, 15, G15_7, 2)
    if out != c or i != 2:
        raise SystemExit("the trapping example changed")
    x0, cw = 130, 27
    body = heading("Rotating two errors of the (15,7) code into the trap",
                   "The syndrome is the error itself once both errors lie in the eight lowest positions")
    for p in range(15):
        body.append(text(x0 + (14 - p + 0.5) * cw, 78, str(p), "middle", mono=True, size=10, fill=TEXT3))
    body += [text(x0 - 10, 78, "position", "end", size=11, fill=TEXT3),
             text(604, 78, "syndrome", "middle", size=11, fill=TEXT3)]
    for row, s in enumerate(seen):
        y, e = 92 + 50 * row, rotate(err, 15, row)
        body.append(text(x0 - 10, y + 17, f"rotation {row}", "end", size=11))
        for p in range(15):
            hot = e >> p & 1
            body.append(rect(x0 + (14 - p) * cw, y, cw, 25, fill=BG2 if p < 8 else "none", stroke=TEXT3, width=0.8))
            if hot:
                body.append(text(x0 + (14 - p + 0.5) * cw, y + 17, "1", "middle", mono=True, size=12, fill=ORANGE,
                                 weight_="600"))
        done = weight(s) <= 2
        body += [text(604, y + 12, bits(s, 8), "middle", mono=True, size=12, fill=GREEN if done else "",
                      weight_="600" if done else ""),
                 text(604, y + 27, f"weight {weight(s)}", "middle", size=10, fill=GREEN if done else TEXT3)]
    body += [wire([(x0 + 7 * cw, 232), (x0 + 7 * cw, 238), (x0 + 15 * cw, 238), (x0 + 15 * cw, 232)], stroke=GREEN),
             text(x0 + 11 * cw, 254, "the trap: r = 8 lowest positions", "middle", size=11, fill=GREEN),
             text(x0 + 3.5 * cw, 254, "k = 7 positions", "middle", size=11, fill=TEXT3)]
    return svg("Fifteen positions drawn three times, with errors at 13 and 4, then 14 and 5, then 0 and 6, where both lie"
               " in the eight lowest positions and the syndrome equals the error", 268, body, W)


def trapped_share() -> str:
    body = heading("Correctable error patterns that error trapping catches",
                   "Every pattern of at most t errors was tried on every rotation")
    x0, full = 200, 330
    for row, (n, g, t) in enumerate(CODES):
        k = n - (g.bit_length() - 1)
        total, caught, *_ = trap_census(n, g, t)
        y, all_ = 66 + row * 36, total == caught
        colour = GREEN if all_ else ORANGE
        if all_ != (n > t * k):
            raise SystemExit("the condition n > tk no longer matches the count")
        body += [text(x0 - 12, y + 16, f"({n},{k}), t = {t}", "end", size=12),
                 rect(x0, y, full, 22, stroke=TEXT3, width=0.6),
                 rect(x0, y, full * caught / total, 22, fill=colour, stroke="none", width=0),
                 text(x0 + full + 12, y + 16, f"{caught} of {total}", size=12, fill=colour)]
    body.append(text(W / 2, 300, "Green bars have n greater than tk, and orange bars do not.", "middle", size=11,
                     fill=TEXT3))
    return svg("Bars for six cyclic codes giving the share of correctable error patterns caught by error trapping, full for"
               " the three codes with n greater than tk", 314, body, W)


CHARTS = {
    "fig-48-1-dividing-encoder.svg": encoder,
    "fig-48-2-encoder-timeline.svg": encoder_timeline,
    "fig-48-3-check-polynomial-encoder.svg": check_encoder,
    "fig-48-4-syndrome-registers.svg": syndrome_registers,
    "fig-48-5-syndrome-rings.svg": syndrome_cycle,
    "fig-48-6-meggitt-decoder.svg": meggitt_blocks,
    "fig-48-7-trapping-window.svg": trapping_window,
    "fig-48-8-trapped-share.svg": trapped_share,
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
