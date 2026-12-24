"""Write the nine figures of chapter 55 of Error Correction Coding as SVG files.

    python3 python/ch55_charts.py
    python3 python/ch55_charts.py --out figures

Every value drawn comes from ch55_interleaving.py: the slots in which the
symbols of each word travel, the failure probability on a channel with memory,
and the memory and burst limit of the two kinds of interleaver. The register
uses the distinctive-shape gates of ANSI/IEEE Std 91-1984. The drawing
functions come from ch40_charts.py and ch48_charts.py, and the first of them
also stops the program at any text that overlaps other text or runs past the
edge. Inside the hub that holds both this repository and the book's website,
the default output folder is the site's figure folder for the book. In a clone
of this repository alone it is a folder named figures in the working directory.
"""

import argparse
import math
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dot, line, r, rect, svg, text, wire,
                         xor_right)
from ch48_charts import heading
from ch55_interleaving import G7, block_slot, bits, branch_slot, failure, most_hits, spread, word_slots

W = 680
VIOLET = "var(--violet,#6b3fa0)"
HUES = (CYAN, GREEN, ORANGE, VIOLET)
NAMES = "ABCDEFG"


def expect(what: str, computed, drawn) -> None:
    if computed != drawn:
        raise SystemExit(f"{what} changed: computed {computed}, the figure draws {drawn}")


def caption(y: float, s: str) -> str:
    return text(W / 2, y, s, "middle", size=11, fill=TEXT3)


def stream(x0: float, y: float, cw: float, symbols: list, hurt=()) -> list:
    """One box for each slot, holding a word's letter and the number of a symbol, and tinted when hurt."""
    body = []
    for t, symbol in enumerate(symbols):
        hue = TEXT3
        if symbol:
            word, place = symbol
            hue = HUES[word] if word < 4 else TEXT3
        body.append(rect(x0 + t * cw, y, cw, 24, fill=BG2 if t in hurt else "none", stroke=TEXT3, width=0.8))
        if symbol:
            body.append(text(x0 + (t + 0.5) * cw, y + 16, f"{NAMES[word]}{place}", "middle", mono=True, size=10,
                             fill=hue, weight_="600"))
    if hurt:
        body.append(rect(x0 + min(hurt) * cw, y - 3, (max(hurt) - min(hurt) + 1) * cw, 30, stroke=RED, width=2, rx=3))
    return body


def grid(x0: float, y0: float, cw: float, ch: float, hurt: set, colour: str = RED) -> list:
    """The array of four words of seven symbols, each box holding its slot."""
    body = []
    for a in range(4):
        for c in range(7):
            t = block_slot(a, c, 4)
            hot = t in hurt
            body += [rect(x0 + c * cw, y0 + a * ch, cw, ch, fill=BG2 if hot else "none", stroke=TEXT3, width=0.8),
                     text(x0 + (c + 0.5) * cw, y0 + (a + 0.5) * ch + 4, str(t), "middle", mono=True, size=11,
                          fill=colour if hot else "", weight_="600" if hot else "")]
    for a in range(4):
        for c in range(7):
            if block_slot(a, c, 4) in hurt:
                body.append(rect(x0 + c * cw + 1.5, y0 + a * ch + 1.5, cw - 3, ch - 3, stroke=colour, width=1.8))
    return body


# The block interleaver -----------------------------------------------------------------------------

def two_orders() -> str:
    hurt, x0, cw = {10, 11, 12, 13}, 32, 22
    plain = [divmod(t, 7) for t in range(28)]
    mixed = [None] * 28
    for a in range(4):
        for c in range(7):
            mixed[block_slot(a, c, 4)] = (a, c)
    counts = [[sum(s[t][0] == a for t in hurt) for a in range(4)] for s in (plain, mixed)]
    expect("wrong bits per word", counts, [[0, 4, 0, 0], [1, 1, 1, 1]])
    body = heading("Four words of seven bits in 28 slots, and a burst over slots 10 to 13",
                   "The letter names the word and the digit names the bit within it")
    body.append(text(x0, 82, "one word after the other", size=12, weight_="600"))
    body += stream(x0, 96, cw, plain, hurt)
    body.append(text(x0, 146, "Word B has four wrong bits, and the others have none.", size=11, fill=TEXT3))
    body.append(text(x0, 188, "the first bit of every word, then the second bit of every word", size=12, weight_="600"))
    body += stream(x0, 202, cw, mixed, hurt)
    body.append(text(x0, 252, "Each of the four words has one wrong bit.", size=11, fill=TEXT3))
    return svg("Two rows of 28 slots. In the first the words A, B, C and D follow one another and a burst over four slots"
               " falls inside word B. In the second the words take turns and the same burst touches each word once", 268,
               body, W)


def block_array() -> str:
    x0, y0, cw, ch = 130, 92, 60, 36
    body = heading("The array of a block interleaver with four rows and seven columns",
                   "Each box holds the slot in which its symbol is sent")
    body += grid(x0, y0, cw, ch, {10, 11, 12, 13})
    for a in range(4):
        body.append(text(x0 - 14, y0 + (a + 0.5) * ch + 4, f"word {NAMES[a]}", "end", size=12, fill=HUES[a], weight_="600"))
    for c in range(7):
        body.append(text(x0 + (c + 0.5) * cw, y0 - 9, f"column {c}", "middle", size=10, fill=TEXT3))
    bottom, right = y0 + 4 * ch, x0 + 7 * cw
    body += [line(x0, bottom + 18, right, bottom + 18, stroke=GREEN, width=1.6, arrow=True),
             text((x0 + right) / 2, bottom + 36, "the transmitter writes along the rows", "middle", size=11, fill=GREEN),
             line(right + 18, y0, right + 18, bottom, stroke=CYAN, width=1.6, arrow=True),
             text(right + 28, y0 + 62, "and sends", size=11, fill=CYAN), text(right + 28, y0 + 78, "down the", size=11, fill=CYAN),
             text(right + 28, y0 + 94, "columns", size=11, fill=CYAN),
             text((x0 + right) / 2, bottom + 58, "The burst over slots 10 to 13 marks one box in each row.", "middle", size=11,
                  fill=RED)]
    return svg("An array of four rows and seven columns in which slot numbers run down the columns, with slots 10 to 13"
               " marked, one in each row", bottom + 74, body, W)


def long_register() -> str:
    expect("the generator", bits(spread(G7, 3), 13), "1001001000001")
    y, wy, ry = 112, 142, 86
    body = heading(r("The syndrome register of g(x) = x^4 + x^3 + x^2 + 1, stretched to g(x^3)"),
                   "Each box is a chain of three flip-flops where the short code has a single one")
    body += [text(24, wy - 2, "received", size=11), line(24, wy + 8, 119, wy + 8),
             wire([(599, wy), (630, wy), (630, ry), (100, ry), (100, wy - 8), (119, wy - 8)]),
             line(160, wy, 180, wy), line(236, wy, 256, wy),
             wire([(312, wy), (324, wy), (324, wy + 8), (339, wy + 8)]), dot(328, ry),
             wire([(328, ry), (328, wy - 8), (339, wy - 8)]), line(380, wy, 400, wy),
             wire([(456, wy), (468, wy), (468, wy + 8), (483, wy + 8)]), dot(472, ry),
             wire([(472, ry), (472, wy - 8), (483, wy - 8)]), line(524, wy, 543, wy)]
    body += xor_right(140, wy) + xor_right(360, wy) + xor_right(504, wy)
    for k, x in enumerate((180, 256, 400, 543)):
        body.append(rect(x, y, 56, 60, fill=BG2, width=1.5, rx=3))
        for j in range(3):
            cx = x + 13 + 15 * j
            body += [rect(cx - 7, wy - 9, 14, 18, fill="none", stroke=TEXT3, width=1),
                     wire([(cx - 4, wy + 9), (cx, wy + 3), (cx + 4, wy + 9)], stroke=TEXT3, width=1)]
        body.append(text(x + 28, y + 78, f"{3 * k} to {3 * k + 2}", "middle", size=11, fill=TEXT3))
    body.append(caption(214, "The numbers under the boxes are the stages of the twelve-stage register."))
    return svg("A register in which four boxes of three flip-flops are joined by exclusive-or gates before stages 0, 6 and 9,"
               " with feedback from the last stage", 230, body, W)


# Channels and patterns -----------------------------------------------------------------------------

def depth_chart() -> str:
    x0, y0, wide, high = 90, 300, 520, 220
    top = 0.014

    def px(d):
        return x0 + wide * math.log2(d) / 6

    def py(p):
        return y0 - high * p / top

    p = 0.0109
    floor = 1 - (1 - p) ** 7 - 7 * p * (1 - p) ** 6
    expect("the ends of the curve", [f"{failure(1):.5f}", f"{failure(64):.5f}", f"{floor:.5f}"],
           ["0.01240", "0.00241", "0.00241"])
    body = heading("Probability that a (7,4) Hamming word gets two or more errors",
                   "The channel makes the same share of errors at every depth")
    body += [line(x0, y0, x0 + wide, y0), line(x0, y0, x0, py(top) - 6)]
    for k in range(0, 15, 2):
        v = k / 1000
        body += [line(x0 - 5, py(v), x0, py(v)), text(x0 - 10, py(v) + 4, f"{v:.3f}", "end", mono=True, size=11)]
        if k:
            body.append(line(x0, py(v), x0 + wide, py(v), stroke=TEXT3, width=0.3))
    for k in range(7):
        body += [line(px(2 ** k), y0, px(2 ** k), y0 + 5), text(px(2 ** k), y0 + 19, str(2 ** k), "middle", mono=True, size=11)]
    body += [line(x0, py(floor), x0 + wide, py(floor), stroke=GREEN, width=1.8, dash="6 4"),
             wire([(px(2 ** (k / 8)), py(failure(2 ** (k / 8)))) for k in range(49)], stroke=ORANGE, width=2)]
    for d in (1, 4, 8, 16, 32, 64):
        body.append(dot(px(d), py(failure(d)), fill=ORANGE, r_=4))
    body += [text(px(1) + 14, py(failure(1)) - 2, "0.0124", size=11, fill=ORANGE),
             text(px(8) + 10, py(failure(8)) - 16, "0.0053", size=11, fill=ORANGE),
             text(px(1.1), py(floor) + 18, "independent errors at the same rate, 0.0024", size=11, fill=GREEN),
             text(x0 + wide / 2, y0 + 40, "interleaver depth", "middle", size=11, fill=TEXT3)]
    return svg("A falling curve of word failure probability against interleaver depth from 1 to 64, which flattens onto a"
               " dashed line for independent errors", 354, body, W)


def two_patterns() -> str:
    solid, pair = {10, 11, 12, 13}, {9, 13}
    expect("largest count in a row", [max(sum(t % 4 == a for t in s) for a in range(4)) for s in (solid, pair)], [1, 2])
    body = heading("The same interleaver under a burst and under two scattered errors",
                   "Each box holds the slot in which its symbol is sent")
    for x0, hurt, hue, name, note in ((48, solid, GREEN, "a burst over slots 10 to 13", "one error in every word, all repaired"),
                                      (372, pair, RED, "errors in slots 9 and 13 only", "two errors in word B, not repaired")):
        body.append(text(x0 + 133, 78, name, "middle", size=12, weight_="600"))
        body += grid(x0, 92, 38, 30, hurt, hue)
        for a in range(4):
            body.append(text(x0 - 8, 92 + 30 * a + 19, NAMES[a], "end", size=11, fill=TEXT3))
        body.append(text(x0 + 133, 232, note, "middle", size=11, fill=hue))
    return svg("Two copies of the array of four words. A burst over slots 10 to 13 marks one box in each row, while errors in"
               " slots 9 and 13 mark two boxes of word B", 248, body, W)


# The convolutional interleaver ---------------------------------------------------------------------

def branches() -> str:
    ys, cell = (104, 144, 184, 224), 30
    body = heading("A convolutional interleaver and its deinterleaver with four branches",
                   "Each box holds M symbols, and all four switches step to the next branch after every symbol")

    def switch(x, distributes):
        """A multiplexer, or its mirror image when it hands one input out to the branches."""
        a, b = (14, 0) if distributes else (0, 14)
        return [f'<path d="M{x} {80 + a}L{x + 28} {80 + b}V{248 - b}L{x} {248 - a}z" fill="{BG2}" '
                f'stroke="currentColor" stroke-width="1.5"/>',
                *(text(x + 14, y + 4, str(j), "middle", mono=True, size=11) for j, y in enumerate(ys))]

    def side(x, counts):
        out = switch(x, True) + switch(x + 178, False)
        for y, k in zip(ys, counts):
            left = x + 28 + (150 - 32 * k + 2) / 2
            if k:
                out.append(line(x + 28, y, left, y))
                for j in range(k):
                    out += [rect(left + 32 * j, y - 12, cell, 24, width=1.3),
                            text(left + 32 * j + 15, y + 4, "M", "middle", size=11, fill=TEXT3)]
                    out.append(line(left + 32 * j + cell, y, left + 32 * (j + 1) if j < k - 1 else x + 178, y))
            else:
                out.append(line(x + 28, y, x + 178, y))
        return out

    body += side(70, (0, 1, 2, 3)) + side(402, (3, 2, 1, 0))
    body += [line(30, 164, 70, 164, arrow=True), text(46, 154, "in", "middle", size=11),
             line(276, 164, 402, 164, arrow=True), text(339, 154, "channel", "middle", size=11),
             line(608, 164, 650, 164, arrow=True), text(632, 154, "out", "middle", size=11),
             text(173, 268, "interleaver", "middle", size=12, weight_="600"),
             text(505, 268, "deinterleaver", "middle", size=12, weight_="600"),
             caption(290, "Every path from in to out passes three boxes, so every symbol waits equally long in all.")]
    return svg("Two banks of four branches joined by a channel. The branches of the interleaver hold 0, 1, 2 and 3 boxes of M"
               " symbols and those of the deinterleaver hold 3, 2, 1 and 0", 306, body, W)


def slots_of_words() -> str:
    x0, cw = 32, 22
    enter = [divmod(t, 4) for t in range(28)]
    leave = [None] * 28
    for t, symbol in enumerate(enter):
        u = branch_slot(t, 4, 1)
        if u < 28:
            leave[u] = symbol
    expect("word A", [u for u in range(28) if leave[u] and leave[u][0] == 0], word_slots(4, 4, 1))
    hurt = set(range(13, 18))
    expect("words in the burst", sorted(leave[u][0] for u in hurt), [0, 1, 2, 3, 4])
    expect("most hits", most_hits(word_slots(4, 4, 1), 5), 1)
    body = heading("Words of four symbols through a convolutional interleaver with I = 4 and M = 1",
                   "An empty box carries filler, sent before all the branches are full")
    body.append(text(x0, 82, "order of entering", size=12, weight_="600"))
    body += stream(x0, 96, cw, enter)
    body.append(text(x0, 158, "order of sending", size=12, weight_="600"))
    body += stream(x0, 172, cw, leave, hurt)
    for t in (0, 5, 10, 15, 20, 25):
        body.append(text(x0 + (t + 0.5) * cw, 214, str(t), "middle", mono=True, size=10, fill=TEXT3))
    body.append(caption(236, "The burst over slots 13 to 17 has length 5 and touches five different words."))
    return svg("Two rows of 28 slots. The symbols of word A enter in slots 0 to 3 and are sent in slots 0, 5, 10 and 15, and"
               " a burst over five slots touches five words", 252, body, W)


def memory_chart() -> str:
    x0, y0, wide, high = 90, 310, 520, 230

    def px(b):
        return x0 + wide * b / 30

    def py(m):
        return y0 - high * m / 350

    points = []
    for M in range(1, 5):
        s = word_slots(7, 7, M)
        points.append((max(b for b in range(1, 60) if most_hits(s, b) == 1), 7 * 6 * M))
    expect("the convolutional points", points, [(8, 42), (15, 84), (22, 126), (29, 168)])
    body = heading("Symbols held on both sides together, for words of seven symbols",
                   "The code repairs one symbol in each word")
    body += [line(x0, y0, x0 + wide, y0), line(x0, y0, x0, py(350) - 4)]
    for m in range(0, 351, 50):
        body += [line(x0 - 5, py(m), x0, py(m)), text(x0 - 10, py(m) + 4, str(m), "end", mono=True, size=11)]
        if m:
            body.append(line(x0, py(m), x0 + wide, py(m), stroke=TEXT3, width=0.3))
    for b in range(0, 31, 5):
        body += [line(px(b), y0, px(b), y0 + 5), text(px(b), y0 + 19, str(b), "middle", mono=True, size=11)]
    body += [dot(px(i), py(12 * (i - 1)), fill=ORANGE, r_=3.2) for i in range(1, 30)]
    for b, m in points:
        x, y = px(b), py(m)
        body += [rect(x - 5, y - 5, 10, 10, fill=GREEN, stroke=GREEN), text(x + 10, y + 4, str(m), size=11, fill=GREEN)]
    body += [text(px(17), py(12 * 16) - 14, "block, depths 1 to 29", "end", size=11, fill=ORANGE),
             text(px(17.5), py(22), "convolutional, M = 1 to 4", size=11, fill=GREEN),
             text(x0 + wide / 2, y0 + 40, "longest burst surely repaired, in slots", "middle", size=11, fill=TEXT3)]
    return svg("Memory against burst limit for words of seven symbols. The block interleaver's points rise twice as fast as"
               " the four points of the convolutional one", 364, body, W)


def crossed() -> str:
    x0, y0, cw, dy = 110, 82, 18, 2
    delays = [4 * j for j in range(28)]
    first, lost = 40, 16
    hit = [j for j, d in enumerate(delays) if first <= d < first + lost]
    expect("symbols in the band", hit, [10, 11, 12, 13])
    expect("the most a band can hold", most_hits(delays, lost), 4)
    right, bottom = x0 + 28 * cw, y0 + 112 * dy
    body = heading("Where the 28 symbols of one outer word go on a compact disc",
                   "Symbol j is held back 4j frames, so each symbol joins a different inner word")
    body += [rect(x0, y0, 28 * cw, 112 * dy, stroke=TEXT3, width=0.8),
             rect(x0, y0 + first * dy, 28 * cw, lost * dy, fill=BG2, stroke=RED, width=1.4)]
    for j, d in enumerate(delays):
        hue = RED if j in hit else CYAN
        body.append(rect(x0 + j * cw + 3, y0 + d * dy, cw - 6, 7, fill=hue, stroke=hue, width=0.5))
    for d in range(0, 109, 36):
        body.append(text(x0 - 10, y0 + d * dy + 8, str(d), "end", mono=True, size=11))
    for j in range(0, 28, 9):
        body.append(text(x0 + (j + 0.5) * cw, bottom + 16, str(j), "middle", mono=True, size=11))
    body += [text(x0 - 10, y0 - 12, "delay in frames", "middle", size=11, fill=TEXT3),
             text((x0 + right) / 2, bottom + 36, "symbol j of the outer word", "middle", size=11, fill=TEXT3),
             text(right - 8, y0 + first * dy + 21, "16 inner words lost, 4 symbols erased", "end", size=11, fill=RED)]
    return svg("A diagonal of 28 marks, one for each symbol of an outer word, with delays from 0 to 108 frames. A band of 16"
               " lost inner words covers four of the marks", bottom + 50, body, W)


CHARTS = {
    "fig-55-1-two-orders.svg": two_orders,
    "fig-55-2-block-array.svg": block_array,
    "fig-55-3-stretched-register.svg": long_register,
    "fig-55-4-failure-by-depth.svg": depth_chart,
    "fig-55-5-burst-and-pair.svg": two_patterns,
    "fig-55-6-branches.svg": branches,
    "fig-55-7-slots-of-words.svg": slots_of_words,
    "fig-55-8-memory.svg": memory_chart,
    "fig-55-9-crossed-codes.svg": crossed,
}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=default_out(), help="folder to write the SVG files to")
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as f:
            f.write(draw())
        print(f"wrote {os.path.join(out, name)}")


if __name__ == "__main__":
    main()
