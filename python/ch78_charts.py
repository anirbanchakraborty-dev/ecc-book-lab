"""Draw the figures of chapter 78 of Error Correction Coding, "Case Study:
Concatenated Systems".

    python3 python/ch78_charts.py                # writes into the site's public/ folder
    python3 python/ch78_charts.py --out figures  # writes somewhere else

The simulated counts come from data/ch78/simulation.txt and the curves from the
functions of the number script. Gates have the distinctive shapes of IEEE Std
91-1984 and a flip-flop has the clock wedge. Plain rectangles are system blocks
and fields of a frame.
"""

import argparse
import math
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dff, dot, fmt, line, rect, sub, svg,
                         text, wire, xor_right)
from ch48_charts import heading, strip
from ch77_charts import module
from ch78_case_study_concatenated_systems import WORDS, error_of_total, read_record, residual

RATIOS, LENGTHS, FAILED = read_record()
DEPTHS = (1, 2, 3, 4, 5, 8, 16)


def chain():
    body = heading("A concatenated system with an interleaver", "The upper row sends and the lower row receives")
    names = (("outer", "encoder"), ("interleaver",), ("inner", "encoder"))
    back = (("outer", "decoder"), ("de-", "interleaver"), ("inner", "decoder"))
    xs = (70, 250, 430)
    for x, top, low in zip(xs, names, back):
        body += module(x, 74, 100, 48, *top)
        body += module(x, 194, 100, 48, *low)
    body += module(556, 134, 70, 48, "channel")
    body += [wire([(14, 98), (70, 98)], True), wire([(170, 98), (250, 98)], True),
             wire([(350, 98), (430, 98)], True), wire([(530, 98), (591, 98), (591, 134)], True),
             wire([(591, 182), (591, 218), (530, 218)], True), wire([(430, 218), (350, 218)], True),
             wire([(250, 218), (170, 218)], True), wire([(70, 218), (14, 218)], True)]
    body += [text(210, 88, "symbols", "middle", size=11), text(390, 88, "symbols", "middle", size=11),
             text(480, 262, "bursts of wrong bits", "middle", size=11, fill=ORANGE),
             text(300, 262, "wrong symbols", "middle", size=11, fill=ORANGE),
             text(120, 262, "residual errors", "middle", size=11, fill=ORANGE)]
    return svg("Block diagram of a concatenated system with outer code, interleaver and inner code", 280, body)


def small_burst():
    body = heading("One burst of 11 bits on symbols of 3 bits", "Shaded boxes are hit, and A, B and C are three words of 7 symbols")
    x0, cw = 116, 24
    body += strip(x0, 66, cw, "bits", ["x" if 2 <= k <= 12 else "." for k in range(21)], range(2, 13), RED)
    for k in range(8):
        body.append(line(x0 + 3 * k * cw, 60, x0 + 3 * k * cw, 95, width=1.6))
    body.append(text(x0, 110, "seven symbols on the channel, of which the first five are hit", size=11, fill=TEXT3))
    first = [w for w in "ABC" for _ in range(7)]
    mixed = ["ABC"[k % 3] for k in range(21)]
    body += strip(x0, 134, cw, "depth 1", first, range(5), RED)
    body.append(text(x0, 176, "word A has 5 wrong symbols and fails, B and C have none", size=11))
    body += strip(x0, 200, cw, "depth 3", mixed, range(5), GREEN)
    body.append(text(x0, 242, "A and B have 2 wrong symbols, C has 1, and all three are corrected", size=11))
    return svg("A burst of 11 bits on three words of seven symbols, sent one after another and interleaved to depth 3", 258, body)


def inverter(x, y):
    """An inverter pointing right: input at x, output of its bubble at x + 26."""
    return [f'<path d="M{fmt(x)} {fmt(y - 11)}L{fmt(x + 20)} {fmt(y)}L{fmt(x)} {fmt(y + 11)}z" fill="{BG2}" '
            f'stroke="currentColor" stroke-width="1.5"/>',
            f'<circle cx="{fmt(x + 23)}" cy="{fmt(y)}" r="3" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>']


def encoder():
    body = heading("The CCSDS convolutional encoder", "Each new bit gives two channel bits, and the lower one is inverted", 760)
    y, wy, up, low = 168, 180, 96, 276
    node = {0: 86, 1: 177, 2: 267, 3: 357, 5: 537, 6: 626}
    body += [text(14, 170, "bit in"), wire([(14, wy), (110, wy)])]
    for k in range(6):
        x = 110 + 90 * k
        body += dff(x, y)
        body.append(text(x + 22, y - 8, sub("s", str(k + 1)), "middle", weight_="600"))
        body.append(line(x + 44, wy, x + (90 if k < 5 else 66), wy))
    for x in node.values():
        body.append(dot(x, wy))
    # the first sum above the register, the second below it
    body.append(wire([(node[0], wy), (node[0], up - 8), (194, up - 8)]))
    body.append(wire([(node[0], wy), (node[0], low + 8), (284, low + 8)]))
    for taps, cy, side in (((1, 2, 3, 6), up, 8), ((2, 3, 5, 6), low, -8)):
        last = None
        for t in taps:
            cx = node[t] + 38
            body.append(wire([(node[t], wy), (node[t], cy + side), (cx - 21, cy + side)]))
            if last is not None:
                body.append(wire([(last + 20, cy), (last + 34, cy), (last + 34, cy - side), (cx - 21, cy - side)]))
            body += xor_right(cx, cy)
            last = cx
    body += [line(684, up, 722, up, arrow=True), text(728, up + 4, sub("C", "1")),
             line(684, low, 692, low), *inverter(692, low), line(718, low, 730, low),
             text(734, low + 4, sub("C", "2"))]
    body.append(line(734, low - 11, 749, low - 11, width=1))
    body += [text(530, 78, "first sum, 1111001", "middle", mono=True, size=11, fill=TEXT3),
             text(400, 312, "second sum, 1011011", "middle", mono=True, size=11, fill=TEXT3)]
    return svg("Six flip-flops in a row, a chain of four XOR gates above them and one below, and an inverter on the lower output", 326, body, 760)


def burst_lengths():
    body = heading("How long the output bursts are", "Share of the bursts of each length at three ratios of the inner code")
    x0, y0, y1 = 70, 90, 300
    sy = lambda v: y1 - v * 3.8
    for v in range(0, 51, 10):
        body += [line(x0, sy(v), 620, sy(v), stroke=TEXT3, width=0.4), text(x0 - 8, sy(v) + 4, str(v), "end", mono=True, size=11)]
    labels = ["1-8", "9-16", "17-24", "25-32", "33-40", "41-48", "49-56", "57-64", "65+"]
    for g, label in enumerate(labels):
        left = x0 + 10 + 60 * g
        for k, (name, colour) in enumerate((("1.5", ORANGE), ("2.0", CYAN), ("2.5", GREEN))):
            row = LENGTHS[name]
            count = row[g] if g < 8 and g < len(row) else (sum(row[8:]) if g == 8 else 0)
            share = 100 * count / sum(row)
            body.append(rect(left + 15 * k, sy(share), 14, y1 - sy(share), colour, colour, 0.5))
        body.append(text(left + 22, y1 + 18, label, "middle", mono=True, size=11))
    body += [line(x0, y1, 620, y1), line(x0, y0, x0, y1), text(x0 - 40, y0 - 14, "percent"),
             text(345, y1 + 40, "burst length in bits", "middle")]
    for k, (name, colour) in enumerate((("1.5 dB", ORANGE), ("2.0 dB", CYAN), ("2.5 dB", GREEN))):
        body += [rect(350 + 90 * k, 64, 12, 12, colour, colour), text(368 + 90 * k, 75, name)]
    return svg("Grouped bars of the share of decoder output bursts by length at 1.5, 2.0 and 2.5 dB", 356, body)


def frame():
    body = heading("From one frame to channel bits at depth 5", "Widths are not to scale, and all counts are bits")
    body += [rect(150, 66, 70, 34, "none", TEXT3, 1, 0, "3 3"), text(185, 87, "920", "middle", mono=True),
             rect(220, 66, 260, 34, BG2), text(350, 87, "8,000", "middle", mono=True),
             rect(480, 66, 130, 34, "none", GREEN, 1.5), text(545, 87, "1,280", "middle", mono=True, fill=GREEN)]
    body += [text(14, 87, "RS codeblock"), text(185, 116, "virtual fill", "middle", size=11),
             text(350, 116, "transfer frame", "middle", size=11), text(545, 116, "check symbols", "middle", size=11)]
    body += [line(220, 122, 220, 148, stroke=TEXT3, dash="3 3"), line(610, 122, 610, 148, stroke=TEXT3, dash="3 3")]
    body += [rect(150, 148, 70, 34, "none", ORANGE, 1.5), text(185, 169, "32", "middle", mono=True, fill=ORANGE),
             rect(220, 148, 390, 34, BG2), text(415, 169, "9,280", "middle", mono=True)]
    body += [text(14, 169, "sent on"), text(185, 198, "sync marker", "middle", size=11),
             text(415, 198, "shortened codeblock, the 5 words taken in turn", "middle", size=11)]
    body += [wire([(380, 208), (380, 232)], True), text(392, 224, "rate 1/2 convolutional code", size=11, fill=TEXT3)]
    body += [rect(150, 234, 460, 34, BG2), text(380, 255, "18,624", "middle", mono=True), text(14, 255, "channel bits")]
    return svg("Virtual fill, frame, check symbols, sync marker and channel bits of a CCSDS frame", 286, body)


def depth_counts():
    body = heading("Words that fail, against interleaving depth", f"Failed words of {WORDS:,} at each depth, with bars of one standard error", 760)
    panels = ((16, "1.5", 0, 600, 150, "E = 16, 1.5 dB"), (8, "2.0", 0, 450, 150, "E = 8, 2.0 dB"),
              (8, "1.5", 2200, 3000, 200, "E = 8, 1.5 dB"))
    y0, y1 = 100, 290
    for k, (e, name, low, high, step, title) in enumerate(panels):
        x0 = 60 + 246 * k
        x1 = x0 + 190
        sy = lambda v: y1 - (v - low) / (high - low) * (y1 - y0)
        body.append(text((x0 + x1) / 2, 78, title, "middle", weight_="600"))
        for v in range(low, high + 1, step):
            body += [line(x0, sy(v), x1, sy(v), stroke=TEXT3, width=0.4),
                     text(x0 - 6, sy(v) + 4, str(v), "end", mono=True, size=11)]
        body += [line(x0, y1, x1, y1), line(x0, y0, x0, y1)]
        bits, _, _, symbols = RATIOS[name][:4]
        expected = WORDS * residual(255, e, symbols / (bits / 8))[0]
        body.append(line(x0, sy(expected), x1, sy(expected), stroke=ORANGE, width=1.6, dash="6 4"))
        for j, depth in enumerate(DEPTHS):
            count, squares = FAILED[(e, name, depth)]
            bar = error_of_total(count, squares)
            x = x0 + 16 + 26.5 * j
            body += [line(x, sy(count - bar), x, sy(count + bar), stroke=CYAN, width=1.4), dot(x, sy(count), CYAN, 3.5),
                     text(x, y1 + 18, str(depth), "middle", mono=True, size=11)]
        body.append(text((x0 + x1) / 2, y1 + 38, "depth", "middle"))
    body += [dot(196, 346, CYAN, 3.5), text(206, 350, "simulated"),
             line(330, 346, 360, 346, stroke=ORANGE, width=1.6, dash="6 4"), text(368, 350, "independent symbol errors")]
    return svg("Three panels of failed words against interleaving depth with the count expected for independent symbol errors", 366, body, 760)


def in_and_out():
    body = heading("Output error rate against input error rate", "Two codes of the same rate, 239/255, on hard decisions")
    x0, y0, x1, y1 = 90, 84, 610, 380
    sx = lambda p: x0 + (math.log10(p) + 5) / 3 * (x1 - x0)
    sy = lambda q: y1 - (math.log10(q) + 16) / 14 * (y1 - y0)
    for k in range(-16, -1, 2):
        body += [line(x0, sy(10.0 ** k), x1, sy(10.0 ** k), stroke=TEXT3, width=0.4),
                 text(x0 - 8, sy(10.0 ** k) + 4, f"1e{k}", "end", mono=True, size=11)]
    for k in range(-5, -1):
        body += [line(sx(10.0 ** k), y1, sx(10.0 ** k), y1 + 5), text(sx(10.0 ** k), y1 + 19, f"1e{k}", "middle", mono=True, size=11)]
    body += [line(x0, y1, x1, y1), line(x0, y0, x0, y1), text(350, y1 + 40, "bit error rate at the decoder input", "middle"),
             text(14, y0 - 16, "bit error rate at the output", size=11)]
    points = []
    for k in range(121):
        e = 10 ** (-5 + 3 * k / 120)
        p = 1 - (1 - e) ** 8
        q = residual(255, 8, p)[1] * e / p
        if q >= 1e-16:
            points.append((sx(e), sy(q)))
    body.append(wire(points, stroke=CYAN, width=1.8))
    body.append(wire([(sx(1e-5), sy(1e-5)), (sx(1e-2), sy(1e-2))], stroke=TEXT3, width=1))
    table = ((4.75e-3, 1e-9), (4.71e-3, 1e-10), (4.67e-3, 1e-11), (4.62e-3, 1e-12), (4.58e-3, 1e-13), (4.54e-3, 1e-14), (4.5e-3, 1e-15))
    body += [dot(sx(p), sy(q), ORANGE, 3.5) for p, q in table]
    body += [text(300, sy(3e-4) - 12, "no code", "end", fill=TEXT3), text(340, 291, "RS (255,239)", fill=CYAN),
             text(532, 218, "staircase", "end", fill=ORANGE)]
    return svg("Output against input bit error rate for the (255,239) Reed-Solomon code and the staircase code of G.709.2", 436, body)


CHARTS = {
    "fig-78-1-concatenated-chain.svg": chain,
    "fig-78-2-burst-on-small-symbols.svg": small_burst,
    "fig-78-3-ccsds-encoder.svg": encoder,
    "fig-78-4-burst-lengths.svg": burst_lengths,
    "fig-78-5-failures-against-depth.svg": depth_counts,
    "fig-78-6-frame-to-channel-bits.svg": frame,
    "fig-78-7-output-against-input.svg": in_and_out,
}


def main():
    parser = argparse.ArgumentParser(description="Draw the figures of chapter 78.")
    parser.add_argument("--out", default=default_out(), help="folder to write the SVG files into")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as handle:
            handle.write(draw())
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
