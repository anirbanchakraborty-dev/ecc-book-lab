"""Draw the figures of chapter 96 of Error Correction Coding, "Serial and Product Turbo Codes".

    python3 python/ch96_charts.py                # writes into the site's public/ folder
    python3 python/ch96_charts.py --out figures  # writes somewhere else

Every value that is drawn is computed with the functions of the number script or read from the
records in data/ch96/.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dff, dot, rect, svg, text, wire, xor_right
from ch48_charts import heading, strip
from ch58_charts import Axes, key, mark, path
from ch77_charts import module
from ch96_serial_and_product_turbo_codes import ORDER, curve, errors, repeat_encode, repetition, union_bound

UNIT = [(v / 5, f"{v / 5:.1f}") for v in range(6)]
VIOLET = "var(--violet,#6b3fa0)"


def decades(low):
    return [(-v, "1" if v == 0 else f"{10.0 ** -v:.{v}f}") for v in range(-low + 1)]


def rates(ax, points, shape, colour, dash=""):
    """One series of block error rates, joined by lines, with a bar of one standard error either way."""
    body = [path([(ax.x(x), ax.y(math.log10(p))) for x, p, _ in points], colour, dash)] if len(points) > 1 else []
    bottom = ax.box[3]
    for x, p, blocks in points:
        error = math.sqrt(p * (1 - p) / blocks)
        low = ax.y(math.log10(p - error)) if p - error > 0 else bottom
        body += [path([(ax.x(x), ax.y(math.log10(p + error))), (ax.x(x), min(low, bottom))], colour),
                 mark(ax.x(x), ax.y(math.log10(p)), shape, colour)]
    return body


def series(name, label, places, step):
    """Eb/N0, block error rate and number of blocks at one iteration, for the runs with errors."""
    out = []
    for db in places:
        rows = {row[0]: row for row in errors(name, *label, db)}
        rate, wrong = rows[step][3], rows[step][4]
        if wrong:
            out.append((db, rate, wrong / rate))
    return out


def encoder():
    message = (1, 0, 1)
    repeated = [b for b in message for _ in range(3)]
    body = heading("A repeat-accumulate encoder", "Three repeats of each bit, a permutation, one XOR gate and one flip-flop")
    body += strip(150, 62, 90, "message", message)
    body += strip(150, 98, 30, "repeated", repeated, (3, 4, 5), ORANGE)
    marked = [i for i, place in enumerate(ORDER) if place in (3, 4, 5)]
    body += strip(150, 134, 30, "permuted", [repeated[i] for i in ORDER], marked, ORANGE)
    body += strip(150, 300, 30, "sent", repeat_encode(message, 3, ORDER))
    body += [text(60, 200, "permuted bits"), wire([(150, 196), (339, 196)])]
    body += xor_right(360, 204)
    body += [wire([(380, 204), (470, 204)], True), text(478, 208, "sent bits"), dot(420, 204)]
    body += dff(270, 224)
    body += [wire([(420, 204), (420, 284), (256, 284), (256, 236), (270, 236)]), wire([(314, 236), (326, 236), (326, 212), (339, 212)])]
    body.append(text(430, 250, "the last sent bit, one step old", size=11))
    return svg("Repeat-accumulate encoder with the bits of the opening example", 336, body)


def chain():
    body = heading("The serial code of the simulation", "Numbers of bits for a message of 1000 bits")
    body += module(108, 84, 112, 56, "outer encoder", "four states")
    body += module(286, 84, 96, 56, "interleaver", "2004 places")
    body += module(448, 84, 112, 56, "inner encoder", "four states")
    for a, b, count in ((40, 106, "1000"), (220, 284, "2004"), (382, 446, "2004"), (560, 628, "3010")):
        body += [wire([(a, 112), (b, 112)], True), text((a + b) / 2, 104, count, "middle", mono=True, size=11)]
    body += [text(164, 162, "2 × (1000 + 2)", "middle", size=11), text(164, 178, "tail included", "middle", size=11),
             text(504, 162, "2006 inputs, 1004 parity bits", "middle", size=11), text(504, 178, "tail included", "middle", size=11)]
    return svg("Serial encoder with the number of bits on every line", 196, body)


def lengths():
    ax = Axes(math.log10(80), 3, -4, -1, top=40, bottom=300)
    sizes = (100, 200, 400, 800)
    body = ax.frame([(math.log10(k), str(k)) for k in (*sizes, 1000)], decades(-4)[1:], "Message length k", "Block error rate")
    points = []
    for k in sizes:
        _, _, _, rate, wrong = errors("repeat", 1, k, 3.0)[-1]
        points.append((math.log10(k), rate, wrong / rate))
    body += rates(ax, points, "disc", CYAN)
    bound = [(ax.x(math.log10(k)), ax.y(math.log10(union_bound(k, 3, 3.0)))) for k in sizes]
    body += [path(bound, ORANGE, "8 3"), *(mark(x, y, "square", ORANGE) for x, y in bound)]
    body.append(rect(340, 46, 272, 46, BG2, BG2, rx=3))
    body += key(348, 64, "disc", CYAN, "iterative decoder, measured") + key(348, 84, "square", ORANGE, "union bound, maximum likelihood", "8 3")
    return svg("Block error rate of the repeat-accumulate code over the message length", 352, body)


def loop():
    body = heading("The decoder of a serial code", "Both extrinsic values are about the coded bits of the outer code")
    body += module(120, 96, 112, 64, "inner", "decoder")
    body += module(296, 104, 88, 48, "inverse", "interleaver")
    body += module(448, 96, 112, 64, "outer", "decoder")
    body += module(296, 204, 88, 48, "interleaver")
    body += [wire([(20, 112), (118, 112)], True), text(66, 92, "channel", "middle", size=11), text(66, 104, "values", "middle", size=11),
             wire([(232, 128), (294, 128)], True), text(263, 120, "extrinsic", "middle", size=11),
             wire([(384, 128), (446, 128)], True), text(415, 120, "input", "middle", size=11),
             wire([(560, 112), (626, 112)], True), text(594, 92, "message", "middle", size=11), text(594, 104, "decision", "middle", size=11),
             wire([(504, 160), (504, 228), (386, 228)], True), text(444, 220, "extrinsic", "middle", size=11),
             wire([(296, 228), (90, 228), (90, 144), (118, 144)], True), text(193, 220, "prior values", "middle", size=11)]
    return svg("Loop of the inner and the outer decoder of a serial code", 272, body)


def curves():
    body = []
    outer = [(y, x) for x, y, _, _ in curve(3)]
    grid = [i / 50 for i in range(50)]
    repeats = [(repetition(x), x) for x in grid]
    panels = ((64, "Serial code", ((2, "disc", CYAN, ""),), outer),
              (384, "Repeat-accumulate code", ((0, "disc", CYAN, ""), (1, "tri", GREEN, "3 3")), repeats))
    for left, title, inner, other in panels:
        ax = Axes(0, 1, 0, 1, left=left, right=left + 236, top=66, bottom=302)
        body.append(text(left + 118, 30, title, "middle", weight_="600"))
        body += ax.frame(UNIT, UNIT, "Inner decoder in, outer out", "Inner decoder out, outer in")
        for kind, shape, colour, dash in inner:
            points = [(ax.x(x), ax.y(y)) for x, y, _, _ in curve(kind)]
            body += [path(points, colour, dash, 2), *(mark(x, y, shape, colour) for x, y in points)]
        body.append(path([(ax.x(x), ax.y(y)) for x, y in other], ORANGE, "8 3", 2))
    body += key(64, 372, "disc", CYAN, "inner with feedback") + key(236, 372, "tri", GREEN, "inner 1 + D", "3 3")
    body += key(372, 372, "", ORANGE, "outer, axes exchanged", "8 3")
    return svg("Transfer curves of the inner and the outer decoder for two serial codes", 388, body)


def serial_parallel():
    ax = Axes(0.4, 1.6, -5, 0, top=40, bottom=320)
    places = (0.5, 0.75, 1.0, 1.25, 1.5)
    body = ax.frame([(x, f"{x:.2f}") for x in places], decades(-5), "Eb/N0 in dB", "Block error rate")
    body += rates(ax, series("concatenated", (0,), places, 10), "disc", CYAN)
    body += rates(ax, series("concatenated", (1,), places, 10), "tri", ORANGE, "8 3")
    body.append(rect(80, 246, 262, 46, BG2, BG2, rx=3))
    body += key(88, 264, "disc", CYAN, "serial, 30,080 trellis steps") + key(88, 284, "tri", ORANGE, "parallel, 20,040 trellis steps", "8 3")
    return svg("Block error rate of the serial and the parallel code over Eb/N0", 372, body)


def product_code():
    ax = Axes(1.9, 3.6, -5, 0, top=40, bottom=320)
    places = (2.0, 2.5, 3.0, 3.5)
    body = ax.frame([(x, f"{x:.1f}") for x in places], decades(-5), "Eb/N0 in dB", "Block error rate")
    body += rates(ax, series("product", (0,), places, 4), "tri", ORANGE, "8 3")
    body += rates(ax, series("product", (2,), places, 4), "ring", VIOLET, "3 3")
    body += rates(ax, series("product", (1,), places, 4), "disc", CYAN)
    body.append(rect(80, 226, 262, 66, BG2, BG2, rx=3))
    body += key(88, 244, "tri", ORANGE, "hard decisions", "8 3") + key(88, 264, "ring", VIOLET, "Chase, factors 1", "3 3")
    body += key(88, 284, "disc", CYAN, "Chase, published factors")
    return svg("Block error rate of the product code with three decoders over Eb/N0", 372, body)


def equalizer():
    ax = Axes(2.4, 6.1, -5, 0, top=40, bottom=320)
    places = (3.0, 4.0, 5.0, 6.0)
    body = ax.frame([(x, f"{x:.0f}") for x in places], decades(-5), "Eb/N0 in dB", "Block error rate")
    body += rates(ax, series("channel", (0,), places, 1), "tri", ORANGE, "8 3")
    body += rates(ax, series("channel", (2,), places, 1), "open", TEXT3, "3 3")
    body += rates(ax, series("channel", (0,), places, 10), "disc", CYAN)
    body += rates(ax, series("channel", (1,), (2.5, 3.0, 3.5, 4.0), 10), "ring", VIOLET, "3 3")
    body.append(rect(394, 216, 218, 86, BG2, BG2, rx=3))
    body += key(402, 234, "tri", ORANGE, "two taps, iteration 1", "8 3") + key(402, 254, "disc", CYAN, "two taps, iteration 10")
    body += key(402, 274, "open", TEXT3, "no memory", "3 3") + key(402, 294, "ring", VIOLET, "precoder, iteration 10", "3 3")
    return svg("Block error rate on the two-tap channel over Eb/N0", 372, body)


CHARTS = {
    "fig-96-1-repeat-accumulate-encoder.svg": encoder,
    "fig-96-2-serial-encoder.svg": chain,
    "fig-96-3-interleaver-gain.svg": lengths,
    "fig-96-4-serial-decoder.svg": loop,
    "fig-96-5-transfer-curves.svg": curves,
    "fig-96-6-serial-and-parallel.svg": serial_parallel,
    "fig-96-7-product-code.svg": product_code,
    "fig-96-8-two-tap-channel.svg": equalizer,
}


def main():
    parser = argparse.ArgumentParser(description="Draw the figures of chapter 96.")
    parser.add_argument("--out", default=default_out(), help="the folder to write into")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        body = draw()
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(body)
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
