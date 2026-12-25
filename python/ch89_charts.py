"""Draw the figures of chapter 89 of Error Correction Coding, "Project: A Viterbi Decoder".

    python3 python/ch89_charts.py --out figures

The metrics, decisions and control signals come from ch89_project_viterbi_decoder.py, and the simulated
counts and gate counts from the records in data/ch89/. It needs Python 3.10 or later and its standard library.
"""

import argparse
import json
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dot, fmt, line, rect, svg, text, wire
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch77_charts import module, mux, or_right, register
from ch89_project_viterbi_decoder import (
    DATA, FOUR, LAST, NAMES, SOFT, STEP, VALID, back, control, forward, places, rate, rates)


def and_right(cx, cy):
    """An AND gate pointing right: inputs meet it at cx - 18, output at cx + 18."""
    return (f'<path d="M{fmt(cx - 18)} {fmt(cy - 16)}H{fmt(cx + 2)}A16 16 0 0 1 {fmt(cx + 2)} {fmt(cy + 16)}'
            f'H{fmt(cx - 18)}z" fill="{BG2}" stroke="currentColor" stroke-width="1.5"/>')


def block():
    levels = [round(v / STEP) for v in SOFT]
    pairs = list(zip(levels[::2], levels[1::2]))
    trace, words, _ = forward(FOUR, 2, pairs)
    states = back(words, 2, 5, 0, 0)[::-1]
    body = heading("One block of the code 5/7", "Metric in each circle, survivors as lines, received pairs below")

    def x(t):
        return 74 + 90 * t

    def y(s):
        return 80 + 50 * s

    for t, word in enumerate(words):
        for s in range(4):
            p = 2 * s % 4 + word[s]
            if not (states[t] == p and states[t + 1] == s):
                body.append(line(x(t), y(p), x(t + 1), y(s), ORANGE if t < 2 else TEXT3, 1.3, "5 3" if t < 2 else ""))
    for t in range(6):
        body.append(line(x(t), y(states[t]), x(t + 1), y(states[t + 1]), GREEN, 3))
    for t in range(7):
        for s in range(4):
            value = (0 if s == 0 else None) if t == 0 else trace[t - 1][s]
            body.append(f'<circle cx="{x(t)}" cy="{y(s)}" r="12" fill="{BG2}" stroke="currentColor" stroke-width="1.2"/>')
            body.append(text(x(t), y(s) + 4, "?" if value is None else str(value), "middle", mono=True))
    for s in range(4):
        body.append(text(48, y(s) + 4, format(s, "02b"), "end", mono=True))
    body += [text(12, 280, "pair", fill=TEXT3), text(12, 300, "bit", fill=TEXT3)]
    for t, pair in enumerate(pairs):
        body.append(text(x(t) + 45, 280, f"{pair[0]} {pair[1]}", "middle", mono=True))
        body.append(text(x(t) + 45, 300, str(states[t + 1] >> 1), "middle", GREEN, True))
    body += key(24, 330, "", ORANGE, "forced to drop 0", "5 3") + key(220, 330, "", TEXT3, "chosen by comparing")
    body += key(434, 330, "", GREEN, "path traced back")
    return svg("The survivors of one block of six pairs, with the forced branches and the path traced back", 346, body)


def decoder():
    body = heading("The decoder", "Every register shares one clock", 760)
    # data path
    body += [text(10, 100, "y1, y2", mono=True), line(56, 96, 110, 96, arrow=True)]
    body += module(110, 80, 140, 70, "branch metrics", "and 64 units")
    body += [wire([(250, 104), (330, 104)], True), text(290, 97, "dropped", "middle", mono=True, size=11)]
    body += [text(318, 130, "0", "end", mono=True), line(319, 126, 330, 126)]
    body += [mux(330, 90, 24, 50), wire([(354, 115), (440, 115)], True), text(397, 108, "word", "middle", mono=True, size=11)]
    body += module(440, 80, 140, 70, "survivor memory", "3 x 64 words")
    body += [line(580, 96, 750, 96, arrow=True), text(750, 88, "message", "end", mono=True)]
    # control
    body += [text(10, 209, "valid", mono=True), wire([(50, 205), (110, 205)], True)]
    body += [dot(80, 205), wire([(80, 205), (80, 134), (110, 134)], True)]
    body += [text(10, 226, "last", mono=True), wire([(50, 222), (110, 222)], True)]
    body += [dot(66, 222), wire([(66, 222), (66, 276), (290, 276)], True)]
    body += register(110, 190, 140, 62, "age, owed")
    body += [line(180, 190, 180, 150, arrow=True), text(186, 174, "known", mono=True, size=11)]
    body += [line(250, 206, 290, 206, arrow=True), text(253, 200, "pad", mono=True, size=11)]
    body += register(290, 195, 62, 40, "2 clocks")
    body += [wire([(250, 140), (276, 140), (276, 172), (394, 172)]), text(284, 165, "real_tick", mono=True, size=11)]
    body += [wire([(352, 215), (374, 215), (374, 188), (394, 188)]), text(380, 219, "pad_2", mono=True, size=11)]
    body += [dot(374, 188), wire([(374, 188), (374, 154), (342, 154), (342, 137)], True)]
    body += [or_right(410, 180), line(430, 180, 510, 180), text(438, 174, "tick", mono=True, size=11), dot(510, 180)]
    body += [line(510, 180, 510, 150, arrow=True), line(510, 180, 510, 250, arrow=True)]
    # marks
    body += register(290, 265, 62, 40, "2 clocks")
    body += [line(352, 285, 440, 285, arrow=True), text(396, 302, "last_2", "middle", mono=True, size=11)]
    body += [dot(276, 172), wire([(276, 172), (276, 250), (420, 250), (420, 266), (440, 266)], True)]
    body += module(440, 250, 140, 66, "marks memory", "256 x 2 bits")
    body += [wire([(580, 134), (596, 134), (596, 254), (612, 254)]), text(602, 170, "turned_out", mono=True, size=11)]
    body += [line(580, 270, 612, 270), and_right(630, 262), line(648, 262, 750, 262, arrow=True)]
    body += [text(750, 254, "out_valid", "end", mono=True, size=11)]
    body += [dot(658, 262), wire([(658, 262), (658, 292), (670, 292)]), line(580, 308, 670, 308), and_right(688, 300)]
    body += [line(706, 300, 750, 300, arrow=True), text(750, 330, "out_last", "end", mono=True, size=11)]
    return svg("Block diagram of the decoder, with its data path above and its control and marks below", 342, body, 760)


def boundary():
    body = heading("Two blocks in groups of 5 ticks", "Each row walks back from state 00, and keeps the bits of one group")
    x0, c, y = 50, 28, 78

    def x(t):
        return x0 + c * t

    for t in range(20):
        name, colour = ("A", GREEN) if t < 8 else ("0", ORANGE) if t < 12 else ("B", CYAN)
        body += [rect(x(t), y, c, 26, BG2, "currentColor", 1), text(x(t) + c / 2, y + 17, name, "middle", colour, True)]
        body.append(text(x(t) + c / 2, y - 8, str(t), "middle", TEXT3, True, 10))
    for t in range(0, 21, 5):
        body.append(line(x(t), y - 4, x(t), 246, TEXT3, 1, "3 3"))
    body.append(line(x(8), y - 2, x(8), 250, "currentColor", 1.6))
    body.append(line(x(10), y - 2, x(10), 250, "currentColor", 1.6))
    rows = ((9, 5, 0, 136), (14, 10, 5, 176), (19, 15, 10, 216))
    for start, turn, stop, h in rows:
        body.append(line(x(start + 1) - 3, h, x(turn) + 2, h, ORANGE, 1.6, "5 3"))
        body.append(line(x(turn), h, x(stop) + 4, h, GREEN, 2.4, arrow=True))
        body.append(dot(x(start + 1) - 3, h, ORANGE, 4))
    body += [text(x(4), 268, "block A, ticks 0 to 7", "middle"), text(x(9), 286, "padding, 8 and 9", "middle"),
             text(x(15), 268, "block B, from tick 10", "middle")]
    body += key(60, 312, "", ORANGE, "walk without keeping bits", "5 3") + key(340, 312, "", GREEN, "bits kept")
    return svg("Traces that cross the end of a block through padding and through the start of the next block", 328, body)


def clock():
    rows = control(VALID, LAST, 2, 5)
    names = ("valid", "last", "age", "owed", "pad", "real_tick", "pad_2", "tick")
    body = heading("The control of the small decoder", "Memory 2 and groups of 5 ticks, 21 ticks owed after a last pair")
    x0, c = 104, 40
    for n in range(len(rows)):
        body.append(text(x0 + c * n + c / 2, 70, str(n), "middle", TEXT3, True, 11))
    for n in range(len(rows) + 1):
        body.append(line(x0 + c * n, 78, x0 + c * n, 78 + 32 * len(names), TEXT3, 0.6, "2 4"))
    for k, (name, column) in enumerate(zip(names, zip(*rows))):
        low = 104 + 32 * k
        body.append(text(x0 - 12, low - 4, name, "end", mono=True))
        if name in ("age", "owed"):
            for n, v in enumerate(column):
                body += [rect(x0 + c * n, low - 18, c, 18, BG2, CYAN, 1),
                         text(x0 + c * n + c / 2, low - 5, str(v), "middle", mono=True, size=11)]
            continue
        points = []
        for n, v in enumerate(column):
            points += [(x0 + c * n, low - 18 * v), (x0 + c * (n + 1), low - 18 * v)]
        body.append(path(points, ORANGE if name in ("pad", "pad_2") else GREEN, width=2))
    body.append(text(12, 70, "clock", fill=TEXT3))
    return svg("Control signals over 13 clocks, with a gap inside a block, two blocks in a row and padding", 344, body)


def shares():
    designs = json.loads((DATA / "decoder_gates.json").read_text())["designs"]

    def part(start, what):
        return next(v[what] for k, v in designs.items() if k.startswith(start))

    whole = designs["viterbi_decoder"]
    body = heading("What each part costs", "Two-input gates and flip-flops of the decoder")
    parts = [("branch metrics", "branch_metrics", None), ("64 units", "path_metrics_block", "branch_metrics"),
             ("survivor memory", "survivor_traceback", None)]
    rows = [(name, [part(k, w) - (part(less, w) if less else 0) for w in ("two_input", "flip_flops")])
            for name, k, less in parts]
    rows.append(("remainder", [whole[w] - sum(r[1][i] for r in rows) for i, w in enumerate(("two_input", "flip_flops"))]))
    for i, (title, left, colour) in enumerate((("gates", 130, GREEN), ("flip-flops", 400, CYAN))):
        total = whole[("two_input", "flip_flops")[i]]
        body.append(text(left, 74, f"{title}, {total:,} in all", weight_="600"))
        for k, (name, values) in enumerate(rows):
            y = 88 + 36 * k
            width = 150 * values[i] / total
            body.append(rect(left, y, max(width, 0.8), 22, colour, colour, 0))
            body.append(text(left + width + 8, y + 15, f"{values[i]:,}, {100 * values[i] / total:.1f} %", mono=True, size=11))
            if i == 0:
                body.append(text(left - 10, y + 15, name, "end"))
    return svg("Gates and flip-flops of the four parts of the decoder", 244, body)


def error_rates():
    points = rates()
    plot = Axes(2, 4.5, -6, -1.8, 74, 620, 72, 340)
    body = heading("Rate 1/2, generators 171 and 133", "Blocks of 1,000 message bits and six zeros")
    body += plot.frame([(v, f"{v:g}") for v in (2, 2.5, 3, 3.5, 4, 4.5)],
                       [(e, f'10<tspan dy="-5" font-size="9">{e}</tspan>') for e in range(-6, -1)],
                       "Eb/N0 in dB", "bit error rate")
    looks = (("unrounded", CYAN, "disc", "6 3"), ("rounded", ORANGE, "open", ""), ("circuit", GREEN, "", ""))
    for name, colour, shape, dash in looks:
        values = [(plot.x(p["db"]), plot.y(math.log10(rate(p, name)[0]))) for p in points]
        body.append(path(values, colour, dash))
        body += [mark(x, y, shape, colour) if shape else dot(x, y, colour, 2) for x, y in values]
    body += key(84, 290, "disc", CYAN, "no rounding", "6 3") + key(84, 308, "open", ORANGE, "4 bits, full walk back")
    body += key(84, 326, "", GREEN, "the circuit")
    if tuple(row[0] for row in looks) != NAMES:
        raise SystemExit("the decoders changed their names")
    return svg("Bit error rate of the circuit and of two decoders that walk back from the end", 392, body)


def walk():
    full, circuit, _ = places()
    extra = {127 - i: c - f for i, (f, c) in enumerate(zip(full, circuit))}
    plot = Axes(63, 128, 0, 220, 74, 620, 66, 270)
    body = heading("Wrong bits that the short walk adds", "500,000 blocks at 3 dB")
    body += plot.frame([(v, str(v)) for v in (64, 72, 80, 88, 96, 104, 112, 120, 127)],
                       [(v, str(v)) for v in range(0, 201, 50)], "ticks walked back before the bit", "added wrong bits")
    for ticks, value in extra.items():
        if value:
            top = plot.y(value)
            body.append(rect(plot.x(ticks) - 3, top, 6, plot.y(0) - top, GREEN, GREEN, 0))
    return svg("Wrong bits that the circuit adds to a full walk back, by the length of the walk", 326, body)


CHARTS = {
    "block": block,
    "decoder": decoder,
    "boundary": boundary,
    "control": clock,
    "cost": shares,
    "error-rates": error_rates,
    "walk": walk,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", default=default_out(), help="output folder")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for k, (name, chart) in enumerate(CHARTS.items(), 1):
        with open(os.path.join(out, f"fig-89-{k}-{name}.svg"), "w", encoding="utf-8") as handle:
            handle.write(chart())
        print(f"wrote fig-89-{k}-{name}.svg")


if __name__ == "__main__":
    main()
