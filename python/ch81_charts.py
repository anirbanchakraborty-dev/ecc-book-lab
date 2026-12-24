"""Draw the figures of chapter 81 of Error Correction Coding, "Convolutional
Encoders and Trellises".

    python3 python/ch81_charts.py                # writes into the site's public/ folder
    python3 python/ch81_charts.py --out figures  # writes somewhere else

Every output pair, transition, state and count that is drawn comes from the
functions of the number script. The seven gains of the split diagram are formed
from the same transitions. Gates have the distinctive shapes of IEEE Std 91-1984
and a flip-flop has the clock wedge.
"""

import argparse
import math
import os

from ch40_charts import (BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dff, dot, fmt, line, r, rect, sub, svg, text,
                         wire, xor_right)
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch81_convolutional_encoders_and_trellises import feedforward, first_returns, tick

FIVE, SEVEN = 0o5, 0o7
G171, G133 = 0o171, 0o133
ZERO = "5 4"
MESSAGE = (1, 0, 1, 1)
STATES = (0b00, 0b10, 0b01, 0b11)      # newest bit on the left


def pair(state, bit):
    a, b, _ = tick(state, bit, FIVE, SEVEN, 2)
    return f"{a}{b}"


def curve(start, bend, end, colour="currentColor", dash="", width=1.3):
    """A quadratic curve with an arrowhead at its end."""
    d = "M{} {}Q{} {} {} {}".format(*(fmt(v) for v in (*start, *bend, *end)))
    dashed = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<path d="{d}" fill="none" stroke="{colour}" stroke-width="{width}"{dashed}'
            f' marker-end="url(#ah)"/>')


def loop(start, bends, end, dash=""):
    d = "M{} {}C{} {} {} {} {} {}".format(*(fmt(v) for v in (*start, *bends[0], *bends[1], *end)))
    dashed = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<path d="{d}" fill="none" stroke="currentColor" stroke-width="1.3"{dashed}'
            f' marker-end="url(#ah)"/>')


def circle(x, y, label, colour="currentColor"):
    return [f'<circle cx="{x}" cy="{y}" r="22" fill="{BG2}" stroke="{colour}" stroke-width="1.5"/>',
            text(x, y + 5, label, "middle", mono=True, size=14, weight_="600")]


def small_encoder():
    body = heading("The encoder with generators 5 and 7", "One message bit enters at each tick and two bits leave")
    wy, y, up, low = 172, 160, 96, 256
    node = (150, 270, 380)
    body += [text(28, wy + 4, sub("u", "t")), line(48, wy, 200, wy)]
    for i, x in enumerate((200, 310)):
        body += dff(x, y)
        body.append(text(x + 22, y - 10, sub("u", f"t-{i + 1}"), "middle", weight_="600"))
        body.append(line(x + 44, wy, 310 if i == 0 else node[2], wy))
    body += [dot(x, wy) for x in node]
    body += [wire([(node[0], wy), (node[0], up - 8), (429, up - 8)]),
             wire([(node[2], wy), (node[2], up + 8), (429, up + 8)]), *xor_right(450, up),
             line(470, up, 540, up, arrow=True), text(548, up + 4, "first bit"),
             text(480, up - 24, "1 0 1", "middle", mono=True, fill=TEXT3)]
    body += [wire([(node[0], wy), (node[0], low + 8), (297, low + 8)]),
             wire([(node[1], wy), (node[1], low - 8), (297, low - 8)]), *xor_right(318, low),
             wire([(338, low), (354, low), (354, low + 8), (429, low + 8)]),
             wire([(node[2], wy), (node[2], low - 8), (429, low - 8)]), *xor_right(450, low),
             line(470, low, 540, low, arrow=True), text(548, low + 4, "second bit"),
             text(480, low + 34, "1 1 1", "middle", mono=True, fill=TEXT3)]
    return svg("Two flip-flops in a row. One XOR gate above them adds the input and the last flip-flop, and two"
               " XOR gates below add all three bits", 306, body)


def response_sum():
    body = heading("The output is a sum of shifted responses", "Each 1 of the message 1011 starts its own copy of 11 01 11")
    x0, cw, y0, ch = 190, 66, 86, 34
    n = len(MESSAGE) + 2
    body += [text(x0 + cw * (t + 0.5), y0 - 12, f"tick {t}" if t == 0 else str(t), "middle", fill=TEXT3)
             for t in range(n)]
    single = [f"{a}{b}" for a, b in feedforward((1, 0, 0), FIVE, SEVEN, 2)[0]]
    colours, row = (GREEN, CYAN, ORANGE), 0
    for t, bit in enumerate(MESSAGE):
        y = y0 + ch * t
        body.append(text(x0 - 14, y + 21, f"message bit {bit} at tick {t}", "end"))
        for i in range(n):
            inside = bit and t <= i < t + 3
            if inside:
                body.append(rect(x0 + cw * i + 3, y + 3, cw - 6, ch - 6, BG2, colours[row], 1.5))
                body.append(text(x0 + cw * (i + 0.5), y + 22, single[i - t], "middle", mono=True, size=14))
        row += bit
    y = y0 + ch * 4 + 12
    body += [line(x0, y - 6, x0 + cw * n, y - 6), text(x0 - 14, y + 21, "sum modulo 2", "end", weight_="600")]
    out = feedforward(MESSAGE + (0, 0), FIVE, SEVEN, 2)[0]
    body += [text(x0 + cw * (i + 0.5), y + 22, f"{a}{b}", "middle", mono=True, size=14, weight_="600")
             for i, (a, b) in enumerate(out)]
    return svg("Three copies of the response 11 01 11, shifted by 0, 2 and 3 ticks, and their sum", y + 40, body)


def recursive_encoder():
    body = heading("The recursive systematic encoder in the direct form", "The first output is the message itself")
    wy, y, up, down, top = 190, 178, 126, 264, 80
    node = (186, 296, 406)
    body += [text(28, 186, sub("u", "t")), line(46, 182, 109, 182), dot(70, 182),
             wire([(70, 182), (70, top), (560, top)], True), text(568, top + 4, "first", "start"),
             *xor_right(130, wy), line(150, wy, 226, wy), text(164, wy + 18, sub("w", "t"), "middle")]
    for i, x in enumerate((226, 336)):
        body += dff(x, y)
        body.append(text(x + 22, y + 68, sub("w", f"t-{i + 1}"), "middle", weight_="600"))
        body.append(line(x + 44, wy, 336 if i == 0 else node[2], wy))
    body += [dot(x, wy) for x in node]
    body += [wire([(node[0], wy), (node[0], up - 8), (313, up - 8)]),
             wire([(node[1], wy), (node[1], up + 8), (313, up + 8)]), *xor_right(334, up),
             wire([(354, up), (370, up), (370, up - 8), (433, up - 8)]),
             wire([(node[2], wy), (node[2], up + 8), (433, up + 8)]), *xor_right(454, up),
             line(474, up, 560, up, arrow=True), text(568, up + 4, "second", "start"),
             wire([(node[2], wy), (node[2], down), (92, down), (92, 198), (109, 198)], stroke=ORANGE),
             text(250, down + 18, "feedback, octal 5", "middle", fill=ORANGE)]
    return svg("An XOR gate adds the message bit and the oldest register bit. Its output enters two flip-flops"
               " in a row, and two further XOR gates form the second output", 298, body)


def observer_encoder():
    body = heading("The same quotient in the observer form", "One XOR gate stands between any two flip-flops")
    wy, bus, back = 172, 92, 254
    body += [text(28, bus + 4, sub("u", "t")), line(46, bus, 418, bus),
             text(574, wy + 4, sub("v", "t")), line(472, wy, 566, wy, arrow=True),
             dot(516, wy), wire([(516, wy), (516, back), (104, back), (104, wy + 8), (131, wy + 8)], stroke=ORANGE),
             text(310, back + 18, "feedback of the output", "middle", fill=ORANGE)]
    for cx, tap in ((152, 116), (302, 272), (452, 418)):
        body += xor_right(cx, wy)
        if cx < 452:
            body.append(dot(tap, bus))
        body.append(wire([(tap, bus), (tap, wy - 8), (cx - 21, wy - 8)]))
    for x, name in ((194, "2"), (344, "1")):
        body += dff(x, wy - 12)
        body += [line(x - 22, wy, x, wy), text(x + 22, wy + 56, sub("r", name), "middle", weight_="600"),
                 wire([(x + 44, wy), (x + 58, wy), (x + 58, wy + 8), (x + 87, wy + 8)])]
    return svg("Three XOR gates and two flip-flops alternate along a line. The message bit reaches all three gates,"
               " and the output returns to the first", 288, body)


PLACE = {0b00: (150, 200), 0b10: (320, 104), 0b01: (320, 296), 0b11: (490, 200)}


def state_diagram():
    body = heading("The state diagram", "Each arrow carries the message bit, a slash and the output pair")

    def label(x, y, s, bit, anchor="middle"):
        return text(x, y, f"{bit}/{pair(s, bit)}", anchor, mono=True, size=13)

    body += [loop((131, 189), ((80, 160), (80, 240)), (131, 211), ZERO), label(84, 205, 0, 0, "end"),
             curve((169, 188), (220, 130), (298, 108)), label(214, 132, 0, 1, "end"),
             curve((298, 292), (220, 270), (169, 212), dash=ZERO), label(214, 282, 1, 0, "end"),
             curve((311, 125), (290, 200), (311, 275), dash=ZERO), label(291, 205, 2, 0, "end"),
             curve((329, 275), (350, 200), (329, 125)), label(349, 205, 1, 1, "start"),
             curve((342, 108), (420, 130), (471, 188)), label(426, 132, 2, 1, "start"),
             curve((471, 212), (420, 270), (342, 292), dash=ZERO), label(426, 282, 3, 0, "start"),
             loop((509, 189), ((560, 160), (560, 240)), (509, 211)), label(556, 205, 3, 1, "start")]
    for s, (x, y) in PLACE.items():
        body += circle(x, y, f"{s:02b}")
    body += [line(186, 346, 218, 346, dash=ZERO, width=1.4), text(226, 350, "message bit 0"),
             line(346, 346, 378, 346, width=1.4), text(386, 350, "message bit 1")]
    return svg("Four states in a diamond with eight arrows, two out of every state and two into every state", 368, body)


def trellis():
    body = heading("The trellis of a word with four message bits", "The green path is the message 1011 and its two tail bits")
    xs, n = [150 + 78 * t for t in range(7)], 4
    place = {s: 92 + 56 * i for i, s in enumerate(STATES)}
    for s in STATES:
        body += [text(20, place[s] + 5, f"{s:02b}", mono=True, size=13, weight_="600"),
                 text(52, place[s] + 5, f"{pair(s, 0)} or {pair(s, 1)}", mono=True, size=11, fill=TEXT3)]
    sent, here, bold, live = [], 0, [], {0}
    for t in range(6):
        after = set()
        bit_sent = (MESSAGE + (0, 0))[t]
        for s in sorted(live):
            for bit in ((0, 1) if t < n else (0,)):
                goes = tick(s, bit, FIVE, SEVEN, 2)[2]
                after.add(goes)
                dash = "" if bit else ZERO
                ends = (xs[t], place[s], xs[t + 1], place[goes])
                if s == here and bit == bit_sent:
                    bold.append(line(*ends, GREEN, 3, dash))
                else:
                    body.append(line(*ends, "currentColor", 1.1, dash))
        sent.append(pair(here, bit_sent))
        here = tick(here, bit_sent, FIVE, SEVEN, 2)[2]
        body += [f'<circle cx="{xs[t]}" cy="{place[s]}" r="4.5" fill="currentColor"/>' for s in sorted(live)]
        live = after
    body += bold + [f'<circle cx="{xs[6]}" cy="{place[0]}" r="4.5" fill="currentColor"/>']
    body += [text(x, 288, f"time {t}" if t == 0 else str(t), "middle", fill=TEXT3) for t, x in enumerate(xs)]
    body += [text((xs[t] + xs[t + 1]) / 2, 314, s, "middle", mono=True, size=13, fill=GREEN, weight_="600")
             for t, s in enumerate(sent)]
    body += [text(20, 314, "pairs sent", fill=GREEN),
             line(186, 338, 218, 338, dash=ZERO, width=1.4), text(226, 342, "bit 0"),
             line(306, 338, 338, 338, width=1.4), text(346, 342, "bit 1")]
    return svg("A graph with 1, 2, 4, 4, 4, 2 and 1 states at times 0 to 6 and one path drawn thick", 358, body)


def split_diagram():
    body = heading("The state diagram with state 00 split in two", "A gain is a power of X for the weight, Y for a message 1 and Z for a step")

    def gain(x, y, s, bit, anchor="middle"):
        weight = pair(s, bit).count("1")
        parts = [["", "X", "X^2"][weight], "Y" if bit else "", "Z"]
        return text(x, y, r(" ".join(p for p in parts if p)), anchor, size=13)

    y = 230
    body += [line(92, y, 204, y, width=1.3, arrow=True), gain(148, y - 12, 0, 1),
             curve((245, 218), (330, 180), (415, 218), dash=ZERO), gain(330, 190, 2, 0),
             curve((415, 242), (330, 280), (245, 242)), gain(330, 282, 1, 1),
             curve((235, 211), (255, 130), (306, 113)), gain(246, 140, 2, 1, "end"),
             curve((354, 113), (405, 130), (425, 211), dash=ZERO), gain(414, 140, 3, 0, "start"),
             loop((318, 90), ((290, 52), (370, 52)), (342, 90)), gain(372, 82, 3, 1, "start"),
             line(456, y, 566, y, dash=ZERO, width=1.3, arrow=True), gain(512, y - 12, 1, 0)]
    for x, yy, name in ((70, y, "00"), (226, y, "10"), (330, 108, "11"), (434, y, "01"), (590, y, "00")):
        body += circle(x, yy, name)
    body += [text(70, y + 40, "start", "middle", fill=TEXT3), text(590, y + 40, "end", "middle", fill=TEXT3)]
    return svg("State 00 appears once as the start and once as the end, with states 10, 11 and 01 between them", 300, body)


def standard_encoder():
    body = heading("The encoder with generators 171 and 133",
                   "Six flip-flops hold the past, and each sum takes five of the seven bits", 760)
    y, wy, up, low = 168, 180, 96, 276
    node = {0: 86, 1: 177, 2: 267, 3: 357, 5: 537, 6: 626}
    body += [text(24, 184, sub("u", "t")), line(44, wy, 110, wy)]
    for k in range(6):
        x = 110 + 90 * k
        body += dff(x, y)
        body.append(text(x + 22, y - 8, sub("u", f"t-{k + 1}"), "middle", weight_="600"))
        body.append(line(x + 44, wy, x + (90 if k < 5 else 66), wy))
    body += [dot(x, wy) for x in node.values()]
    taps = [[i for i in range(7) if g >> (6 - i) & 1] for g in (G171, G133)]
    assert taps == [[0, 1, 2, 3, 6], [0, 2, 3, 5, 6]]
    for row, cy, side in ((taps[0], up, 8), (taps[1], low, -8)):
        body.append(wire([(node[0], wy), (node[0], cy - side), (node[row[1]] + 17, cy - side)]))
        last = None
        for t in row[1:]:
            cx = node[t] + 38
            body.append(wire([(node[t], wy), (node[t], cy + side), (cx - 21, cy + side)]))
            if last is not None:
                body.append(wire([(last + 20, cy), (last + 34, cy), (last + 34, cy - side), (cx - 21, cy - side)]))
            body += xor_right(cx, cy)
            last = cx
        body += [line(684, cy, 716, cy, arrow=True)]
    body += [text(724, up + 4, "first", size=11), text(716, low + 24, "second", size=11),
             text(530, 78, "octal 171, binary 1 111 001", "middle", size=11, fill=TEXT3),
             text(400, 314, "octal 133, binary 1 011 011", "middle", size=11, fill=TEXT3)]
    return svg("Six flip-flops in a row with a chain of four XOR gates above them and another chain of four below",
               330, body, 760)


def path_counts():
    small = first_returns(FIVE, SEVEN, 2, 12)[0]
    large = first_returns(G171, G133, 6, 20)[0]
    body = heading("Paths that return to state 0 for the first time", "Paths by output weight, on a logarithmic scale")
    ax = Axes(4, 21, 0, 5.2, 70, 610, 84, 330)
    body += ax.frame([(w, str(w)) for w in range(4, 21, 2)],
                     [(e, r(f"10^{e}") if e else "1") for e in range(6)], "weight of the output", "paths")
    for counts, first, colour, shape in ((small, 5, GREEN, "disc"), (large, 10, ORANGE, "ring")):
        points = [(ax.x(w), ax.y(math.log10(c))) for w, c in enumerate(counts) if c]
        assert min(w for w, c in enumerate(counts) if c) == first
        body.append(path(points, colour))
        body += [mark(x, y, shape, colour) for x, y in points]
    body += key(96, 112, "disc", GREEN, "generators 5 and 7")
    body += key(96, 136, "ring", ORANGE, "generators 171 and 133, even weights only")
    return svg("Two rising series, one from weight 5 to 12 and one from weight 10 to 20", 384, body)


CHARTS = {
    "fig-81-1-small-encoder.svg": small_encoder,
    "fig-81-2-response-sum.svg": response_sum,
    "fig-81-3-recursive-encoder.svg": recursive_encoder,
    "fig-81-4-observer-form.svg": observer_encoder,
    "fig-81-5-state-diagram.svg": state_diagram,
    "fig-81-6-trellis.svg": trellis,
    "fig-81-7-split-diagram.svg": split_diagram,
    "fig-81-8-standard-encoder.svg": standard_encoder,
    "fig-81-9-path-counts.svg": path_counts,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", default=default_out(), help="folder for the SVG files")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        body = draw()
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(body)
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
