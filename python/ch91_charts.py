"""Draw the figures of chapter 91 of Error Correction Coding, "BCJR and MAP Decoding".

    python3 python/ch91_charts.py                # writes into the site's public/ folder
    python3 python/ch91_charts.py --out figures  # writes somewhere else

Every probability, product and curve that is drawn is computed with the functions of the number
script, and the simulated points come from the counts in data/ch91/.
"""

import argparse
import math
import os
from fractions import Fraction

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, line, rect, svg, text
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch81_charts import STATES
from ch83_the_viterbi_algorithm import NAMES, paired
from ch91_bcjr_and_map_decoding import (
    CHANCES, EVEN, READ, RECEIVED, WEIGHT, bcjr, long_run, rates, ratio, records, recursive, single)

WIDE = 740


def four_words():
    chance = [math.prod(q if int(c) != r else 1 - q for c, r, q in zip(w, READ, CHANCES)) for w in EVEN]
    total = sum(chance)
    body = heading("Which word, and which bits", "The four words after 100 was read, each with its probability")
    body += [text(60, 78, "word", "middle", fill=TEXT3), text(100, 78, "probability", fill=TEXT3)]
    body += [text(430 + 70 * i, 78, f"bit {i + 1}", "middle", fill=TEXT3) for i in range(3)]
    for r, (w, c) in enumerate(zip(EVEN, chance)):
        y, best = 104 + 32 * r, c == max(chance)
        part = c / total
        colour = GREEN if best else CYAN
        body += [text(60, y + 4, w, "middle", mono=True, size=13, weight_="600" if best else ""),
                 rect(100, y - 9, 500 * float(part), 18, colour, stroke="none"),
                 text(108 + 500 * float(part), y + 4, f"{part.numerator}/{part.denominator}", mono=True)]
        for i, bit in enumerate(w):
            one = bit == "1"
            body.append(text(430 + 70 * i, y + 4, str(part.numerator) if one else "-", "middle", mono=True,
                             fill="" if one else TEXT3))
    body += [line(396, 220, 604, 220), text(386, 240, "sum for a 1", "end")]
    ones = [sum(c for c, w in zip(chance, EVEN) if w[i] == "1") / total for i in range(3)]
    for i, one in enumerate(ones):
        body.append(text(430 + 70 * i, 240, f"{one.numerator}/{one.denominator}", "middle", mono=True, weight_="600"))
    body += [text(386, 268, "likelier value of each bit", "end")]
    body += [text(430 + 70 * i, 268, str(int(one > Fraction(1, 2))), "middle", mono=True, size=13,
                  fill=ORANGE, weight_="600") for i, one in enumerate(ones)]
    body += [text(386, 294, "bits of the likeliest word", "end")]
    body += [text(430 + 70 * i, 294, bit, "middle", mono=True, size=13, fill=GREEN, weight_="600")
             for i, bit in enumerate(EVEN[chance.index(max(chance))])]
    return svg("Four words with their probabilities and the sums for each bit", 314, body)


def cut():
    """The three stretches of received values around one branch."""
    body = heading("One branch splits the received values into three", "Each quantity uses the values below it and no others")
    for x, w, title, under in ((24, 210, "forward number", "of the state on the left"),
                               (262, 116, "branch number", "of the branch"),
                               (406, 210, "backward number", "of the state on the right")):
        body += [text(x + w / 2, 78, title, "middle", weight_="600"),
                 text(x + w / 2, 95, under, "middle", fill=TEXT3)]
    left, right = (248, 168), (392, 208)
    for p, colour in ((left, CYAN), (right, ORANGE)):
        body.append(f'<circle cx="{p[0]}" cy="{p[1]}" r="9" fill="{BG2}" stroke="{colour}" stroke-width="2.4"/>')
    body.append(line(256.7, 170.4, 383.3, 205.6, GREEN, 2.6))
    for p, sign, colour in ((left, -1, CYAN), (right, 1, ORANGE)):
        for dy in (-40, 40):
            q = (p[0] + sign * 90, p[1] + dy)
            d = math.dist(p, q)
            ux, uy = (q[0] - p[0]) / d, (q[1] - p[1]) / d
            body.append(line(p[0] + 9 * ux, p[1] + 9 * uy, q[0], q[1], colour))
            body.append(line(q[0], q[1], q[0] + sign * 50, q[1], colour, 1.2, "3 3"))
    body += [line(248, 128, 248, 146, TEXT3, 0.8, "3 3"), line(392, 128, 392, 186, TEXT3, 0.8, "3 3"),
             text(248, 122, "tick t-1", "middle", fill=TEXT3), text(392, 122, "tick t", "middle", fill=TEXT3)]
    y = 278
    for x, w, label, colour in ((24, 210, "values of ticks 1 to t-1", CYAN), (262, 116, "values of t", GREEN),
                                (406, 210, "values of ticks t+1 to n", ORANGE)):
        body += [rect(x, y, w, 30, BG2, rx=3, stroke=colour), text(x + w / 2, y + 19, label, "middle")]
    return svg("One branch with the received values before it, on it and after it", 326, body)


def passes(numbers, title, note):
    """The small trellis with one number in every state that is reached."""
    left, step, top, gap = 112, 118, 122, 60
    place = lambda t, s: (left + step * t, top + gap * STATES.index(s))
    body = heading(title, note, WIDE)
    body += [text(22, 92, "state", fill=TEXT3)]
    body += [text(28, place(0, s)[1] + 4, NAMES[s], mono=True) for s in STATES]
    body += [text(left + step * (t + 0.5), 92, pair, "middle", mono=True, size=13)
             for t, pair in enumerate(paired(RECEIVED).split())]
    body += [text(left + step * (t + 0.5), 72, "read", "middle", fill=TEXT3, size=11) for t in range(5)]
    for t, rows in enumerate(recursive(3)):
        for a, b, u, x, y in rows:
            p, q = place(t, a), place(t + 1, b)
            size = WEIGHT[(x == RECEIVED[2 * t]) + (y == RECEIVED[2 * t + 1])]
            body.append(line(p[0] + 34, p[1], q[0] - 34, q[1], {1: TEXT3, 9: "currentColor", 81: GREEN}[size],
                             {1: 0.9, 9: 1.4, 81: 2.8}[size], "" if u else "5 4"))
    for t, now in enumerate(numbers):
        for s, value in now.items():
            x, y = place(t, s)
            body += [rect(x - 34, y - 13, 68, 26, BG2, rx=12), text(x, y + 4, str(value), "middle", mono=True, size=11)]
        body.append(text(left + step * t, 340, f"tick {t}", "middle", fill=TEXT3))
    x = 60
    for label, colour, width, dash in (("branch 81", GREEN, 2.8, ""), ("9", "currentColor", 1.4, ""),
                                       ("1", TEXT3, 0.9, ""), ("input bit 0", "currentColor", 1.4, "5 4"),
                                       ("input bit 1", "currentColor", 1.4, "")):
        body += [line(x, 368, x + 30, 368, colour, width, dash), text(x + 38, 372, label)]
        x += 62 + 7 * len(label) + 22
    return body


def tables():
    whole = lambda t, _, x, y: WEIGHT[(x == RECEIVED[2 * t]) + (y == RECEIVED[2 * t + 1])]
    return bcjr(recursive(3), 3, whole, scale=lambda t: 2 if t < 3 else 1)


def forward_pass():
    body = passes(tables()[0], "The forward pass", "Each number is the sum over the branches that enter the state")
    return svg("The forward numbers on the small trellis", 390, body, WIDE)


def backward_pass():
    body = passes(tables()[1], "The backward pass", "Each number is the sum over the branches that leave the state")
    return svg("The backward numbers on the small trellis", 390, body, WIDE)


def split_bars():
    sums = tables()[2]
    scale, zero = 44, 332
    body = heading("What each part contributes", "Log-likelihood ratios of the three message bits, with an even prior")
    for v in range(-4, 6):
        body += [line(zero + scale * v, 66, zero + scale * v, 296, TEXT3, 0.4 if v else 1.2, "3 3" if v else ""),
                 text(zero + scale * v, 314, str(v), "middle")]
    for i, pair in enumerate(sums):
        whole = ratio(pair)
        channel = math.log(9) * (1 if RECEIVED[2 * i] == 0 else -1)
        y = 78 + 76 * i
        body.append(text(20, y + 32, f"bit {i + 1}", weight_="600"))
        for j, (name, value, colour) in enumerate((("systematic", channel, CYAN), ("extrinsic", whole - channel, ORANGE),
                                                   ("total", whole, GREEN))):
            x = zero + scale * min(value, 0)
            body += [rect(x, y + 20 * j, scale * abs(value), 14, colour, stroke="none"),
                     text(70, y + 20 * j + 11, name, size=11),
                     text(618, y + 20 * j + 11, f"{value:.3f}", "end", mono=True, size=11)]
    body += [text(70, 340, "1 is likelier", fill=TEXT3), text(618, 340, "0 is likelier", "end", fill=TEXT3)]
    return svg("The systematic and extrinsic parts of the output ratio of three bits", 354, body)


def curves():
    plot = Axes(0, 5, -5, 0, 74, 620, 70, 350)
    body = heading("Two decoders on the same noise", "1,000 message bits and the tail, doubles, no quantization")
    body += plot.frame([(v, str(v)) for v in range(6)],
                       [(v, f'10<tspan dy="-5" font-size="9">{v}</tspan>' if v else "1") for v in range(-5, 1)],
                       "Eb/N0 in dB", "Bit error rate")
    series = (("small", 0, "disc", CYAN, "", "5, 7, Viterbi"), ("small", 1, "ring", CYAN, "4 3", "5, 7, BCJR"),
              ("seven", 0, "square", ORANGE, "", "171, 133, Viterbi"), ("seven", 1, "open", ORANGE, "4 3", "171, 133, BCJR"))
    for i, (name, which, shape, colour, dash, label) in enumerate(series):
        points = [(plot.x(p[0]), plot.y(math.log10(rates(p)["bits"][which]))) for p in records(name)]
        body.append(path(points, colour, dash))
        body += [mark(x, y, shape, colour) for x, y in points]
        body += key(420, (92, 112, 148, 168)[i], shape, colour, label, dash)
    return svg("Simulated bit error rates of the Viterbi and the BCJR decoder", 402, body)


def saving():
    plot = Axes(-0.3, 5.3, 0, 10, 74, 620, 70, 330)
    body = heading("How many wrong bits the BCJR decoder saves", "Share of the wrong bits of the Viterbi decoder")
    body += plot.frame([(v, str(v)) for v in range(6)], [(v, str(v)) for v in range(0, 11, 2)],
                       "Eb/N0 in dB", "Percent fewer")
    for name, shape, colour, slide, label in (("small", "disc", CYAN, -0.04, "generators 5 and 7"),
                                              ("seven", "square", ORANGE, 0.04, "generators 171 and 133")):
        for p in records(name):
            r = rates(p)
            x, y = plot.x(p[0] + slide), 100 * r["saved"]
            half = 100 * r["less_half"] / r["bits"][0]
            body += [line(x, plot.y(y - half), x, plot.y(y + half), colour, 1.4)]
            body += [line(x - 4, plot.y(v), x + 4, plot.y(v), colour, 1.4) for v in (y - half, y + half)]
            body.append(mark(x, plot.y(y), shape, colour))
    body += key(400, 92, "disc", CYAN, "generators 5 and 7") + key(400, 112, "square", ORANGE, "generators 171 and 133")
    return svg("The share of wrong bits that the BCJR decoder saves", 382, body)


def calibrated():
    plot = Axes(0, 1, 0, 1, 74, 474, 70, 390)
    body = heading("Is a computed probability right", "Message bits in ten groups, generators 5 and 7 at 1 dB")
    ticks = [(v / 5, f"{v / 5:.1f}") for v in range(6)]
    body += plot.frame(ticks, ticks, "Average computed probability of a 1", "Share of ones")
    body.append(path([(plot.x(0), plot.y(0)), (plot.x(1), plot.y(1))], TEXT3, "", 1.1))
    for first, shape, colour, dash in ((1, "disc", GREEN, ""), (4, "ring", ORANGE, "4 3")):
        points = [(plot.x(g[first + 2] / g[first]), plot.y(g[first + 1] / g[first])) for g in records("calibration")]
        if dash:
            body.append(path(points, colour, dash))
        body += [mark(x, y, shape, colour) for x, y in points]
    body += [line(490, 116, 516, 116, TEXT3, 1.1), text(523, 120, "equal")]
    body += [mark(503, 140, "disc", GREEN), text(523, 144, "true variance")]
    body += key(490, 168, "ring", ORANGE, "half of it", "4 3")
    return svg("Computed probabilities against measured shares of ones", 442, body)


def underflow():
    plot = Axes(0, 1000, -600, 0, 74, 620, 70, 330)
    body = heading("The forward numbers shrink at every tick", "Sum over the states, and dashed the smallest number of two formats")
    body += plot.frame([(v, f"{v:,}") for v in range(0, 1001, 200)], [(v, str(v)) for v in range(-600, 1, 100)],
                       "Tick", "Power of ten")
    logs = long_run(float, True)[1]
    body.append(path([(plot.x(t), plot.y(v)) for t, v in enumerate(logs) if t <= 1000 and t % 5 == 0], GREEN, "", 2))
    for bits, name, colour, stop in ((149, "single", ORANGE, long_run(single, False)[0]),
                                     (1074, "double", CYAN, long_run(float, False)[0])):
        y = plot.y(-bits * math.log10(2))
        body += [line(74, y, 620, y, colour, 1.4, "6 4"), mark(plot.x(stop), plot.y(logs[stop]), "disc", colour)]
        body.append(text(plot.x(stop) + 14, y - (8 if bits == 149 else 19), f"{name}, all zero from tick {stop}", size=11))
    return svg("The size of the forward numbers without normalization", 382, body)


CHARTS = {
    "fig-91-1-word-and-bits.svg": four_words,
    "fig-91-2-three-parts.svg": cut,
    "fig-91-3-forward-pass.svg": forward_pass,
    "fig-91-4-backward-pass.svg": backward_pass,
    "fig-91-5-extrinsic-split.svg": split_bars,
    "fig-91-6-underflow.svg": underflow,
    "fig-91-7-error-rates.svg": curves,
    "fig-91-8-bits-saved.svg": saving,
    "fig-91-9-calibration.svg": calibrated,
}


def main():
    parser = argparse.ArgumentParser(description="Draw the figures of chapter 91.")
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
