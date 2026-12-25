"""Write the eight figures of chapter 88 of Error Correction Coding as SVG files.

    python3 python/ch88_charts.py
    python3 python/ch88_charts.py --out figures

The pulses, the ten samples and the trellis metrics come from
ch88_case_study_viterbi_in_standards_and_read_channels.py, and the error rates from the counts in
data/ch88/. Registers carry a clock wedge. A figure is corrected by fixing that script and running this
one again, never by editing its output. Inside the hub that holds both this repository and the book's
website, the default output folder is the site's figure folder for the book. In a clone of this
repository alone it is a folder named figures in the working directory.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, TEXT3, default_out, dot, line, rect, svg, text, wire, xor_right
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch77_charts import module, register
from ch88_case_study_viterbi_in_standards_and_read_channels import (
    CROWDED, TEN_SAMPLES, pulse, read_signal, record, spread, survivors)


def chains():
    rows = (("Wi-Fi: one packet, ended by a tail", 3,
             ("Service, data,", "tail and pad"), ("Scrambler",), ("Six tail zeros", "put back"),
             ("Encoder", "133, 171"), ("Puncturing",), ("Interleaver,", "one symbol"), ("Mapper",)),
            ("Satellite television: one stream without an end", 4,
             ("Packets of", "188 bytes"), ("Randomizer",), ("Reed-Solomon", "(204, 188)"),
             ("Byte", "interleaver"), ("Encoder", "171, 133"), ("Puncturing",), ("QPSK", "mapper")),
            ("CDMA forward link: one frame of 20 ms, ended by a tail", 3,
             ("Voice bits",), ("Check bits,", "0, 8 or 12"), ("Eight tail", "zeros"),
             ("Encoder", "753, 561"), ("Repetition,", "1 to 8 times"), ("Interleaver,", "one frame"),
             ("Spreading",)))
    body = heading("Three transmitters around a convolutional encoder", "The encoder is outlined in green", 760)
    for r, (name, chosen, *boxes) in enumerate(rows):
        y = 88 + 104 * r
        body.append(text(8, y - 12, name, weight_="600"))
        for k, words in enumerate(boxes):
            x = 8 + 108 * k
            body += module(x, y, 92, 48, *words)
            if k == chosen:
                body.append(rect(x, y, 92, 48, "none", GREEN, 2.5))
            if k:
                body.append(wire([(x - 16, y + 24), (x - 2, y + 24)], True))
    return svg("The transmitter chains of Wi-Fi, satellite television and the CDMA forward link", 362, body, 760)


def speech_frame():
    body = heading("From 260 speech bits to 456 sent bits", "Widths are in proportion to the number of bits")
    left, scale = 30, 580 / 260

    def bar(x, y, w, colour, label, dash=""):
        out = [rect(x, y, w, 34, BG2, colour, 1.5, 0, dash)]
        return out + ([text(x + w / 2, y + 21, label, "middle")] if label else [])

    body.append(text(left, 72, "Bits in order of importance"))
    x = left
    for size, colour, label in ((50, GREEN, "1a: 50"), (132, CYAN, "1b: 132"), (78, ORANGE, "class 2: 78")):
        body += bar(x, 80, size * scale, colour, label)
        x += size * scale
    two = left + 189 * 580 / 228
    step = 580 / 456 * 2
    body.append(text(left, 164, "Encoder input: 189 bits"))
    x = left
    for size, colour, label in ((25, GREEN, "1a: 25"), (66, CYAN, "1b: 66"), (3, "currentColor", ""),
                                (66, CYAN, "1b: 66"), (25, GREEN, "1a: 25"), (4, TEXT3, "")):
        body += bar(x, 172, size * step, colour, label)
        x += size * step
    parity_x, tail_x = left + 92.5 * step, left + 187 * step
    body += [line(parity_x, 206, parity_x, 218), text(parity_x, 231, "3 parity bits", "middle"),
             line(tail_x, 206, tail_x, 218), text(tail_x, 231, "4 zeros", "middle")]
    end = left + 378 * step / 2
    body.append(text(left, 274, "Sent block: 456 bits"))
    body += bar(left, 282, 378 * step / 2, GREEN, "378 coded bits, two for each encoder input")
    body += bar(end, 282, 78 * step / 2, ORANGE, "78 uncoded")
    body += [wire([(left + 91 * scale, 114), (left + 91 * scale, 169)], True),
             wire([(570, 114), (570, 279)], True), wire([(left + 40 * step, 206), (left + 40 * step, 279)], True)]
    assert abs(two - end) < 1e-6
    return svg("The GSM full-rate speech frame, its classes and its coded block", 334, body)


def curve(axes, points, shape, colour, dash="", floor=0.0):
    """Points as (ratio, rate, half width of the interval), with a bar for each interval cut at floor."""
    out = [path([(axes.x(a), axes.y(math.log10(p))) for a, p, _ in points], colour, dash)]
    for a, p, h in points:
        if h < p:
            out.append(line(axes.x(a), axes.y(math.log10(max(p - h, floor))), axes.x(a), axes.y(math.log10(p + h)), colour, 1.2))
        out.append(mark(axes.x(a), axes.y(math.log10(p)), shape, colour))
    return out


def powers(low):
    """Grid labels for the powers of ten from 10^low to 1."""
    return [(k, "1" if k == 0 else f'10<tspan dy="-5" font-size="9">{k}</tspan>') for k in range(low, 1)]


def speech_rates():
    axes = Axes(-1, 4, -7, 0, top=34, bottom=330)
    body = axes.frame([(k, str(k)) for k in range(-1, 5)], powers(-7),
                      "Energy of one sent bit over the noise density (dB)", "Bit error rate")

    def rates(plan, part, size):
        out = []
        for words in record("speech"):
            wrong, squares, frames = int(words[3 + 2 * part]), int(words[4 + 2 * part]), int(words[2])
            if words[0] == plan and wrong:
                out.append((float(words[1]), *spread(wrong, squares, frames, frames * size)))
        return out

    body += curve(axes, rates("0", 2, 78), "square", ORANGE)
    body += curve(axes, rates("1", 3, 260), "ring", CYAN, "3 3")
    body += curve(axes, rates("0", 0, 50), "disc", GREEN)
    body += key(84, 262, "square", ORANGE, "Classes, 78 bits sent uncoded")
    body += key(84, 284, "ring", CYAN, "One protection, all 260 bits", "3 3")
    body += key(84, 306, "disc", GREEN, "Classes, 50 most important bits")
    return svg("Bit error rates of the speech frame with classes and with one protection", 382, body)


def pulses():
    body = heading("Four transitions and the signal that the head reads", "Each pulse is two bit times wide at half height")
    bits, x0, step = (0, 1, 1, 0, 1, 0, 0, 0), 86, 66
    body.append(text(20, 74, "Bit"))
    body.append(text(20, 110, "Level"))
    points = []
    for t, b in enumerate(bits):
        body.append(text(x0 + step * (t + 0.5), 74, str(b), "middle", mono=True))
        points += [(x0 + step * t, 122 - 30 * b), (x0 + step * (t + 1), 122 - 30 * b)]
    body.append(wire(points, width=1.5))
    base, high = 240, 78
    body.append(line(x0, base, x0 + 8 * step, base, TEXT3, 1))
    body.append(text(20, base - 8, "Read"))
    body.append(text(20, base + 8, "signal"))
    grid = [k / 20 for k in range(161)]
    for at, sign in CROWDED:
        body.append(line(x0 + step * at, 132, x0 + step * at, 328, TEXT3, 0.5, "3 3"))
        body.append(path([(x0 + step * t, base - high * sign * pulse(t - at)) for t in grid], CYAN, "3 3", 1))
    body.append(path([(x0 + step * t, base - high * read_signal(CROWDED, t)) for t in grid], GREEN, "", 2))
    for at, _ in CROWDED:
        value = read_signal(CROWDED, at)
        body.append(dot(x0 + step * at, base - high * value, GREEN, 4))
        body.append(text(x0 + step * at, 344, f"{value:.2f}", "middle", mono=True))
    body.append(text(20, 344, "Value"))
    body += key(150, 372, "", CYAN, "Pulse of one transition", "3 3") + key(380, 372, "", GREEN, "Sum of the pulses")
    return svg("Overlapping pulses of neighboring transitions add up to the read signal", 388, body)


def target():
    body = heading("The precoder and the target 1 - D\u00b2", "The second register pair stands for the recording channel, not for hardware")
    body += [rect(44, 62, 212, 158, "none", TEXT3, 1, 6, "3 3"), text(150, 238, "Precoder, on bits", "middle"),
             rect(366, 62, 236, 158, "none", TEXT3, 1, 6, "3 3"), text(484, 238, "Target, on levels", "middle")]
    body += [text(8, 86, "u"), text(17, 90, "t", size=9), wire([(8, 92), (169, 92)]),
             wire([(240, 100), (240, 172), (202, 172)], True)]
    body += xor_right(190, 100) + [wire([(210, 100), (268, 100)], True), dot(240, 100, r_=3)]
    body += [text(222, 90, "b"), text(231, 94, "t", size=9)]
    body += register(155, 152, 45, 40, "D") + register(90, 152, 45, 40, "D")
    body += [wire([(155, 172), (137, 172)], True), wire([(90, 172), (62, 172), (62, 108), (169, 108)])]
    body += module(270, 78, 76, 44, "0 to -1", "1 to +1")
    body += [wire([(346, 100), (538, 100)], True), dot(386, 100, r_=3), text(352, 90, "x"), text(361, 94, "t", size=9)]
    body += [wire([(386, 100), (386, 172), (408, 172)], True)]
    body += register(410, 152, 45, 40, "D") + register(475, 152, 45, 40, "D")
    body += [wire([(455, 172), (473, 172)], True), wire([(520, 172), (565, 172), (565, 122)], True)]
    body += module(540, 80, 50, 40, "A - B")
    body += [text(533, 92, "A", "end"), text(558, 137, "B", "end"), wire([(590, 100), (630, 100)], True),
             text(612, 90, "v"), text(621, 94, "t", size=9)]
    return svg("The precoder with an XOR gate and two registers, and the target 1 - D squared", 254, body)


def trellises():
    body = heading("One four-state trellis or two of two states", "Beside a state: the output for a written 0, then for a written 1")

    def section(x0, x1, ys, names, outputs, targets, size):
        out = []
        for s, y in enumerate(ys):
            for b in (1, 0):
                y1 = ys[targets[s][b]]
                out.append(line(x0, y, x1, y1, GREEN if b else "currentColor", 1.5, "" if b else "3 3"))
        for s, y in enumerate(ys):
            for x in (x0, x1):
                out.append(f'<circle cx="{x}" cy="{y}" r="{size}" fill="{BG2}" stroke="currentColor" '
                           'stroke-width="1.5"/>')
                out.append(text(x, y + 4, names[s], "middle", mono=True, size=11))
            out.append(text(x0 - size - 8, y + 4, outputs[s], "end", mono=True))
        return out

    body += section(104, 280, [98, 158, 218, 278], ["00", "01", "10", "11"], ["0, 2", "-2, 0", "0, 2", "-2, 0"],
                    [(0, 2), (0, 2), (1, 3), (1, 3)], 14)
    body.append(text(192, 318, "Every sample", "middle", weight_="600"))
    for top, name in ((98, "Even samples"), (218, "Odd samples")):
        body += section(430, 590, [top, top + 60], ["0", "1"], ["0, 2", "-2, 0"], [(0, 1), (0, 1)], 14)
        body.append(text(510, top + 96 if top > 100 else top + 88, name, "middle", weight_="600"))
    body += key(170, 346, "", GREEN, "written 1") + key(330, 346, "", "currentColor", "written 0", "3 3")
    return svg("The trellis of the target 1 - D squared and its split into two", 360, body)


def detection():
    body = heading("The Viterbi algorithm on ten samples of the target 1 - D\u00b2",
                   "Numbers at the states are path metrics, and the green path wins")
    for panel, name in enumerate(("Even", "Odd")):
        top = 116 + 150 * panel
        ys = (top, top + 62)
        y = TEN_SAMPLES[panel::2]
        steps, best = survivors(y)
        xs = [96 + 98 * i for i in range(6)]
        body.append(text(16, top - 32, name, weight_="600"))
        body += [text(16, ys[0] + 4, "Bit 0"), text(16, ys[1] + 4, "Bit 1")]
        before, green = [0.0, math.inf], []
        for i, value in enumerate(y):
            body.append(text((xs[i] + xs[i + 1]) / 2, top - 32, f"y = {value}", "middle", mono=True))
            for b in (0, 1):
                sums = [before[old] + (value - 2 * (b - old)) ** 2 for old in (0, 1)]
                kept = int(sums[1] < sums[0])
                for old in (0, 1):
                    if before[old] < math.inf:
                        ends = (xs[i], ys[old], xs[i + 1], ys[b])
                        chosen = best[i] == b and (best[i - 1] if i else 0) == old
                        if chosen:
                            assert old == kept
                            green.append(line(*ends, GREEN, 2.5))
                        elif old == kept:
                            body.append(line(*ends))
                        else:
                            body.append(line(*ends, TEXT3, 1, "3 3"))
            before = steps[i]
        body += green
        body.append(dot(xs[0], ys[0], r_=4))
        body.append(text(xs[0], ys[0] - 10, "0", "middle", mono=True))
        for i, pair in enumerate(steps):
            for b in (0, 1):
                body.append(dot(xs[i + 1], ys[b], GREEN if best[i] == b else "currentColor", 4))
                body.append(text(xs[i + 1], ys[b] + (18 if b else -10), f"{pair[b]:.2f}", "middle", mono=True))
    body += key(76, 378, "", GREEN, "best path") + key(238, 378, "", "currentColor", "other survivor")
    body += key(430, 378, "", TEXT3, "rejected branch", "3 3")
    return svg("The two two-state trellises of the worked run with their path metrics", 394, body)


def response_rates():
    axes = Axes(6, 12, -8, 0, top=34, bottom=350)
    body = axes.frame([(k, str(k)) for k in range(6, 13)], powers(-8),
                      "Energy of the response to one level over the noise density (dB)", "Bit error rate")

    def rates(name, column):
        return [(float(w[1]), *spread(int(w[column]), int(w[column + 1]), int(w[2]) / 4000, int(w[2])))
                for w in record("response") if w[0] == name]

    body += curve(axes, rates("extended", 3), "square", ORANGE, "3 3")
    body += curve(axes, rates("four", 3), "disc", GREEN, "3 3")
    body += curve(axes, rates("extended", 5), "square", ORANGE, floor=1e-8)
    body += curve(axes, rates("four", 5), "disc", GREEN, floor=1e-8)
    extended = "1 + D - D\u00b2 - D\u00b3"
    body += key(80, 262, "square", ORANGE, extended + ", each alone", "3 3")
    body += key(80, 284, "disc", GREEN, "1 - D\u00b2, each alone", "3 3")
    body += key(80, 306, "square", ORANGE, extended + ", sequence")
    body += key(80, 328, "disc", GREEN, "1 - D\u00b2, sequence")
    return svg("Bit error rates of sample decisions and of sequence detection on two targets", 402, body)


CHARTS = {"chains": chains, "speech-frame": speech_frame, "speech-rates": speech_rates, "pulses": pulses,
          "target": target, "trellises": trellises, "detection": detection, "response-rates": response_rates}


def main():
    parser = argparse.ArgumentParser(description="Write the figures of chapter 88.")
    parser.add_argument("--out", default=default_out(), help="output folder")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for k, (name, chart) in enumerate(CHARTS.items(), 1):
        file = os.path.join(out, f"fig-88-{k}-{name}.svg")
        with open(file, "w", encoding="utf-8") as handle:
            handle.write(chart())
        print(f"wrote fig-88-{k}-{name}.svg")


if __name__ == "__main__":
    main()
