"""Draw the figures of chapter 95 of Error Correction Coding, "EXIT Charts".

    python3 python/ch95_charts.py                # writes into the site's public/ folder
    python3 python/ch95_charts.py --out figures  # writes somewhere else

Every value that is drawn is computed with the functions of the number script or read from the
records in data/ch95/.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, line, rect, svg, text
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch77_charts import module
from ch95_exit_charts import (HIGH, LONG, LOW, SHORT, STEPS, between, curve, gain, histogram, j_of, log_ratio, loop,
                              records, sigma_of, staircase, threshold)

UNIT = [(v / 5, f"{v / 5:.1f}") for v in range(6)]


def level(ax, y, dash="3 3"):
    left, right, _, _ = ax.box
    return line(left, ax.y(y), right, ax.y(y), TEXT3, 1, dash)


def four_values():
    ax = Axes(-4, 4, -5, 1.5, top=40, bottom=300)
    body = ax.frame([(v, f"{v}".replace("-", "−")) for v in range(-4, 5)],
                    [(v, f"{v}".replace("-", "−")) for v in range(-5, 2)],
                    "LLR times the sign of the sent bit", "Score in bits")
    body += [level(ax, 0, ""), path([(ax.x(v / 10), ax.y(gain(v / 10))) for v in range(-40, 41)], CYAN, width=2)]
    for x, shape, colour, label, dx, dy in ((math.log(15), "disc", GREEN, "bit 1", 0, 20), (math.log(7), "disc", GREEN, "bit 2", 0, 20),
                                            (-math.log(3), "square", RED, "bit 3", 14, 14), (math.log(3), "disc", GREEN, "bit 4", 0, 20)):
        body += [mark(ax.x(x), ax.y(gain(x)), shape, colour), text(ax.x(x) + dx, ax.y(gain(x)) + dy, label, "start" if dx else "middle")]
    return svg("Score of one LLR in bits, with the four example values", 352, body)


def model():
    left = Axes(-6, 14, 0, 0.32, left=64, right=310, top=40, bottom=270)
    right = Axes(0, 6, 0, 1, left=384, right=620, top=40, bottom=270)
    body = left.frame([(v, f"{v}".replace("-", "−")) for v in (-6, -2, 2, 6, 10, 14)], [(v / 10, f"{v / 10:.1f}") for v in range(4)],
                      "LLR times the sign", "Density")
    body += right.frame([(v, str(v)) for v in range(7)], UNIT, "Standard deviation of the LLR", "Information in bits")
    body.append(path([(right.x(s / 20), right.y(j_of(s / 20))) for s in range(1, 121)], TEXT3, width=2))
    for x, shape, colour, dash in ((0.25, "tri", ORANGE, "3 3"), (0.5, "disc", CYAN, ""), (0.75, "square", GREEN, "8 3")):
        s = sigma_of(x)
        points = [(left.x(v / 10), left.y(math.exp(-(v / 10 - s * s / 2) ** 2 / 2 / s / s) / s / math.sqrt(2 * math.pi))) for v in range(-60, 141)]
        body += [path(points, colour, dash, 1.8), mark(right.x(s), right.y(x), shape, colour)]
        body.append(mark(left.x(s * s / 2), left.y(1 / s / math.sqrt(2 * math.pi)), shape, colour))
        body.append(text(right.x(s) + 10, right.y(x) + 5, f"{x:.2f}"))
    return svg("Gaussian LLRs for three information values and the function J", 324, body)


def setup():
    body = heading("Measuring one point of a transfer curve", "The prior values are made from the message bits, without a second decoder")
    body += module(12, 76, 92, 48, "random", "message")
    body += module(148, 76, 92, 48, "encoder 1", "with tail")
    body += module(284, 76, 92, 48, "Gaussian", "noise")
    body += module(284, 164, 92, 48, "Gaussian", "prior LLRs")
    body += module(430, 76, 84, 136, "log-MAP", "decoder")
    body += module(548, 120, 84, 48, "average", "over bits")
    body += [line(104, 100, 146, 100, arrow=True), line(240, 100, 282, 100, arrow=True), line(376, 100, 428, 100, arrow=True),
             line(376, 188, 428, 188, arrow=True), line(514, 144, 546, 144, arrow=True)]
    body += [line(58, 124, 58, 270), line(58, 188, 282, 188, arrow=True), line(58, 270, 590, 270), line(590, 270, 590, 170, arrow=True)]
    body.append('<circle cx="58" cy="188" r="2.5" fill="currentColor"/>')
    body += [text(402, 92, "channel", "middle", size=11), text(402, 180, "prior", "middle", size=11), text(530, 136, "E", "middle"),
             text(324, 262, "sent bits, needed for the sign", "middle", size=11)]
    body += [text(330, 230, "information x sets the variance", "middle", size=11)]
    return svg("Block diagram of the measurement of one point of a transfer curve", 288, body)


def consistency():
    ax = Axes(0, 6, 0, 6.5, top=40, bottom=300)
    body = ax.frame([(v, str(v)) for v in range(7)], [(v, str(v)) for v in range(7)], "Extrinsic LLR times the sign, middle of the bin",
                    "Log ratio of the counts at v and −v")
    body.append(path([(ax.x(0), ax.y(0)), (ax.x(6), ax.y(6))], TEXT3, "3 3"))
    for m, shape, colour in ((0, "disc", CYAN), (1, "tri", ORANGE)):
        counts = histogram(m)
        body += [mark(ax.x((b + 0.5) / 4), ax.y(log_ratio(counts, b)), shape, colour) for b in range(0, 24, 2)]
    body.append(rect(80, 50, 200, 66, BG2, BG2, rx=3))
    body += key(88, 68, "", TEXT3, "consistent values", "3 3")
    body += [mark(101, 84, "disc", CYAN), text(121, 88, "log-MAP"), mark(101, 104, "tri", ORANGE), text(121, 108, "max-log-MAP")]
    return svg("Log ratio of the histogram of extrinsic values for log-MAP and max-log-MAP", 352, body)


def chart():
    body = []
    for point, left in ((LOW, 64), (HIGH, 384)):
        ax = Axes(0, 1, 0, 1, left=left, right=left + 236, top=66, bottom=302)
        values = curve(point)
        body += [text(left + 118, 30, f"{point / 100:.1f} dB".replace("-", "−"), "middle", weight_="600")]
        body += ax.frame(UNIT, UNIT, "Decoder 1 in, decoder 2 out", "Decoder 1 out, decoder 2 in")
        grid = [(i / STEPS, v) for i, v in enumerate(values)]
        body += [path([(ax.x(a), ax.y(b)) for a, b in grid], CYAN, width=2), path([(ax.x(b), ax.y(a)) for a, b in grid], ORANGE, "8 3", 2)]
        x = y = 0.0
        steps = [(0.0, 0.0)]
        for h in range(40):
            if h % 2 == 0:
                y = between(values, x)
            else:
                x = between(values, y)
            steps.append((x, y))
        body.append(path([(ax.x(a), ax.y(b)) for a, b in steps], TEXT3, width=1.2))
    body += key(64, 372, "", CYAN, "decoder 1") + key(200, 372, "", ORANGE, "decoder 2, axes exchanged", "8 3") + key(430, 372, "", TEXT3, "staircase")
    return svg("EXIT charts of the turbo code at two values of Eb/N0", 388, body)


def search():
    ax = Axes(-2.5, 10.5, -0.012, 0.014, top=40, bottom=300)
    rows = records("search")
    body = ax.frame([(v, f"{v / 100:.2f}".replace("-", "−")) for v in range(-2, 11, 2)],
                    [(v / 1000, f"{v / 1000:.3f}".replace("-", "−")) for v in range(-12, 13, 4)], "Eb/N0 in dB", "Smallest gap in bits")
    body.append(level(ax, 0, ""))
    for run in range(1, 11):
        body.append(path([(ax.x(r[1]), ax.y(r[3])) for r in rows if r[0] == run], TEXT3, "", 0.7))
    dots = [(ax.x(r[1]), ax.y(r[3])) for r in rows if r[0] == 0]
    body += [path(dots, CYAN, width=2), *(mark(x, y, "disc", CYAN) for x, y in dots)]
    x = ax.x(100 * threshold(0))
    body += [line(x, ax.y(0), x, 300, RED, 1.2, "3 3"), text(x + 6, 290, "0.034 dB")]
    body.append(rect(80, 46, 236, 46, BG2, BG2, rx=3))
    body += key(88, 64, "disc", CYAN, "200 blocks") + key(88, 84, "", TEXT3, "ten runs of 20 blocks each")
    return svg("Smallest gap between the transfer curve and the diagonal over Eb/N0", 352, body)


def trajectories():
    ax = Axes(0, 40, 0, 1.05, top=40, bottom=320)
    body = ax.frame([(v, str(v)) for v in range(0, 41, 5)], UNIT, "Half iteration", "Extrinsic information in bits")
    for point, label, y in ((HIGH, "0.3 dB", 0.93), (LOW, "−0.2 dB", 0.24)):
        body.append(path([(ax.x(h), ax.y(v)) for h, v in enumerate(staircase(curve(point)), 1)], TEXT3, width=1.8))
        for k, shape, colour in ((LONG, "disc", CYAN), (SHORT, "ring", ORANGE)):
            body += [mark(ax.x(r[2]), ax.y(r[4]), shape, colour) for r in loop(k, point) if r[2] % 2 == 1 or r[2] == 40]
        body.append(text(ax.x(39.8), ax.y(y), label, "end", weight_="600"))
    body.append(rect(400, 136, 212, 62, BG2, BG2, rx=3))
    body += key(408, 154, "", TEXT3, "staircase of the chart")
    body += [mark(421, 168, "disc", CYAN), text(441, 172, "decoder, 65,536 bits"), mark(421, 186, "ring", ORANGE), text(441, 190, "decoder, 1024 bits")]
    return svg("Extrinsic information for each half iteration, predicted and measured", 372, body)


CHARTS = {
    "fig-95-1-four-values.svg": four_values,
    "fig-95-2-gaussian-model.svg": model,
    "fig-95-3-measurement.svg": setup,
    "fig-95-4-consistency.svg": consistency,
    "fig-95-5-exit-charts.svg": chart,
    "fig-95-6-threshold.svg": search,
    "fig-95-7-trajectories.svg": trajectories,
}


def main():
    parser = argparse.ArgumentParser(description="Draw the figures of chapter 95.")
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
