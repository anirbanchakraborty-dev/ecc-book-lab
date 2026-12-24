"""Write the eight figures of chapter 80 of Error Correction Coding as SVG files.

    python3 python/ch80_charts.py
    python3 python/ch80_charts.py --out figures

The simulated points come from the counts in data/ch80/, which ch80_simulation.py writes.
The curves for hard decisions and the guaranteed gains come from the formulas in
ch80_lab_soft_decision_gain.py. Inside the hub that holds both this repository and the
book's website, the default output folder is the site's figure folder for the book. In a
clone of this repository alone it is a folder named figures in the working directory.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, line, rect, svg, text, wire
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch80_lab_soft_decision_gain import (DATA, LABELS, RECEIVED, SENT, SMALL_COLUMNS, bch_columns, bounded,
                                         load, simulated_crossing, small_chase, solve, union, weights, wilson)

VIOLET = "var(--violet,#6b3fa0)"


def one_word():
    z = [int(v < 0) for v in RECEIVED]
    r = [abs(v) for v in RECEIVED]
    out = heading("One received word of the extended Hamming (8,4) code",
                  "Shaded bits differ from the hard decisions.")
    x0, cw = 214, 48
    rows = [("position label", LABELS, None), ("received value", [f"{v:+d}" for v in RECEIVED], None),
            ("hard decisions", z, None), ("hard-decision answer", small_chase(z, r, 0)[1], RED),
            ("Chase answer, p = 2", small_chase(z, r, 2)[1], GREEN), ("order-0 answer", SENT, GREEN),
            ("sent word", SENT, TEXT3)]
    y = 66
    for name, values, colour in rows:
        out.append(text(x0 - 12, y + 18, name, "end"))
        for i, v in enumerate(values):
            hot = colour is not None and v != z[i]
            out.append(rect(x0 + i * cw, y, cw, 26, BG2 if hot else "none", colour if hot else TEXT3,
                            2 if hot else 1))
            out.append(text(x0 + (i + 0.5) * cw, y + 18, str(v), "middle", mono=True,
                            weight_="600" if hot else ""))
        y += 34
    out += [text(370, y + 14, "Discrepancy: 8 for the hard-decision answer, 6 for the sent word.", "middle")]
    return svg("The hard, Chase and order-0 answers for one received word of eight values", y + 30, out)


def experiment():
    out = heading("One noisy word, every decoder", "All decoders of a code answer the same received word.")

    def box(x, y, w, h, title, *lines, colour="currentColor"):
        return [rect(x, y, w, h, BG2, colour, rx=3), text(x + w / 2, y + 19, title, "middle", weight_="600")] + [
            text(x + w / 2, y + 36 + 15 * i, s, "middle", size=11) for i, s in enumerate(lines)]
    out += box(14, 162, 104, 74, "Source", "random message,", "encoder")
    out += box(150, 162, 104, 74, "Channel", "+1 or −1 plus", "Gaussian noise")
    out += [wire([(118, 199), (149, 199)], True), line(254, 199, 278, 199)]
    decoders = [("Hard decisions", "bounded distance"), ("Chase", "p = 1 to 3 or 1 to 6"), ("Ordered statistics", "orders 0, 1 and 2"),
                ("All codewords", "(8,4) code only"), ("Rounded values", "(32,21) code, Chase p = 3")]
    tops = [64, 122, 180, 238, 296]
    for y, (a, b) in zip(tops, decoders):
        out += [rect(300, y, 166, 46, BG2, rx=3), text(383, y + 19, a, "middle", weight_="600"),
                text(383, y + 36, b, "middle", size=11), wire([(278, y + 23), (299, y + 23)], True),
                line(466, y + 23, 486, y + 23)]
    out += [line(278, tops[0] + 23, 278, tops[-1] + 23), line(486, tops[0] + 23, 486, tops[-1] + 23)]
    out += box(508, 150, 118, 98, "Compare", "with the sent word,", "count per decoder", "and per pair of", "decoders")
    out += [wire([(486, 199), (507, 199)], True)]
    out += [wire([(66, 236), (66, 366), (567, 366), (567, 249)], True, stroke=TEXT3), text(76, 360, "sent word", fill=TEXT3, size=11)]
    return svg("The paired experiment, from source to counts", 386, out)


LOG_TICKS = [(0, "1"), (-1, "0.1"), (-2, "0.01"), (-3, "0.001"), (-4, "0.0001")]


def curves(title, note, name, series, legend_at, floor, xticks, height=402, exact=True):
    """Word error rates on a log scale with 95% intervals, over the exact hard-decision curve."""
    wrong, closer, _, xs, n = load(name)
    out = heading(title, note)
    ax = Axes(xticks[0], xticks[-1], floor, 0, top=84, bottom=350)
    out += ax.frame([(v, str(v)) for v in xticks], [t for t in LOG_TICKS if t[0] >= floor],
                    "Eb/N0 in dB", "word error rate")
    if exact:
        fine = [xs[0] + i * (xs[-1] - xs[0]) / 80 for i in range(81)]
        out.append(path([(ax.x(v), ax.y(math.log10(bounded(name, v)))) for v in fine], RED))
    for d, shape, colour, _, dash, shift in series:
        counts = closer["any"] if d == "bound" else wrong[d]
        points = [(ax.x(v) + shift, ax.y(math.log10(counts[v] / n))) for v in xs]
        if d != "hard":
            out.append(path(points, colour, dash))
        for (x, y), v in zip(points, xs):
            lo, hi = wilson(counts[v], n)
            out += [line(x, ax.y(math.log10(lo)), x, ax.y(math.log10(hi)), colour, 1.5), mark(x, y, shape, colour)]
    out.append(rect(legend_at[0] - 8, legend_at[1] - 18, 252, 18 * len(series) + 10, BG2, "none", rx=3))
    for i, (_, shape, colour, label, dash, _) in enumerate(series):
        out += key(legend_at[0], legend_at[1] + 18 * i, shape, colour, label, dash)
    return svg(title, height, out)


def large_rates():
    return curves("Word error rates of the extended (32,21) BCH code",
                  "Each point has a million words, and the bars are 95% intervals.", "large",
                  [("hard", "square", RED, "hard decisions, exact curve", "", 0),
                   ("osd0", "triangle", VIOLET, "ordered statistics, order 0", "", 0),
                   ("chase3", "ring", ORANGE, "Chase, p = 3", "", 0),
                   ("osd1", "disc", CYAN, "ordered statistics, order 1", "", -2),
                   ("bound", "open", GREEN, "lower bound on maximum likelihood", "3 3", 2)],
                  (84, 262), -4.5, [2, 3, 4, 5, 6])


def small_rates():
    return curves("Word error rates of the extended Hamming (8,4) code",
                  "Each point has a million words, and the bars are 95% intervals.", "small",
                  [("hard", "square", RED, "hard decisions, exact curve", "", 0),
                   ("osd0", "triangle", VIOLET, "ordered statistics, order 0", "", 0),
                   ("chase1", "ring", ORANGE, "Chase, p = 1", "", 0),
                   ("chase2", "disc", CYAN, "Chase, p = 2", "", -2),
                   ("ml", "open", GREEN, "maximum likelihood, 16 codewords", "3 3", 2)],
                  (84, 262), -4.5, [2, 3, 4, 5, 6, 7])


def gain_of(name, d, target):
    wrong, _, _, _, n = load(name)
    exact = solve(lambda v: bounded(name, v), target)
    mid, lo, hi = simulated_crossing(wrong[d], n, target)
    return exact - mid, exact - hi, exact - lo


def gain_steps():
    out = heading("Soft-decision gain of the (32,21) code at a word error rate of 0.01",
                  "The 95% intervals of the gains are smaller than the marks.")
    ax = Axes(-0.5, 10.5, 0, 2.5, top=84, bottom=330)
    ticks = [(i, str(i)) for i in range(7)] + [(8 + i, str(i)) for i in range(3)]
    out += ax.frame(ticks, [(v / 2, f"{v / 2:.1f}") for v in range(6)], "", "gain in dB")
    top = gain_of("large", "osd2", 1e-2)[0]
    out += [line(ax.x(-0.5), ax.y(top), ax.x(10.5), ax.y(top), TEXT3, 1, "3 3"),
            text(ax.x(-0.3), ax.y(top) - 7, "order 2", fill=TEXT3, size=11)]
    for i in range(7):
        g = (0, 0, 0) if i == 0 else gain_of("large", f"chase{i}", 1e-2)
        out += bar(ax, i, g, "ring" if i else "square", ORANGE if i else RED)
    for i in range(3):
        out += bar(ax, 8 + i, gain_of("large", f"osd{i}", 1e-2), "disc", CYAN)
    out += [text(ax.x(3), 369, "Chase, tested positions p", "middle"),
            text(ax.x(9), 369, "ordered statistics, order", "middle"),
            text(ax.x(0.25), ax.y(0.05) - 6, "hard decisions", size=11)]
    return svg("Gain against the number of tested positions and against the order", 384, out)


def bar(ax, x, g, shape, colour):
    return [line(ax.x(x), ax.y(g[1]), ax.x(x), ax.y(g[2]), colour, 1.5),
            mark(ax.x(x), ax.y(g[0]), shape, colour),
            text(ax.x(x), ax.y(g[0]) + 21, f"{g[0]:.2f}", "middle", mono=True, size=11)] if g[0] else [
            mark(ax.x(x), ax.y(0), shape, colour)]


def gain_work():
    out = heading("Gain against work for the (32,21) code at a word error rate of 0.01",
                  "Mean operations over 2,000 words at 4 dB, on a logarithmic scale.")
    ops = {a: int(b) for a, b in (ln.split() for ln in (DATA / "work.txt").read_text().splitlines())}
    ax = Axes(math.log10(20), math.log10(4000), 0, 2.5, top=84, bottom=330)
    ticks = [(math.log10(v), f"{v:,}") for v in (30, 100, 300, 1000, 3000)]
    out += ax.frame(ticks, [(v / 2, f"{v / 2:.1f}") for v in range(6)], "operations per received word", "gain in dB")
    chain = []
    for i in range(7):
        d = f"chase{i}" if i else "hard"
        x = ax.x(math.log10(ops[d] / ops["words"]))
        y = ax.y(gain_of("large", d, 1e-2)[0] if i else 0)
        chain.append((x, y))
    out.append(path(chain, ORANGE))
    for i, (x, y) in enumerate(chain):
        out.append(mark(x, y, "ring" if i else "square", ORANGE if i else RED))
        out.append(text(x - 10, y - 8, f"p = {i}" if i else "hard", "end", size=11))
    chain = []
    for i in range(3):
        d = f"osd{i}"
        chain.append((ax.x(math.log10(ops[d] / ops["words"])), ax.y(gain_of("large", d, 1e-2)[0])))
    out.append(path(chain, CYAN, "3 3"))
    for i, (x, y) in enumerate(chain):
        out += [mark(x, y, "disc", CYAN), text(x + 10, y + 18, f"order {i}", size=11)]
    out += key(400, 290, "ring", ORANGE, "Chase") + key(400, 308, "disc", CYAN, "ordered statistics", "3 3")
    return svg("Gain against operations per word for Chase and ordered statistics", 384, out)


def few_bits():
    return curves("Chase decoding with p = 3 from received values of few bits",
                  "Extended (32,21) BCH code, a million words a point, 95% intervals.", "large",
                  [("bits2", "triangle", VIOLET, "2 bits, a zero level", "", 0),
                   ("hard", "square", RED, "hard decisions, exact curve", "", 0),
                   ("sign2", "open", CYAN, "2 bits, sign and weak or strong", "3 3", 0),
                   ("bits3", "ring", ORANGE, "3 bits", "", 0),
                   ("bits4", "triangle", CYAN, "4 bits", "", 0),
                   ("chase3", "disc", GREEN, "real values", "", 0)],
                  (84, 248), -4.5, [2, 3, 4, 5, 6])


def limit():
    out = heading("Gain of maximum likelihood over hard decisions",
                  "Curves are guaranteed gains from the union bound, points are simulated.")
    ax = Axes(1.4, 16, 1.5, 3.25, top=84, bottom=330)
    out += ax.frame([(e, "1" if e == 0 else "10" + f'<tspan dy="-5" font-size="9">-{e}</tspan>') for e in range(2, 17, 2)],
                    [(v / 2, f"{v / 2:.1f}") for v in range(3, 7)], "word error rate", "gain in dB")
    three = 10 * math.log10(2)
    out += [line(ax.x(2), ax.y(three), ax.x(16), ax.y(three), TEXT3, 1, "3 3"),
            text(ax.x(16), ax.y(three) - 7, "3.01 dB, the limit for both codes", "end", fill=TEXT3, size=11)]
    for name, spectrum, colour, shape, d in (("small", weights(SMALL_COLUMNS, 4), GREEN, "open", "ml"),
                                             ("large", weights(bch_columns(), 11), CYAN, "disc", "osd2")):
        points = []
        for i in range(57):
            e = 2 + i / 4
            g = solve(lambda v: bounded(name, v), 10 ** -e) - solve(lambda v: union(name, spectrum, v), 10 ** -e)
            if g >= 1.5:
                points.append((ax.x(e), ax.y(g)))
        out.append(path(points, colour))
        for e in (2, 3):
            g = gain_of(name, d, 10.0 ** -e)
            x = ax.x(e)
            out += [line(x, ax.y(g[1]), x, ax.y(g[2]), colour, 1.5), mark(x, ax.y(g[0]), shape, colour)]
    out += key(310, 286, "open", GREEN, "(8,4), maximum likelihood")
    out += key(310, 306, "disc", CYAN, "(32,21), points from order 2")
    return svg("Gain of maximum-likelihood decoding against word error rate, with its limit", 384, out)


CHARTS = {
    "fig-80-1-one-word.svg": one_word,
    "fig-80-2-paired-experiment.svg": experiment,
    "fig-80-3-bch-word-error-rates.svg": large_rates,
    "fig-80-4-hamming-word-error-rates.svg": small_rates,
    "fig-80-5-gain-per-step.svg": gain_steps,
    "fig-80-6-gain-against-work.svg": gain_work,
    "fig-80-7-few-bits.svg": few_bits,
    "fig-80-8-gain-limit.svg": limit,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default=default_out(), help="folder to write the SVG files into")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as handle:
            handle.write(draw())
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
