"""Write the seven figures of chapter 72 of Error Correction Coding as SVG files.

    python3 python/ch72_charts.py
    python3 python/ch72_charts.py --out figures

The chart of word error rates is drawn from the counts in data/ch72/simulation.txt,
which python/ch72_simulation.py writes. The other figures are drawn from the small
examples that ch72_soft_decision_decoding_of_block_codes.py checks. The drawing
functions come from ch40_charts.py, ch48_charts.py and ch58_charts.py. Inside the
hub that holds both this repository and the book's website, the default output
folder is the site's figure folder for the book. In a clone of this repository
alone it is a folder named figures in the working directory.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, line, rect, svg, text
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch72_soft_decision_decoding_of_block_codes import RECORD, hard, wilson


def circle(x, y, radius, colour, dash=""):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{radius:.1f}" fill="none" stroke="{colour}"'
            f' stroke-width="1.5"{d}/>')


def received_values():
    y = [0.9, -0.1, 1.1, 0.8]
    out = heading("Four received values", "The sign gives the decision and the length gives the reliability.")
    zero, unit = 330, 190
    out += [line(zero, 66, zero, 232, TEXT3, 1.2, "3 3")]
    for i, v in enumerate(y):
        top = 78 + 38 * i
        colour = ORANGE if i == 1 else CYAN
        out += [text(24, top + 14, f"bit {i + 1}"), text(74, top + 14, f"{v:.1f}", mono=True),
                rect(min(zero, zero + unit * v), top, abs(unit * v), 20, colour, colour),
                text(560, top + 14, f"decided {1 if v < 0 else 0}")]
    out += [line(120, 238, 545, 238)]
    for v in (-1, -0.5, 0, 0.5, 1):
        x = zero + unit * v
        out += [line(x, 238, x, 242), text(x, 257, f"{v:g}", "middle")]
    out += [text(140, 278, "values read as 1"), text(420, 278, "values read as 0")]
    return svg("Received values 0.9, -0.1, 1.1 and 0.8 drawn as bars from zero", 292, out)


def signal_plane():
    out = heading("Two bits that repeat one another", "Bit 0 is sent as the pair (1, 1) and bit 1 as the pair (-1, -1).")
    cx, cy, u = 230, 250, 72
    x, y = (lambda v: cx + u * v), (lambda v: cy - u * v)
    out += [line(x(-2.5), cy, x(2.6), cy, TEXT3, 1), line(cx, y(-2.4), cx, y(2.5), TEXT3, 1)]
    out += [line(x(-2.2), y(2.2), x(2.2), y(-2.2), CYAN, 1.5, "3 3")]
    out += [circle(x(1), y(1), u * math.sqrt(2), CYAN), circle(x(1), y(1), u, ORANGE)]
    out += [mark(x(1), y(1), "disc", GREEN), mark(x(-1), y(-1), "disc", RED), mark(x(1.4), y(-0.3), "square", CYAN)]
    out += [text(x(1), y(1) - 10, "(1, 1)", "middle"), text(x(-1), y(-1) + 22, "(-1, -1)", "middle"),
            text(x(1.4) + 8, y(-0.3) + 16, "(1.4, -0.3)")]
    out += [text(x(2.6) + 4, cy + 4, "y1"), text(cx + 6, y(2.5) + 4, "y2")]
    left = 452
    out += [*key(left, 130, "", CYAN, "inside this circle"), text(left + 33, 146, "(1, 1) is nearest"),
            *key(left, 180, "", ORANGE, "largest circle in"), text(left + 33, 196, "which both signs"),
            text(left + 33, 212, "are positive"),
            *key(left, 320, "", CYAN, "equally far from", "3 3"), text(left + 33, 336, "the two pairs")]
    return svg("Signal pairs of the two-bit repetition code with circles of radius 1 and root 2", 440, out)


def trial_counts():
    counts = [4, 3, 2, 3, 4, 5, 6, 7]
    out = heading("Erasures plus twice the errors", "A trial succeeds for certain when its count lies below d = 3.")
    ax = Axes(0, 7, 0, 8, top=78, bottom=300)
    out += ax.frame([(v, str(v)) for v in range(8)], [(v, str(v)) for v in range(0, 9, 2)],
                    "number e of erased positions, least reliable first", "e + 2t")
    out += [line(ax.x(0), ax.y(3), ax.x(7), ax.y(3), ORANGE, 1.5, "3 3"), text(ax.x(6.1), ax.y(3) + 16, "d = 3", fill=ORANGE)]
    out += [path([(ax.x(e), ax.y(v)) for e, v in enumerate(counts)], CYAN)]
    for e, v in enumerate(counts):
        out.append(mark(ax.x(e), ax.y(v), "disc" if v < 3 else "ring", GREEN if v < 3 else CYAN))
    out += [text(ax.x(2), ax.y(2) + 20, "both errors erased", "middle")]
    return svg("The count e plus 2t against e for one received word", 352, out)


def test_patterns():
    out = heading("Test patterns for d = 5", "Fifteen positions run from the least reliable at the left to the most reliable.")
    left, size = 250, 24
    rows = [("algorithm 3", [(), (1, 2), (1, 2, 3, 4)], GREEN),
            ("algorithm 2", [(), (1,), (2,), (1, 2)], CYAN),
            ("algorithm 1", [(1, 2), (3, 9), (14, 15)], ORANGE)]
    top = 74
    notes = {"algorithm 3": "all 3 patterns", "algorithm 2": "all 4 patterns", "algorithm 1": "3 of its 105 patterns"}
    for name, patterns, colour in rows:
        out += [text(24, top + 14, name, weight_="600"), text(24, top + 32, notes[name], fill=TEXT3)]
        for p in patterns:
            for j in range(15):
                on = j + 1 in p
                out += [rect(left + size * j, top, size - 3, 20, colour if on else BG2, colour if on else TEXT3)]
            top += 25
        top += 16
    out += [text(left, top + 6, "least reliable"), text(left + 15 * size - 3, top + 6, "most reliable", "end")]
    return svg("Which positions the test patterns of the three Chase algorithms flip", top + 24, out)


def ordered_statistics():
    out = heading("Building a codeword from four positions", "The columns run from the most reliable position to the least reliable.")
    columns = [4, 6, 7, 5, 3, 2, 1]
    y = [0.3, 0.4, -0.5, 1.2, 0.9, 1.1, 1.0]
    z = hard(y)
    zero, one = (1, 1, 1, 0, 0, 0, 0), (0, 0, 0, 0, 0, 0, 0)
    basis = (4, 6, 7, 3)
    left, w = 210, 58
    labels = ["position", "reliability", "hard decision", "order 0 codeword", "flip position 3"]
    values = [columns, [f"{abs(y[c - 1]):.1f}" for c in columns], [z[c - 1] for c in columns],
              [zero[c - 1] for c in columns], [one[c - 1] for c in columns]]
    for r_, (label, row) in enumerate(zip(labels, values)):
        top = 66 + 36 * r_
        out.append(text(24, top + 19, label))
        for j, v in enumerate(row):
            wrong = r_ > 2 and v != z[columns[j] - 1]
            if r_:
                out.append(rect(left + w * j, top, w - 6, 28, BG2, ORANGE if wrong else TEXT3, 2 if wrong else 1))
            out.append(text(left + w * j + (w - 6) / 2, top + 19, str(v), "middle", mono=True))
    for j, c in enumerate(columns):
        if c in basis:
            out.append(rect(left + w * j - 3, 66, w, 180, "none", CYAN, 1.5, 4))
    out += [text(24, 274, "outlined columns: the four most reliable independent positions", fill=CYAN),
            text(24, 294, "orange boxes: positions where the codeword differs from the hard decision", fill=ORANGE)]
    return svg("Ordered statistics decoding of one received word of the (7,4) code", 310, out)


def orthogonal_checks():
    out = heading("Three checks that share only bit 1", "Each check joins bit 1 to two further bits, and no further bit is used twice.")
    pairs = [((2, 2), (3, 1), "0.735"), ((4, 2), (5, 1), "0.735"), ((6, 2), (7, 2), "1.325")]
    out += [rect(24, 146, 130, 48, BG2, ORANGE, 1.5, 4), text(89, 166, "bit 1", "middle"),
            text(89, 184, "reliability 2", "middle")]
    out += [line(154, 170, 184, 170), line(184, 98, 184, 242)]
    for i, (a, b, w) in enumerate(pairs):
        y = 98 + 72 * i
        out += [line(184, y, 210, y), rect(210, y - 24, 84, 48, BG2, CYAN, 1.5, 4),
                text(252, y - 4, f"check {i + 1}", "middle"), text(252, y + 14, "fails", "middle")]
        out += [line(294, y, 320, y)]
        for k, (bit, rel) in enumerate((a, b)):
            x = 320 + 92 * k
            out += [rect(x, y - 24, 82, 48, BG2, TEXT3, 1, 4), text(x + 41, y - 4, f"bit {bit}", "middle"),
                    text(x + 41, y + 14, f"rel. {rel}", "middle")]
        out += [line(402, y, 412, y), text(510, y + 4, f"weight {w}")]
    out += [text(24, 298, "The weights add to 2.796, which is more than 2, so bit 1 is changed.")]
    return svg("Three orthogonal parity checks on bit 1 with their weights", 316, out)


def word_error_rates():
    with open(RECORD, encoding="utf-8") as f:
        rows = [[int(v) for v in ln.split()] for ln in f if not ln.startswith("#")]
    out = heading("Word error rates of the (15,7) BCH code", "Each point has a million words, and the bars are 95% intervals.")
    ax = Axes(0, 5, -3, 0, top=84, bottom=350)
    ax_ys = [(v, label) for v, label in ((0, "1"), (-1, "0.1"), (-2, "0.01"), (-3, "0.001"))]
    out += ax.frame([(v, str(v)) for v in range(6)], ax_ys, "Eb/N0 in dB", "word error rate")
    series = [(2, "square", RED, "hard decisions, up to two errors", "", 0),
              (3, "ring", ORANGE, "Chase algorithm 2, four patterns", "", 0),
              (5, "disc", CYAN, "maximum likelihood, 128 codewords", "", -2),
              (4, "open", GREEN, "ordered statistics, order 1", "3 3", 2)]
    for column, shape, colour, _, dash, shift in series:
        points = [(ax.x(row[0]) + shift, ax.y(math.log10(row[column] / row[1]))) for row in rows]
        out.append(path(points, colour, dash))
        for (x, y), row in zip(points, rows):
            lo, hi = wilson(row[column], row[1])
            out += [line(x, ax.y(math.log10(lo)), x, ax.y(math.log10(hi)), colour, 1.5), mark(x, y, shape, colour)]
    for i, (_, shape, colour, label, dash, _) in enumerate(series):
        out += key(84, 282 + 18 * i, shape, colour, label, dash)
    return svg("Word error rate against Eb/N0 for four decoders of the (15,7) code", 402, out)


CHARTS = {
    "fig-72-1-received-values.svg": received_values,
    "fig-72-2-signal-plane.svg": signal_plane,
    "fig-72-3-trial-counts.svg": trial_counts,
    "fig-72-4-test-patterns.svg": test_patterns,
    "fig-72-5-ordered-statistics.svg": ordered_statistics,
    "fig-72-6-orthogonal-checks.svg": orthogonal_checks,
    "fig-72-7-word-error-rates.svg": word_error_rates,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=default_out())
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        body = draw()
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(body)
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
