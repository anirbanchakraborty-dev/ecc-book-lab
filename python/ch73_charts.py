"""Write the eight figures of chapter 73 of Error Correction Coding as SVG files.

    python3 python/ch73_charts.py
    python3 python/ch73_charts.py --out figures

The states, branches, spans and sums drawn come from the functions of
ch73_trellises_for_block_codes.py, which checks the numbers of the chapter. The
drawing functions come from ch40_charts.py, ch48_charts.py and ch58_charts.py.
Inside the hub that holds both this repository and the book's website, the
default output folder is the site's figure folder for the book. In a clone of
this repository alone it is a folder named figures in the working directory.
"""

import argparse
import math
import os

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, line, rect, svg, text
from ch48_charts import heading
from ch58_charts import Axes, key, mark, path
from ch73_trellises_for_block_codes import CODES, Trellis, active_profile, golay_order, reorder, row, span

ZERO = "5 4"


def state(x, y, colour="currentColor", radius=4.5, hollow=False):
    fill = BG2 if hollow else colour
    return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{radius}" fill="{fill}" stroke="{colour}" stroke-width="1.2"/>'


def branch(p, q, bit, colour="currentColor", width=1.2):
    return line(*p, *q, colour, width, "" if bit else ZERO)


def legend(x, y):
    out = []
    for i, (label, dash) in enumerate((("bit 0", ZERO), ("bit 1", ""))):
        out += [line(x + 92 * i, y - 4, x + 92 * i + 30, y - 4, "currentColor", 1.4, dash),
                text(x + 92 * i + 37, y, label)]
    return out


def times(xs, y):
    return [text(x, y, f"time {t}" if t == 0 else str(t), "middle", fill=TEXT3) for t, x in enumerate(xs)]


def draw_trellis(trellis, xs, place, bold=()):
    """The branches and states of a trellis with one-bit sections. place(t, s) is the height of a state,
    and bold holds a word whose path is drawn thick and green."""
    out, late, on = [], [], {(0, 0)}
    where = 0
    for t, section in enumerate(trellis.branches):
        target = None
        for a, (bit,), b in section:
            p, q = (xs[t], place(t, a)), (xs[t + 1], place(t + 1, b))
            if bold and a == where and bit == bold[t]:
                late.append(branch(p, q, bit, GREEN, 3))
                target = b
            else:
                out.append(branch(p, q, bit))
        if bold:
            where = target
            on.add((t + 1, where))
    for t, states in enumerate(trellis.states):
        for s in states:
            late.append(state(xs[t], place(t, s), GREEN if bold and (t, s) in on else "currentColor"))
    return out + late


def parity_graph():
    out = heading("The eight words of the (4,3) parity code as paths", "The thick path spells 0110.")
    xs = [100 + 110 * t for t in range(5)]
    out += draw_trellis(Trellis(*CODES["(4,3)"]), xs, lambda t, s: 90 + 80 * s, row("0110"))
    out += [text(84, 94, "even", "end"), text(84, 174, "odd", "end")]
    out += times(xs, 208) + legend(226, 238)
    return svg("Trellis of the (4,3) parity code with the path of the word 0110", 252, out)


def syndrome_graph():
    trellis = Trellis(*CODES["(5,2)"])
    out = heading("The syndrome trellis of the (5,2) code",
                  "Gray lines and hollow dots lie on no codeword's path.")
    xs = [110 + 100 * t for t in range(6)]
    place = lambda t, s: 80 + 34 * s
    reach = [{0}]
    ghosts, dots = [], []
    for t, column in enumerate((0b110, 0b101, 0b100, 0b010, 0b001)):
        kept = set(trellis.branches[t])
        following = set()
        for s in sorted(reach[-1]):
            for bit in (0, 1):
                to = s ^ (column if bit else 0)
                following.add(to)
                if (s, (bit,), to) not in kept:
                    ghosts.append(branch((xs[t], place(t, s)), (xs[t + 1], place(t + 1, to)), bit, TEXT3, 0.6))
        reach.append(following)
        dots += [state(xs[t + 1], place(t + 1, s), TEXT3, 3, True)
                 for s in sorted(following) if s not in trellis.states[t + 1]]
    out += ghosts + dots + draw_trellis(trellis, xs, place, row("01101"))
    out += [text(92, place(0, s) + 4, f"{s:03b}", "end", mono=True) for s in range(8)]
    out += times(xs, 350)
    out += [text((xs[t] + xs[t + 1]) / 2, 372, h, "middle", mono=True, size=11)
            for t, h in enumerate(("110", "101", "100", "010", "001"))]
    out += [text(92, 372, "column", "end", fill=TEXT3, size=11)] + legend(240, 402)
    return svg("Syndrome trellis of the (5,2) code before and after trimming", 416, out)


def span_bars():
    gen = CODES["(8,4)"][0]
    oriented = [row("11110000"), row("01011010"), row("00111100"), row("00001111")]
    out = heading("Spans of two generator matrices of the (8,4) code",
                  "A row is active at each vertical line that its bar crosses.")
    x0, cell = 150, 52
    for top, name, rows, colour in ((74, "rows as given", gen, ORANGE), (240, "after row additions", oriented, GREEN)):
        out.append(text(12, top + 4, name, weight_="600"))
        for t in range(9):
            out.append(line(x0 + cell * t, top + 14, x0 + cell * t, top + 118, TEXT3, 0.6, "3 3"))
        for i, r in enumerate(rows):
            s, e = span(r)
            y = top + 20 + 24 * i
            out.append(rect(x0 + cell * (s - 1) + 7, y, cell * (e - s + 1) - 14, 18, BG2, colour, 1.4, 3))
            out += [text(x0 + cell * (j + 0.5), y + 13, str(b), "middle", mono=True) for j, b in enumerate(r)
                    if s <= j + 1 <= e]
        out.append(text(x0 - 14, top + 134, "active rows", "end", fill=TEXT3))
        active = [int(math.log2(v)) for v in active_profile(rows)[0]]
        out += [text(x0 + cell * t, top + 134, str(a), "middle", mono=True, weight_="600")
                for t, a in enumerate(active)]
    out.append(text(x0 - 14, 398, "states", "end", fill=TEXT3))
    out += [text(x0 + cell * t, 398, str(v), "middle", mono=True, weight_="600", fill=GREEN)
            for t, v in enumerate(active_profile(oriented)[0])]
    out.append(text(x0 - 14, 422, "time", "end", fill=TEXT3))
    out += [text(x0 + cell * t, 422, str(t), "middle", fill=TEXT3) for t in range(9)]
    return svg("Spans of the rows of two generator matrices of the (8,4) code", 436, out)


def eight_four_graph():
    trellis = Trellis(*CODES["(8,4)"])
    out = heading("The trimmed syndrome trellis of the (8,4) code", "The thick path spells 01011010.")
    xs = [60 + 65 * t for t in range(9)]

    def place(t, s):
        states = trellis.states[t]
        gap = 28 if len(states) == 8 else 56
        return 178 + gap * (states.index(s) - (len(states) - 1) / 2)

    out += draw_trellis(trellis, xs, place, row("01011010"))
    out += times(xs, 306)
    out += [text(12, 326, "states", fill=TEXT3)]
    out += [text(x, 326, str(v), "middle", mono=True) for x, v in zip(xs, trellis.profile()) if x > 60]
    out += legend(240, 354)
    return svg("Trimmed syndrome trellis of the (8,4) extended Hamming code", 368, out)


def two_profiles(title, note, first, second, names, step, top_power):
    n = len(first) - 1
    out = heading(title, note)
    ax = Axes(0, n, 0, top_power, top=92, bottom=290)
    out += ax.frame([(v, str(v)) for v in range(0, n + 1, step)],
                    [(v, str(2 ** v)) for v in range(0, top_power + 1, 1 if top_power < 6 else 2)], "time", "states")
    for profile, colour, shape, dash in ((second, ORANGE, "open", "3 3"), (first, GREEN, "disc", "")):
        points = [(ax.x(t), ax.y(math.log2(v))) for t, v in enumerate(profile)]
        out.append(path(points, colour, dash))
        out += [mark(x, y, shape, colour) for x, y in points]
    out += key(150, 354, "disc", GREEN, names[0]) + key(370, 354, "open", ORANGE, names[1], "3 3")
    return out


def order_profiles():
    gen, check = CODES["(8,4)"]
    swapped = [0, 1, 2, 4, 3, 5, 6, 7]
    out = two_profiles("States of the (8,4) code in two orders", "Each grid line stands for twice the states of the one below.",
                       Trellis(gen, check).profile(), Trellis(reorder(gen, swapped), reorder(check, swapped)).profile(),
                       ("order as given", "places 4 and 5 exchanged"), 1, 4)
    return svg("State profiles of the (8,4) code in two coordinate orders", 370, out)


def golay_profiles():
    gen, check = CODES["(24,12)"]
    order, _ = golay_order()
    out = two_profiles("States of the (24,12) Golay code in two orders", "Each grid line stands for four times the states of the one below.",
                       Trellis(reorder(gen, order), reorder(check, order)).profile(), Trellis(gen, check).profile(),
                       ("order in groups of four", "systematic order"), 4, 12)
    return svg("State profiles of the (24,12) Golay code in two coordinate orders", 370, out)


def sections_graph():
    trellis = Trellis(*CODES["(8,4)"], [0, 4, 8])
    out = heading("The (8,4) code in two sections of four bits", "Each line stands for two parallel branches.")
    xs, middle = (90, 320, 550), 166
    spots = {s: 82 + 56 * i for i, s in enumerate(sorted(trellis.states[1],
             key=lambda s: min(l for _, l, b in trellis.branches[0] if b == s)))}
    lines, labels = [], []
    for t, section in enumerate(trellis.branches):
        for s, y in spots.items():
            pair = ["".join(map(str, l)) for a, l, b in section if s == (b if t == 0 else a)]
            p, q = ((xs[0], middle), (xs[1], y)) if t == 0 else ((xs[1], y), (xs[2], middle))
            thick = "0101" in pair
            lines.append(line(*p, *q, GREEN if thick else "currentColor", 3 if thick else 1.3))
            f = 0.62 if t == 0 else 0.38
            x, h = p[0] + f * (q[0] - p[0]), p[1] + f * (q[1] - p[1])
            labels += [rect(x - 39, h - 9, 78, 18, BG2, GREEN if thick else TEXT3, 1.4 if thick else 0.8, 3),
                       text(x, h + 4, " ".join(pair), "middle", mono=True, size=11)]
    out += lines + labels
    out += [state(xs[0], middle), state(xs[2], middle)] + [state(xs[1], y) for y in spots.values()]
    out += [text(x, 290, label, "middle", fill=TEXT3) for x, label in zip(xs, ("time 0", "time 4", "time 8"))]
    return svg("Trellis of the (8,4) code in two sections of four bits", 306, out)


def by_hand():
    trellis = Trellis(*CODES["(4,3)"])
    values = [9, -1, 11, 8]
    table = trellis.viterbi(values)[3]
    out = heading("Viterbi decoding of 0.9, -0.1, 1.1, 0.8", "Each state shows its greatest sum. A cross marks a branch that lost.")
    xs = [90 + 120 * t for t in range(5)]
    place = lambda t, s: 128 + 100 * s
    late = []
    for t, section in enumerate(trellis.branches):
        out.append(text(xs[t] + 60, 78, f"{values[t] / 10:.1f}", "middle", mono=True, fill=CYAN, weight_="600"))
        for a, (bit,), b in section:
            p, q = (xs[t], place(t, a)), (xs[t + 1], place(t + 1, b))
            total = table[t][a] + (-values[t] if bit else values[t])
            if total < table[t + 1][b]:
                out.append(branch(p, q, bit, TEXT3, 0.8))
                x, y = p[0] + 0.76 * (q[0] - p[0]), p[1] + 0.76 * (q[1] - p[1])
                late += [line(x - 5, y - 5, x + 5, y + 5, RED, 2), line(x - 5, y + 5, x + 5, y - 5, RED, 2)]
            elif a == 0 and b == 0:
                out.append(branch(p, q, bit, GREEN, 3))
            else:
                out.append(branch(p, q, bit))
    out += late
    for t, sums in enumerate(table):
        for s, total in sums.items():
            out.append(state(xs[t], place(t, s), GREEN if s == 0 else "currentColor"))
            out.append(text(xs[t], place(t, s) + (-14 if s == 0 else 22), f"{total / 10:.1f}", "middle", mono=True,
                            weight_="600"))
    out += [text(74, 132, "even", "end"), text(74, 232, "odd", "end")]
    out += times(xs, 276) + legend(226, 306)
    return svg("Viterbi decoding on the two-state trellis of the (4,3) parity code", 320, out)


CHARTS = {
    "fig-73-1-parity-trellis.svg": parity_graph,
    "fig-73-2-syndrome-trellis.svg": syndrome_graph,
    "fig-73-3-spans.svg": span_bars,
    "fig-73-4-trellis-of-the-8-4-code.svg": eight_four_graph,
    "fig-73-5-two-orders.svg": order_profiles,
    "fig-73-6-golay-orders.svg": golay_profiles,
    "fig-73-7-two-sections.svg": sections_graph,
    "fig-73-8-viterbi-by-hand.svg": by_hand,
}


def main():
    parser = argparse.ArgumentParser(description="Write the figures of chapter 73 as SVG files.")
    parser.add_argument("--out", default=default_out(), help="folder that receives the files")
    out = parser.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        body = draw()
        with open(os.path.join(out, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(body)
        print(f"wrote {name}")


if __name__ == "__main__":
    main()
