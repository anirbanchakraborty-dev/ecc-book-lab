"""Draw the figures of chapter 52 of Error Correction Coding, "ARQ and
Retransmission Protocols".

Needs Python 3.10 or later and nothing beyond the standard library:

    python3 python/ch52_charts.py --out <folder>

Every value drawn comes from ch52_arq_and_retransmission_protocols.py: the
curves are its formulas, the simulated points are its simulations with the same
seeds, and the residual errors use its counts of undetected patterns.

The fonts and the page's color tokens come from ch40_charts.py, which also stops
the program at any text that overlaps other text or leaves the figure.
"""

import argparse
import os
from decimal import Decimal, getcontext
from math import log10

from ch40_charts import BG2, CYAN, GREEN, ORANGE, RED, TEXT3, default_out, dot, line, rect, svg, text, wire
from ch48_charts import heading
from ch52_arq_and_retransmission_protocols import (A, CRC16, CRC32, N, P_BIT, bursty, dual_weights, frame_error,
                                                   go_back_n, go_back_n_bursts, independent, simulate_gbn,
                                                   simulate_sr, stop_and_wait, weight_five)

W = 640


def curve(points: list, stroke: str, width: float = 1.8, dash: str = "") -> str:
    d = "M" + "L".join(f"{x:.1f} {y:.1f}" for x, y in points)
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    return f'<path d="{d}" fill="none" stroke="{stroke}" stroke-width="{width}"{extra}/>'


def cross(x: float, y: float) -> list:
    return [line(x - 5, y - 5, x + 5, y + 5, stroke=RED, width=2), line(x - 5, y + 5, x + 5, y - 5, stroke=RED, width=2)]


def square(x: float, y: float) -> str:
    return rect(x - 3.5, y - 3.5, 7, 7, fill=ORANGE, stroke=ORANGE)


def message(x1: float, y1: float, x2: float, drop: float, lost: bool, stroke: str = "currentColor") -> list:
    """One message between the two lifelines, falling by `drop` as time passes."""
    if lost:
        xm, ym = x1 + 0.55 * (x2 - x1), y1 + 0.55 * drop
        return [line(x1, y1, xm, ym, stroke=stroke)] + cross(xm, ym)
    return [line(x1, y1, x2 - (2 if x2 > x1 else -2), y1 + drop, stroke=stroke, arrow=True)]


def lifelines(sx: float, rx: float, top: float, bottom: float) -> list:
    return [text(sx, top - 8, "sender", "middle", size=11, weight_="600"),
            text(rx, top - 8, "receiver", "middle", size=11, weight_="600"),
            line(sx, top, sx, bottom, stroke=TEXT3), line(rx, top, rx, bottom, stroke=TEXT3)]


def three_failures() -> str:
    body = heading("Three ways the first exchange can go wrong",
                   "Time runs downward. The digits are one-bit numbers, and a cross marks a loss.", W)
    top, bottom, drop = 106, 330, 30

    def panel(x, title, frames, replies, left, right):
        sx, rx = x + 58, x + 136
        out = [text(x + 97, 72, title, "middle", weight_="600")] + lifelines(sx, rx, top, bottom)
        for y, lost in frames:
            out += message(sx, y, rx, drop, lost)
        for y, lost in replies:
            out += message(rx, y, sx, drop, lost, CYAN)
        for y, s, fill in left:
            out.append(text(sx - 7, y, s, "end", size=11, fill=fill))
        for y, s, fill in right:
            out.append(text(rx + 7, y, s, size=11, fill=fill))
        return out

    body += panel(8, "The frame is lost",
                  [(116, True), (196, False), (262, False)], [(230, False), (296, False)],
                  [(120, "frame 0", ""), (187, "timeout", ORANGE), (201, "frame 0", ""), (268, "frame 1", "")],
                  [(226, "keeps 0", GREEN), (240, "wants 1", CYAN), (292, "keeps 1", GREEN), (306, "wants 0", CYAN)])
    body += panel(218, "The reply is lost",
                  [(116, False), (196, False), (262, False)], [(150, True), (230, False), (296, False)],
                  [(120, "frame 0", ""), (187, "timeout", ORANGE), (201, "frame 0", ""), (268, "frame 1", "")],
                  [(146, "keeps 0", GREEN), (160, "wants 1", CYAN), (226, "drops 0", RED), (240, "wants 1", CYAN),
                   (292, "keeps 1", GREEN), (306, "wants 0", CYAN)])
    body += panel(428, "The timer is early",
                  [(116, False), (156, False), (190, False)], [(150, False), (194, False), (232, False)],
                  [(120, "frame 0", ""), (147, "timeout", ORANGE), (161, "frame 0", ""), (194, "frame 1", ""),
                   (228, "ignored", TEXT3), (266, "accepted", GREEN)],
                  [(146, "keeps 0", GREEN), (160, "wants 1", CYAN), (186, "drops 0", RED), (200, "wants 1", CYAN),
                   (222, "keeps 1", GREEN), (236, "wants 0", CYAN)])
    return svg("Three message charts of stop-and-wait: a lost frame, a lost reply and a timer that runs out early",
               346, body, W)


def windows_on_a_line() -> str:
    body = heading("Which numbers can the receiver confuse?",
                   "Numbers count modulo M = 4. The receiver has frames 0 to 5 and expects frame 6.", W)
    cw, x0 = 64, 88

    def row(y, w, verdict, fill):
        out = [text(28, y - 12, f"Both windows hold {w} frames", weight_="600")]
        old, fresh = range(6 - w, 6), range(6, 6 + w)
        for name, frames in (("frame", True), ("number", False)):
            out.append(text(x0 - 12, y + (17 if frames else 43), name, "end", size=11, fill=TEXT3))
        clash = {x % 4 for x in old} & {x % 4 for x in fresh}
        for i in range(2, 10):
            x = x0 + (i - 2) * cw
            out.append(text(x + cw / 2, y + 17, str(i), "middle", mono=True))
            hit = (i in old or i in fresh) and i % 4 in clash
            out.append(rect(x, y + 26, cw, 26, fill=BG2 if i in old or i in fresh else "none",
                            stroke=RED if hit else TEXT3, width=1))
            out.append(text(x + cw / 2, y + 43, str(i % 4), "middle", mono=True,
                            weight_="600" if hit else "", fill=RED if hit else ""))
        for frames, name, col in ((old, "old copies that may still arrive", ORANGE), (fresh, "frames it would accept", GREEN)):
            a, b = x0 + (frames[0] - 2) * cw + 4, x0 + (frames[-1] - 1) * cw - 4
            out += [line(a, y + 60, b, y + 60, stroke=col, width=3)]
            if frames is old:
                out.append(text(b, y + 78, name, "end", size=11, fill=col))
            else:
                out.append(text(a, y + 78, name, size=11, fill=col))
        out.append(text(x0 + 8 * cw, y - 12, verdict, "end", fill=fill, weight_="600"))
        return out

    body += row(92, 2, "no number appears twice", GREEN)
    body += row(224, 3, "3 and 0 appear on both sides", RED)
    return svg("Frame numbers modulo 4 around the receiver, safe with windows of two and ambiguous with windows of three",
               318, body, W)


def selective_repeat_fails() -> str:
    body = heading("Selective repeat with four numbers and a window of three",
                   "All three replies are lost, and the old frame 0 is filed as the new frame 4.", W)
    sx, rx, top, bottom, drop = 220, 400, 92, 318, 28
    body += lifelines(sx, rx, top, bottom)
    for i in range(3):
        y = 104 + 24 * i
        body += message(sx, y, rx, drop, False)
        body.append(text(sx - 10, y + 4, f"sends frame {i}, number {i}", "end", size=11))
        body.append(text(rx + 10, y + drop + 4, f"stores frame {i}", size=11, fill=GREEN))
        body += message(rx, y + drop + 6, sx, drop, True, CYAN)
    body += [text(rx + 10, 208, "now accepts frames 3, 4 and 5,", size=11),
             text(rx + 10, 223, "which carry numbers 3, 0 and 1", size=11),
             text(sx - 10, 228, "timeout for frame 0", "end", size=11, fill=ORANGE),
             text(sx - 10, 244, "sends frame 0, number 0", "end", size=11)]
    body += message(sx, 240, rx, drop, False)
    body += [text(rx + 10, 272, "number 0 is in the window, so it", size=11, fill=RED),
             text(rx + 10, 287, "stores old frame 0 as frame 4", size=11, fill=RED, weight_="600")]
    return svg("Message chart in which a repeated frame 0 is taken for frame 4 because both carry the number 0",
               334, body, W)


def axes(left, right, top, base, xticks, yticks, xname, yname, px, py) -> list:
    out = [line(left, base, right, base), line(left, top, left, base)]
    for v, s in yticks:
        if py(v) < base - 1:
            out.append(line(left, py(v), right, py(v), stroke=TEXT3, width=0.5, dash="2 5"))
        out.append(text(left - 8, py(v) + 4, s, "end", mono=True, size=11))
    for v, s in xticks:
        out += [line(px(v), base, px(v), base + 5), text(px(v), base + 19, s, "middle", mono=True, size=11)]
    out += [text((left + right) / 2, base + 40, xname, "middle", fill=TEXT3, size=11),
            text(left, top - 10, yname, size=11, fill=TEXT3)]
    return out


def window_sizes() -> str:
    body = heading("Frames delivered per slot against the window",
                   "Round trip a = 10 slots, P = 0.095. Points are simulated over 100,000 slots each.", W)
    left, right, top, base = 64, 500, 90, 330

    def px(w):
        return left + 14 + log10(w) / log10(64) * (right - left - 28)

    def py(v):
        return base - v * (base - top)

    p = frame_error(P_BIT, N)
    windows = (1, 2, 4, 8, 11, 16, 22, 32, 64)
    body += axes(left, right, top, base, [(w, str(w)) for w in windows], [(v / 5, f"{v / 5:.1f}") for v in range(6)],
                 "window W in frames, logarithmic scale", "frames per slot", px, py)
    steps = [10 ** (i / 100 * log10(11)) for i in range(101)]
    body.append(curve([(px(w), py((1 - p) * w / 11)) for w in steps] + [(px(64), py(1 - p))], TEXT3, 1.6, "5 4"))
    bad = independent(p, 52)
    sr = [(px(w), py(simulate_sr(bad, w, A))) for w in windows]
    gbn = [(px(w), py(simulate_gbn(bad, w, A, A))) for w in windows]
    body += [curve(sr, GREEN, 1.4), curve(gbn, ORANGE, 1.4)]
    body += [dot(x, y, fill=GREEN, r_=4) for x, y in sr] + [square(x, y) for x, y in gbn]
    body += [text(right + 8, py(1 - p) - 6, "upper bound", size=11, fill=TEXT3),
             text(right + 8, py(1 - p) + 12, "selective repeat", size=11, fill=GREEN),
             text(right + 8, gbn[-1][1] + 4, "go-back-N", size=11, fill=ORANGE)]
    return svg("Frames per slot against window size: selective repeat climbs to the bound, go-back-N levels off at half of it",
               384, body, W)


def burst_lengths() -> str:
    body = heading("Go-back-N gains when the damage is bunched together",
                   "The damaged share stays at P = 0.095. Points are simulated over 100,000 slots each.", W)
    left, right, top, base = 64, 500, 90, 310

    def px(b):
        return left + 10 + log10(b) / log10(50) * (right - left - 24)

    def py(v):
        return base - v * (base - top)

    p = frame_error(P_BIT, N)
    body += axes(left, right, top, base, [(b, str(b)) for b in (1, 2, 5, 10, 20, 50)],
                 [(v / 5, f"{v / 5:.1f}") for v in range(6)],
                 "mean length of a damaged spell in frames, logarithmic scale", "frames per slot", px, py)
    first = 1 / (1 - p)
    pts = [first * (50 / first) ** (i / 120) for i in range(121)]
    body += [line(px(1), py(1 - p), px(50), py(1 - p), stroke=GREEN, width=1.6, dash="5 4"),
             curve([(px(b), py(go_back_n_bursts(p, b, A))) for b in pts], ORANGE),
             line(px(1), py(stop_and_wait(p, A, A)), px(50), py(stop_and_wait(p, A, A)), stroke=CYAN, width=1.6, dash="2 3")]
    body.append(square(px(first), py(simulate_gbn(independent(p, 52), 11, A, A))))
    for b in (2, 5, 10, 20, 50):
        body.append(square(px(b), py(simulate_gbn(bursty(p, b, 520 + b), 11, A, A))))
    body += [text(right + 8, py(1 - p) - 6, "selective repeat", size=11, fill=GREEN),
             text(right + 8, py(1 - p) + 13, "go-back-N", size=11, fill=ORANGE),
             text(right + 8, py(stop_and_wait(p, A, A)) + 4, "stop-and-wait", size=11, fill=CYAN),
             text(px(first) + 12, py(go_back_n(p, A)) + 9, "independent damage", size=11, fill=TEXT3)]
    return svg("Go-back-N efficiency rising with the mean length of a damaged spell while the other two protocols stay level",
               364, body, W)


def frame_lengths() -> str:
    body = heading("Each protocol has its own best frame length",
                   "Bit error rate 0.0001, 32 check bits, round trip of 10,000 bit times.", W)
    left, right, top, base = 64, 616, 90, 330

    def px(n):
        return left + (log10(n) - 2) / (log10(50000) - 2) * (right - left)

    def py(v):
        return base - v * (base - top)

    body += axes(left, right, top, base, [(100, "100"), (1000, "1000"), (10000, "10 000")],
                 [(v / 5, f"{v / 5:.1f}") for v in range(6)], "frame length n in bits, logarithmic scale", "efficiency", px, py)
    lengths = [100 * 500 ** (i / 200) for i in range(201)]

    def pf(n):
        return frame_error(P_BIT, n)

    rules = (("selective repeat", 582, GREEN, "", lambda n: 1 - pf(n)),
             ("go-back-N", 666, ORANGE, "6 3", lambda n: go_back_n(pf(n), 10000 / n)),
             ("stop-and-wait", 6218, CYAN, "2 3", lambda n: stop_and_wait(pf(n), 10000 / n, 10000 / n)))
    for name, best, col, dash, f in rules:
        body.append(curve([(px(n), py(f(n) * (1 - 32 / n))) for n in lengths], col, 1.8, dash))
        x, y = px(best), py(f(best) * (1 - 32 / best))
        body += [dot(x, y, fill=col, r_=4), text(x, y + (30 if name == "stop-and-wait" else -11), f"{name}, best at {best}", "middle", size=11, fill=col)]
    return svg("Efficiency against frame length for the three protocols, with maxima at 582, 666 and 6218 bits", 384, body, W)


def slipped_numbers() -> str:
    body = heading("One undetected flip in a one-bit number",
                   "Dashed messages carry the flipped bit. Both ends agree again afterward.", W)
    top, bottom, drop, step = 106, 372, 24, 64

    def panel(x, title, rows, foot):
        sx, rx = x + 100, x + 196
        out = [text(x + 148, 72, title, "middle", weight_="600")] + lifelines(sx, rx, top, bottom)
        for i, (sent, there, got, fill, reply, back, seen) in enumerate(rows):
            y = 118 + i * step
            for x1, y1, x2, fate, col in ((sx, y, rx, there, "currentColor"), (rx, y + drop + 6, sx, back, CYAN)):
                if fate == "flip":
                    end = x2 - (2 if x2 > x1 else -2)
                    out.append(line(x1, y1, end, y1 + drop, stroke=RED, width=1.2, dash="4 3", arrow=True))
                else:
                    out += message(x1, y1, x2, drop, fate == "lost", col)
            out += [text(sx - 7, y + 4, sent, "end", size=11),
                    text(rx + 7, y + drop + 1, got, size=11, fill=fill),
                    text(rx + 7, y + drop + 15, reply, size=11, fill=CYAN)]
            if seen:
                out.append(text(sx - 7, y + 2 * drop + 6, seen, "end", size=11, fill=TEXT3))
        out.append(text(x + 148, bottom + 20, foot, "middle", weight_="600", fill=RED))
        return out

    body += panel(4, "A frame's number flips",
                  [("frame 0, no. 0", "ok", "keeps frame 0", GREEN, "wants 1", "lost", "timeout"),
                   ("frame 0, no. 0", "flip", "sees 1, keeps it", RED, "wants 0", "ok", "reads wants 0"),
                   ("frame 0, no. 0", "ok", "keeps it again", RED, "wants 1", "ok", ""),
                   ("frame 1, no. 1", "ok", "keeps frame 1", GREEN, "wants 0", "ok", "")],
                  "frame 0 is delivered three times")
    body += panel(322, "A reply's number flips",
                  [("frame 0, no. 0", "ok", "keeps frame 0", GREEN, "wants 1", "ok", ""),
                   ("frame 1, no. 1", "ok", "sees damage", ORANGE, "wants 1", "flip", "reads wants 0"),
                   ("frame 2, no. 0", "ok", "drops it", RED, "wants 1", "ok", ""),
                   ("frame 3, no. 1", "ok", "keeps frame 3", GREEN, "wants 0", "ok", "")],
                  "frames 1 and 2 are never delivered")
    return svg("Two message charts: a flipped frame number triplicates one frame and a flipped reply number loses two",
               408, body, W)


def residual_errors() -> str:
    getcontext().prec = 60
    body = heading("The real slip probability against the rule of thumb",
                   "Frames of 1000 bits with independent bit errors. Both scales are logarithmic.", W)
    left, right, top, base = 76, 500, 90, 370

    def px(e):
        return left + (e + 6) / 3 * (right - left)

    def py(v):
        return base - (v + 28) / 28 * (base - top)

    body += axes(left, right, top, base, [(-6, "1e-6"), (-5, "1e-5"), (-4, "1e-4"), (-3, "1e-3")],
                 [(v, f"1e{v}") for v in (-28, -24, -20, -16, -12, -8, -4)] + [(0, "1")],
                 "bit error rate p", "probability per frame", px, py)
    dual = [(j, b) for j, b in enumerate(dual_weights(CRC16, N)) if b]
    a5 = weight_five(CRC32, N)
    exps = [-6 + i / 20 for i in range(61)]
    ends = {}
    for name, col, dash, f in (
            ("2^-16 rule", ORANGE, "5 4", lambda p: (1 - (1 - p) ** N) / 2 ** 16),
            ("16-bit check", ORANGE, "", lambda p: sum(b * (1 - 2 * p) ** j for j, b in dual) / 2 ** 16 - (1 - p) ** N),
            ("2^-32 rule", GREEN, "5 4", lambda p: (1 - (1 - p) ** N) / 2 ** 32),
            ("CRC-32", GREEN, "", lambda p: a5 * p ** 5 * (1 - p) ** (N - 5))):
        pts = [(px(e), py(float(f(Decimal(10) ** Decimal(str(round(e, 6)))).log10()))) for e in exps]
        body.append(curve(pts, col, 1.8, dash))
        ends[name] = pts[-1][1]
    body += [text(right + 8, ends["2^-16 rule"] + 1, "16-bit rule", size=11, fill=ORANGE),
             text(right + 8, ends["16-bit check"] + 8, "16-bit check", size=11, fill=ORANGE),
             text(right + 8, ends["2^-32 rule"] + 1, "32-bit rule", size=11, fill=GREEN),
             text(right + 8, ends["CRC-32"] + 8, "CRC-32,", size=11, fill=GREEN),
             text(right + 8, ends["CRC-32"] + 22, "leading term", size=11, fill=GREEN)]
    return svg("Undetected error probability of two checks falling far below the rule of thumb as the bit error rate falls",
               424, body, W)


CHARTS = {
    "fig-52-1-three-failures.svg": three_failures,
    "fig-52-2-number-windows.svg": windows_on_a_line,
    "fig-52-3-selective-repeat-fails.svg": selective_repeat_fails,
    "fig-52-4-window-sizes.svg": window_sizes,
    "fig-52-5-burst-lengths.svg": burst_lengths,
    "fig-52-6-frame-lengths.svg": frame_lengths,
    "fig-52-7-residual-errors.svg": residual_errors,
    "fig-52-8-slipped-numbers.svg": slipped_numbers,
}


def main() -> None:
    ap = argparse.ArgumentParser(description="Draw the figures of chapter 52.")
    ap.add_argument("--out", default=default_out(), help="folder to write the SVG files into")
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, draw in CHARTS.items():
        with open(os.path.join(out, name), "w", encoding="utf-8") as fh:
            fh.write(draw())
        print(os.path.join(out, name))


if __name__ == "__main__":
    main()
