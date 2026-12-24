#!/usr/bin/env python3
"""Recompute the numbers of chapter 78 of Error Correction Coding, "Case Study:
Concatenated Systems".

    python3 python/ch78_case_study_concatenated_systems.py

Only the standard library is used. The numbers of the tables and of the main examples
are printed beside the values in the text, and the script stops with exit code 1 at the first
one that differs. The simulated counts are read from data/ch78/simulation.txt,
which python/ch78_simulation.py writes. The GNU Octave twin,
octave/ch78_case_study_concatenated_systems.m, prints the same lines.
"""

import math
import os
import sys
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data", "ch78", "simulation.txt")
WORDS = 4800
RUNS = 20
G1, G2 = 0o171, 0o133


def show(label, value, stated):
    ok = str(value) == str(stated)
    print(f"{label}: {value} (chapter: {stated}) {'ok' if ok else 'DIFFERS'}")
    if not ok:
        sys.exit(1)


def db(x):
    return 10 * math.log10(x)


def q_function(x):
    return 0.5 * math.erfc(x / math.sqrt(2))


def q_inverse(p):
    """The x with Q(x) = p, for p below one half, by bisection."""
    low, high = 0.0, 40.0
    for _ in range(100):
        mid = (low + high) / 2
        if q_function(mid) > p:
            low = mid
        else:
            high = mid
    return low


def residual(n, t, p):
    """Word error probability and symbol error rate after a decoder that corrects
    up to t of n symbols and leaves any other word as it is."""
    term = (1 - p) ** n
    terms = [term]
    for i in range(1, n + 1):
        term *= (n - i + 1) / i * p / (1 - p)
        terms.append(term)
    word = 0.0
    wrong = 0.0
    for i in range(n, t, -1):
        word += terms[i]
        wrong += i * terms[i]
    return word, wrong / n


def read_record():
    ratios, lengths, failed = {}, {}, {}
    with open(DATA) as f:
        for row in f:
            part = row.split()
            if not part or part[0] == "#":
                continue
            if part[0] == "ratio":
                ratios[part[1]] = [int(v) for v in part[2:]]
            elif part[0] == "lengths":
                lengths[part[1]] = [int(v) for v in part[2:]]
            elif part[0] == "failed":
                failed[(int(part[1]), part[2], int(part[3]))] = (int(part[4]), int(part[5]))
    return ratios, lengths, failed


def error_of_total(count, squares):
    """Standard error of a total of RUNS runs, from the spread of the runs."""
    return math.sqrt(RUNS / (RUNS - 1) * (squares - count * count / RUNS))


def parity(value):
    return bin(value).count("1") % 2


def encode(bits, invert):
    state = 0
    out = []
    for u in bits:
        window = u << 6 | state
        out.append(f"{parity(window & G1)}{parity(window & G2) ^ invert}")
        state = window >> 1
    return " ".join(out)


def longest_run(invert, value, limit):
    """Longest run of equal channel bits over every state and message, cut off
    at limit steps of the encoder."""
    current = {}
    for state in range(64):
        for old in range(2):
            window = state << 1 | old
            if parity(window & G2) ^ invert == value:
                current[state] = 1
    best = 1
    steps = 0
    while current and steps < limit:
        following = {}
        for state, length in current.items():
            for u in range(2):
                window = u << 6 | state
                if parity(window & G1) != value:
                    continue
                best = max(best, length + 1)
                if parity(window & G2) ^ invert != value:
                    continue
                best = max(best, length + 2)
                nxt = window >> 1
                following[nxt] = max(following.get(nxt, 0), length + 2)
        current = following
        steps += 1
    return best if not current else 0


def small_case():
    start, length, m, t = 2, 11, 3, 2
    touched = list(range(start // m, (start + length - 1) // m + 1))
    show("symbols touched by the burst", len(touched), 5)
    show("fewest symbols 11 bits can touch", -(-length // m), 4)
    for depth, stated in ((1, "5"), (3, "2 2 1")):
        counts = [0] * depth
        for s in touched:
            counts[s % depth] += 1
        show(f"wrong symbols per word at depth {depth}", " ".join(map(str, counts)), stated)
    counts = [0] * 3
    for s in range(7):
        counts[s % 3] += 1
    show("seven wrong symbols at depth 3", " ".join(map(str, counts)), "3 2 2")

    # Every way to place wrong symbols in small frames against the bound.
    checked = 0
    for words, n, t_ in ((2, 4, 1), (3, 4, 1), (3, 3, 1), (2, 6, 2)):
        fewest = {}
        for counts in product(range(n + 1), repeat=words):
            total = sum(counts)
            bad = sum(c > t_ for c in counts)
            fewest[total] = min(fewest.get(total, words), bad)
        for total, bad in fewest.items():
            bound = max(0, -(-(total - words * t_) // (n - t_)))
            if bad != bound:
                show("fewest failed words", bad, bound)
            checked += 1
    show("frames checked against the bound", checked, 45)
    show("bound for 45 wrong symbols in 5 words, E = 8", -(-(45 - 40) // (255 - 8)), 1)


def outer_formula():
    word, out = residual(7, 2, 0.05)
    show("(7,3), p = 0.05, word", f"{word:.3e}", "3.757e-03")
    show("(7,3), p = 0.05, symbol", f"{out:.3e}", "1.639e-03")


def simulated(ratios, lengths, failed):
    stated = {
        "1.5": ("0.1174", "1.52e-02", "3.72e-02", "16.8", "0.58", "2.98", "9.48", "130"),
        "2.0": ("0.1041", "5.10e-03", "1.33e-02", "13.4", "0.59", "2.55", "3.38", "100"),
        "2.5": ("0.0912", "1.44e-03", "4.00e-03", "10.7", "0.60", "2.21", "1.02", "60"),
    }
    for name, row in ratios.items():
        bits, sliced, wrong, symbols, bursts, spanned, longest, touched = row
        want = stated[name]
        show(f"{name} dB, channel bits wrong", f"{sliced / (2 * bits):.4f}", want[0])
        show(f"{name} dB, decoded bits wrong", f"{wrong / bits:.2e}", want[1])
        show(f"{name} dB, symbols wrong", f"{symbols / (bits / 8):.2e}", want[2])
        show(f"{name} dB, mean burst", f"{spanned / bursts:.1f}", want[3])
        show(f"{name} dB, wrong share of a burst", f"{wrong / spanned:.2f}", want[4])
        show(f"{name} dB, symbols per burst", f"{touched / bursts:.2f}", want[5])
        show(f"{name} dB, wrong symbols per word", f"{255 * symbols / (bits / 8):.2f}", want[6])
        show(f"{name} dB, longest burst", longest, want[7])
        show(f"{name} dB, bursts counted", sum(lengths[name]), bursts)
        show(f"{name} dB, touched symbols all wrong", touched, symbols)
    show("Q at 2.0 dB inner", f"{q_function(math.sqrt(10 ** 0.2)):.4f}", "0.1040")
    show("bursts per word at 1.5 dB", f"{ratios['1.5'][4] / WORDS:.2f}", "3.19")
    show("bits simulated per ratio", ratios["1.5"][0], 9792000)

    texts = {
        (16, "1.5"): "576+-23 313+-22 217+-17 132+-20 97+-18 76+-10 89+-13",
        (8, "1.5"): "2456+-32 2653+-42 2759+-48 2816+-46 2875+-52 2946+-52 2876+-53",
        (8, "2.0"): "404+-19 144+-14 90+-13 58+-7 46+-7 34+-7 44+-8",
    }
    for (e, name), text_ in texts.items():
        cells = []
        for depth in (1, 2, 3, 4, 5, 8, 16):
            count, squares = failed[(e, name, depth)]
            cells.append(f"{count}+-{error_of_total(count, squares):.0f}")
        show(f"failed words, E = {e}, {name} dB", " ".join(cells), text_)
    show("failed words, E = 16, 2.0 dB",
         " ".join(str(failed[(16, "2.0", d)][0]) for d in (1, 2, 3, 4, 5, 8, 16)), "12 2 0 0 0 0 0")
    show("failed words, E = 8, 2.5 dB",
         " ".join(str(failed[(8, "2.5", d)][0]) for d in (1, 2, 3, 4, 5, 8, 16)), "16 2 0 0 0 0 0")

    formula = {
        ("1.5", 16): ("1.56e-02", "74.9", "4.5e-04"),
        ("1.5", 8): ("6.10e-01", "2925.8", "1.1e-02"),
        ("2.0", 16): ("8.27e-08", "0.0", "2.1e-09"),
        ("2.0", 8): ("7.63e-03", "36.6", "1.1e-04"),
        ("2.5", 16): ("9.10e-16", "0.0", "2.2e-17"),
        ("2.5", 8): ("1.17e-06", "0.0", "1.5e-08"),
    }
    for (name, e), want in formula.items():
        bits, _, wrong, symbols = ratios[name][:4]
        p = symbols / (bits / 8)
        word, out = residual(255, e, p)
        show(f"formula, {name} dB, E = {e}, word", f"{word:.2e}", want[0])
        show(f"formula, {name} dB, E = {e}, failures in 4800", f"{WORDS * word:.1f}", want[1])
        show(f"formula, {name} dB, E = {e}, bit", f"{out * (wrong / bits) / p:.1e}", want[2])
    p = ratios["1.5"][3] / (ratios["1.5"][0] / 8)
    show("formula, (232,200) at 1.5 dB, word", f"{residual(232, 16, p)[0]:.2e}", "6.51e-03")


def encoder():
    show("impulse response", encode([1, 0, 0, 0, 0, 0, 0], 0), "11 10 11 11 00 01 11")
    show("impulse response, C2 inverted", encode([1, 0, 0, 0, 0, 0, 0], 1),
         "10 11 10 10 01 00 10")
    show("zero message, C2 inverted", encode([0] * 4, 1), "01 01 01 01")
    show("message 1 0 1", encode([1, 0, 1], 1), "10 11 01")
    for value in range(2):
        show(f"longest run of {value}, C2 inverted", longest_run(1, value, 200), 14)
        show(f"longest run of {value}, C2 as it is", longest_run(0, value, 200), 0)


def frames():
    show("rate with Golay outer code", f"{0.5 * 0.5:.2f}", "0.25")
    show("rate with (255,223)", f"{223 / 510:.4f}", "0.4373")
    show("rate gained", f"{223 / 510 / 0.25:.2f}", "1.75")
    show("overhead of (255,223) in percent", f"{3200 / 223:.1f}", "14.3")
    show("(19/5.2)^2", f"{(19 / 5.2) ** 2:.1f}", "13.4")
    show("(10/5.2)^2", f"{(10 / 5.2) ** 2:.1f}", "3.7")
    show("115200 / 13.35", f"{115200 / (19 / 5.2) ** 2:.0f}", "8629")
    show("29900 over that", f"{29900 / (115200 / (19 / 5.2) ** 2):.1f}", "3.5")
    for e, stated in ((16, "1784 3568 5352 7136 8920 14272"), (8, "1912 3824 5736 7648 9560 15296")):
        show(f"information bits, E = {e}",
             " ".join(str(8 * (255 - 2 * e) * i) for i in (1, 2, 3, 4, 5, 8)), stated)
    show("codeblock at depth 5", 8 * 255 * 5, 10200)
    show("with the marker", 10200 + 32, 10232)
    show("channel bits", 2 * 10232, 20464)
    show("rate with the marker, E = 16", f"{8920 / 20464:.4f}", "0.4359")
    show("rate with the marker, E = 8", f"{9560 / 20464:.4f}", "0.4672")
    show("rate without the marker, E = 8", f"{239 / 510:.4f}", "0.4686")
    show("ratio lost to (255,223)", f"{db(255 / 223):.2f}", "0.58")
    show("ratio lost to (255,239)", f"{db(255 / 239):.2f}", "0.28")
    fill = 8920 - 8000
    show("virtual fill for 8000 bits", fill, 920)
    show("fill symbols per word", f"{fill // 40} {fill % 40}", "23 0")
    show("shortened codeblock", 8000 + 1280, 9280)
    show("channel bits after fill", 2 * (9280 + 32), 18624)
    show("rate after fill", f"{8000 / 18624:.4f}", "0.4296")
    show("burst bound at depths 1 and 5", f"{15 * 8 + 1} {79 * 8 + 1}", "121 633")
    show("symbols a burst of 130 bits can touch", max((s + 129) // 8 + 1 for s in range(8)), 18)
    show("at depth 5, per word", -(-18 // 5), 4)


def staircase():
    show("BCH(1022,990)", f"{510 + 512} {1022 - 32}", "1022 990")
    show("block", 512 * 510, 261120)
    show("information and parity of a block", f"{512 * 478} {512 * 32}", "244736 16384")
    show("rate", f"{478 / 510:.4f} {239 / 255:.4f}", "0.9373 0.9373")
    show("two frames", 2 * 130560, 261120)
    show("overhead in percent", f"{100 * 32 / 478:.1f}", "6.7")
    show("seven blocks", 7 * 261120, 1827840)
    show("wrong bits per 1022, 0.0045", f"{1022 * 0.0045:.1f}", "4.6")
    show("wrong bits per 510, 0.0045", f"{510 * 0.0045:.1f}", "2.3")
    show("rows beyond 3 errors, 510 bits", f"{residual(510, 3, 0.0045)[0]:.2f}", "0.20")
    show("rows beyond 3 errors, 1022 bits", f"{residual(1022, 3, 0.0045)[0]:.2f}", "0.67")

    rate = 239 / 255
    x_out = q_inverse(1e-15)
    show("Q inverse of 1e-15", f"{x_out:.3f} {2 * db(x_out):.2f}", "7.941 18.00")
    table = ((4.75e-3, 1e-9, "8.28 7.28 7.00"), (4.71e-3, 1e-10, "8.29 7.78 7.50"),
             (4.67e-3, 1e-11, "8.30 8.23 7.95"), (4.62e-3, 1e-12, "8.31 8.64 8.35"),
             (4.58e-3, 1e-13, "8.32 9.00 8.72"), (4.54e-3, 1e-14, "8.33 9.34 9.06"),
             (4.50e-3, 1e-15, "8.34 9.66 9.38"))
    for p, out, stated in table:
        gross = 2 * db(q_inverse(out) / q_inverse(p))
        show(f"input {p:.2e}, output {out:.0e}",
             f"{2 * db(q_inverse(p)):.2f} {gross:.2f} {gross + db(rate):.2f}", stated)
    x_in = q_inverse(4.5e-3)
    show("Q inverse of 0.0045", f"{x_in:.3f}", "2.612")
    show("rate in dB", f"{db(rate):.2f}", "-0.28")
    show("uncoded Eb/N0 at 1e-15", f"{db(x_out ** 2 / 2):.2f}", "14.99")
    show("staircase Es/N0 and Eb/N0", f"{db(x_in ** 2 / 2):.2f} {db(x_in ** 2 / 2 / rate):.2f}",
         "5.33 5.61")
    show("input error rate at 9.41 dB net",
         f"{q_function(x_out / 10 ** ((9.41 - db(rate)) / 20)):.2e}", "4.63e-03")

    def outer(e):
        p = 1 - (1 - e) ** 8
        return residual(255, 8, p)[1] * e / p

    low, high = 1e-6, 1e-2
    for _ in range(100):
        mid = math.sqrt(low * high)
        if outer(mid) < 1e-15:
            low = mid
        else:
            high = mid
    gross = 2 * db(x_out / q_inverse(low))
    show("(255,239) input for 1e-15", f"{low:.2e}", "8.26e-05")
    show("(255,239) gross and net gain", f"{gross:.2f} {gross + db(rate):.2f}", "6.48 6.20")
    show("input rates compared", f"{4.5e-3 / low:.0f}", "54")
    show("(255,239) at 0.0045", f"{outer(4.5e-3):.1e}", "3.1e-03")
    show("wrong symbols per word at 0.0045", f"{255 * (1 - (1 - 4.5e-3) ** 8):.2f}", "9.04")

    show("bits for no error at 95 percent", f"{math.log(20) / 1e-15:.2e}", "3.00e+15")
    show("bits for 100 errors", f"{100 / 1e-15:.0e}", "1e+17")
    show("bits for 100 patterns of 16", f"{1600 / 1e-15:.1e}", "1.6e+18")
    show("days at 100 Gbit/s", f"{1e17 / 1e11 / 86400:.1f}", "11.6")
    show("years at 1 Mbit/s", f"{1e17 / 1e6 / 86400 / 365.25:.0f}", "3169")


def comparison(ratios):
    half = db(0.5)
    show("Es/N0 at 2.5 dB inner", f"{2.5 + half:.2f}", "-0.51")
    show("Eb/N0 with Golay", f"{2.5 - half:.2f}", "5.51")
    show("Eb/N0 with (255,223)", f"{2.5 + db(255 / 223):.2f}", "3.08")
    show("Eb/N0 with (255,239)", f"{2.5 + db(255 / 239):.2f}", "2.78")
    show("Eb/N0 with (255,223) at 2.0 inner", f"{2.0 + db(255 / 223):.2f}", "2.58")
    show("staircase over (255,223)", f"{5.61 - 3.08:.2f}", "2.53")
    show("rate ratio", f"{(239 / 255) / (223 / 510):.2f}", "2.14")
    bits, _, wrong = ratios["2.5"][:3]
    word, out = residual(24, 3, wrong / bits)
    show("Golay at 2.5 dB inner", f"{word:.1e} {out:.1e}", "4.5e-08 7.4e-09")


def main():
    ratios, lengths, failed = read_record()
    small_case()
    outer_formula()
    encoder()
    simulated(ratios, lengths, failed)
    frames()
    staircase()
    comparison(ratios)
    print("All chapter 78 numbers reproduced.")


if __name__ == "__main__":
    main()
