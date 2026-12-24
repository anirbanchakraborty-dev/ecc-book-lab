"""Reproduce every number in chapter 58 of Error Correction Coding,
"Lab: CRC Throughput and Coverage".

    python3 python/ch58_lab_crc_throughput_and_coverage.py

The gate counts come from data/ch58/sweep.json and the counted frames from
data/ch58/coverage.json. Those records are remade by synth/sweep_crc.py and
synth/coverage_crc.py, which take a few minutes each. Everything set beside them
is computed here: the ones in the matrices, the lower bounds on the levels, the
throughput of the model, the weights of the codes, the exact probabilities of an
undetected error and the intervals.

Each line prints the value computed here beside the value the chapter states, and
the program stops with exit status 1 at the first pair that differs. It needs
only the standard library.
"""

import json
import math
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data" / "ch58"
WIDTHS = [8, 16, 32, 64, 128, 256, 512]
CRCS = {"crc8_smbus": (8, 0x07), "crc16_t10dif": (16, 0x8BB7), "crc32": (32, 0x04C11DB7), "crc32c": (32, 0x1EDC6F41)}


def same(label, computed, stated):
    computed, stated = str(computed), str(stated)
    print(f"  {label:<62} {computed:<18} {stated}")
    if computed != stated:
        print(f"MISMATCH in '{label}': computed {computed}, the chapter states {stated}")
        sys.exit(1)


def section(name):
    print(f"\n{name}")


# ------------------------------------------------------------ the first half

def powers(r, poly, first, count):
    """x^first, x^(first+1), ... modulo g(x), as integers."""
    v, out = 1, []
    for k in range(first + count):
        if k >= first:
            out.append(v)
        v <<= 1
        if v >> r:
            v ^= 1 << r | poly
    return out


def ones(r, poly, w):
    """The ones in the data matrix of a step of w bits."""
    return sum(c.bit_count() for c in powers(r, poly, r, w))


def largest(r, poly, w):
    """The most inputs, message and register bits together, that one row adds."""
    columns = powers(r, poly, r, w) + powers(r, poly, w, r)
    return max(sum(c >> i & 1 for c in columns) for i in range(r))


def ceil_log2(m):
    return (m - 1).bit_length()


def beats(size, w):
    return -(-8 * size // w)


# ----------------------------------------------------------- the second half

def dual_weights(r, poly, n):
    """How many of the 2^r words of the dual code have each weight."""
    columns = powers(r, poly, 0, n)
    rows = [sum((c >> i & 1) << k for k, c in enumerate(columns)) for i in range(r)]
    count, word = {0: 1}, 0
    for t in range(1, 1 << r):
        word ^= rows[(t & -t).bit_length() - 1]
        w = word.bit_count()
        count[w] = count.get(w, 0) + 1
    return count


def weight(dual, r, n, i):
    """A_i from the MacWilliams identity."""
    total = 0
    for j, b in dual.items():
        total += b * sum((-1) ** s * math.comb(j, s) * math.comb(n - j, i - s) for s in range(i + 1))
    return total >> r


def missed(dual, r, n, p):
    """The probability of an undetected error on a binary symmetric channel."""
    return math.fsum(b * (1 - 2 * p) ** j for j, b in dual.items()) / 2 ** r - (1 - p) ** n


def wilson(m, n, z=1.96):
    share = m / n
    center = share + z * z / (2 * n)
    half = z * math.sqrt(share * (1 - share) / n + z * z / (4 * n * n))
    return max(0.0, (center - half) / (1 + z * z / n)), (center + half) / (1 + z * z / n)


SHARED = {
    "crc8_smbus": "21/3 44/5 79/6 154/7 297/8 425/9 682/10",
    "crc16_t10dif": "43/5 82/6 142/7 238/8 444/9 822/10 1514/12",
    "crc32": "71/5 125/6 254/6 452/7 839/9 1555/9 2895/10",
    "crc32c": "81/5 145/6 252/7 454/7 845/9 1556/10 2882/11",
}
ROWS = {
    "generator": "114/4 215/5 452/6 937/6 1995/7 3976/8 7989/9",
    "written": "91/4 162/5 332/6 684/6 1401/7 2790/8 5556/9",
    "area": "84/4 150/5 322/6 669/6 1369/7 2724/8 5444/9",
    "delay": "93/4 164/5 326/6 674/6 1391/7 2747/8 5459/9",
}
FLOPS = {"crc8_smbus": "17 27 38 50 63 77 92", "crc16_t10dif": "33 51 70 90 111 133 156",
         "crc32": "65 99 134 170 207 245 284"}
# code, m: frames as a power of two, undetected, expected, rate, low, high
CAMPAIGN = {
    ("usb5", 3): "24 181059 1.807e+05 1.077e-02 1.07e-02 1.08e-02",
    ("usb5", 5): "24 7180 7146 4.259e-04 4.18e-04 4.38e-04",
    ("usb5", 7): "26 595 563 8.389e-06 8.18e-06 9.61e-06",
    ("usb5", 10): "26 0 1.176 1.753e-08 0.00e+00 5.72e-08",
    ("parity5", 3): "24 158142 1.583e+05 9.438e-03 9.38e-03 9.47e-03",
    ("parity5", 5): "24 12050 1.196e+04 7.131e-04 7.06e-04 7.31e-04",
    ("parity5", 7): "26 3738 3700 5.514e-05 5.39e-05 5.75e-05",
    ("parity5", 10): "26 55 63.14 9.408e-07 6.30e-07 1.07e-06",
    ("crc8_07", 1): "24 65362 6.554e+04 3.906e-03 3.87e-03 3.93e-03",
    ("crc8_07", 3): "24 65042 6.515e+04 3.883e-03 3.85e-03 3.91e-03",
    ("crc8_07", 5): "24 17789 1.773e+04 1.057e-03 1.04e-03 1.08e-03",
    ("crc8_07", 6): "26 11631 1.17e+04 1.744e-04 1.70e-04 1.76e-04",
    ("crc8_07", 7): "26 1183 1217 1.814e-05 1.67e-05 1.87e-05",
    ("crc8_07", 8): "28 365 394.8 1.471e-06 1.23e-06 1.51e-06",
    ("crc8_07", 10): "26 2 0.4698 7.000e-09 8.17e-09 1.09e-07",
    ("crc8_1d", 1): "24 65867 6.554e+04 3.906e-03 3.90e-03 3.96e-03",
    ("crc8_1d", 3): "24 65728 6.534e+04 3.895e-03 3.89e-03 3.95e-03",
    ("crc8_1d", 5): "24 28017 2.793e+04 1.665e-03 1.65e-03 1.69e-03",
    ("crc8_1d", 6): "26 30376 3.056e+04 4.554e-04 4.48e-04 4.58e-04",
    ("crc8_1d", 7): "26 5746 5758 8.580e-05 8.34e-05 8.79e-05",
    ("crc8_1d", 8): "28 3574 3548 1.322e-05 1.29e-05 1.38e-05",
    ("crc8_1d", 10): "26 17 16.24 2.420e-07 1.58e-07 4.06e-07",
    ("crc8_07_long", 5): "24 49191 4.967e+04 2.960e-03 2.91e-03 2.96e-03",
    ("crc8_07_long", 7): "24 5734 5715 3.407e-04 3.33e-04 3.51e-04",
    ("crc8_07_long", 8): "26 6482 6475 9.648e-05 9.43e-05 9.90e-05",
    ("crc8_07_long", 10): "26 498 511.1 7.617e-06 6.80e-06 8.10e-06",
    ("crc16_t10dif", 8): "24 270 256 1.526e-05 1.43e-05 1.81e-05",
    ("crc16_t10dif", 12): "24 30 21.58 1.286e-06 1.25e-06 2.55e-06",
    ("crc32", 7): "24 0 0.003906 2.328e-10 0.00e+00 2.29e-07",
}


def main():
    sweep = json.loads((DATA / "sweep.json").read_text(encoding="utf-8"))
    part, flops = {}, {}
    for row in sweep["runs"]:
        flops[row["crc"], row["form"], row["bits"]] = row["flops"]
        for name, counts in row["parts"].items():
            for flow, c in counts.items():
                part[row["crc"], row["form"], row["bits"], name, flow] = (c["gates"], c["levels"])

    def cells(crc, form, flow, name="step", widths=WIDTHS):
        return " ".join("{}/{}".format(*part[crc, form, w, name, flow]) for w in widths)

    print("Chapter 58: Lab: CRC Throughput and Coverage")
    section("What was synthesized and checked")
    same("modules", len(sweep["runs"]), 61)
    same("netlists of parts", sum(3 * len(r["parts"]) for r in sweep["runs"]), 270)
    same("CRCs compared at the outputs of whole modules", sum(r["crcs_compared"] for r in sweep["runs"]), 199355)

    section("Gates and levels, pairs shared, as the generator counts them")
    for crc, stated in SHARED.items():
        got = cells(crc, "shared", "generator").split()
        for w, a, b in zip(WIDTHS, got, stated.split()):
            same(f"{crc}, {w} bits", a, b)
    section("CRC-32, rows alone, after each flow")
    for flow, stated in ROWS.items():
        for w, a, b in zip(WIDTHS, cells("crc32", "rows", flow).split(), stated.split()):
            same(f"{flow}, {w} bits", a, b)
    section("Flip-flops")
    for crc, stated in FLOPS.items():
        same(crc, " ".join(str(flops[crc, "shared", w]) for w in WIDTHS), stated)
    same("formula at r = 32, W = 512", (6 + 2) * 32 + (6 + 1) + 6 * 7 // 2, 284)

    section("What the counts say")
    g = {w: part["crc32", "shared", w, "step", "generator"] for w in WIDTHS}
    a = {w: part["crc32", "rows", w, "step", "generator"] for w in WIDTHS}
    same("shared gates, 512 over 64", f"{g[512][0] / g[64][0]:.2f}", "6.40")
    same("rows alone, 512 over 64", f"{a[512][0] / a[64][0]:.2f}", "8.53")
    same("shared gates a bit at 8", f"{g[8][0] / 8:.2f}", "8.88")
    same("shared gates a bit at 512", f"{g[512][0] / 512:.2f}", "5.65")
    same("rows alone, gates a bit at 8", f"{a[8][0] / 8:.2f}", "14.25")
    same("rows alone, gates a bit at 512", f"{a[512][0] / 512:.2f}", "15.60")
    same("saved by sharing at 8, percent", f"{100 * (1 - g[8][0] / a[8][0]):.1f}", "37.7")
    same("saved by sharing at 512, percent", f"{100 * (1 - g[512][0] / a[512][0]):.1f}", "63.8")
    area = part["crc32", "rows", 512, "step", "area"][0]
    same("ABC's rows over the shared form at 512", f"{area / g[512][0]:.2f}", "1.88")
    same("CRC-32 over CRC-8 at 512, shared", f"{g[512][0] / part['crc8_smbus', 'shared', 512, 'step', 'generator'][0]:.2f}",
         "4.24")
    trims = [part["crc32", "shared", 512, f"trim{8 << k}", "generator"][0] for k in range(6)]
    same("gates of the six trims of CRC-32", " ".join(map(str, trims)), "61 121 210 224 218 214")
    same("all six together", sum(trims), 1048)
    same("step and trims at 512", sum(trims) + g[512][0], 3943)

    section("Ones in the matrices, against the gates of the rows")
    for crc, (r, poly) in CRCS.items():
        counts = [ones(r, poly, w) for w in WIDTHS]
        same(f"{crc}, equal at every width", all(c == part[crc, "rows", w, "step", "generator"][0]
                                               for c, w in zip(counts, WIDTHS)), True)
    same("CRC-32 at 512, ones", ones(32, 0x04C11DB7, 512), 7989)
    same("half of 32 x 512", 32 * 512 // 2, 8192)
    same("CRC-8 at 8, ones", ones(8, 0x07, 8), 26)
    same("CRC-8 at 8, weights of the columns",
         " ".join(str(c.bit_count()) for c in powers(8, 0x07, 8, 8)), "3 3 3 3 3 3 5 3")

    section("Largest rows and the fewest levels they allow, CRC-32")
    most = [largest(32, 0x04C11DB7, w) for w in WIDTHS]
    same("inputs in the largest row", " ".join(map(str, most)), "14 20 34 52 89 157 288")
    same("fewest levels", " ".join(str(ceil_log2(m)) for m in most), "4 5 6 6 7 8 9")

    section("CRC-32 with the data sums registered ahead")
    wide = WIDTHS[2:]
    same("data part", cells("crc32", "ahead", "generator", "data", wide), "222/5 420/7 807/8 1523/9 2863/10")
    same("loop", cells("crc32", "ahead", "generator", "loop", wide), "254/5 249/5 260/6 243/6 255/6")
    same("flip-flops", " ".join(str(flops["crc32", "ahead", w]) for w in wide), "170 207 245 284 324")
    same("bound on the loop, r = 32", ceil_log2(33), 6)
    extra = sum(part["crc32", "ahead", 512, n, "generator"][0] for n in ("data", "loop")) - g[512][0]
    same("gates added at 512", extra, 223)

    section("The model of throughput, CRC-32")
    for c, stated in ((0, "1.60 2.67 5.33 9.14 14.22 28.44 51.20"), (5, "0.80 1.45 2.91 5.33 9.14 18.29 34.13"),
                      (20, "0.32 0.62 1.23 2.37 4.41 8.83 17.07")):
        same(f"bits a level delay, overhead {c}", " ".join(f"{w / (c + g[w][1]):.2f}" for w in WIDTHS), stated)
    for c, stated in ((0, "5.60"), (5, "6.40"), (20, "7.20")):
        same(f"gain from 64 to 512 bits, overhead {c}", f"{8 * (c + g[64][1]) / (c + g[512][1]):.2f}", stated)
    for size, w, n, rate in ((64, 512, 1, "512.0"), (65, 512, 2, "260.0"), (1500, 512, 24, "500.0"),
                             (1500, 64, 188, "63.8"), (65, 64, 9, "57.8"), (9000, 512, 141, "510.6")):
        same(f"{size} bytes at {w} bits, clocks and bits a clock", f"{beats(size, w)} {8 * size / beats(size, w):.1f}",
             f"{n} {rate}")

    section("Exact weights")
    dual = {}
    for name, r, poly, n in (("usb5", 5, 0x05, 16), ("parity5", 5, 0x0B, 16), ("crc8_07", 8, 0x07, 72),
                             ("crc8_1d", 8, 0x1D, 72), ("crc8_07_long", 8, 0x07, 136),
                             ("crc16_t10dif", 16, 0x8BB7, 4112)):
        dual[name] = (dual_weights(r, poly, n), r, n)
    for name, stated in (("usb5", "0 19 60 137 257"), ("parity5", "1 0 133 0 469"), ("crc8_07", "0 0 8224 0 1219469"),
                         ("crc8_1d", "0 274 3997 53824 611205"), ("crc8_07_long", "9 0 108466 0 61354986")):
        d, r, n = dual[name]
        same(f"{name}, words of weight 2 to 6", " ".join(str(weight(d, r, n, i)) for i in range(2, 7)), stated)
    same("patterns of weight 3 and 4 in 72 bits", f"{math.comb(72, 3)} {math.comb(72, 4)}", "59640 1028790")
    for name, i, stated in (("crc8_1d", 3, "1.176"), ("crc8_07", 4, "2.046"), ("crc8_1d", 4, "0.995"),
                            ("crc8_07", 6, "1.998"), ("crc8_1d", 6, "1.001")):
        d, r, n = dual[name]
        same(f"{name}, share of weight {i} over 2^-8", f"{256 * weight(d, r, n, i) / math.comb(n, i):.3f}", stated)
    d, r, n = dual["crc8_07"]
    p = 1 / 256
    first = 8224 * p ** 4 * (1 - p) ** 68
    same("0x07 at 2^-8, term of weight 4", f"{first:.4g}", "1.467e-06")
    same("0x07 at 2^-8, exact", f"{missed(d, r, n, p):.4g}", "1.471e-06")
    same("term of weight 4, percent of the whole", f"{100 * first / missed(d, r, n, p):.1f}", "99.8")
    damaged = 1 - pow(1 - p, n)
    same("one damaged frame in 256 over the exact value", f"{p * damaged / missed(d, r, n, p):.0f}", "652")
    q = 1 / 1024
    long_, rl, nl = dual["crc8_07_long"]
    same("0x07, 128 over 64 message bits at 2^-10", f"{missed(long_, rl, nl, q) / missed(d, r, n, q):.0f}", "1088")
    same("the nine double errors, percent of it",
         f"{100 * 9 * q ** 2 * (1 - q) ** 134 / missed(long_, rl, nl, q):.1f}", "98.9")
    e, re_, ne = dual["crc8_1d"]
    same("0x1D over 0x07 at 2^-8", f"{missed(e, re_, ne, p) / missed(d, r, n, p):.2f}", "8.99")
    same("0x1D over 0x07 at 2^-3", f"{missed(e, re_, ne, 1 / 8) / missed(d, r, n, 1 / 8):.3f}", "1.003")
    u, v = dual["usb5"], dual["parity5"]
    same("0x0B over 0x05 at 2^-10", f"{missed(*v, q) / missed(*u, q):.1f}", "53.7")
    same("0x0B over 0x05 at 2^-3", f"{missed(*v, 1 / 8) / missed(*u, 1 / 8):.3f}", "0.876")
    top = max(missed(*x, 2 ** -m) * 2 ** x[1] for x in dual.values() for m in range(1, 14))
    same("no code above 2^-r at the rates 2^-1 to 2^-13", top <= 1, True)

    section("The campaign: frames, undetected, expected, exact rate, interval")
    runs = json.loads((DATA / "coverage.json").read_text(encoding="utf-8"))["runs"]
    same("runs", len(runs), len(CAMPAIGN))
    same("frames sent", sum(x["frames"] for x in runs), 1593835520)
    inside = 0
    for x in runs:
        n = x["message_bits"] + x["r"]
        exact = missed(*dual[x["code"]], 2.0 ** -x["m"]) if x["code"] in dual else 2.0 ** -32
        low, high = wilson(x["undetected"], x["frames"])
        inside += low <= exact <= high
        same(f"{x['code']} at 2^-{x['m']}", f"{x['frames'].bit_length() - 1} {x['undetected']} "
             f"{exact * x['frames']:.4g} {exact:.3e} {low:.2e} {high:.2e}", CAMPAIGN[x["code"], x["m"]])
    same("runs whose interval holds the expected rate", inside, 27)
    same("runs expected outside a 95% interval", f"{0.05 * len(runs):.2f}", "1.45")
    seen = {(x["code"], x["m"]): x for x in runs}
    x = seen["crc8_07", 8]
    same("0x07 at 2^-8, damaged frames", x["damaged"], 65906388)
    same("one undetected in this many damaged", f"{x['damaged'] / x['undetected']:.0f}", "180565")
    same("2^28 over 256", 2 ** 28 // 256, 1048576)
    same("0x1D over 0x07 as counted at 2^-8", f"{3574 / 365:.2f}", "9.79")
    y = seen["crc16_t10dif", 8]
    same("CRC-16, damaged frames over undetected", f"{y['damaged'] / y['undetected']:.0f}", "62138")
    same("chance of two or more when 0.4698 is expected", f"{1 - math.exp(-0.4698) * 1.4698:.3f}", "0.081")

    section("Runs with no events")
    n = 2 ** 26
    same("0x05 at 2^-10, upper limit", f"{-math.expm1(math.log(0.05) / n):.3g}", "4.46e-08")
    same("0x05 at 2^-10, chance of a clean run", f"{(1 - missed(*u, q)) ** n:.2f}", "0.31")
    n = 2 ** 24
    same("CRC-32, upper limit", f"{-math.expm1(math.log(0.05) / n):.3g}", "1.79e-07")
    same("that limit over 2^-32", f"{-math.expm1(math.log(0.05) / n) * 2 ** 32:.0f}", "767")
    same("clean frames needed for a limit of 2^-32", f"{-math.log(0.05) * 2 ** 32:.4g}", "1.287e+10")
    same("minus the logarithm of 0.05", f"{-math.log(0.05):.4f}", "2.9957")

    section("Worked examples and exercises")
    same("CRC-16 at 16 bits, ones", ones(16, 0x8BB7, 16), 141)
    same("largest row of CRC-16 at 512, fewest levels",
         f"{largest(16, 0x8BB7, 512)} {ceil_log2(largest(16, 0x8BB7, 512))}", "281 9")
    same("frames for 100 events, 0x07 at 2^-10", f"{100 / missed(d, r, 72, q):.3g}", "1.43e+10")
    low, high = wilson(365, 2 ** 28)
    same("interval of 365 events, as events", f"{low * 2 ** 28:.1f} {high * 2 ** 28:.1f}", "329.4 404.4")
    same("1000 bytes at 256 bits", f"{beats(1000, 256)} {8000 / beats(1000, 256):.1f}", "32 250.0")
    same("33 bytes at 256 bits", f"{beats(33, 256)} {264 / beats(33, 256):.1f}", "2 132.0")
    same("USB token, 0x05 at 2^-7, term of weight 3",
         f"{19 * 2.0 ** -21 * (1 - 1 / 128) ** 13:.3g}", "8.18e-06")
    same("clean frames for a limit of 1e-9", f"{-math.log(0.05) / 1e-9:.4g}", "2.996e+09")
    same("bound on the loop, r = 8 and r = 16", f"{ceil_log2(9)} {ceil_log2(17)}", "4 5")
    same("CRC-32C, shared, 512 over 64", f"{2882 / 454:.2f}", "6.35")

    section("Smaller statements in the text")
    pairs = [(value, part[key[:4] + ("written",)]) for key, value in part.items()
             if key[1] == "shared" and key[4] == "generator"]
    same("shared parts whose gates and levels Yosys confirms", f"{sum(u == v for u, v in pairs)} of {len(pairs)}",
         "52 of 52")
    same("rows alone, CRC-16 and CRC-32C at 512", "{}/{} {}/{}".format(
        *part["crc16_t10dif", "rows", 512, "step", "generator"], *part["crc32c", "rows", 512, "step", "generator"]),
         "4164/9 8226/9")
    same("CRC-16 at 512, shared after the delay flow and rows after the area flow", "{}/{} {}/{}".format(
        *part["crc16_t10dif", "shared", 512, "step", "delay"], *part["crc16_t10dif", "rows", 512, "step", "area"]),
         "1520/11 3170/9")
    same("rows alone, gates a bit at 16, the least", f"{a[16][0] / 16:.1f}", "13.4")
    kept = [100 * (1 - part["crc32", "rows", w, "step", "area"][0] / a[w][0]) for w in WIDTHS]
    same("removed by the area flow, percent, least and most", f"{min(kept):.1f} {max(kept):.1f}", "26.3 31.9")
    same("damaged frames over 256", f"{65906388 / 256:.0f}", "257447")
    same("patterns of weight 4 for each one missed by 0x07", f"{math.comb(72, 4) / 8224:.1f}", "125.1")
    same("the nine double errors at 2^-10", f"{9 * q ** 2 * (1 - q) ** 134:.3g}", "7.53e-06")
    same("frames of 2^26 for 100 events", f"{100 / missed(*dual['crc8_07'], q) / 2 ** 26:.0f}", "213")
    print("\nAll chapter 58 numbers reproduced.")


if __name__ == "__main__":
    main()
