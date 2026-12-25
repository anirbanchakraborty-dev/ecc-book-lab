"""Reproduce the numbers in chapter 95 of Error Correction Coding, "EXIT Charts".

It prints every number beside the one the chapter states and exits with an error at the first
difference. The simulated information values are read from the records in data/ch95/, which
ch95_simulation.py repeats. It needs Python 3.10 or later and its standard library only.

The encoder is the one of chapters 93 and 94, with feedback 1 + D + D^2 and parity 1 + D^2. An
information value is in bits for each message bit unless a name says otherwise.
"""

import math
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import head, show
from ch93_turbo_codes_and_iterative_decoding import encode

DATA = Path(__file__).resolve().parent.parent / "data" / "ch95"
LONG, SHORT = 65536, 1024
LOW, HIGH = -20, 30     # the two operating points in hundredths of a dB
STEPS = 50              # prior informations 0, 0.02, ..., 0.98 on a measured curve
HALVES = (1, 2, 3, 4, 6, 8, 13, 20, 40)     # half iterations that the chapter lists


def listed(values, form="{}"):
    return " ".join(form.format(v) for v in values)


def records(name):
    lines = (DATA / f"{name}.txt").read_text(encoding="utf-8").splitlines()
    return [[float(v) for v in line.split()] for line in lines if not line.startswith("#")]


def rate_of(k):
    return k / (3 * k + 8)


def variance_of(k, db):
    return 1 / (2 * rate_of(k) * 10 ** (db / 10))


def gain(x):
    """1 - log2(1 + exp(-x)) for a value x = s L."""
    return 1 - (max(-x, 0.0) + math.log1p(math.exp(-abs(x)))) / math.log(2)


def gaussian(mean, variance, scale=1.0):
    """The average of gain(scale * X) for a Gaussian X."""
    total = 0.0
    for i in range(-800, 801):
        z = i / 80
        total += math.exp(-z * z / 2) * gain(scale * (mean + math.sqrt(variance) * z))
    return total / 80 / math.sqrt(2 * math.pi)


def j_of(sigma):
    return gaussian(sigma * sigma / 2, sigma * sigma)


def tail_of(x):
    """The probability that a standard Gaussian value exceeds x."""
    return math.erfc(x / math.sqrt(2)) / 2


def bisect(low, high, below):
    """The point where below(x) turns from true to false."""
    for _ in range(60):
        middle = (low + high) / 2
        low, high = (middle, high) if below(middle) else (low, middle)
    return (low + high) / 2


def sigma_of(information):
    return bisect(0.0, 20.0, lambda sigma: j_of(sigma) < information)


def limit(rate):
    """The Eb/N0 in dB at which the capacity with inputs +1 and -1 equals the rate."""
    return bisect(-5.0, 10.0, lambda db: j_of(2 * math.sqrt(2 * rate * 10 ** (db / 10))) < rate)


def curve(point, errors=0):
    """The measured transfer curve at one operating point, closed by its value at full prior.
    errors shifts every measured point by that many of its standard errors."""
    values = [row[3] + errors * row[4] for row in records("curves") if row[0] == point]
    return values + [ends(LONG, point / 100)]


def between(values, x):
    """Linear interpolation on the prior informations 0, 0.02, ..., 1."""
    i = min(int(x * STEPS), STEPS - 1)
    return values[i] + (x * STEPS - i) * (values[i + 1] - values[i])


def staircase(values, halves=40):
    out, x = [], 0.0
    for _ in range(halves):
        x = between(values, x)
        out.append(x)
    return out


def meeting(values):
    """The smallest prior information at which the curve falls to the diagonal, or None."""
    for i in range(STEPS - 1):
        a, b = values[i] - i / STEPS, values[i + 1] - (i + 1) / STEPS
        if a >= 0 > b:
            return (i + a / (a - b)) / STEPS
    return None


def ones_after(r):
    """Ones added by one encoder for a single 1 with r places after it."""
    return 2 * (r // 3) + 4 + int(r % 3 > 0)


def ends(k, db):
    """The information of the recursive encoder's extrinsic values at full prior information."""
    sigma, total = math.sqrt(variance_of(k, db)), 0.0
    for r in range(k):
        w = ones_after(r)
        if w > 400:         # the missing information is below 1e-60 there
            return (total + k - r) / k
        total += j_of(2 * math.sqrt(w) / sigma)
    return total / k


def constant_end(ones, k, db):
    """The same for an encoder in which one message bit changes a fixed number of parity bits."""
    return j_of(2 * math.sqrt(ones / variance_of(k, db)))


def feedforward(bits):
    """Parity bits of 1 + D + D^2 without feedback, with two zeros as the tail."""
    a = b = 0
    out = []
    for u in (*bits, 0, 0):
        out.append(u ^ a ^ b)
        a, b = u, a
    return out


def threshold(run):
    """Eb/N0 in dB at which the smallest gap of a run changes sign, between two searched points."""
    rows = [row for row in records("search") if row[0] == run]
    for a, b in zip(rows, rows[1:]):
        if a[3] <= 0 < b[3]:
            return (a[1] + (b[1] - a[1]) * -a[3] / (b[3] - a[3])) / 100
    return None


def loop(k, point):
    """The rows of the turbo decoder at one operating point, one for each half iteration."""
    return [row for row in records("loop") if row[0] == k and row[1] == point]


def pool(point):
    return [row[3] for row in records("pool") if row[0] == point]


def histogram(m):
    """Counts of s E in 240 bins of width 0.25 from -30 to 30, for log-MAP (0) or max-log-MAP (1)."""
    return [row[1 + m] for row in records("histogram")]


def information(counts):
    """The mutual information of the binned values, with p(-x) for the other bit."""
    n, total = sum(counts), 0.0
    for a, b in zip(counts, reversed(counts)):
        if a > 0:
            total += a / n * math.log2(2 * a / (a + b))
    return total


def log_ratio(counts, b):
    """ln p(x)/p(-x) for the bin from b/4 to (b + 1)/4."""
    return math.log(counts[120 + b] / counts[119 - b])


def slope(counts, most=24):
    """Least-squares slope through 0 of the log ratio, for bins up to x = 6."""
    xs = [(b + 0.5) / 4 for b in range(most)]
    return sum(x * log_ratio(counts, b) for b, x in enumerate(xs)) / sum(x * x for x in xs)


def small_code(k=4):
    """The code words of one encoder with its tail, and their length."""
    words = []
    for m in range(2 ** k):
        bits = [m >> i & 1 for i in range(k)]
        parity, tail, _ = encode(bits)
        words.append(sum(bit << i for i, bit in enumerate([*bits, *tail, *parity])))
    return words, 2 * k + 4


def undetermined(words, n):
    """counts[e]: pairs of a place and a pattern of e erasures among the other places of a linear
    code that leave the bit of the place open."""
    counts = [0] * n
    for i in range(n):
        rest = [w & ~(1 << i) for w in words if w >> i & 1]
        for erased in range(2 ** n):
            if not erased >> i & 1 and any(w & ~erased == 0 for w in rest):
                counts[erased.bit_count()] += 1
    return counts


def area(counts, n):
    """The integral over the erasure probability of the average probability of an open bit."""
    return sum(c * math.factorial(e) * math.factorial(n - 1 - e) / math.factorial(n) for e, c in enumerate(counts)) / n


def main():
    head("Four values")
    values = [math.log(15), -math.log(7), -math.log(3), -math.log(3)]
    gains = [gain(-v if b else v) for v, b in zip(values, (0, 1, 0, 1))]
    show("LLRs", listed(values, "{:.2f}"), "2.71 -1.95 -1.10 -1.10")
    show("contributions", listed(gains, "{:.3f}"), "0.907 0.807 -1.000 0.585")
    show("average", f"{sum(gains) / 4:.3f}", "0.325")

    head("The Gaussian model")
    show("J at 1, 2, 3, 4", listed([j_of(s) for s in (1, 2, 3, 4)], "{:.4f}"), "0.1607 0.4859 0.7600 0.9128")
    show("sigma for information 0.25, 0.5, 0.75, 0.98", listed([sigma_of(x) for x in (0.25, 0.5, 0.75, 0.98)], "{:.3f}"), "1.291 2.044 2.954 5.155")
    show("mean and variance at information 0.5", f"{sigma_of(0.5) ** 2 / 2:.3f} {sigma_of(0.5) ** 2:.3f}", "2.088 4.176")
    show("noise variances at -0.2 and 0.3 dB", listed([variance_of(LONG, p / 100) for p in (LOW, HIGH)], "{:.4f}"), "1.5708 1.3999")
    show("information of one channel value at -0.2 and 0.3 dB", listed([constant_end(1, LONG, p / 100) for p in (LOW, HIGH)], "{:.4f}"), "0.3513 0.3831")
    show("change of Eb/N0 between 65536 and 1024 bits for the same noise", f"{10 * math.log10(rate_of(LONG) / rate_of(SHORT)):.3f} dB", "0.011 dB")

    head("The histogram")
    stated = (("0.5431", "0.5427", "1.128 3.129 5.088", "0.999"), ("0.5187", "0.5305", "0.815 2.437 4.186", "0.806"))
    for m, name in enumerate(("log-MAP", "max-log-MAP")):
        counts = histogram(m)
        show(f"{name}: values", f"{sum(counts):.0f}", "13107200")
        show(f"{name}: average of the formula", f"{records('averages')[m][4]:.4f}", stated[m][0])
        show(f"{name}: information of the histogram", f"{information(counts):.4f}", stated[m][1])
        show(f"{name}: log ratio near 1.125, 3.125 and 5.125", listed([log_ratio(counts, b) for b in (4, 12, 20)], "{:.3f}"), stated[m][2])
        show(f"{name}: slope up to 6", f"{slope(counts):.3f}", stated[m][3])

    head("The transfer curve")
    stated = (("0.1405 0.2403 0.3819 0.5680 0.7897", "-0.0327 0.56"), ("0.1977 0.3103 0.4583 0.6376 0.8330", "0.0077 0.98"))
    for point, wanted in zip((LOW, HIGH), stated):
        values = curve(point)
        show(f"{point / 100:.1f} dB, priors 0, 0.2, 0.4, 0.6, 0.8", listed([values[i] for i in (0, 10, 20, 30, 40)], "{:.4f}"), wanted[0])
        gaps = [v - i / STEPS for i, v in enumerate(values[:STEPS])]
        show(f"{point / 100:.1f} dB, smallest gap and its prior", f"{min(gaps):.4f} {gaps.index(min(gaps)) / STEPS:.2f}", wanted[1])
        show(f"{point / 100:.1f} dB, largest standard error", f"{max(row[4] for row in records('curves') if row[0] == point):.4f}", "0.0006")
        show(f"{point / 100:.1f} dB, points that do not rise", sum(a >= b for a, b in zip(values, values[1:])), 0)
    show("gap at 0.6 for 0.3 dB", f"{curve(HIGH)[30] - 0.6:.4f}", "0.0376")
    stall = meeting(curve(LOW))
    show("first crossing at -0.2 dB", f"{stall:.3f}", "0.320")

    head("The threshold")
    runs = sorted(threshold(run) for run in range(1, 11))
    mean = sum(runs) / 10
    spread = math.sqrt(sum((x - mean) ** 2 for x in runs) / 9)
    show("all runs together", f"{threshold(0):.3f} dB", "0.034 dB")
    show("ten runs", listed(runs, "{:.3f}"), "0.007 0.027 0.031 0.031 0.034 0.035 0.037 0.039 0.046 0.052")
    show("standard deviation of a run and of the mean", f"{spread:.3f} {spread / math.sqrt(10):.3f}", "0.012 0.004")
    show("smallest gap at 0.03 and 0.04 dB", listed([row[3] for row in records("search") if row[0] == 0 and row[1] in (3, 4)], "{:.5f}"), "-0.00056 0.00084")
    show("capacity limit for this rate", f"{limit(rate_of(LONG)):.2f} dB", "-0.50 dB")
    show("threshold less limit", f"{threshold(0) - limit(rate_of(LONG)):.2f} dB", "0.53 dB")

    head("The staircase and the decoder")
    stated = (("0.141 0.207 0.244 0.268 0.294 0.306 0.317 0.319 0.320",
               "0.140 0.206 0.244 0.268 0.295 0.308 0.320 0.323 0.324",
               "0.140 0.207 0.245 0.268 0.295 0.307 0.318 0.321 0.322",
               "0.141 0.207 0.247 0.272 0.303 0.322 0.350 0.371 0.390",
               "400 18400"),
              ("0.198 0.309 0.387 0.447 0.543 0.622 0.798 0.974 1.000",
               "0.197 0.309 0.388 0.450 0.548 0.631 0.812 0.972 1.000",
               "0.198 0.307 0.387 0.448 0.548 0.631 0.812 0.978 1.000",
               "0.198 0.310 0.390 0.453 0.552 0.629 0.746 0.807 0.844",
               "15 7138"))
    for point, wanted in zip((LOW, HIGH), stated):
        rows = [staircase(curve(point)), [r[4] for r in loop(LONG, point)], pool(point), [r[4] for r in loop(SHORT, point)]]
        for name, row, text in zip(("staircase", "decoder, 65536 bits", "independent priors", "decoder, 1024 bits"), rows, wanted):
            show(f"{point / 100:.1f} dB, {name}", listed([row[h - 1] for h in HALVES], "{:.3f}"), text)
        show(f"{point / 100:.1f} dB, wrong blocks of 65536 and 1024 bits", listed([loop(k, point)[-1][9] for k in (LONG, SHORT)], "{:.0f}"), wanted[4])
        show(f"{point / 100:.1f} dB, blocks", listed([loop(k, point)[-1][3] for k in (LONG, SHORT)], "{:.0f}"), "400 20000")
    stairs, real, free = staircase(curve(HIGH)), [r[4] for r in loop(LONG, HIGH)], pool(HIGH)
    show("half iterations to 0.99: staircase, decoder, independent priors", listed([next(i for i, v in enumerate(r, 1) if v > 0.99) for r in (stairs, real, free)]), "23 23 22")
    show("staircase at half iteration 13, curve one standard error lower and higher", listed([staircase(curve(HIGH, e))[12] for e in (-1, 1)], "{:.3f}"), "0.793 0.803")
    show("standard error of the decoder at half iteration 13 and 20", listed([loop(LONG, HIGH)[h - 1][5] for h in (13, 20)], "{:.4f}"), "0.0021 0.0011")
    show("largest distance from the staircase and its half iteration", listed(max((abs(a - b), h) for h, (a, b) in enumerate(zip(real, stairs), 1)), "{:.2g}"), "0.013 13")
    show("largest distance from independent priors and its half iteration", listed(max((abs(a - b), h) for h, (a, b) in enumerate(zip(real, free), 1)), "{:.2g}"), "0.0071 18")
    first = loop(LONG, HIGH)
    show("variance over twice the mean at half iterations 1, 4, 8", listed([(first[h - 1][7] - first[h - 1][6] ** 2) / 2 / first[h - 1][6] for h in (1, 4, 8)], "{:.2f}"), "1.20 1.25 1.19")
    show("standard deviation between blocks at half iteration 10, 1024 and 65536 bits", listed([loop(k, HIGH)[9][5] * math.sqrt(loop(k, HIGH)[9][3]) for k in (SHORT, LONG)], "{:.2f}"), "0.21 0.03")

    head("The error rate at the stall")
    power = sigma_of(stall) ** 2
    channel = 4 / variance_of(LONG, LOW / 100)
    show("variances: extrinsic, channel, sum", listed([power, channel, 2 * power + channel], "{:.3f}"), "2.254 2.547 7.054")
    show("predicted error rate", f"{tail_of(math.sqrt(2 * power + channel) / 2):.3f}", "0.092")
    show("measured error rate", f"{loop(LONG, LOW)[-1][8] / 400 / LONG:.3f}", "0.091")

    head("The end point")
    agree = all(sum(sum(part) for part in encode([int(t == i) for t in range(k)])[:2]) == ones_after(k - 1 - i) for k in range(1, 41) for i in range(k))
    show("ones for a single 1, blocks of 1 to 40 bits", agree, True)
    agree = all(sum(feedforward([int(t == i) for t in range(k)])) == 3 for k in range(1, 41) for i in range(k))
    show("feedforward: three ones, blocks of 1 to 40 bits", agree, True)
    stated = ("0.98774 0.98791 0.5", "0.99930 0.99929 -0.5", "0.99999 0.99999 -0.4", "0.73083 0.73159 0.8", "0.74339 0.74370 0.6", "0.74422 0.74408 -0.3")
    for (kind, k, _, blocks, mean, error), text in zip(records("ends"), stated):
        exact = constant_end(3, k, 0.3) if kind else ends(int(k), 0.3)
        show(f"{'feedforward' if kind else 'recursive'}, {k:.0f} bits: formula, simulation, distance in standard errors",
             f"{exact:.5f} {mean:.5f} {(mean - exact) / error:.1f}", text)
    show("missing bits of information per block of 64, 1024 and 65536 bits", listed([k * (1 - ends(k, 0.3)) for k in (64, SHORT, LONG)], "{:.2f}"), "0.78 0.71 0.71")

    head("The area on the erasure channel")
    words, n = small_code()
    counts = undetermined(words, n)
    show("sent bits and code words", f"{n} {len(words)}", "12 16")
    show("open cases for 0 to 11 erasures", listed(counts), "0 0 0 0 20 170 628 1258 1344 584 128 12")
    show("area", f"{area(counts, n):.10f}", "0.3333333333")

    head("The exercises")
    gains = [gain(x) for x in (math.log(3), math.log(7), 0, -math.log(3))]
    show("contributions and average", listed([*gains, sum(gains) / 4], "{:.3f}"), "0.585 0.807 0.000 -1.000 0.098")
    show("average for values times 0.5, 1 and 2", listed([gaussian(1, 2, c) for c in (0.5, 1, 2)], "{:.3f}"), "0.235 0.290 0.180")
    x, steps = 0.0, []
    for _ in range(4):
        x = 0.2 + 0.6 * x
        steps.append(x)
    show("four half iterations of 0.2 + 0.6 x", listed(steps, "{:.4f}"), "0.2000 0.3200 0.3920 0.4352")
    show("threshold from the two gaps", f"{0.03 + 0.01 * 0.00056 / (0.00056 + 0.00084):.3f}", "0.034")
    show("end point for the parity 1 + D^2 without feedback", f"{constant_end(2, LONG, 0.3):.3f}", "0.606")
    show("areas of the repetition and the parity-check code of length 3", listed([area(undetermined(w, 3), 3) for w in ([0, 7], [0, 3, 5, 6])], "{:.4f}"), "0.3333 0.6667")

    print("All chapter 95 numbers reproduced.")


if __name__ == "__main__":
    main()
