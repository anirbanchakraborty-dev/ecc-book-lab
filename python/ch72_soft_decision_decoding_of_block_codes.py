"""Reproduce the numbers in chapter 72 of Error Correction Coding,
"Soft-Decision Decoding of Block Codes".

    python3 python/ch72_soft_decision_decoding_of_block_codes.py

It needs Python 3.10 or later and the standard library. Each line prints a computed value beside the
value stated in the chapter, and the script stops with a non-zero exit status at the first disagreement.
The simulated error rates are computed from the counts in data/ch72/simulation.txt, which
python/ch72_simulation.py writes and can repeat.
"""

import itertools
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RECORD = os.path.join(HERE, "..", "data", "ch72", "simulation.txt")


def show(label, value, stated):
    ok = value == stated
    print(f"{label}: {value} (chapter: {stated}) {'ok' if ok else 'DIFFERS'}")
    if not ok:
        sys.exit(1)


def bits(word):
    return "".join(str(b) for b in word)


def head(title):
    print(f"== {title}")


# Small tools ---------------------------------------------------------------------------------------

def hard(y):
    return [1 if v < 0 else 0 for v in y]


def disc(c, z, rel):
    """The discrepancy: the reliabilities added over the positions where c differs from z."""
    return sum(r for a, b, r in zip(c, z, rel) if a != b)


def q_function(x):
    return 0.5 * math.erfc(x / math.sqrt(2))


def hamming_words():
    """The (7,4) Hamming code whose check on a word is the exclusive or of the positions of its ones."""
    return [w for w in itertools.product((0, 1), repeat=7) if syndrome(w) == 0]


def syndrome(w):
    s = 0
    for i, b in enumerate(w):
        if b:
            s ^= i + 1
    return s


def correct(w):
    s = syndrome(w)
    w = list(w)
    if s:
        w[s - 1] ^= 1
    return w


def flip(w, positions):
    return [b ^ (i + 1 in positions) for i, b in enumerate(w)]


def wilson(k, n, z=1.96):
    p = k / n
    mid = p + z * z / (2 * n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (mid - half) / (1 + z * z / n), (mid + half) / (1 + z * z / n)


CODE7 = hamming_words()


def main():
    head("Four bits with a parity bit")
    y = [0.9, -0.1, 1.1, 0.8]
    z = hard(y)
    rel = [abs(v) for v in y]
    show("hard decision", bits(z), "0100")
    even = [w for w in itertools.product((0, 1), repeat=4) if sum(w) % 2 == 0]
    ranked = sorted(even, key=lambda w: disc(w, z, rel))
    show("least discrepancy", bits(ranked[0]) + f" {disc(ranked[0], z, rel):.1f}", "0000 0.1")
    show("the other single flips", " ".join(f"{bits(w)}:{disc(w, z, rel):.1f}" for w in ranked[1:4]),
         "0101:0.8 1100:0.9 0110:1.1")
    corr = [sum((-1) ** b * v for b, v in zip(w, y)) for w in ranked[:4]]
    show("correlations", " ".join(f"{v:.1f}" for v in corr), "2.7 1.3 1.1 0.7")
    show("sum of the reliabilities", f"{sum(rel):.1f}", "2.9")
    show("sum less twice the discrepancy", " ".join(f"{sum(rel) - 2 * disc(w, z, rel):.1f}" for w in ranked[:4]),
         "2.7 1.3 1.1 0.7")
    factor = 2 / 0.8 ** 2
    show("LLRs at sigma 0.8", " ".join(f"{factor * v:.4f}" for v in y), "2.8125 -0.3125 3.4375 2.5000")
    show("chance that bit 2 is wrong", f"{1 / (1 + math.exp(factor * 0.1)):.3f}", "0.423")
    weight = [math.exp(-factor * disc(w, z, rel)) for w in even]
    top = [math.exp(-factor * disc(w, z, rel)) / sum(weight) for w in ranked[:2]]
    show("posterior of the two best words", " ".join(f"{v:.3f}" for v in top), "0.801 0.090")

    head("Wagner decoding with a zero reliability")
    y = [0.0, -0.7, 0.4, 0.0, 0.5]
    z = hard(y)
    rel = [abs(v) for v in y]
    best = min(disc(w, z, rel) for w in itertools.product((0, 1), repeat=5) if sum(w) % 2 == 0)
    winners = [bits(w) for w in itertools.product((0, 1), repeat=5)
               if sum(w) % 2 == 0 and disc(w, z, rel) == best]
    show("hard decision and winners", bits(z) + " -> " + " ".join(winners), "01000 -> 01010 11000")

    head("One received word of the (7,4) code")
    y = [0.9, 0.1, -1.0, 0.8, -0.2, -0.9, -1.0]
    z = hard(y)
    rel = [abs(v) for v in y]
    show("hard decision and syndrome", f"{bits(z)} {syndrome(z)}", "0010111 7")
    first = correct(z)
    sent = [0, 1, 1, 0, 0, 1, 1]
    show("hard decoding gives", bits(first), "0010110")
    show("its distance from the sent word", str(sum(a != b for a, b in zip(first, sent))), "3")
    order = sorted(range(7), key=lambda i: rel[i])
    show("positions from the least reliable", " ".join(str(i + 1) for i in order), "2 5 4 1 6 3 7")

    def forney(c):
        return sum(1 + r if a != b else 1 - r for a, b, r in zip(c, z, rel))

    show("Forney's sum for the hard decoder's word", f"{forney(first):.1f}", "4.1")
    show("Forney's sum for the sent word", f"{forney(sent):.1f}", "2.7")
    count = []
    for e in range(8):
        kept = order[e:]
        count.append(e + 2 * sum(sent[i] != z[i] for i in kept))
    show("e + 2t for e = 0..7", " ".join(map(str, count)), "4 3 2 3 4 5 6 7")
    lam = [rel[order[0]]] + [rel[order[i + 1]] - rel[order[i]] for i in range(6)] + [1 - rel[order[6]]]
    show("weights", " ".join(f"{v:.1f}" for v in lam), "0.1 0.1 0.6 0.1 0.0 0.1 0.0 0.0")
    show("weighted average", f"{sum(a * b for a, b in zip(lam, count)):.1f}", "2.7")

    rows = []
    for t in range(1, 8):
        w = correct(flip(z, {t}))
        rows.append(f"{t}:{bits(w)}:{disc(w, z, rel):.1f}")
    show("algorithm 1", " ".join(rows), "1:1010101:1.8 2:0110011:0.3 3:0001111:1.8 4:0001111:1.8 "
         "5:0110011:0.3 6:1010101:1.8 7:0010110:1.0")
    show("pattern of positions 2 and 5", bits(correct(flip(z, {2, 5}))), "0110011")

    head("Two words that defeat test patterns")
    for y, stated in (([-0.1, -0.2, 1, -0.3, 1, 1, 1], "1.0 1.0 0.6 0.6 4.34"),
                      ([0.3, -0.4, 1, -0.5, 1, 1, 1], "0.9 1.0 1.0 0.9 4.70")):
        z = hard(y)
        rel = [abs(v) for v in y]
        order = sorted(range(7), key=lambda i: rel[i])
        low, two = order[0] + 1, order[1] + 1
        tests = ([{t} for t in range(1, 8)], [set(), {low}], [set(), {low, two}])
        got = [min(disc(correct(flip(z, t)), z, rel) for t in s) for s in tests]
        got.append(min(disc(c, z, rel) for c in CODE7))
        noise = sum((1 - v) ** 2 for v in y)
        show(f"y = {' '.join(f'{v:g}' for v in y)}", " ".join(f"{v:.1f}" for v in got) + f" {noise:.2f}", stated)

    head("Every pattern of three reliability levels on the (7,4) code")
    total = accepted = 0
    miss = [0, 0, 0]
    stops = 0
    for s in range(8):
        z = flip([0] * 7, {s})
        table = {t: correct(flip(z, t)) for t in map(frozenset, itertools.chain(
            [()], itertools.combinations(range(1, 8), 1), itertools.combinations(range(1, 8), 2)))}
        for rel in itertools.product((0, 1, 2), repeat=7):
            total += 1
            values = [disc(c, z, rel) for c in CODE7]
            least = min(values)
            order = sorted(range(7), key=lambda i: rel[i])
            low, two = order[0] + 1, order[1] + 1
            found = [min(disc(table[frozenset(t)], z, rel) for t in tests)
                     for tests in ([(t,) for t in range(1, 8)] + ([()] if s == 0 else []), [(), (low,)], [(), (low, two)])]
            for i in range(3):
                miss[i] += found[i] > least
            good = [c for c, v in zip(CODE7, values) if 7 * max(rel) - sum(rel) + 2 * v < 3 * max(rel)]
            assert len(good) <= 1
            if good:
                accepted += 1
                c = good[0]
                assert disc(c, z, rel) == least and values.count(least) == 1 and found == [least] * 3
                assert any(e + 2 * sum(c[i] != z[i] for i in order[e:]) < 3 for e in (0, 2))
            for c, v in zip(CODE7, values):
                diff = [a != b for a, b in zip(c, z)]
                need = max(0, 3 - sum(diff))
                agree = sorted(r for r, x in zip(rel, diff) if not x)
                if v <= sum(agree[:need]):
                    stops += 1
                    assert v == least
    show("cases", str(total), "17496")
    show("cases with an accepted word, all found by every method", str(accepted), "1605")
    show("cases missed by algorithms 1, 2, 3", " ".join(map(str, miss)), "616 1876 2212")
    show("words that pass the stopping test, all most likely", str(stops), "20073")

    head("Ordered statistics on the (7,4) code")
    y = [0.3, 0.4, -0.5, 1.2, 0.9, 1.1, 1.0]
    z = hard(y)
    rel = [abs(v) for v in y]
    order = sorted(range(7), key=lambda i: -rel[i])
    show("positions from the most reliable", " ".join(str(i + 1) for i in order), "4 6 7 5 3 2 1")
    basis = []
    for p in order:
        if len({tuple(c[i] for i in basis + [p]) for c in CODE7}) == 2 ** (len(basis) + 1):
            basis.append(p)
    show("most reliable independent positions", " ".join(str(i + 1) for i in basis), "4 6 7 3")
    cands = []
    for f in [None] + basis:
        want = [z[i] ^ (i == f) for i in basis]
        c = next(c for c in CODE7 if [c[i] for i in basis] == want)
        cands.append(f"{'none' if f is None else f + 1}:{bits(c)}:{disc(c, z, rel):.1f}")
    show("order 0 and order 1", " ".join(cands),
         "none:1110000:0.7 4:0111100:2.5 6:0010110:2.0 7:1010101:2.2 3:0000000:0.5")

    head("Hartmann and Rudolph on the (3,2) code")
    rho = [0.6, -0.5, 0.2]
    q0 = [(1 + v) / 2 for v in rho]
    words = [w for w in itertools.product((0, 1), repeat=3) if sum(w) % 2 == 0]
    prob = [math.prod(q if b == 0 else 1 - q for b, q in zip(w, q0)) for w in words]
    show("word products", " ".join(f"{bits(w)}:{p:.2f}" for w, p in zip(words, prob)),
         "000:0.12 011:0.24 101:0.02 110:0.09")
    direct = [sum(p * (-1) ** w[m] for w, p in zip(words, prob)) / sum(prob) for m in range(3)]
    dual = [(rho[m] + rho[(m + 1) % 3] * rho[(m + 2) % 3]) / (1 + math.prod(rho)) for m in range(3)]
    show("through the codewords", " ".join(f"{v:.4f}" for v in direct), "0.5319 -0.4043 -0.1064")
    show("through the dual words", " ".join(f"{v:.4f}" for v in dual), "0.5319 -0.4043 -0.1064")
    show("three equal values of -0.5", f"{(-0.5 + 0.25) / (1 - 0.125):.4f}", "-0.2857")
    show("chance of a 1 there", f"{(1 + 2 / 7) / 2:.3f}", "0.643")

    head("Threshold decoding on the (7,3) code")
    llr = [-2, 2, 1, 2, 1, -2, -2]
    z = hard(llr)
    t = [math.tanh(abs(v) / 2) for v in llr]
    pairs = ((1, 2), (3, 4), (5, 6))
    checks = [z[0] ^ z[a] ^ z[b] for a, b in pairs]
    show("hard decision and checks", bits(z) + " " + bits(checks), "1000011 111")
    odd = [(1 - t[a] * t[b]) / 2 for a, b in pairs]
    show("chance of an odd number of errors", " ".join(f"{v:.3f}" for v in odd), "0.324 0.324 0.210")
    w = [math.log((1 - p) / p) for p in odd]
    show("weights", " ".join(f"{v:.3f}" for v in w), "0.735 0.735 1.325")
    show("vote against the threshold 2", f"{sum((2 * a - 1) * v for a, v in zip(checks, w)):.3f}", "2.796")
    duals = CODE7
    simplex = [c for c in itertools.product((0, 1), repeat=7)
               if all(sum(a & b for a, b in zip(c, h)) % 2 == 0 for h in duals)]
    show("codewords and dual words", f"{len(simplex)} {len(duals)}", "8 16")
    mass = [0.0, 0.0]
    for c in simplex:
        mass[c[0]] += math.exp(sum((-1) ** b * v / 2 for b, v in zip(c, llr)))
    exact = math.log(mass[0] / mass[1])
    show("LLR of bit 1 from the threshold rule", f"{llr[0] + sum(w):.3f}", "0.796")
    show("LLR of bit 1 from the codewords", f"{exact:.3f}", "-0.764")
    r = [math.tanh(v / 2) for v in llr]
    top = sum(math.prod(r[i] for i in range(7) if h[i] ^ (i == 0)) for h in duals)
    bottom = sum(math.prod(r[i] for i in range(7) if h[i]) for h in duals)
    show("LLR of bit 1 from the dual words", f"{2 * math.atanh(top / bottom):.3f}", "-0.764")

    head("Numbers of candidates")

    def numbers(n, k, d):
        p = d // 2
        osd = [sum(math.comb(k, i) for i in range(o + 1)) for o in (1, 2)]
        return " ".join(map(str, [2 ** k, (d + 1) // 2, math.comb(n, p), 2 ** p, p + 1, *osd, 2 ** (n - k)]))

    show("(7,4) with d = 3", numbers(7, 4, 3), "16 2 7 2 2 5 11 8")
    show("(15,7) with d = 5", numbers(15, 7, 5), "128 3 105 4 3 8 29 256")
    show("(31,16) with d = 7", numbers(31, 16, 7), "65536 4 4495 8 4 17 137 32768")

    head("The (15,7) code")
    words = [0]
    for i in range(7):
        words += [w ^ (0b111010001 << i) for w in words]
    spectrum = {}
    for w in words:
        spectrum[bin(w).count("1")] = spectrum.get(bin(w).count("1"), 0) + 1
    show("weights", " ".join(f"{w}:{spectrum[w]}" for w in sorted(spectrum)),
         "0:1 5:18 6:30 7:15 8:15 9:30 10:18 15:1")
    show("ratio of the squared radii in dB", f"{10 * math.log10(5 / 3):.2f}", "2.22")
    with open(RECORD, encoding="utf-8") as f:
        rows = [[int(v) for v in line.split()] for line in f if not line.startswith("#")]
    show("words at each Eb/N0", " ".join(sorted({str(row[1]) for row in rows})), "1000000")
    rates = {
        0: ("469.59 280.06 224.37 223.37", "469.19", "42.4"),
        1: ("348.10 172.86 130.00 129.22", "348.44", "55.7"),
        2: ("230.97 90.50 62.68 62.29", "231.77", "69.8"),
        3: ("133.85 37.70 23.84 23.67", "133.53", "82.6"),
        4: ("64.21 11.83 6.94 6.87", "64.03", "92.1"),
        5: ("24.64 2.61 1.37 1.36", "24.38", "97.3"),
    }
    inside = under = 0
    for db, n, h, c, o, m, cw, ow, stop in rows:
        # The small addition moves an exact half, such as 348.095, up on every machine.
        show(f"failures per thousand words at {db} dB",
             " ".join(f"{1000 * v / n + 1e-9:.2f}" for v in (h, c, o, m)), rates[db][0])
        ebn0 = 10 ** (db / 10)
        p = q_function(math.sqrt(2 * 7 / 15 * ebn0))
        exact = 1 - sum(math.comb(15, i) * p ** i * (1 - p) ** (15 - i) for i in range(3))
        show(f"exact hard-decision value at {db} dB", f"{1000 * exact:.2f}", rates[db][1])
        lo, hi = wilson(h, n)
        inside += lo <= exact <= hi
        union = sum(a * q_function(math.sqrt(2 * w * 7 / 15 * ebn0)) for w, a in spectrum.items() if w)
        under += wilson(m, n)[0] <= union
        show(f"order-0 words that pass the stopping test at {db} dB, percent", f"{100 * stop / n:.1f}", rates[db][2])
    show("levels where the exact value lies in the interval", str(inside), "6")
    show("levels where the union bound does not contradict the ml interval", str(under), "6")
    widest = max((wilson(v, row[1])[1] - wilson(v, row[1])[0]) / 2 / (v / row[1]) for row in rows for v in row[2:6])
    show("widest half-width as a share of the rate, percent", f"{100 * widest:.1f}", "5.3")
    ends = [1000 * v for v in (*wilson(rows[3][5], rows[3][1]), *wilson(rows[5][2], rows[5][1]))]
    show("intervals for ml at 3 dB and hard decisions at 5 dB", " ".join(f"{v:.2f}" for v in ends),
         "23.38 23.97 24.34 24.94")
    show("words where algorithm 2 and order 1 are less likely than ml at 5 dB", f"{rows[5][6]} {rows[5][7]}", "1564 20")
    print("All chapter 72 numbers reproduced.")


if __name__ == "__main__":
    main()
