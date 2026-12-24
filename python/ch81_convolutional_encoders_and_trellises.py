"""Reproduce the numbers in chapter 81 of Error Correction Coding,
"Convolutional Encoders and Trellises".

    python3 python/ch81_convolutional_encoders_and_trellises.py

It needs Python 3.10 or later and the standard library. Each line prints a computed value beside the
value stated in the chapter, and the script stops with a non-zero exit status at the first disagreement.

A generator of a code with memory m is a mask of m + 1 bits, newest message bit first, and octal is that
mask read as a number. A state is a number of m bits, newest bit first. A sequence is a list of bits with
time 0 first, so the entry at index t is the coefficient of D to the power t. The checks of the theorems
run over the small cases that their lines name, and a passing line is no proof.
"""

import itertools
import math
import sys


def show(label, value, stated):
    ok = value == stated
    print(f"{label}: {value} (chapter: {stated}) {'ok' if ok else 'DIFFERS'}")
    if not ok:
        sys.exit(1)


def head(title):
    print(f"== {title}")


def bits(text):
    return [int(c) for c in text]


def word(values):
    return "".join(str(v) for v in values)


def listed(values):
    return ", ".join(str(v) for v in values)


def parity(value):
    return bin(value).count("1") % 2


def tick(state, bit, g1, g2, m):
    """One tick of the feedforward encoder: the two output bits and the next state."""
    window = (bit << m) | state
    return parity(window & g1), parity(window & g2), window >> 1


def feedforward(message, g1, g2, m):
    """Output pairs of the feedforward encoder from state 0, and its last state."""
    state, pairs = 0, []
    for bit in message:
        a, b, state = tick(state, bit, g1, g2, m)
        pairs.append((a, b))
    return pairs, state


def recursive(message, g1, g2, m, tail):
    """Output pairs of the recursive systematic encoder, its input bits and its last state.

    After the message, tail further ticks feed the bit that makes a 0 enter the register.
    """
    state, pairs, inputs = 0, [], []
    for bit in list(message) + [None] * tail:
        back = parity(state & g1 & ((1 << m) - 1))
        a = back if bit is None else bit
        first, second, state = tick(state, a ^ back, g1, g2, m)
        assert first == a
        pairs.append((first, second))
        inputs.append(a)
    return pairs, inputs, state


def spaced(pairs):
    return " ".join(f"{a}{b}" for a, b in pairs)


def times(p, q, n):
    """The first n coefficients of the product of two sequences."""
    out = [0] * n
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if i + j < n:
                    out[i + j] ^= b
    return out


def over(p, q, n):
    """The first n coefficients of p/q, where q starts with 1."""
    out = []
    for t in range(n):
        value = p[t] if t < len(p) else 0
        for i in range(1, min(t, len(q) - 1) + 1):
            value ^= q[i] & out[t - i]
        out.append(value)
    return out


def observer(message, p, q):
    """The observer form of p/q, with p and q of equal length m + 1 and q starting with 1."""
    m = len(q) - 1
    r = [0] * (m + 2)
    out = []
    for u in message:
        y = (p[0] & u) ^ r[1]
        out.append(y)
        r = [0] + [r[i + 1] ^ (p[i] & u) ^ (q[i] & y) for i in range(1, m + 1)] + [0]
    return out


def first_returns(g1, g2, m, top):
    """Count the paths that leave state 0 and end at their first return, by output weight up to top.

    Returns the numbers of paths, the total numbers of ones that enter the register, and the total
    numbers of ones in the first output, which is the message of the recursive systematic encoder.
    """
    paths, ones, firsts = ([0] * (top + 1) for _ in range(3))
    a, b, start = tick(0, 1, g1, g2, m)
    live = {(start, a + b): (1, 1, a)}
    while live:
        following = {}
        for (state, weight), (count, one, first) in live.items():
            for bit in (0, 1):
                a, b, after = tick(state, bit, g1, g2, m)
                total = weight + a + b
                if total > top:
                    continue
                new = (count, one + bit * count, first + a * count)
                if after == 0:
                    paths[total] += new[0]
                    ones[total] += new[1]
                    firsts[total] += new[2]
                else:
                    old = following.get((after, total), (0, 0, 0))
                    following[(after, total)] = tuple(x + y for x, y in zip(old, new))
        live = following
    return paths, ones, firsts


def reverse(mask, m):
    return int(format(mask, f"0{m + 1}b")[::-1], 2)


def rank(rows):
    pivots = []
    for row in rows:
        for p in pivots:
            row = min(row, row ^ p)
        if row:
            pivots.append(row)
    return len(pivots)


def main():
    five, seven = 0o5, 0o7
    head("A Message Through Two Flip-Flops")
    pairs, state = feedforward(bits("101100"), five, seven, 2)
    show("output pairs for 1011 and two zeros", spaced(pairs), "11 01 00 10 10 11")
    show("last state", state, 0)
    states, s = [], 0
    for bit in bits("101100"):
        s = tick(s, bit, five, seven, 2)[2]
        states.append(format(s, "02b"))
    show("states after each tick", listed(states), "10, 01, 10, 11, 01, 00")
    show("weight of the output", sum(a + b for a, b in pairs), 7)
    show("response to a single 1", spaced(feedforward(bits("1000"), five, seven, 2)[0]), "11 01 11 00")

    head("Memory, Rate and Octal")
    for name, mask, m, text in (("5", 0o5, 2, "101"), ("7", 0o7, 2, "111"),
                                ("171", 0o171, 6, "1111001"), ("133", 0o133, 6, "1011011")):
        show(f"{name} octal, newest bit first", format(mask, f"0{m + 1}b"), text)
    show("171 octal with the bits reversed", format(reverse(0o171, 6), "o"), "117")
    show("133 octal with the bits reversed", format(reverse(0o133, 6), "o"), "155")
    show("117 octal in hexadecimal", format(0o117, "x"), "4f")
    show("155 octal in hexadecimal", format(0o155, "x"), "6d")
    show("5 and 7 octal with the bits reversed", f"{reverse(5, 2):o}, {reverse(7, 2):o}", "5, 7")
    right = feedforward(bits("1000000"), 0o171, 0o133, 6)[0]
    wrong = feedforward(bits("1000000"), 0o117, 0o155, 6)[0]
    show("response of 171 and 133 to a single 1", spaced(right), "11 10 11 11 00 01 11")
    show("response with both masks reversed", spaced(wrong), "11 01 00 11 11 10 11")

    head("Encoding Is Multiplication")
    u = bits("1011")
    show("u times 1 + D^2", word(times(u, bits("101"), 6)), "100111")
    show("u times 1 + D + D^2", word(times(u, bits("111"), 6)), "110001")
    ok = True
    for m, g1, g2 in ((2, 5, 7), (6, 0o171, 0o133)):
        for message in itertools.product((0, 1), repeat=8):
            got = feedforward(message, g1, g2, m)[0]
            for k, g in enumerate((g1, g2)):
                poly = bits(format(g, f"0{m + 1}b"))
                ok &= [p[k] for p in got] == times(message, poly, 8)
    show("circuit equals product for all 256 messages of 8 bits, both codes", ok, True)
    words = [feedforward(x, 5, 7, 2)[0] for x in itertools.product((0, 1), repeat=6)]
    index = {tuple(x): i for i, x in enumerate(itertools.product((0, 1), repeat=6))}
    ok = True
    for x in index:
        for y in index:
            total = tuple(i ^ j for i, j in zip(x, y))
            added = [(a ^ c, b ^ d) for (a, b), (c, d) in zip(words[index[x]], words[index[y]])]
            ok &= words[index[total]] == added
    show("sum rule for all 4096 pairs of messages of 6 bits", ok, True)
    ok = all(feedforward((0,) + x, 5, 7, 2)[0] == [(0, 0)] + feedforward(x, 5, 7, 2)[0] for x in index)
    show("shift rule for all 64 messages of 6 bits", ok, True)

    head("States, Trellis and Tail")
    rows = []
    for s in (0b00, 0b10, 0b01, 0b11):
        for bit in (0, 1):
            a, b, after = tick(s, bit, 5, 7, 2)
            rows.append(f"{s:02b}/{bit}:{a}{b}>{after:02b}")
    show("transitions", " ".join(rows),
         "00/0:00>00 00/1:11>10 10/0:01>01 10/1:10>11 01/0:11>00 01/1:00>10 11/0:10>01 11/1:01>11")
    generator = [[0] * (2 * i) + bits("110111") + [0] * (6 - 2 * i) for i in range(4)]
    show("rows of the terminated generator", listed(word(r) for r in generator),
         "110111000000, 001101110000, 000011011100, 000000110111")
    masks = [int(word(r), 2) for r in generator]
    show("rank of the terminated generator", rank(masks), 4)
    profile = []
    for t in range(7):
        profile.append(2 ** sum(i < t < i + 3 for i in range(4)))
    show("states of the terminated trellis at times 0 to 6", listed(profile), "1, 2, 4, 4, 4, 2, 1")
    reached = []
    for t in range(7):
        seen = {feedforward(tuple(x + (0, 0))[:t], 5, 7, 2)[1] for x in itertools.product((0, 1), repeat=4)}
        reached.append(len(seen))
    show("states reached by the 16 messages", listed(reached), "1, 2, 4, 4, 4, 2, 1")
    dist = {}
    for x in itertools.product((0, 1), repeat=4):
        w = sum(a + b for a, b in feedforward(x + (0, 0), 5, 7, 2)[0])
        dist[w] = dist.get(w, 0) + 1
    show("weights of the 16 words", listed(f"{w}:{dist[w]}" for w in sorted(dist)), "0:1, 5:4, 6:5, 7:4, 8:1, 10:1")
    dist5 = min(sum(a + b for a, b in feedforward(x + (0, 0), 5, 7, 2)[0])
                for x in itertools.product((0, 1), repeat=5) if any(x))
    show("least nonzero weight with 5 message bits", dist5, 5)
    for m in (2, 6):
        values = [f"{L / (2 * (L + m)):.4f}" for L in (4, 10, 100, 1000)]
        show(f"rate with memory {m} for 4, 10, 100 and 1000 message bits", listed(values),
             {2: "0.3333, 0.4167, 0.4902, 0.4990", 6: "0.2000, 0.3125, 0.4717, 0.4970"}[m])
    show("least message length for a rate loss of at most 1 percent, memory 6",
         next(L for L in range(1, 5000) if 100 * 6 <= L + 6), 594)

    head("The Recursive Systematic Encoder")
    show("(1 + D + D^2)/(1 + D^2), 10 terms", word(over(bits("111"), bits("101"), 10)), "1101010101")
    show("inverse of 1 + D^2, 10 terms", word(over([1], bits("101"), 10)), "1010101010")
    got, inputs, state = recursive(bits("1011"), 5, 7, 2, 2)
    show("output pairs for 1011 and two tail bits", spaced(got), "11 01 11 11 01 11")
    show("input with its tail", word(inputs), "101101")
    show("feedforward message with the same output", spaced(feedforward(bits("100100"), 5, 7, 2)[0]),
         "11 01 11 11 01 11")
    got = recursive(bits("10000000"), 5, 7, 2, 0)[0]
    show("response to a single 1", spaced(got), "11 01 00 01 00 01 00 01")
    show("response to 101", spaced(recursive(bits("101000"), 5, 7, 2, 0)[0]), "11 01 11 00 00 00")
    for m, g1, g2 in ((2, 5, 7), (6, 0o171, 0o133)):
        plain, back = set(), set()
        for x in itertools.product((0, 1), repeat=8):
            plain.add(tuple(feedforward(x, g1, g2, m)[0]))
            back.add(tuple(recursive(x, g1, g2, m, 0)[0]))
        show(f"same sequences of 8 pairs, {g1:o} and {g2:o}", (len(plain), plain == back), (256, True))
        plain, back = set(), set()
        for x in itertools.product((0, 1), repeat=8):
            plain.add(tuple(feedforward(x + (0,) * m, g1, g2, m)[0]))
            pairs, _, last = recursive(x, g1, g2, m, m)
            assert last == 0
            back.add(tuple(pairs))
        show(f"same ended words for 8 message bits, {g1:o} and {g2:o}", (len(plain), plain == back), (256, True))
    show("messages of 8 bits with different outputs, 5 and 7",
         sum(feedforward(x, 5, 7, 2)[0] != recursive(x, 5, 7, 2, 0)[0]
             for x in itertools.product((0, 1), repeat=8)), 252)
    same = [word(x) for x in itertools.product((0, 1), repeat=8)
            if feedforward(x, 5, 7, 2)[0] == recursive(x, 5, 7, 2, 0)[0]]
    show("messages of 8 bits with equal outputs", listed(same), "00000000, 00000001, 00000010, 00000011")

    head("Which Messages Give a Finite Response")
    ok, cases = True, 0
    for q in (bits("101"), bits("111"), bits("1101"), bits("1011")):
        for p in itertools.product((0, 1), repeat=len(q)):
            pval, qval = int(word(p[::-1]), 2), int(word(q[::-1]), 2)
            if pval == 0 or poly_gcd(pval, qval) != 1:
                continue
            for x in range(1, 256):
                message = [(x >> i) & 1 for i in range(8)]
                y = over(times(message, p, 40), q, 40)
                finite = not any(y[20:])
                ok &= finite == (poly_mod(x, qval) == 0)
                cases += 1
    show("finite response exactly when q divides u, cases tried", (cases, ok), (9690, True))
    ok = True
    for q in (bits("101"), bits("111"), bits("1101"), bits("1011")):
        for p in itertools.product((0, 1), repeat=len(q)):
            for x in itertools.product((0, 1), repeat=8):
                ok &= observer(x, p, q) == over(times(x, p, 8), q, 8)
    show("observer form equals p/q for all messages of 8 bits", ok, True)

    head("The Transfer Function")
    paths, ones, firsts = first_returns(5, 7, 2, 12)
    show("paths of weight 5 to 12", listed(paths[5:]), "1, 2, 4, 8, 16, 32, 64, 128")
    show("message ones on them, feedforward", listed(ones[5:]), "1, 4, 12, 32, 80, 192, 448, 1024")
    for text, stated in (("1100", "11 10 10 11"), ("10100", "11 01 00 01 11"),
                         ("1010100", "11 01 00 01 00 01 11")):
        show(f"detour of {text}", spaced(feedforward(bits(text), 5, 7, 2)[0]), stated)
    show("message ones on them, recursive", listed(firsts[5:]), "2, 6, 14, 32, 72, 160, 352, 768")
    show("paths of weight below 5", sum(paths[:5]), 0)
    found = {}
    for n in range(3, 14):
        for middle in itertools.product((0, 1), repeat=max(n - 4, 0)):
            x = (1,) if n == 3 else (1,) + middle + (1,)
            if any(x[i:i + 2] == (0, 0) for i in range(len(x) - 1)):
                continue
            w = sum(a + b for a, b in feedforward(x + (0, 0), 5, 7, 2)[0])
            key = (w, sum(x), n)
            found[key] = found.get(key, 0) + 1
    listing = [f"{w}/{o}/{n}:{found[(w, o, n)]}" for w, o, n in sorted(found) if w <= 7]
    show("paths found by listing messages, weight/ones/steps", listed(listing),
         "5/1/3:1, 6/2/4:1, 6/2/5:1, 7/3/5:1, 7/3/6:2, 7/3/7:1")
    ok = all(count == math.comb(w - 5, n - 3 - (w - 5)) and o == w - 4 for (w, o, n), count in found.items())
    show("closed form of the coefficients, steps 3 to 13", ok, True)
    show("paths listed", sum(found.values()), 232)
    closed = [{0: 1}, {0: 1}, {0: 1}]
    for n in range(3, 7):
        total = dict(closed[n - 1])
        for k in range(3, n + 1):
            for (w, _, steps), count in found.items():
                if steps == k:
                    for v, c in closed[n - k].items():
                        total[w + v] = total.get(w + v, 0) + c * count
        closed.append(total)
    show("weights from the recursion with 6 steps", listed(f"{w}:{closed[6][w]}" for w in sorted(closed[6])),
         "0:1, 5:4, 6:5, 7:4, 8:1, 10:1")
    show("the word of weight 10", spaced(feedforward(bits("100100"), 5, 7, 2)[0]), "11 01 11 11 01 11")

    head("The Code with Generators 171 and 133")
    paths, ones, firsts = first_returns(0o171, 0o133, 6, 20)
    show("paths of weight 10 to 20", listed(paths[10:]), "11, 0, 38, 0, 193, 0, 1331, 0, 7275, 0, 40406")
    show("paths of weight below 10", sum(paths[:10]), 0)
    show("message ones on them, feedforward", listed(ones[10::2]), "36, 211, 1404, 11633, 77433, 502690")
    show("message ones on them, recursive", listed(firsts[10::2]), "50, 233, 1334, 10333, 64779, 399202")
    show("same counts with both masks reversed", first_returns(0o117, 0o155, 6, 20)[0] == paths, True)
    light = []
    for length in range(1, 13):
        for middle in itertools.product((0, 1), repeat=max(length - 2, 0)):
            message = (1,) if length == 1 else (1,) + middle + (1,)
            if sum(a + b for a, b in feedforward(message + (0,) * 6, 0o171, 0o133, 6)[0]) == 10:
                light.append(word(message))
    show("messages of at most 12 bits with weight 10", listed(light),
         "1, 11, 111, 1001, 1011, 10101, 11001, 111001, 1100111, 10101001, 1100111001")
    show("their number and their ones", (len(light), sum(x.count("1") for x in light)), (11, 36))
    late = sum(sum(times(bits(x + "000000"), bits("1111001"), len(x) + 6)[-6:]) for x in light)
    show("ones in the recursive encoder's tail on the same paths", late, 30)
    ok = True
    for m, g1, g2 in ((2, 5, 7), (6, 0o171, 0o133)):
        odd = parity(g1) ^ parity(g2)
        for x in itertools.product((0, 1), repeat=10):
            w = sum(a + b for a, b in feedforward(x + (0,) * m, g1, g2, m)[0])
            ok &= w % 2 == odd * sum(x) % 2
    show("parity of the weight, all messages of 10 bits, both codes", ok, True)

    head("Worked Examples and Exercises")
    pairs = feedforward(bits("110100"), 5, 7, 2)[0]
    show("1101 through the feedforward encoder", spaced(pairs), "11 10 10 00 01 11")
    show("sums of the two bits of each pair", word(a ^ b for a, b in pairs), "011010")
    got, inputs, state = recursive(bits("1101"), 5, 7, 2, 2)
    show("1101 through the recursive encoder with its tail", spaced(got), "11 10 01 10 11 00")
    show("input with its tail", (word(inputs), state), ("110110", 0))
    show("feedforward message with the same output", spaced(feedforward(bits("111000"), 5, 7, 2)[0]),
         "11 10 01 10 11 00")
    show("rate of 4 message bits with 2 tail bits", f"{4 / 12:.4f}", "0.3333")
    show("mask 1101 and its reverse in octal", f"{0b1101:o}, {reverse(0b1101, 3):o}", "15, 13")
    show("mask 1111 and its reverse in octal", f"{0b1111:o}, {reverse(0b1111, 3):o}", "17, 17")
    show("111 through the feedforward encoder", spaced(feedforward(bits("11100"), 5, 7, 2)[0]), "11 10 01 10 11")
    show("(1 + D^2)/(1 + D + D^2), 10 terms", word(over(bits("101"), bits("111"), 10)), "1110110110")
    show("111 divided by the feedback 111, second output", word(over(times(bits("111"), bits("101"), 8),
                                                                     bits("111"), 8)), "10100000")
    show("least message length for a rate of 0.49, memory 6",
         next(k for k in range(1, 5000) if 100 * k >= 98 * (k + 6)), 294)
    show("paths of weight 8 by steps", listed(f"{n}:{found[(8, 4, n)]}" for n in range(6, 10)),
         "6:1, 7:3, 8:3, 9:1")
    show("paths of weight 3 to 8, generators 2 and 3", listed(first_returns(2, 3, 1, 8)[0][3:]), "1, 1, 1, 1, 1, 1")
    show("taps of 171 and 133", f"{bin(0o171).count('1')}, {bin(0o133).count('1')}", "5, 5")
    print("All chapter 81 numbers reproduced.")


def poly_mod(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def poly_gcd(a, b):
    while b:
        a, b = b, poly_mod(a, b)
    return a


if __name__ == "__main__":
    main()
