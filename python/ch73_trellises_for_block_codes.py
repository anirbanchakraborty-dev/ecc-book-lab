"""Reproduce the numbers in chapter 73 of Error Correction Coding,
"Trellises for Block Codes".

    python3 python/ch73_trellises_for_block_codes.py

It needs Python 3.10 or later and the standard library. Each line prints a computed value beside the
value stated in the chapter, and the script stops with a non-zero exit status at the first disagreement.
The random received words come from a small generator that the GNU Octave twin repeats, and their
values are whole numbers, so sums are exact and ties are real.
"""

import itertools
import sys


def show(label, value, stated):
    ok = value == stated
    print(f"{label}: {value} (chapter: {stated}) {'ok' if ok else 'DIFFERS'}")
    if not ok:
        sys.exit(1)


def head(title):
    print(f"== {title}")


def row(text):
    return [int(ch) for ch in text]


def bits(word):
    return "".join(str(b) for b in word)


def listed(values):
    return ",".join(str(v) for v in values)


def add(u, v):
    return [a ^ b for a, b in zip(u, v)]


def codewords(gen):
    """All codewords, with message bit 1 as the most significant bit of the index."""
    words = [[0] * len(gen[0])]
    for g in gen:
        words = [w for old in words for w in (old, add(old, g))]
    return words


def null_check(gen, check):
    """True if every row of gen passes every row of check."""
    return all(sum(a & b for a, b in zip(g, h)) % 2 == 0 for g in gen for h in check)


# The codes of the chapter, each as a generator matrix and a parity-check matrix.

def reed_muller(m, degree):
    """Rows of RM(degree, m), with x1 as the fastest-changing variable."""
    points = range(2 ** m)
    rows = []
    for d in range(degree + 1):
        for chosen in itertools.combinations(range(m), d):
            rows.append([int(all((p >> j) & 1 for j in chosen)) for p in points])
    return rows


GOLAY_B0 = row("110111000101")


def golay():
    """[I | B] of the chapter on Golay codes. Row i of the block is shifted i places to the left."""
    rows = []
    for i in range(12):
        left = [int(j == i) for j in range(12)]
        if i < 11:
            right = [GOLAY_B0[(i + j) % 11] for j in range(11)] + [1]
        else:
            right = [1] * 11 + [0]
        rows.append(left + right)
    return rows


CODES = {
    "(4,3)": ([row("1001"), row("0101"), row("0011")], [row("1111")]),
    "(5,2)": ([row("10110"), row("01101")], [row("11100"), row("10010"), row("01001")]),
    "(6,3)": ([row("100110"), row("010011"), row("001111")],
              [row("101100"), row("111010"), row("011001")]),
    "(7,4)": ([row("1110000"), row("1001100"), row("0101010"), row("1101001")],
              [row("0001111"), row("0110011"), row("1010101")]),
    "(8,4)": (reed_muller(3, 1), reed_muller(3, 1)),
    "(16,5)": (reed_muller(4, 1), reed_muller(4, 2)),
    "(16,11)": (reed_muller(4, 2), reed_muller(4, 1)),
    "(24,12)": (golay(), golay()),
}


def reorder(matrix, order):
    return [[r[j] for j in order] for r in matrix]


class Trellis:
    """The syndrome trellis of a code, trimmed to the states on some codeword's path.

    cuts lists the times that are kept, 0 and n included. A branch is a triple of the state it
    leaves, its label and the state it enters."""

    def __init__(self, gen, check, cuts=None):
        n = len(gen[0])
        self.n = n
        self.cuts = cuts or list(range(n + 1))
        columns = [sum(h[j] << (len(check) - 1 - r) for r, h in enumerate(check)) for j in range(n)]
        states = [set() for _ in self.cuts]
        branches = [set() for _ in self.cuts[1:]]
        for word in codewords(gen):
            path = [0]
            for bit, column in zip(word, columns):
                path.append(path[-1] ^ (column if bit else 0))
            for t, cut in enumerate(self.cuts):
                states[t].add(path[cut])
            for t, (a, b) in enumerate(zip(self.cuts, self.cuts[1:])):
                branches[t].add((path[a], tuple(word[a:b]), path[b]))
        self.states = [sorted(s) for s in states]
        self.branches = [sorted(b) for b in branches]

    def profile(self):
        return [len(s) for s in self.states]

    def branch_profile(self):
        return [len(b) for b in self.branches]

    def operations(self):
        """Additions and comparisons, counted as the section on sections counts them."""
        additions = comparisons = 0
        for t, section in enumerate(self.branches):
            length = self.cuts[t + 1] - self.cuts[t]
            classes = {min(label, tuple(1 - b for b in label)) for _, label, _ in section}
            pairs = {(a, b) for a, _, b in section}
            additions += len(classes) * (length - 1) + len(pairs)
            comparisons += len(section) - len(pairs)
            comparisons += len(pairs) - len(self.states[t + 1])
        return additions, comparisons

    def viterbi(self, values):
        """Greatest correlation, one word that has it, the number of words that have it,
        and the table of best sums. Only for sections of one bit."""
        best = {0: 0}
        kept = {0: ()}
        count = {0: 1}
        table = [best]
        for value, section in zip(values, self.branches):
            new, path, number = {}, {}, {}
            for a, (bit,), b in section:
                total = best[a] + (-value if bit else value)
                if b not in new or total > new[b]:
                    new[b], path[b], number[b] = total, kept[a] + (bit,), count[a]
                elif total == new[b]:
                    number[b] += count[a]
            best, kept, count = new, path, number
            table.append(best)
        return best[0], kept[0], count[0], table


def correlation(word, values):
    return sum(-v if b else v for b, v in zip(word, values))


# Spans.

def span(word):
    ones = [j + 1 for j, b in enumerate(word) if b]
    return ones[0], ones[-1]


def spans_reduce(rows):
    """Row additions until all starts differ and all ends differ. The row with the longer span
    is replaced, and the later one if the spans are equally long."""
    rows = [list(r) for r in rows]
    steps = 0
    while True:
        for i, j in itertools.combinations(range(len(rows)), 2):
            (si, ei), (sj, ej) = span(rows[i]), span(rows[j])
            if si == sj or ei == ej:
                target, other = (i, j) if ei - si > ej - sj else (j, i)
                rows[target] = add(rows[target], rows[other])
                steps += 1
                break
        else:
            return rows, steps


def active_profile(rows):
    n = len(rows[0])
    spans = [span(r) for r in rows]
    states = [2 ** sum(s <= t < e for s, e in spans) for t in range(n + 1)]
    branches = [2 ** sum(s <= t <= e for s, e in spans) for t in range(1, n + 1)]
    return states, branches


def subcode_profile(gen):
    """The profile from the state-space theorem, by counting past and future codewords."""
    words = codewords(gen)
    n = len(gen[0])
    out = []
    for t in range(n + 1):
        past = sum(not any(w[t:]) for w in words)
        future = sum(not any(w[:t]) for w in words)
        out.append(len(words) // (past * future))
    return out


def order_search(gen):
    """Every order of the coordinates: for each profile, the number of orders that have it."""
    words = codewords(gen)
    n = len(gen[0])
    masks = [sum(b << j for j, b in enumerate(w)) for w in words]
    full = 2 ** n - 1
    inside = [sum(m & ~s == 0 for m in masks) for s in range(full + 1)]
    states = [len(words) // (inside[s] * inside[full ^ s]) for s in range(full + 1)]
    found = {}
    for order in itertools.permutations(range(n)):
        s = 0
        profile = [1]
        for j in order:
            s |= 1 << j
            profile.append(states[s])
        found[tuple(profile)] = found.get(tuple(profile), 0) + 1
    return found


def golay_order():
    """Places 1 to 4, then four new places at a time from the five codewords of weight 8 that have
    ones in places 1 to 4, taken in the order of their lowest new place."""
    blocks = []
    for w in codewords(golay()):
        if sum(w) == 8 and all(w[:4]):
            blocks.append([j for j in range(4, 24) if w[j]])
    blocks.sort()
    return [0, 1, 2, 3] + [j for b in blocks for j in b], len(blocks)


class Generator:
    """x becomes 16807 x mod 2^31 - 1. A value is a whole number from -9 to 9."""

    def __init__(self, seed):
        self.x = seed

    def value(self):
        self.x = (16807 * self.x) % 2147483647
        return (self.x // 65536) % 19 - 9


def main():
    head("The parity code as a graph")
    parity = Trellis(*CODES["(4,3)"])
    show("codewords of the (4,3) code", len(codewords(CODES["(4,3)"][0])), 8)
    show("states", listed(parity.profile()), "1,2,2,2,1")
    show("branches", listed(parity.branch_profile()), "2,4,4,2")
    show("all branches", sum(parity.branch_profile()), 12)
    show("bits in the list of codewords", 8 * 4, 32)

    head("The syndrome trellis of the (5,2) code")
    gen, check = CODES["(5,2)"]
    five = Trellis(gen, check)
    show("generator passes the checks", null_check(gen, check), True)
    show("states", listed(five.profile()), "1,2,4,4,2,1")
    show("branches", listed(five.branch_profile()), "2,4,4,4,2")
    for t, stated in ((1, "000,110"), (2, "000,011,101,110"), (3, "000,001,010,011"), (4, "000,001")):
        show(f"states at time {t}", ",".join(f"{s:03b}" for s in five.states[t]), stated)
    reach = [{0}]
    for column in (0b110, 0b101, 0b100, 0b010, 0b001):
        reach.append(reach[-1] | {s ^ column for s in reach[-1]})
    show("states before trimming", listed(len(r) for r in reach), "1,2,4,8,8,8")

    head("Past and future subcodes")
    for name, (gen, check) in CODES.items():
        trellis = Trellis(gen, check)
        same = trellis.profile() == subcode_profile(gen)
        rows, _ = spans_reduce(gen)
        states, branches = active_profile(rows)
        same = same and states == trellis.profile() and branches == trellis.branch_profile()
        show(f"{name}: syndromes, subcodes and spans agree", same and null_check(gen, check), True)

    head("Spans of the (8,4) code")
    gen, check = CODES["(8,4)"]
    show("rows", ",".join(bits(r) for r in gen), "11111111,01010101,00110011,00001111")
    show("spans", " ".join(f"{s}-{e}" for s, e in map(span, gen)), "1-8 2-8 3-8 5-8")
    oriented = [add(gen[0], gen[3]), add(gen[1], gen[3]), add(gen[2], gen[3]), gen[3]]
    show("rows after three additions", ",".join(bits(r) for r in oriented),
         "11110000,01011010,00111100,00001111")
    show("spans after", " ".join(f"{s}-{e}" for s, e in map(span, oriented)), "1-4 2-7 3-6 5-8")
    states, branches = active_profile(oriented)
    show("states", listed(states), "1,2,4,8,4,8,4,2,1")
    show("branches", listed(branches), "2,4,8,8,8,8,4,2")
    show("the same from syndromes", Trellis(gen, check).profile() == states, True)

    head("The order of the coordinates")
    swapped = [0, 1, 2, 4, 3, 5, 6, 7]
    other = Trellis(reorder(gen, swapped), reorder(check, swapped))
    show("states with places 4 and 5 exchanged", listed(other.profile()), "1,2,4,8,16,8,4,2,1")
    show("branches with places 4 and 5 exchanged", listed(other.branch_profile()), "2,4,8,16,16,8,4,2")
    show("additions with places 4 and 5 exchanged", other.operations()[0], 60)
    show("comparisons with places 4 and 5 exchanged", other.operations()[1], 15)
    found = order_search(gen)
    show("orders of 8 places", sum(found.values()), 40320)
    show("different profiles", len(found), 2)
    show("orders with 4 states at time 4", found[(1, 2, 4, 8, 4, 8, 4, 2, 1)], 8064)
    show("orders with 16 states at time 4", found[(1, 2, 4, 8, 16, 8, 4, 2, 1)], 32256)
    show("codewords of weight 4", sum(sum(w) == 4 for w in codewords(gen)), 14)

    head("Sections")
    for cuts, states, branches, additions, comparisons in (
            (list(range(9)), "1,2,4,8,4,8,4,2,1", "2,4,8,8,8,8,4,2", 44, 11),
            ([0, 2, 4, 6, 8], "1,4,4,4,1", "4,8,8,4", 32, 11),
            ([0, 4, 8], "1,4,1", "8,8", 32, 11),
            ([0, 8], "1,1", "16", 57, 15)):
        t = Trellis(gen, check, cuts)
        name = f"{len(cuts) - 1} sections"
        show(f"{name}, states", listed(t.profile()), states)
        show(f"{name}, branches", listed(t.branch_profile()), branches)
        show(f"{name}, additions", t.operations()[0], additions)
        show(f"{name}, comparisons", t.operations()[1], comparisons)
        show(f"{name}, together", sum(t.operations()), additions + comparisons)

    head("Viterbi decoding by hand")
    tenths = [9, -1, 11, 8]
    total, word, number, table = parity.viterbi(tenths)
    show("best sums for even, in tenths", listed(t[0] for t in table), "0,9,8,19,27")
    show("best sums for odd, in tenths", listed(t[1] for t in table[1:4]), "-9,10,21")
    show("decision", bits(word), "0000")
    show("words with that sum", number, 1)

    head("Operations against a search through all codewords")
    stated = {
        "(7,4)": (8, 36, 11, 112, 15),
        "(8,4)": (8, 44, 11, 128, 15),
        "(16,5)": (16, 172, 23, 512, 31),
        "(16,11)": (16, 252, 103, 32768, 2047),
        "(24,12)": (4096, 16380, 4095, 98304, 4095),
    }
    for name, (peak, additions, comparisons, all_add, all_compare) in stated.items():
        gen, check = CODES[name]
        t = Trellis(gen, check)
        n, k = len(gen[0]), len(gen)
        show(f"{name}, most states", max(t.profile()), peak)
        show(f"{name}, additions", t.operations()[0], additions)
        show(f"{name}, comparisons", t.operations()[1], comparisons)
        show(f"{name}, branches less states plus 1",
             sum(t.branch_profile()) - sum(t.profile()) + 1, comparisons)
        show(f"{name}, additions of the search", n * 2 ** k, all_add)
        show(f"{name}, comparisons of the search", 2 ** k - 1, all_compare)

    head("The Golay code in another order")
    gen, check = CODES["(24,12)"]
    order, blocks = golay_order()
    show("codewords of weight 8 on places 1 to 4", blocks, 5)
    show("order", listed(j + 1 for j in order),
         "1,2,3,4,5,7,15,18,6,11,16,19,8,9,13,20,10,14,22,24,12,17,21,23")
    t = Trellis(reorder(gen, order), reorder(check, order))
    show("states", listed(t.profile()),
         "1,2,4,8,16,32,64,128,64,128,256,512,256,512,256,128,64,128,64,32,16,8,4,2,1")
    show("most states", max(t.profile()), 512)
    show("additions", t.operations()[0], 3580)
    show("comparisons", t.operations()[1], 895)

    head("Random received words")
    generator = Generator(73)
    for name, trials, tied in (("(4,3)", 1000, 101), ("(5,2)", 1000, 67), ("(7,4)", 1000, 110),
                               ("(8,4)", 1000, 105), ("(16,5)", 1000, 77), ("(16,11)", 50, 10)):
        gen, check = CODES[name]
        t = Trellis(gen, check)
        words = codewords(gen)
        agree = ties = 0
        for _ in range(trials):
            values = [generator.value() for _ in range(t.n)]
            sums = [correlation(w, values) for w in words]
            top = max(sums)
            total, word, number, _ = t.viterbi(values)
            agree += (total == top and correlation(word, values) == top and list(word) in words
                      and number == sums.count(top))
            ties += number > 1
        show(f"{name}, words that agree with the full search", agree, trials)
        show(f"{name}, words with a tie", ties, tied)

    head("The parity code and Wagner's rule")
    good = 0
    for _ in range(1000):
        values = [generator.value() for _ in range(4)]
        table = parity.viterbi(values)[3]
        fine = True
        for t in range(1, 5):
            reliabilities = [abs(v) for v in values[:t]]
            ones = sum(v < 0 for v in values[:t]) % 2
            fine = fine and table[t].get(ones, sum(reliabilities)) == sum(reliabilities)
            other_sum = sum(reliabilities) - 2 * min(reliabilities)
            fine = fine and table[t].get(1 - ones, other_sum) == other_sum
        good += fine
    show("words on which both sums are as the theorem says", good, 1000)

    head("Worked examples")
    gen, check = CODES["(6,3)"]
    oriented = [gen[0], add(gen[1], gen[2]), gen[2]]
    show("(6,3) rows", ",".join(bits(r) for r in oriented), "100110,011100,001111")
    show("(6,3) states", listed(active_profile(oriented)[0]), "1,2,4,8,4,2,1")
    show("(6,3) states from syndromes", listed(Trellis(gen, check).profile()), "1,2,4,8,4,2,1")
    found = order_search(gen)
    show("(6,3) profiles over all 720 orders",
         " ".join(f"{listed(p)}:{c}" for p, c in sorted(found.items())),
         "1,2,4,4,4,2,1:288 1,2,4,8,4,2,1:432")
    tenths = [9, -4, 11, 2, -3, 8, -7, 5]
    total, word, number, _ = Trellis(*CODES["(8,4)"]).viterbi(tenths)
    show("(8,4) decision", bits(word), "01011010")
    show("(8,4) correlation in tenths", total, 45)
    show("(8,4) words with that sum", number, 1)
    halves = [[max(correlation(w, part), -correlation(w, part)) for w in map(row, ("0000", "0101", "0011", "0110"))]
              for part in (tenths[:4], tenths[4:])]
    show("best sums of the first section", listed(halves[0]), "18,22,8,4")
    show("best sums of the second section", listed(halves[1]), "3,23,7,1")
    show("totals of the four states", listed(a + b for a, b in zip(*halves)), "21,45,15,5")
    total, word, number, table = parity.viterbi([5, -5, 5, 5])
    show("tied parity word, best sum in tenths", total, 10)
    show("tied parity word, words with that sum", number, 4)
    show("tied parity word, even sums", listed(t[0] for t in table), "0,5,0,5,10")
    show("tied parity word, odd sums", listed(t[1] for t in table[1:4]), "-5,10,15")
    loose = Trellis([row("110"), row("001")], [row("110")])
    show("a zero column, states", listed(loose.profile()), "1,2,1,1")
    show("a zero column, branches", listed(loose.branch_profile()), "2,2,2")

    head("Exercises")
    six = [[int(j == i or j == 5) for j in range(6)] for i in range(5)]
    t = Trellis(six, [row("111111")])
    show("(6,5) parity code, additions and comparisons", listed(t.operations()), "20,9")
    t = Trellis([row("11111")], [row("11000"), row("01100"), row("00110"), row("00011")])
    show("(5,1) repetition code, states", listed(t.profile()), "1,2,2,2,2,1")
    show("(5,1) repetition code, additions and comparisons", listed(t.operations()), "10,1")
    total, word, number, table = five.viterbi([4, -7, 2, 6, -9])
    show("(5,2) decision", bits(word), "01101")
    show("(5,2) correlation in tenths", total, 24)
    show("(5,2) all four sums", listed(correlation(w, [4, -7, 2, 6, -9]) for w in codewords(CODES["(5,2)"][0])),
         "-4,24,-28,8")
    show("(5,2) sums at the last two states", listed(table[4][s] for s in five.states[4]), "5,15")
    rows, _ = spans_reduce(CODES["(7,4)"][0])
    show("(7,4) rows", ",".join(bits(r) for r in rows), "1110000,0111100,0010110,0001111")
    show("(7,4) states", listed(active_profile(rows)[0]), "1,2,4,4,8,4,2,1")

    print("All chapter 73 numbers reproduced.")


if __name__ == "__main__":
    main()
