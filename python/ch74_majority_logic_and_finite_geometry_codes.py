"""Reproduce the numbers in chapter 74 of Error Correction Coding,
"Majority Logic and Finite-Geometry Codes".

    python3 python/ch74_majority_logic_and_finite_geometry_codes.py

Words are integers whose bit i is position i, and a position is a power of x. A
vote inverts a position when more than half of its checks fail, so a tie changes
nothing. The gate counts of the synthesized decoders are read from the records in
data/ch74 and data/ch30, which the runners in synth/ and tb/ write.

Needs Python 3.10 or later and nothing outside the standard library. Exits
non-zero at the first number that disagrees with the chapter.
"""

import json
import sys
from itertools import combinations
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"


def show(label, value, stated):
    ok = value == stated
    print(f"{label}: {value} (chapter: {stated}) {'ok' if ok else 'DIFFERS'}")
    if not ok:
        sys.exit(1)


def head(title):
    print(f"== {title}")


def listed(values):
    return ",".join(str(v) for v in values)


def sets(families):
    """Sets of positions, each sorted, with a bar between them."""
    return " | ".join(listed(sorted(f)) for f in families)


def mask(positions):
    return sum(1 << p for p in positions)


def positions_of(word):
    return [i for i in range(word.bit_length()) if word >> i & 1]


def parity(word):
    return word.bit_count() & 1


def shifts(base, n):
    return [frozenset((b + s) % n for b in base) for s in range(n)]


def rank_and_basis(rows):
    """Row reduce words over GF(2). Returns the rank and a reduced basis keyed by leading bit."""
    basis = {}
    for row in rows:
        for lead, b in basis.items():
            if row >> lead & 1:
                row ^= b
        if row:
            lead = row.bit_length() - 1
            for other in basis:
                if basis[other] >> lead & 1:
                    basis[other] ^= row
            basis[lead] = row
    return len(basis), basis


def null_space(rows, n):
    """A basis of the words of length n that satisfy every check in rows."""
    _, basis = rank_and_basis(rows)
    free = [i for i in range(n) if i not in basis]
    return [1 << f | sum(1 << lead for lead, b in basis.items() if b >> f & 1) for f in free]


def span(basis):
    words = [0]
    for b in basis:
        words += [w ^ b for w in words]
    return words


def least_weight(words):
    return min(w.bit_count() for w in words if w)


def orthogonal_on(checks, m):
    """True when every check holds m and no other position lies in two of them."""
    others = [p for c in checks for p in c if p != m]
    return all(m in c for c in checks) and len(others) == len(set(others))


def orthogonal_on_set(checks, target):
    others = [p for c in checks for p in c if p not in target]
    return all(target <= c for c in checks) and len(others) == len(set(others))


def failures(checks, word):
    return [parity(mask(c) & word) for c in checks]


def votes(checks, word, n):
    """The number of failed checks that hold each position."""
    failed = failures(checks, word)
    return [sum(f for c, f in zip(checks, failed) if p in c) for p in range(n)]


def parallel_vote(checks, word, n, j):
    return word ^ mask(p for p, v in enumerate(votes(checks, word, n)) if 2 * v > j)


def serial_vote(checks, word, n, j):
    """Positions 0, 1, ... in turn, each correction made before the next vote."""
    for p in range(n):
        if 2 * sum(failures([c for c in checks if p in c], word)) > j:
            word ^= 1 << p
    return word


def patterns(n, weight):
    return [mask(c) for c in combinations(range(n), weight)]


def is_perfect(base, n):
    """True when the differences of distinct elements meet every nonzero residue once."""
    found = sorted((a - b) % n for a in base for b in base if a != b)
    return found == list(range(1, n))


def powers(m, poly):
    """The powers of x modulo a primitive polynomial, as integers."""
    out, v = [], 1
    for _ in range(2 ** m - 1):
        out.append(v)
        v <<= 1
        if v >> m:
            v ^= poly
    return out


def line_missing_origin(power, q):
    """Exponents of the points 1 + t * x^4 over the q values t of the subfield."""
    n = len(power)
    log = {v: i for i, v in enumerate(power)}
    subfield = [0] + [power[(q + 1) * i] for i in range(q - 1)]
    steps = [0 if t == 0 else power[(log[t] + 4) % n] for t in subfield]
    return sorted(log[1 ^ v] for v in steps)


def sig(value):
    return f"{value:.3e}"


# ------------------------------------------------------------------------------------
head("Votes on one bit")
C7 = shifts({0, 2, 3}, 7)
ON0 = [c for c in C7 if 0 in c]
show("checks on position 0 of the (7,3) code", sets(ON0), "0,2,3 | 0,4,6 | 0,1,5")
show("orthogonal on position 0", orthogonal_on(ON0, 0), True)
CODE7 = span(null_space([mask(c) for c in C7], 7))
show("codewords of the (7,3) code", len(CODE7), 8)
show("its minimum distance", least_weight(CODE7), 4)
for errors, stated in (({0}, "1,1,1"), ({0, 2}, "0,1,1"), ({1, 2}, "1,0,1")):
    show(f"checks that fail with errors at {listed(sorted(errors))}", listed(failures(ON0, mask(errors))), stated)
show("single errors corrected", sum(parallel_vote(C7, e, 7, 3) == 0 for e in patterns(7, 1)), 7)
wrong = sum((sum(failures(ON0, e)) >= 2) != (e & 1 == 1) for e in patterns(7, 2))
show("double errors that give a wrong verdict on position 0", wrong, 12)
show("double errors in all", len(patterns(7, 2)), 21)

# ------------------------------------------------------------------------------------
head("Orthogonal checks")
B15 = shifts({0, 1, 3, 7}, 15)
ON0 = [c for c in B15 if 0 in c]
show("checks on position 0 of the (15,7) code", sets(ON0), "0,1,3,7 | 0,8,9,11 | 0,4,12,13 | 0,2,6,14")
show("orthogonal on position 0", orthogonal_on(ON0, 0), True)
show("positions in none of the four", listed(p for p in range(15) if not any(p in c for c in ON0)), "5,10")
RANK15, BASIS15 = rank_and_basis([mask(c) for c in B15])
CODE15 = span(null_space([mask(c) for c in B15], 15))
DUAL15 = span(list(BASIS15.values()))
show("rank of the fifteen checks", RANK15, 8)
show("codewords", len(CODE15), 128)
show("minimum distance", least_weight(CODE15), 5)
show("minimum distance of the dual code", least_weight(DUAL15), 4)
G15 = mask([0, 4, 6, 7, 8])
show("the generator polynomial x^8+x^7+x^6+x^4+1 is a codeword of lowest degree",
     min(w for w in CODE15 if w & 1) == G15 and all(w.bit_length() >= 9 for w in CODE15 if w), True)
SIMPLEX = [w for w in span(list(rank_and_basis([0b1111111 ^ mask(c) for c in C7])[1].values())) if w]
show("nonzero words of the dual of the (7,4) code", len(SIMPLEX), 7)
show("their weights", sorted({w.bit_count() for w in SIMPLEX}), [4])
show("positions shared by two of them", sorted({(a & b).bit_count() for a, b in combinations(SIMPLEX, 2)}), [2])
show("bound (n-1)/(d'-1) for the (7,3), (15,7) and (7,4) codes", listed([6 // 2, 14 // 3, 6 // 3]), "3,4,2")

# ------------------------------------------------------------------------------------
head("Difference sets")
DIFFERENCE_SETS = (
    ({0, 2, 3}, 7, 4, 3, 4),
    ({0, 1, 3, 9}, 13, 12, 1, 13),
    ({0, 1, 4, 14, 16}, 21, 10, 11, 6),
    ({0, 1, 3, 8, 12, 18}, 31, 30, 1, 31),
    ({0, 1, 3, 7, 15, 31, 36, 54, 63}, 73, 28, 45, 10),
)
for base, n, rank, k, d in DIFFERENCE_SETS:
    l_ = len(base)
    show(f"{listed(sorted(base))} is a perfect difference set modulo {n}", is_perfect(base, n), True)
    checks = shifts(base, n)
    show("  every position has orthogonal checks",
         all(orthogonal_on([c for c in checks if p in c], p) for p in range(n)), True)
    rows = [mask(c) for c in checks]
    got, _ = rank_and_basis(rows)
    show("  rank and k", listed([got, n - got]), listed([rank, k]))
    if k > 1:
        oval = {-b % n for b in base}
        words = [oval | {p} for p in range(n) if p not in oval]
        found = [w for w in words if all(len(w & c) % 2 == 0 for c in checks)]
        show("  codewords of weight l+1 made of the negated set and one more position", len(found), 1)
        show("  distance, from d >= l+1 and that word", l_ + 1, d)
    else:
        show("  the word of all ones is the nonzero codeword", all(parity(r) == 0 for r in rows), True)
D21 = shifts({0, 1, 4, 14, 16}, 21)
CODE21 = span(null_space([mask(c) for c in D21], 21))
show("least weight over all codewords of the (21,11) code", least_weight(CODE21), 6)
show("positions shared by two shifts modulo 21", sorted({len(a & b) for a, b in combinations(D21, 2)}), [1])
show("0,1,4,6 is a perfect difference set modulo 13", is_perfect({0, 1, 4, 6}, 13), True)
show("rank of its shifts", rank_and_basis([mask(c) for c in shifts({0, 1, 4, 6}, 13)])[0], 12)

# ------------------------------------------------------------------------------------
head("Lines of a plane")
POWER16 = powers(4, 0b10011)
show("powers of alpha 4 and 7", listed([POWER16[4], POWER16[7]]), "3,11")
show("the line of the points 1 + t alpha^4",listed(line_missing_origin(POWER16, 4)), "0,1,3,7")
LOG16 = {v: i for i, v in enumerate(POWER16)}
SUB4 = [0, 1, POWER16[5], POWER16[10]]
MUL16 = lambda a, b: 0 if 0 in (a, b) else POWER16[(LOG16[a] + LOG16[b]) % 15]
LINES16 = {frozenset(a ^ MUL16(t, b) for t in SUB4) for a in range(16) for b in range(1, 16)}
show("lines of EG(2,4)", len(LINES16), 20)
show("lines through each point", sorted({sum(p in line for line in LINES16) for p in range(16)}), [5])
AWAY = {frozenset(LOG16[p] for p in line) for line in LINES16 if 0 not in line}
show("lines that miss the origin", len(AWAY), 15)
show("they are the fifteen shifts of 0,1,3,7", AWAY == set(B15), True)
PLANES = ((2, 0b10011, 15, 7, 5), (3, 0b1000011, 63, 37, 9), (4, 0b100011101, 255, 175, 17))
for s, poly, n, k, d in PLANES:
    q = 2 ** s
    base = line_missing_origin(powers(2 * s, poly), q)
    checks = shifts(base, n)
    show(f"EG(2,{q}): points on a line and checks on position 0",
         listed([len(base), sum(0 in c for c in checks)]), listed([q, q]))
    show("  orthogonal on position 0", orthogonal_on([c for c in checks if 0 in c], 0), True)
    show("  n and k", listed([n, n - rank_and_basis([mask(c) for c in checks])[0]]), listed([n, k]))
    word = frozenset((q - 1) * j for j in range(q + 1))
    show("  the multiples of q-1 are a codeword of weight q+1",
         [all(len(word & c) % 2 == 0 for c in checks), len(word)], [True, d])
show("lines of EG(2,3), through a point, missing the origin", listed([3 * 8 // 2, 8 // 2, 12 - 4]), "12,4,8")
for q in (3, 5, 7):
    # the line u x + v y = 1 misses the origin, and each (u, v) other than (0, 0) gives one such line
    rows = [mask(q * x + y - 1 for x in range(q) for y in range(q) if (u * x + v * y) % q == 1)
            for u in range(q) for v in range(q) if u or v]
    show(f"EG(2,{q}): lines missing the origin and their rank", listed([len(rows), rank_and_basis(rows)[0]]),
         {3: "8,8", 5: "24,24", 7: "48,48"}[q])

# ------------------------------------------------------------------------------------
head("Projective planes")
show("lines of the Fano plane", sets(C7), "0,2,3 | 1,3,4 | 2,4,5 | 3,5,6 | 0,4,6 | 0,1,5 | 1,2,6")
show("two lines share one point", sorted({len(a & b) for a, b in combinations(C7, 2)}), [1])
POWER64 = powers(6, 0b1000011)
LOG64 = {v: i for i, v in enumerate(POWER64)}
SUB64 = [0, 1, POWER64[21], POWER64[42]]
MUL64 = lambda a, b: 0 if 0 in (a, b) else POWER64[(LOG64[a] + LOG64[b]) % 63]
# the points are the exponents modulo 21, the line joins the points 0 and 1
LINE21 = {LOG64[MUL64(a, 1) ^ MUL64(b, 2)] % 21 for a in SUB64 for b in SUB64 if (a, b) != (0, 0)}
show("the line of PG(2,4) through the points 0 and 1", listed(sorted(LINE21)), "0,1,6,8,18")
show("it is a perfect difference set modulo 21", is_perfect(LINE21, 21), True)
show("rank of its shifts", rank_and_basis([mask(c) for c in shifts(LINE21, 21)])[0], 10)

# ------------------------------------------------------------------------------------
head("Two steps")
A, B, C = frozenset({0, 1, 3, 6}), frozenset({0, 1, 2, 4}), frozenset({0, 2, 5, 6})
HAMMING = span(null_space(SIMPLEX, 7))
show("codewords and distance of the (7,4) code", listed([len(HAMMING), least_weight(HAMMING)]), "16,3")
show("the three checks are words of its dual", all(mask(c) in SIMPLEX for c in (A, B, C)), True)
show("A and B orthogonal on 0,1", orthogonal_on_set([A, B], {0, 1}), True)
show("B and C orthogonal on 0,2", orthogonal_on_set([B, C], {0, 2}), True)


def two_step(word):
    a, b, c = failures((A, B, C), word)
    first, second = a + b > 1, b + c > 1
    return a, b, c, int(first), int(second), int(first + second > 1)


show("error at 0", listed(two_step(mask({0}))), "1,1,1,1,1,1")
show("error at 1", listed(two_step(mask({1}))), "1,1,0,1,0,0")
show("no error or one error, verdicts on position 0 that are right",
     sum(two_step(e)[-1] == (e & 1) for e in [0] + patterns(7, 1)), 8)

# ------------------------------------------------------------------------------------
head("What the vote leaves uncorrected")


def corrected(decode, checks, j):
    return [sum(decode(checks, e, 15, j) == 0 for e in patterns(15, w)) for w in range(6)]


PAR = corrected(parallel_vote, B15, 4)
SER = corrected(serial_vote, B15, 4)
show("patterns of weight 0 to 5 that the parallel vote corrects", listed(PAR), "1,15,105,0,0,0")
show("patterns that the serial vote corrects, positions 0 upward", listed(SER), "1,15,105,68,38,2")
show("patterns of three errors", len(patterns(15, 3)), 455)
CHECK_ROWS = list(BASIS15.values())


def syndrome(word):
    return sum(parity(r & word) << i for i, r in enumerate(CHECK_ROWS))


COSETS = {}
for w in range(4):
    for e in patterns(15, w):
        COSETS.setdefault(syndrome(e), []).append(e)
show("syndromes met by patterns of weight up to 3", len(COSETS), 256)
LEADERS = [min(e.bit_count() for e in c) for c in COSETS.values()]
show("coset leaders by weight", listed(LEADERS.count(w) for w in range(4)), "1,15,105,135")
UNIQUE = [c[0] for c in COSETS.values() if c[0].bit_count() == 3 and len(c) == 1]
show("three-error patterns lighter than every other word of their coset", len(UNIQUE), 65)
first = min(UNIQUE, key=positions_of)
show("one of them", listed(positions_of(first)), "0,1,3")
show("  votes on positions 0 to 14", listed(votes(B15, first, 15)), "4,4,3,4,3,2,2,1,2,3,2,2,3,2,3")
after = parallel_vote(B15, first, 15, 4)
show("  errors after the parallel vote", listed(positions_of(after)), "2,4,9,12,14")
show("  number of errors after the serial vote", serial_vote(B15, first, 15, 4).bit_count(), 0)

# the (15,5) code, checks from the zeros alpha, alpha^3 and alpha^5
ZERO_ROWS = [mask(i for i in range(15) if POWER16[z * i % 15] >> b & 1) for z in (1, 3, 5) for b in range(4)]
RANK5, BASIS5 = rank_and_basis(ZERO_ROWS)
CODE5 = span(null_space(ZERO_ROWS, 15))
show("the (15,5) code: k, d and distance of the dual",
     listed([15 - RANK5, least_weight(CODE5), least_weight(span(list(BASIS5.values())))]), "5,7,4")

head("Word errors")


def word_error(good, p):
    return 1 - sum(a * p ** w * (1 - p) ** (15 - w) for w, a in enumerate(good))


LEAD = [1, 15, 105, 135]
for p, stated in ((0.01, "4.158e-04,3.552e-04,2.961e-04"),):
    show(f"word error at p={p:.2f}, parallel, serial, complete",
         ",".join(sig(word_error(g, p)) for g in (PAR, SER, LEAD)), stated)
show("three-error patterns left, parallel, serial, complete", listed([455, 455 - 68, 455 - 135]), "455,387,320")

# ------------------------------------------------------------------------------------
head("Gates")
show("parallel by hand: checks, votes, corrections, sum", listed([45, 15 * 7, 15, 45 + 105 + 15]), "45,105,15,165")
show("levels by hand", 2 + 3 + 1, 6)
show("serial by hand: 4 x 3 + 7 + 1", 12 + 7 + 1, 20)
GATES = json.loads((DATA / "ch74" / "majority_gates.json").read_text(encoding="utf-8"))["designs"]
for name, stated in (("majority15_parallel", "165,6,0"), ("majority15_data", "98,6,0"),
                     ("majority15_serial", "65,8,15"),
                     ("table15_parallel", "427,11,0")):
    row = GATES[name]
    show(f"{name}: two-input gates, depth, flip-flops",
         listed([row["two_input"], row["depth"], row["flip_flops"]]), stated)
show("three gates for each of fifteen multiplexers", 65 - 20, 45)
show("ratio of the parallel counts", f"{427 / 165:.1f}", "2.6")
HSIAO = json.loads((DATA / "ch30" / "secded72_gates.json").read_text(encoding="utf-8"))["codes"][0]
row = HSIAO["decoder_whole_flag0"]
show("Hsiao (72,64) decoder: two-input gates and levels to the data", listed([row["two_input"], row["data_depth"]]), "550,9")
show("gates for each data bit, (15,7) data outputs and (72,64)", f"{98 / 7:.1f},{550 / 64:.1f}", "14.0,8.6")
SIM = json.loads((DATA / "ch74" / "majority_sim.json").read_text(encoding="utf-8"))
TOTALS = SIM["totals"]
show("words simulated with up to two errors", [TOTALS["words"], 128 * 121], [15488, 15488])
show("wrong outputs", [TOTALS[f"wrong_{d}"] for d in ("parallel", "serial", "table")], [0, 0, 0])
show("words simulated with three errors", [TOTALS["triples"], 128 * 455], [58240, 58240])
show("of them corrected", [TOTALS[f"right_{d}"] for d in ("parallel", "serial", "table")], [0, 128 * 68, 0])
show("planted faults, each caught", [len(SIM["faults"]), all(sum(f["wrong"].values()) > 0 for f in SIM["faults"])],
     [7, True])

# ------------------------------------------------------------------------------------
head("Worked examples and exercises")
sent = G15
show("a codeword", sent in CODE15, True)
received = sent ^ mask({4, 11})
show("received word, ones at", listed(positions_of(received)), "0,6,7,8,11")
show("failed checks", listed(s for s, c in enumerate(B15) if parity(mask(c) & received)), "1,3,8,10,11,12")
show("votes on positions 0 to 14", listed(votes(B15, received, 15)), "2,1,2,2,3,0,1,0,2,1,2,3,2,2,1")
show("the vote returns the codeword", parallel_vote(B15, received, 15, 4) == sent, True)
tie = mask({1, 2})
show("errors at 1 and 2, failed checks on position 0", votes(B15, tie, 15)[0], 2)
h_word = mask({0, 2, 3})
show("the word 1011000 is in the (7,4) code", h_word in HAMMING, True)
show("  two steps on 0011000", listed(two_step(h_word ^ 1)), "1,1,1,1,1,1")
show("  two steps on 1001000", listed(two_step(h_word ^ 4)), "0,1,1,0,1,0")
TRIPLES = [frozenset({0, i, LOG16[POWER16[i] ^ 1]}) for i in range(1, 15) if i < LOG16[POWER16[i] ^ 1]]
show("checks on position 0 of the (15,4) simplex code", sets(TRIPLES),
     "0,1,4 | 0,2,8 | 0,3,14 | 0,5,10 | 0,6,13 | 0,7,9 | 0,11,12")
show("  orthogonal on position 0", orthogonal_on(TRIPLES, 0), True)
SIMPLEX15 = span(null_space([mask(c) for t in TRIPLES for c in shifts(t, 15)], 15))
show("  codewords and distance", listed([len(SIMPLEX15), least_weight(SIMPLEX15)]), "16,8")
GOLAY = mask([0, 2, 4, 5, 6, 10, 11])
GOLAY_CODE = span([GOLAY << i for i in range(12)])
show("the (23,12) Golay code: codewords and distance", listed([len(GOLAY_CODE), least_weight(GOLAY_CODE)]), "4096,7")
GOLAY_DUAL = span(null_space([GOLAY << i for i in range(12)], 23))
show("distance of its dual and the bound on J", listed([least_weight(GOLAY_DUAL), 22 // 7]), "8,3")
show("gates for the checks of the (21,11) code, parallel and serial", listed([21 * 4, 5 * 4]), "84,20")

print("All chapter 74 numbers reproduced.")
