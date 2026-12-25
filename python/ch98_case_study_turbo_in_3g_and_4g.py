"""The numbers of chapter 98, "Case Study: Turbo in 3G and 4G".

Every number of the chapter is worked out again and compared with the value the
chapter states, and the script exits with status 1 at the first one that
differs. The parameters of the standards are those of ETSI TS 125 212 V15.0.0
(UMTS), ETSI TS 136 212 V15.2.1 (LTE) and CCSDS 131.0-B-5. The error counts and
the light codewords come from the records that ch98_simulation.py wrote.
Standard library only.
"""

import math
from pathlib import Path

from ch81_convolutional_encoders_and_trellises import head, show
from ch95_exit_charts import listed

DATA = Path(__file__).resolve().parent.parent / "data" / "ch98"

# Table 5.1.3-3 of TS 36.212, f1:f2 in the order of the block lengths.
QPP = (
    "3:10 7:12 19:42 7:16 7:18 11:20 5:22 11:24 7:26 41:84 103:90 15:32 9:34 17:108 9:38 21:120 101:84 21:44 "
    "57:46 23:48 13:50 27:52 11:36 27:56 85:58 29:60 33:62 15:32 17:198 33:68 103:210 19:36 19:74 37:76 19:78 "
    "21:120 21:82 115:84 193:86 21:44 133:90 81:46 45:94 23:48 243:98 151:40 155:102 25:52 51:106 47:72 91:110 "
    "29:168 29:114 247:58 29:118 89:180 91:122 157:62 55:84 31:64 17:66 35:68 227:420 65:96 19:74 37:76 41:234 "
    "39:80 185:82 43:252 21:86 155:44 79:120 139:92 23:94 217:48 25:98 17:80 127:102 25:52 239:106 17:48 "
    "137:110 215:112 29:114 15:58 147:118 29:60 59:122 65:124 55:84 31:64 17:66 171:204 67:140 35:72 19:74 "
    "39:76 19:78 199:240 21:82 211:252 21:86 43:88 149:60 45:92 49:846 71:48 13:28 17:80 25:102 183:104 55:954 "
    "127:96 27:110 29:112 29:114 57:116 45:354 31:120 59:610 185:124 113:420 31:64 17:66 171:136 209:420 "
    "253:216 367:444 265:456 181:468 39:80 27:164 127:504 143:172 43:88 29:300 45:92 157:188 47:96 13:28 "
    "111:240 443:204 51:104 51:212 451:192 257:220 57:336 313:228 271:232 179:236 331:120 363:244 375:248 "
    "127:168 31:64 33:130 43:264 33:134 477:408 35:138 233:280 357:142 337:480 37:146 71:444 71:120 37:152 "
    "39:462 127:234 39:158 39:80 31:96 113:902 41:166 251:336 43:170 21:86 43:174 45:176 45:178 161:120 89:182 "
    "323:184 47:186 23:94 47:190 263:480"
)
LENGTHS = [*range(40, 512, 8), *range(512, 1024, 16), *range(1024, 2048, 32), *range(2048, 6145, 64)]
TABLE = dict(zip(LENGTHS, (tuple(map(int, pair.split(":"))) for pair in QPP.split())))

# Table 2 of TS 25.212: the primes from 7 to 257 with a primitive root of each.
PRIMES = [7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109,
          113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233,
          239, 241, 251, 257]
ROOTS = [3, 2, 2, 3, 2, 5, 2, 3, 2, 6, 3, 5, 2, 2, 2, 2, 7, 5, 3, 2, 3, 5, 2, 5, 2, 6, 3, 3, 2, 3, 2, 2, 6, 5, 2, 5, 2, 2,
         2, 19, 5, 2, 3, 2, 3, 2, 6, 3, 7, 7, 6, 3]
ROWS_FIRST = [19, 9, 14, 4, 0, 2, 5, 7, 12, 18, 16, 13, 17, 15, 3, 1, 6, 11, 8, 10]
ROWS_OTHER = [19, 9, 14, 4, 0, 2, 5, 7, 12, 18, 10, 8, 13, 17, 3, 1, 16, 6, 15, 11]

COLUMNS = [0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30, 1, 17, 9, 25, 5, 21, 13, 29, 3, 19, 11, 27, 7, 23,
           15, 31]


def records(name):
    lines = (DATA / f"{name}.txt").read_text(encoding="utf-8").splitlines()
    return [[float(v) for v in line.split()] for line in lines if not line.startswith("#")]


def step(state, bit, tail=False):
    """One tick of 1 + D^2 + D^3 with parity 1 + D + D^3, newest register bit first."""
    s1, s2, s3 = state
    if tail:
        bit = s2 ^ s3
    w = bit ^ s2 ^ s3
    return bit, w ^ s1 ^ s3, (w, s1, s2)


def encode(message):
    state, sent, states = (0, 0, 0), [], []
    for t in range(len(message) + 3):
        x, z, state = step(state, message[t] if t < len(message) else 0, t >= len(message))
        sent.append((x, z))
        states.append("".join(map(str, state)))
    return sent, states


def rectangle(k):
    """R, C, p, v, the row order T and the numbers r of TS 25.212 for block length k."""
    middle = 481 <= k <= 530
    rows = 5 if k <= 159 else 10 if k <= 200 or middle else 20
    p = 53 if middle else next(p for p in PRIMES if k <= rows * (p + 1))
    columns = p if middle else p - 1 if k <= rows * (p - 1) else p if k <= rows * p else p + 1
    if rows < 20:
        order = list(range(rows - 1, -1, -1))
    else:
        order = ROWS_FIRST if 2281 <= k <= 2480 or 3161 <= k <= 3210 else ROWS_OTHER
    q = [1] + [n for n in PRIMES if (p - 1) % n][: rows - 1]
    r = [0] * rows
    for i in range(rows):
        r[order[i]] = q[i]
    return rows, columns, p, ROOTS[PRIMES.index(p)], order, r


def permuted_rows(k):
    rows, columns, p, v, order, r = rectangle(k)
    s = [1]
    for _ in range(p - 2):
        s.append(s[-1] * v % p)
    inside = []
    for i in range(rows):
        u = [s[j * r[i] % (p - 1)] for j in range(p - 1)]
        if columns == p - 1:
            u = [x - 1 for x in u]
        if columns >= p:
            u.append(0)
        if columns == p + 1:
            u.append(p)
        inside.append(u)
    if columns == p + 1 and k == rows * columns:
        last = inside[-1]
        last[0], last[p] = last[p], last[0]
    return [[t * columns + x for x in inside[t]] for t in order]


def umts(k):
    table = permuted_rows(k)
    return [x for column in zip(*table) for x in column if x < k]


def lte(k):
    f1, f2 = TABLE[k]
    return [(f1 * i + f2 * i * i) % k for i in range(k)]


def ccsds(k):
    p, k2, out = [31, 37, 43, 47, 53, 59, 61, 67], k // 8, []
    for s in range(1, k + 1):
        m, i = (s - 1) % 2, (s - 1) // (2 * k2)
        j = (s - 1) // 2 - i * k2
        t = (19 * i + 1) % 4
        c = (p[t % 8] * j + 21 * m) % k2
        out.append(2 * (t + 4 * c + 1) - m)
    return out


def clashes(pi, units):
    """Steps at which two units read the same bank, each unit and bank holding k / units places."""
    window = len(pi) // units
    banks = [x // window for x in pi]
    return sum(len(set(banks[j::window])) < units for j in range(window))


def segment(size):
    """Blocks of TS 36.212 clause 5.1.2: C, C+, K+, C-, K-, F."""
    blocks = 1 if size <= 6144 else -(-size // 6120)
    total = size if blocks == 1 else size + 24 * blocks
    at = next(n for n, k in enumerate(LENGTHS) if blocks * k >= total)
    large, small, few = LENGTHS[at], 0, 0
    if blocks > 1:
        small = LENGTHS[at - 1]
        few = (blocks * large - total) // (large - small)
    return blocks, blocks - few, large, few, small, (blocks - few) * large + few * small - total


def cut(size):
    """Blocks of TS 25.212 clause 4.2.2.2: their number, their length and the fillers."""
    blocks = -(-size // 5114)
    length = max(40, -(-size // blocks))
    return blocks, length, blocks * length - size


def buffer(k):
    """The circular buffer of TS 36.212 for one block without fillers: (stream, place) or None."""
    d = k + 4
    rows = -(-d // 32)
    size, empty = 32 * rows, 32 * rows - d
    read = [COLUMNS[n // rows] + 32 * (n % rows) for n in range(size)]
    first = [x - empty if x >= empty else None for x in read]
    last = [(x + 1) % size - empty if (x + 1) % size >= empty else None for x in read]
    out = [None if x is None else (0, x) for x in first]
    for a, b in zip(first, last):
        out += [None if a is None else (1, a), None if b is None else (2, b)]
    return out, rows


def select(k, version, wanted):
    ring, rows = buffer(k)
    at = rows * (2 * -(-len(ring) // (8 * rows)) * version + 2)
    out = []
    while len(out) < wanted:
        if ring[at % len(ring)] is not None:
            out.append(ring[at % len(ring)])
        at += 1
    return out


def tail(x):
    """Upper tail of the normal distribution."""
    return math.erfc(x / math.sqrt(2)) / 2


def pair_term(weight, many, k, n, dB):
    return many * tail(math.sqrt(2 * weight * k / n * pow(10, dB / 10)))


def main():
    head("One encoder")
    sent, states = encode([1, 0, 1, 0])
    show("parity bits of 1010", "".join(str(z) for _, z in sent[:4]), "1100")
    show("registers after each bit", listed(states[:4]), "100 010 001 100")
    show("tail inputs and parities", f"{''.join(str(x) for x, _ in sent[4:])} {''.join(str(z) for _, z in sent[4:])}",
         "011 101")
    show("registers during the tail", listed(states[4:]), "010 001 000")
    state, length = step((0, 0, 0), 1)[2], 1
    while step(state, 0)[2] != (1, 0, 0):
        state, length = step(state, 0)[2], length + 1
    show("period of the feedback", length, 7)
    show("coded bits at 40, 5114 and 6144", listed([3 * k + 12 for k in (40, 5114, 6144)]), "132 15354 18444")
    show("rates at 40, 5114 and 6144", listed([k / (3 * k + 12) for k in (40, 5114, 6144)], "{:.4f}"),
         "0.3030 0.3331 0.3331")
    show("price of the tail at 40 and 6144 in dB",
         listed([10 * math.log10((3 * k + 12) / (3 * k)) for k in (40, 6144)], "{:.4f}"), "0.4139 0.0028")
    streams = [["x0", "z1", "x'0", "z'1"], ["z0", "x2", "z'0", "x'2"], ["x1", "z2", "x'1", "z'2"]]
    serial = [f"{c}{mark}{n}" for mark in ("", "'") for n in range(3) for c in "xz"]
    show("LTE tail streams read column by column give the UMTS order",
         [s[c] for c in range(4) for s in streams] == serial, True)

    head("The interleaver of UMTS")
    show("primes of the table and those whose entry is a primitive root", listed(
        [len(PRIMES), sum(len({pow(v, j, p) for j in range(p - 1)}) == p - 1 for p, v in zip(PRIMES, ROOTS))]), "52 52")
    rows, columns, p, v, order, r = rectangle(40)
    show("rectangle for 40: R, C, p, v", listed([rows, columns, p, v]), "5 8 7 3")
    show("numbers r of rows 0 to 4", listed(r), "17 13 11 7 1")
    show("base sequence", listed([pow(3, j, 7) for j in range(6)]), "1 3 2 6 4 5")
    table = permuted_rows(40)
    for n, stated in enumerate(("39 35 34 38 36 37 32 33", "25 27 26 30 28 29 24 31", "17 21 20 22 18 19 16 23",
                                "9 11 10 14 12 13 8 15", "1 5 4 6 2 3 0 7")):
        show(f"row {n} of the permuted rectangle", listed(table[n]), stated)
    show("first ten places for 40", listed(umts(40)[:10]), "39 25 17 9 1 35 27 21 11 5")
    rows, columns, p, v, _, _ = rectangle(1024)
    show("rectangle for 1024: R, C, p, v, pruned", listed([rows, columns, p, v, rows * columns - 1024]), "20 52 53 2 16")
    good, free, steps, bad, tested = 0, [0, 0, 0], [0, 0, 0], [0, 0, 0], 0
    pruned = 0
    for k in range(40, 5115):
        pi = umts(k)
        good += sorted(pi) == list(range(k))
        rows, columns = rectangle(k)[:2]
        pruned = max(pruned, rows * columns - k)
        if k % 8 == 0:
            tested += 1
            for n, units in enumerate((2, 4, 8)):
                c = clashes(pi, units)
                free[n] += c == 0
                bad[n] += c
                steps[n] += k // units
    show("lengths from 40 to 5114 with a permutation", good, 5075)
    show("largest number of pruned places", pruned, 239)

    head("Why LTE changed the interleaver")
    show("places at step 0 for 40 with four units", listed(umts(40)[0::10]), "39 34 36 32")
    show("clashes at 40 with 4 units, UMTS and LTE", f"{clashes(umts(40), 4)} {clashes(lte(40), 4)}", "10 0")
    show("LTE places at step 0 for 40 with four units", listed(lte(40)[0::10]), "0 30 20 10")
    for k, stated in ((40, "20 10 5"), (1024, "512 256 128"), (5056, "2528 1264 632")):
        show(f"steps at {k} with 2, 4 and 8 units", listed([k // m for m in (2, 4, 8)]), stated)
    for k, stated in ((40, "18 10 5"), (1024, "286 247 128"), (5056, "1220 1102 631")):
        show(f"steps with a clash at {k}, UMTS", listed([clashes(umts(k), m) for m in (2, 4, 8)]), stated)
    show("lengths divisible by 8 in UMTS", tested, 635)
    show("of these without a clash for 2, 4 and 8 units", listed(free), "0 0 0")
    show("share of steps with a clash in percent", listed([100 * b / s for b, s in zip(bad, steps)], "{:.1f}"),
         "61.1 93.9 99.6")
    same = fits = 0
    for k in range(40, 5115):
        rows, columns = rectangle(k)[:2]
        if k == rows * columns:
            pi = umts(k)
            for units in range(3, k // rows + 1):
                if k % (units * rows) == 0:
                    fits += 1
                    same += clashes(pi, units) == k // units
    show("cases of the theorem on full rectangles, tested and true", f"{fits} {same}", "656 656")
    show("entries of the LTE table", f"{len(TABLE)} {LENGTHS[0]} {LENGTHS[-1]}", "188 40 6144")
    show("entries that are permutations", sum(sorted(lte(k)) == list(range(k)) for k in LENGTHS), 188)
    show("entries without a clash for 2, 4 and 8 units", sum(all(clashes(lte(k), m) == 0 for m in (2, 4, 8))
                                                             for k in LENGTHS), 188)
    show("entry for 5056", listed(TABLE[5056]), "39 158")
    show("entries for 40, 1024 and 6144", listed(TABLE[40] + TABLE[1024] + TABLE[6144]), "3 10 31 64 263 480")

    head("Light codewords and error rates")
    stated = {(0, 40): ["15 1", "14 1", "13 5", "12 2"], (1, 40): ["13 1", "12 1", "11 1", "16 2"],
              (0, 1024): ["27 1", "30 2", "25 1", "28 47"], (1, 1024): ["27 1", "28 2", "29 3", "44 484"],
              (0, 5056): ["69 1", "28 1", "28 39"], (1, 5056): ["61 1", "40 1", "60 2486"]}
    found = {}
    for code, k, search, weight, many, *places in records("weights"):
        code, k, search, weight, many = map(int, (code, k, search, weight, many))
        message = [int(t in places) for t in range(k)]
        pi = lte(k) if code else umts(k)
        one, two = encode(message)[0], encode([message[x] for x in pi])[0]
        encoded = sum(x + z for x, z in one) + sum(z for _, z in two) + sum(x for x, _ in two[k:])
        show(f"{('UMTS', 'LTE')[code]} {k}, search {search}: weight of the recorded message", encoded, weight)
        found.setdefault((code, k), []).append(f"{weight} {many}")
    for code, k in ((0, 40), (1, 40), (0, 1024), (1, 1024), (0, 5056), (1, 5056)):
        show(f"{('UMTS', 'LTE')[code]} {k}: smallest weights and messages", ", ".join(found[code, k]),
             ", ".join(stated[code, k]))
    errors = {}
    for code, k, dB, *counts in records("errors"):
        errors[int(code), int(k), dB] = [int(c) for c in counts]

    def wrong(k, dB, first=0, second=1):
        return listed([errors[code, k, dB][1] for code in (first, second)])

    def share(code, k, dB):
        """The block error rate and the half width of its 95% interval."""
        _, bad, _, blocks = errors[code, k, dB]
        p = bad / blocks
        return f"{p:.2e} {1.96 * math.sqrt(p * (1 - p) / blocks):.1e}"

    show("wrong blocks at 40 and 4.0 dB, UMTS and LTE, blocks", f"{wrong(40, 4.0)} {errors[0, 40, 4.0][3]}",
         "1104 993 4480000")
    show("wrong blocks at 1024 and 1.0 dB", f"{wrong(1024, 1.0)} {errors[0, 1024, 1.0][3]}", "2050 1765 1680000")
    show("rates at 1024 and 1.0 dB", f"{share(0, 1024, 1.0)} {share(1, 1024, 1.0)}", "1.22e-03 5.3e-05 1.05e-03 4.9e-05")
    show("wrong blocks at 1024 and 1.4 dB", wrong(1024, 1.4), "56 9")
    show("of these with at most ten wrong bits", listed([errors[c, 1024, 1.4][2] for c in (0, 1)]), "54 9")
    show("wrong blocks at 5056 and 0.4 dB", f"{wrong(5056, 0.4)} {errors[0, 5056, 0.4][3]}", "9932 9986 56000")
    show("wrong blocks at 5056 and 0.9 dB", f"{wrong(5056, 0.9)} {errors[0, 5056, 0.9][3]}", "41 1 448000")
    show("measured rate of UMTS at 5056 and 0.9 dB", share(0, 5056, 0.9), "9.15e-05 2.8e-05")
    for k, ones, stated in ((1024, (870, 871, 895, 900), 34), (5056, (86, 89, 118, 119), 50)):
        message = [int(t in ones) for t in range(k)]
        one, two = encode(message)[0], encode([message[x] for x in lte(k)])[0]
        show(f"LTE {k}: weight for ones at {listed(ones)}",
             sum(x + z for x, z in one) + sum(z for _, z in two) + sum(x for x, _ in two[k:]), stated)
    show("estimate from 40 words of weight 28", f"{pair_term(28, 40, 5056, 15180, 0.9):.1e}", "3.3e-05")
    show("estimate from the LTE word of weight 40", f"{pair_term(40, 1, 5056, 15180, 0.9):.1e}", "5.2e-09")
    show("wrong blocks of CCSDS 1784 and LTE 1792 at 0.4 dB", listed([errors[2, 1784, 0.4][1], errors[1, 1792, 0.4][1]]),
         "20379 14307")
    show("the same at 0.8 dB", listed([errors[2, 1784, 0.8][1], errors[1, 1792, 0.8][1]]), "1521 674")
    show("the same at 1.0 dB, blocks", listed([errors[2, 1784, 1.0][1], errors[1, 1792, 1.0][1], errors[2, 1784, 1.0][3]]),
         "58 79 672000")
    show("their light blocks at 1.0 dB", listed([errors[2, 1784, 1.0][2], errors[1, 1792, 1.0][2]]), "10 67")
    show("rates at 1.0 dB", f"{share(2, 1784, 1.0)} {share(1, 1792, 1.0)}", "8.63e-05 2.2e-05 1.18e-04 2.6e-05")
    show("CCSDS 8920 at rate 1/6 and 0.1 dB", share(3, 8920, 0.1), "8.26e-04 1.2e-04")
    show("LTE 6144 at 0.6 dB", share(1, 6144, 0.6), "1.40e-03 1.8e-04")
    show("blocks decoded", sum(row[3] for row in errors.values()), 39211200)

    head("Code blocks and rate matching")
    show("6145 bits in LTE: C, C+, K+, C-, K-, F", listed(segment(6145)), "2 1 3136 1 3072 15")
    show("6145 bits in UMTS: blocks, length, fillers", listed(cut(6145)), "2 3073 1")
    worst, sound = 0, 0
    for size in range(40, 100001):
        blocks, more, large, few, small, fill = segment(size)
        at = LENGTHS.index(large)
        gap = large - LENGTHS[at - 1] if at else 1
        sound += 0 <= fill < gap and more * large + few * small == size + fill + (24 * blocks if blocks > 1 else 0)
        worst = max(worst, fill)
    show("sizes from 40 to 100000 that keep the filler rule", sound, 99961)
    show("most fillers in LTE", worst, 63)
    ring, rows = buffer(40)
    show("buffer for 40: rows, positions, empty", listed([rows, len(ring), ring.count(None)]), "2 192 60")
    show("starting positions of the four versions",
         listed([rows * (2 * -(-len(ring) // (8 * rows)) * rv + 2) for rv in range(4)]), "4 52 100 148")
    show("empty positions leave every coded bit once", sorted(x for x in ring if x) ==
         sorted((s, n) for s in range(3) for n in range(44)), True)
    seen = set()
    for rv, streams, total in ((0, "42 19 19 38", 80), (1, "9 35 36 8", 113), (2, "16 32 32 15", 132),
                               (3, "44 18 18 40", 132)):
        part = select(40, rv, 80)
        seen |= set(part)
        show(f"version {rv}, 80 bits: bits of the streams, message bits among them",
             listed([sum(s == n for s, _ in part) for n in range(3)] + [sum(s == 0 and n < 40 for s, n in part)]),
             streams)
        show(f"version {rv}, 80 bits: different bits sent so far", len(seen), total)
    part = select(40, 0, 80)
    show("message bits missing from version 0", listed(sorted(set(range(40)) - {n for s, n in part if s == 0})), "12 28")
    show("first five bits of version 0", listed([f"d{s}:{n}" for s, n in part[:5]]), "d0:20 d0:4 d0:36 d0:16 d0:0")

    head("The code of deep space")
    for k, lengths in ((1784, "3576 5364 7152 10728"), (3568, "7144 10716 14288 21432"),
                       (7136, "14280 21420 28560 42840"), (8920, "17848 26772 35696 53544")):
        show(f"permutation for {k}", sorted(ccsds(k)) == list(range(1, k + 1)), True)
        show(f"lengths n for {k} at 1/2, 1/3, 1/4, 1/6", listed([(k + 4) * x for x in (2, 3, 4, 6)]), lengths)
    show("loss from the tail at 1784 and 8920 in dB",
         listed([10 * math.log10((k + 4) / k) for k in (1784, 8920)], "{:.4f}"), "0.0097 0.0019")

    head("Examples and exercises")
    rows, columns, p, v, order, r = rectangle(1024)
    show("first five places read at 1024", listed(umts(1024)[:5]), "988 468 728 208 0")
    show("numbers r of these rows", listed([r[t] for t in order[:5]]), "1 7 11 17 19")
    show("places of eight units at step 0 for 5056 in LTE", listed(lte(5056)[0::632]),
         "0 4424 3792 3160 2528 1896 1264 632")
    show("their banks", listed([x // 632 for x in lte(5056)[0::632]]), "0 7 6 5 4 3 2 1")
    sent, states = encode([1, 1, 0, 1])
    show("message 1101: parities, tail inputs, tail parities",
         " ".join("".join(str(x[n]) for x in part) for part, n in ((sent[:4], 1), (sent[4:], 0), (sent[4:], 1))),
         "1001 001 011")
    show("registers for 1101", listed(states), "100 110 111 111 011 001 000")
    show("rectangles for 480 and 481: R, C, p, pruned", listed(
        [x for k in (480, 481) for x in (*rectangle(k)[:3], rectangle(k)[0] * rectangle(k)[1] - k)]),
         "20 24 23 0 10 53 53 49")
    pi = umts(480)
    crowd = [max([pi[j + 120 * t] // 120 for t in range(4)].count(b) for b in range(4)) for j in range(120)]
    show("units on the busiest bank at 480, least and most", f"{min(crowd)} {max(crowd)}", "4 4")
    show("LTE places at 40 with five units, step 1", listed(lte(40)[1::8]), "13 37 21 5 29")
    show("their banks", listed([x // 8 for x in lte(40)[1::8]]), "1 4 2 0 3")
    show("12250 bits in LTE: C, C+, K+, C-, K-, F", listed(segment(12250)), "3 1 4160 2 4096 30")
    show("12250 bits in UMTS: blocks, length, fillers", listed(cut(12250)), "3 4084 2")
    show("CCSDS places 1 and 2 for 1784", listed(ccsds(1784)[:2]), "4 171")
    print("All chapter 98 numbers reproduced.")


if __name__ == "__main__":
    main()
