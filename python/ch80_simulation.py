#!/usr/bin/env python3
"""The paired experiment of "Lab: Soft-Decision Gain", Python 3.10+, standard library only.

Every received word goes to every decoder of its code, so all of them meet the same noise.
The two codes are the extended Hamming (8,4) code, small enough for maximum-likelihood
decoding by trying all 16 codewords, and the extended (32,21) BCH code of "Project: A Chase
Decoder", whose reference model supplies its columns, its table and its encoder.

Without options the program repeats the runs and compares them with data/ch80/, and it
exits with an error if they differ. `--write` rewrites the records. The normal deviates come
from random.Random.gauss, whose sequence Python does not promise to keep between versions.
"""

import argparse
import itertools
import json
import math
import os
import random
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch80"
sys.path.insert(0, str(LAB / "tb" / "chase"))
import chase_model as model  # noqa: E402

WORDS = 1_000_000
CHECKED = 2_000
WIDTHS = (5, 4, 3, 2)
GRAY = [m ^ (m >> 1) for m in range(64)]


class Code:
    """A binary code given by the columns of its check matrix, with a table for up to t errors."""

    def __init__(self, columns, m, k, t, pmax):
        self.columns, self.n, self.m, self.k, self.pmax = columns, len(columns), m, k, pmax
        self.table = {}
        for weight in range(t + 1):
            for places in itertools.combinations(range(self.n), weight):
                s = 0
                for i in places:
                    s ^= columns[i]
                self.table[s] = places
        self.decoders = (["hard"] + [f"chase{p}" for p in range(1, pmax + 1)]
                         + ["osd0", "osd1", "osd2"])


SMALL_LABELS = [5, 7, 6, 3, 4, 2, 1, 0]
SMALL = Code([8 | x for x in SMALL_LABELS], 4, 4, 1, 3)
LARGE = Code(list(model.COLUMNS), 11, 21, 2, 6)
SMALL_WORDS = [w for w in range(256)
               if not (sum(w >> i & 1 for i in range(8)) % 2
                       or any(sum((w >> i & 1) * (SMALL_LABELS[i] >> b & 1) for i in range(8)) % 2
                              for b in range(3)))]

SMALL_NAMES = SMALL.decoders + ["ml"]
LARGE_NAMES = LARGE.decoders + [f"bits{b}" for b in WIDTHS] + ["sign2"]
SMALL_POINTS = [2 + i / 2 for i in range(10)]
LARGE_POINTS = [2 + i / 2 for i in range(8)]


def sigma_of(rate, decibels):
    """Noise standard deviation for pulses of +1 and -1 at the given Eb/N0."""
    return math.sqrt(1 / (2 * rate * 10 ** (decibels / 10)))


def quantize(y, bits):
    """Round to a whole number of steps, halves away from zero, with a = 2^(bits-2) steps."""
    v = min(math.floor(abs(y) * 2 ** (bits - 2) + 0.5), 2 ** (bits - 1) - 1)
    return -v if y < 0 else v


def hard_decisions(y):
    """The word of hard decisions, a zero counting as bit 0, with bit i holding position i."""
    z = 0
    for i, v in enumerate(y):
        if v < 0:
            z |= 1 << i
    return z


def syndrome(code, z):
    s = 0
    for i, c in enumerate(code.columns):
        if z >> i & 1:
            s ^= c
    return s


def chase(code, s0, r, order, pmax):
    """Best (discrepancy, flipped positions) for p = 0 to pmax tested positions, None if none.

    The first 2^p patterns in Gray order are exactly the patterns on the p least reliable
    positions, so one pass serves every p. Equal discrepancies keep the earlier pattern.
    """
    sums, syndromes, flips, rank = [0], [s0], [0], {}
    for j, q in enumerate(order[:pmax]):
        rank[q] = 1 << j
        sums += [x + r[q] for x in sums]
        syndromes += [x ^ code.columns[q] for x in syndromes]
        flips += [x | 1 << q for x in flips]
    best, best_flips, out, table = None, None, [], code.table
    for m in range(1 << pmax):
        g = GRAY[m]
        places = table.get(syndromes[g])
        if places is not None:
            d, f = sums[g], flips[g]
            for e in places:
                d += -r[e] if rank.get(e, 0) & g else r[e]
                f ^= 1 << e
            if best is None or d < best:
                best, best_flips = d, f
        if m & (m + 1) == 0:
            out.append(None if best is None else (best, best_flips))
    return out


def reduced(code, s0, order):
    """Least reliable check positions, and every other position and the syndrome over them.

    Columns are taken from the least reliable position upward and kept when independent of
    those kept before. The positions left over are the most reliable basis. Each returned
    tag says which check positions change when that position is flipped.
    """
    pivots, checks, basis, tags = {}, [], [], []
    for q in order:
        v, tag = code.columns[q], 0
        while v:
            lead = v.bit_length()
            if lead not in pivots:
                pivots[lead] = (v, tag | 1 << len(checks))
                checks.append(q)
                break
            pv, pt = pivots[lead]
            v ^= pv
            tag ^= pt
        else:
            basis.append(q)
            tags.append(tag)
    v, tag = s0, 0
    while v:
        pv, pt = pivots[v.bit_length()]
        v ^= pv
        tag ^= pt
    return checks, basis, tags, tag


def ordered(code, s0, r, order):
    """Best (discrepancy, flipped positions) of ordered statistics decoding, orders 0, 1, 2.

    A candidate's discrepancy is at least the sum over its flipped basis positions, so a
    pair is skipped once that sum alone reaches the best value found. No answer changes.
    """
    checks, basis, tags, s = reduced(code, s0, order)
    low, high = [0], [0]
    half = (code.m + 1) // 2
    for q in checks[:half]:
        low += [x + r[q] for x in low]
    for q in checks[half:]:
        high += [x + r[q] for x in high]
    mask = (1 << half) - 1
    rel = [r[q] for q in basis]
    best, move = low[s & mask] + high[s >> half], ()
    picks = [(best, move)]
    single = []
    for j, tag in enumerate(tags):
        x = s ^ tag
        single.append(x)
        d = rel[j] + low[x & mask] + high[x >> half]
        if d < best:
            best, move = d, (j,)
    picks.append((best, move))
    k = code.k
    for j in range(k - 1):
        rj, sj = rel[j], single[j]
        if rj + rel[j + 1] >= best:
            break
        for l in range(j + 1, k):
            base = rj + rel[l]
            if base >= best:
                break
            x = sj ^ tags[l]
            d = base + low[x & mask] + high[x >> half]
            if d < best:
                best, move = d, (j, l)
    picks.append((best, move))
    out = []
    for d, move in picks:
        x, f = s, 0
        for j in move:
            x ^= tags[j]
            f |= 1 << basis[j]
        for i, q in enumerate(checks):
            if x >> i & 1:
                f |= 1 << q
        out.append((d, f))
    return out


def every_codeword(z, r):
    """Maximum likelihood for the small code, the least discrepancy over all 16 codewords."""
    best = None
    for c in SMALL_WORDS:
        f, d = z ^ c, 0
        for i in range(8):
            if f >> i & 1:
                d += r[i]
        if best is None or d < best[0]:
            best = (d, f)
    return best


def run(job):
    """One point: words sent, wrong words per decoder, bound counts, and all paired counts."""
    name, decibels, seed, words = job
    small = name == "small"
    code, names = (SMALL, SMALL_NAMES) if small else (LARGE, LARGE_NAMES)
    rng = random.Random(seed)
    sigma = sigma_of(code.k / code.n, decibels)
    masks, closer = Counter(), Counter()
    span = range(code.n)
    for _ in range(words):
        message = rng.getrandbits(code.k)
        if small:
            sent = SMALL_WORDS[message]
        else:
            sent = sum(b << i for i, b in enumerate(model.encode(message)))
        y = [(-1 if sent >> i & 1 else 1) + rng.gauss(0, sigma) for i in span]
        z = hard_decisions(y)
        r = [abs(v) for v in y]
        order = sorted(span, key=r.__getitem__)
        s0 = syndrome(code, z)
        error = z ^ sent
        true = sum(r[i] for i in span if error >> i & 1)
        answers = chase(code, s0, r, order, code.pmax) + ordered(code, s0, r, order)
        if small:
            answers.append(every_codeword(z, r))
        wrong, best = 0, None
        for i, a in enumerate(answers):
            if a is None:
                wrong |= 1 << i
                continue
            if a[1] != error:
                wrong |= 1 << i
                if a[0] < true:
                    closer[names[i]] += 1
                    best = a
        if best is not None:
            closer["any"] += 1
        if not small:
            for i, bits in enumerate(WIDTHS + ("sign",)):
                if bits == "sign":
                    zq, rq = z, [3 if x >= 0.5 else 1 for x in r]
                else:
                    v = [quantize(x, bits) for x in y]
                    zq = hard_decisions(v)
                    rq = [abs(x) for x in v]
                low = sorted(span, key=rq.__getitem__)[:3]
                a = chase(code, syndrome(code, zq), rq, low, 3)[3]
                if a is None or zq ^ a[1] != sent:
                    wrong |= 1 << (len(answers) + i)
        masks[wrong] += 1
    count = len(names)
    pairs = [[sum(c for m, c in masks.items() if m >> i & 1 and not m >> j & 1)
              for j in range(count)] for i in range(count)]
    wrong = [sum(c for m, c in masks.items() if m >> i & 1) for i in range(count)]
    return name, decibels, words, wrong, [closer[n] for n in names[:len(code.decoders)]] + [closer["any"]], pairs


# Work, counted in one direct program per decoder. One operation is an addition or a
# comparison of two reliabilities, an exclusive OR of two words, or a read of the table.

def merge_count(values):
    """Comparisons made by a top-down merge sort, and the sorted list."""
    if len(values) < 2:
        return 0, values
    half = len(values) // 2
    a, left = merge_count(values[:half])
    b, right = merge_count(values[half:])
    out, i, j, count = [], 0, 0, a + b
    while i < len(left) and j < len(right):
        count += 1
        if right[j] < left[i]:
            out.append(right[j])
            j += 1
        else:
            out.append(left[i])
            i += 1
    return count, out + left[i:] + right[j:]


def additions(f):
    """Additions that sum the reliabilities of the flipped positions."""
    return max(f.bit_count() - 1, 0)


def work_hard(code, s0):
    return code.n + 1 + (1 if s0 in code.table else 0)


def work_chase(code, s0, order, p):
    """Syndrome, a search for each tested position, then the patterns one by one."""
    ops = code.n + sum(code.n - 1 - i for i in range(p))
    s, f, seen = s0, 0, False
    for m in range(1 << p):
        if m:
            q = order[(m & -m).bit_length() - 1]
            s ^= code.columns[q]
            f ^= 1 << q
            ops += 2
        ops += 1
        if s in code.table:
            g = f
            for e in code.table[s]:
                g ^= 1 << e
            ops += 1 + additions(g) + (1 if seen else 0)
            seen = True
    return ops


def work_ordered(code, s0, r, order, level):
    """Syndrome, sort, elimination on the check matrix, then every candidate of the order."""
    ops = code.n + merge_count([(r[i], i) for i in range(code.n)])[0]
    pivots = {}
    for v in [code.columns[q] for q in order] + [s0]:
        while v:
            if v.bit_length() not in pivots:
                pivots[v.bit_length()] = v
                break
            v ^= pivots[v.bit_length()]
            ops += 1
    _, _, tags, s = reduced(code, s0, order)
    for weight in range(level + 1):
        for move in itertools.combinations(range(code.k), weight):
            x = s
            for j in move:
                x ^= tags[j]
            flipped = x.bit_count() + weight
            ops += max(flipped - 1, 0) + (2 if weight else 0)
    return ops


def work():
    """Mean operations a word of the (32,21) code takes over CHECKED words at 4 dB."""
    code, rng, sigma = LARGE, random.Random(8000), sigma_of(21 / 32, 4)
    totals = Counter()
    for _ in range(CHECKED):
        sent = model.encode(rng.getrandbits(21))
        y = [(-1 if b else 1) + rng.gauss(0, sigma) for b in sent]
        r = [abs(v) for v in y]
        order = sorted(range(32), key=r.__getitem__)
        s0 = syndrome(code, hard_decisions(y))
        totals["hard"] += work_hard(code, s0)
        for p in range(1, 7):
            totals[f"chase{p}"] += work_chase(code, s0, order, p)
        for level in range(3):
            totals[f"osd{level}"] += work_ordered(code, s0, r, order, level)
    return [f"{n} {totals[n]}" for n in LARGE.decoders]


def generator_answer(rows, n, z, r, level):
    """Ordered statistics decoding from its definition, on the rows of a generator matrix."""
    rows, basis, done = list(rows), [], 0
    for q in sorted(range(n), key=lambda i: (-r[i], -i)):
        hit = next((a for a in range(done, len(rows)) if rows[a] >> q & 1), None)
        if hit is None:
            continue
        rows[done], rows[hit] = rows[hit], rows[done]
        for a in range(len(rows)):
            if a != done and rows[a] >> q & 1:
                rows[a] ^= rows[done]
        basis.append(q)
        done += 1
    word = 0
    for a, q in enumerate(basis):
        if z >> q & 1:
            word ^= rows[a]
    best = None
    for weight in range(level + 1):
        for move in itertools.combinations(range(len(rows)), weight):
            c = word
            for a in move:
                c ^= rows[a]
            d = sum(r[i] for i in range(n) if (c ^ z) >> i & 1)
            if best is None or d < best[0]:
                best = (d, c)
    return best[1]


def self_check():
    """Compare the fast decoders with the definitions and with the model of chapter 79."""
    rng, sigma = random.Random(8001), sigma_of(21 / 32, 2)
    rows = [sum(b << i for i, b in enumerate(model.encode(1 << a))) for a in range(21)]
    for number in range(CHECKED):
        y = [(-1 if b else 1) + rng.gauss(0, sigma) for b in model.encode(rng.getrandbits(21))]
        v = [quantize(x, 5) for x in y]
        z, r = model.split(v)
        low = sorted(range(32), key=r.__getitem__)
        word = hard_decisions(v)
        mine = chase(LARGE, syndrome(LARGE, word), r, low, 3)
        for p in range(4):
            theirs, found = model.decode(z, r, p)
            ours = word if mine[p] is None else word ^ mine[p][1]
            assert found == (mine[p] is not None)
            assert ours == sum(b << i for i, b in enumerate(theirs))
        if number < CHECKED // 10:
            z, r = hard_decisions(y), [abs(x) for x in y]
            order = sorted(range(32), key=r.__getitem__)
            answers = ordered(LARGE, syndrome(LARGE, z), r, order)
            for level in range(3):
                assert z ^ answers[level][1] == generator_answer(rows, 32, z, r, level)
    print(f"{CHECKED} words agree with the chapter 79 model, "
          f"{CHECKED // 10} with the generator-matrix definition")


def separate(job):
    """Run one point in a Python process of its own, so that the points share the cores."""
    done = subprocess.run([sys.executable, __file__, "--point", json.dumps(job)],
                          capture_output=True, text=True, check=True)
    return json.loads(done.stdout)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", action="store_true", help="rewrite the records")
    parser.add_argument("--point", help=argparse.SUPPRESS)
    options = parser.parse_args()
    if options.point:
        print(json.dumps(run(json.loads(options.point))))
        return
    self_check()
    jobs =([("small", d, 8100 + i, WORDS) for i, d in enumerate(SMALL_POINTS)]
            + [("large", d, 8200 + i, WORDS) for i, d in enumerate(LARGE_POINTS)])
    with ThreadPoolExecutor(os.cpu_count()) as workers:
        old = workers.submit(separate, ("large", 4, 7900, 200_000))
        results = list(workers.map(separate, jobs))
        again = dict(zip(LARGE_NAMES, old.result()[3]))
    texts = {}
    for name, names, code in (("small", SMALL_NAMES, SMALL), ("large", LARGE_NAMES, LARGE)):
        rows = [r for r in results if r[0] == name]
        texts[f"{name}_wrong.txt"] = ["# decibels words " + " ".join(names)] + [
            f"{d:g} {w} " + " ".join(map(str, wrong)) for _, d, w, wrong, _, _ in rows]
        texts[f"{name}_closer.txt"] = ["# decibels words " + " ".join(code.decoders) + " any"] + [
            f"{d:g} {w} " + " ".join(map(str, closer)) for _, d, w, _, closer, _ in rows]
        texts[f"{name}_pairs.txt"] = [
            "# decibels, number of the decoder that is wrong, then the words each other decoder gets right"] + [
            f"{d:g} {i} " + " ".join(map(str, line))
            for _, d, _, _, _, pairs in rows for i, line in enumerate(pairs)]
    texts["work.txt"] = [f"words {CHECKED}"] + work()
    texts["chapter79.txt"] = [f"{n} {again[n]}" for n in ("hard", "chase3", "bits5")]
    different = False
    if options.write:
        DATA.mkdir(parents=True, exist_ok=True)
    for file, lines in texts.items():
        text = "\n".join(lines) + "\n"
        if options.write:
            (DATA / file).write_text(text, encoding="utf-8")
            print(f"wrote data/ch80/{file}")
        elif (DATA / file).read_text(encoding="utf-8") == text:
            print(f"data/ch80/{file} agrees")
        else:
            different = True
            print(f"data/ch80/{file} DIFFERS")
    print(f"{sum(r[2] for r in results)} words sent over {len(results)} points")
    if different:
        sys.exit(1)


if __name__ == "__main__":
    main()
