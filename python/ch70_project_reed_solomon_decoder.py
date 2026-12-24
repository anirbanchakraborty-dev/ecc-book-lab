"""Reproduce the numbers in chapter 70 of Error Correction Coding,
"Project: A Reed-Solomon Decoder".

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees.

The two-error word is worked out here from the equations and compared, clock by
clock, with the registers that the simulation of hdl/rs printed. The latencies,
the gate counts by formula, the number of words that can be corrected and the
words of the examples are computed here too. The counts that come from
Verilator, SymbiYosys and Yosys are read from the records in data/ch70/, which
the runners in tb/rs, formal/rs and synth write.

Usage: python3 python/ch70_project_reed_solomon_decoder.py
Needs Python 3.10 or later and the standard library only.
"""

import json
import sys
from math import comb
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data" / "ch70"


def same(label, computed, stated):
    computed, stated = str(computed), str(stated)
    print(f"  {label:<62} {computed:<20} {stated}")
    if computed != stated:
        print(f"MISMATCH in '{label}': computed {computed}, the chapter states {stated}")
        sys.exit(1)


def section(title):
    print(f"\n{title}")


class Field:
    def __init__(self, m, poly):
        self.m, self.q1 = m, 2 ** m - 1
        self.exp, self.log, v = [], [0] * 2 ** m, 1
        for i in range(self.q1):
            self.exp.append(v)
            self.log[v] = i
            v *= 2
            if v > self.q1:
                v ^= poly

    def a(self, e):
        return self.exp[e % self.q1]

    def mul(self, x, y):
        return self.a(self.log[x] + self.log[y]) if x and y else 0

    def inv(self, x):
        return self.a(-self.log[x])


def digits(v):
    """Symbols in the order of the trace, cell 0 last, as hex digits."""
    return "".join(f"{x:x}" for x in reversed(v))


def syndromes(f, word, b, t):
    """Registers after each symbol, highest position first."""
    s, seen = [0] * (2 * t), []
    for u in reversed(word):
        s = [f.mul(x, f.a(b + i)) ^ u for i, x in enumerate(s)]
        seen.append(s)
    return seen


def solve(f, s, t):
    """(delta, theta, gamma, k) at the start and after each of the 2t rounds."""
    d = s + [0] * t + [1]
    th, g, k, seen = list(d), 1, 0, []
    seen.append((d, th, g, k))
    for _ in range(2 * t):
        up = d[1:] + [0]
        new = [f.mul(g, x) ^ f.mul(d[0], y) for x, y in zip(up, th)]
        if d[0] and k >= 0:
            th, g, k = up, d[0], -k - 1
        else:
            k += 1
        d = new
        seen.append((d, th, g, k))
    return seen


def search(f, d, k, n, t, b):
    """(position, sum of the locator, value) for n-1 down to 0, and the verdict."""
    loc, high, rows = d[t:2 * t + 1], d[:t], []
    for i in range(n - 1, -1, -1):
        x = f.a(-i)
        terms = [f.mul(c, f.a(-i * j)) for j, c in enumerate(loc)]
        total = odd = up = 0
        for j, v in enumerate(terms):
            total ^= v
            odd ^= v if j % 2 else 0
        for j, c in enumerate(high):
            up ^= f.mul(c, f.a(-i * (j + b + 2 * t)))
        value = f.mul(up, f.inv(odd)) if odd else 0
        rows.append((i, total, value, x))
    length = t - k // 2
    degree = max((j for j, c in enumerate(loc) if c), default=-1)
    zeros = sum(1 for r in rows if r[1] == 0)
    return rows, length, degree, zeros


def groups(t, p):
    return (3 * t + p) // p


def xors(f, e):
    """XOR gates of a multiplier by alpha^e."""
    return sum(bin(f.a(e + j)).count("1") for j in range(f.m)) - f.m


def main():
    small, big = Field(4, 0x13), Field(8, 0x11D)
    bench = json.loads((DATA / "rs_bench.json").read_text())
    proof = json.loads((DATA / "rs_formal.json").read_text())
    synth = json.loads((DATA / "rs_synth.json").read_text())
    n, t, b = 15, 2, 1

    section("The two-error word, computed here and printed by the simulation")
    word = [0] * n
    word[3], word[10] = small.a(5), small.a(9)
    steps = syndromes(small, word, b, t)
    runs = solve(small, steps[-1], t)
    rows, length, degree, zeros = search(small, runs[-1][0], runs[-1][3], n, t, b)
    trace = [x.split() for x in bench["trace"]]
    same("clocks compared for the syndrome registers", n, 15)
    for c in range(n):
        if trace[c + 1][5] != digits(steps[c]):
            same(f"syndromes after clock {c}", trace[c + 1][5], digits(steps[c]))
    same("syndromes after position 10", " ".join(map(str, steps[4])), "10 10 10 10")
    same("syndromes S_1 to S_4 as exponents", " ".join(str(small.log[x]) for x in steps[-1]), "5 10 4 10")
    same("clock in which the four syndromes stand", next(
        c for c in range(37) if trace[c][5] == digits(steps[-1])), 15)
    for r, (d, th, g, k) in enumerate(runs):
        got = trace[16 + r]
        same(f"solver registers in clock {16 + r}", f"{got[8]} {got[9]} {got[11]} {got[13]}",
             f"{digits(d)} {digits(th)} {g:x} {k}")
    same("exponents of the locator times a constant",
         " ".join(str(small.log[x]) for x in runs[-1][0][2:5]), "1 13 14")
    same("exponents of the high part", " ".join(str(small.log[x]) for x in runs[-1][0][:2]), "13 9")
    same("length L, degree and number of zeros", f"{length} {degree} {zeros}", "2 2 2")
    for i, total, value, _ in rows:
        got = trace[36 - i]
        if (got[23], got[24] == "1") != (str(i), total == 0) or (total == 0 and int(got[25], 16) != value):
            same(f"search at position {i}", " ".join(got[23:26]), f"{i} {int(total == 0)} {value:x}")
    found = [(36 - i, i, small.log[v]) for i, total, v, _ in rows if total == 0]
    same("clock, position and exponent of the first correction", " ".join(map(str, found[0])), "26 10 9")
    same("clock, position and exponent of the second correction", " ".join(map(str, found[1])), "33 3 5")
    leaving = [c for c in range(len(trace)) if trace[c][27] == "1"]
    same("first and last clock at the output", f"{leaving[0]} {leaving[-1]}", "37 51")
    same("symbols other than 0 at the output", sum(trace[c][28] != "0" for c in leaving), 0)

    section("Clocks from the first symbol in to the first symbol out")
    stated = {"small7": (4, 37), "small3": (12, 45), "short10": (4, 27), "cd32": (4, 71), "byte255": (208, 721)}
    params = {"small7": (15, 2, 7), "small3": (15, 2, 3), "short10": (10, 2, 7),
              "cd32": (32, 2, 7), "byte255": (255, 8, 2)}
    for name, (nn, tt, p) in params.items():
        o = 2 * tt * groups(tt, p)
        same(f"{name}: solver clocks and 2n + O + 3", f"{o} {2 * nn + o + 3}", " ".join(map(str, stated[name])))
        measured = {r["latency"] for r in bench["runs"] if r["decoder"] == name and r["run"] != "random"}
        same(f"{name}: latency measured by the bench", " ".join(map(str, sorted(measured))), stated[name][1])
    same("memory of the small decoder, symbols and bits", f"{3 * 15} {3 * 15 * 4}", "45 180")
    same("memory of the byte decoder, symbols and bits", f"{3 * 255} {3 * 255 * 8}", "765 6120")
    for name, tt, nn, low in (("RS(15,11)", 2, 15, 3), ("RS(255,239)", 8, 255, 2)):
        first = next(p for p in range(1, 3 * tt + 2) if 2 * tt * groups(tt, p) + 3 <= nn)
        same(f"{name}: least number of cells that keeps up", first, low)
    same("RS(15,11) with 2 cells: O + 3", 4 * groups(2, 2) + 3, 19)
    same("RS(255,239) with 1 cell: O + 3", 16 * groups(8, 1) + 3, 403)

    section("Words in the simulation")
    by = {(r["decoder"], r["run"]): r for r in bench["runs"]}
    same("patterns of up to 2 errors, n = 15",
         sum(comb(15, w) * 15 ** w for w in range(3)), 23851)
    same("patterns of up to 2 errors, n = 10",
         sum(comb(10, w) * 15 ** w for w in range(3)), 10276)
    same("syndrome sets of the small code", 16 ** 4, 65536)
    for key, stated_ in ((("small7", "patterns"), "23851 23851"), (("small3", "patterns"), "23851 23851"),
                         (("small7", "syndromes"), "65536 23851"), (("small3", "syndromes"), "65536 23851"),
                         (("short10", "syndromes"), "65536 10276"), (("small7", "random"), "7800 6195"),
                         (("small3", "random"), "7800 6195"), (("short10", "random"), "7800 5676"),
                         (("cd32", "random"), "7800 5410"), (("byte255", "random"), "2500 1500"),
                         (("small7", "framing"), "886 886"), (("small3", "framing"), "875 875"),
                         (("short10", "framing"), "882 882"), (("cd32", "framing"), "901 901"),
                         (("byte255", "framing"), "109 109")):
        r = by[key]
        same(f"{key[0]} {key[1]}: words out and words corrected", f"{r['words']} {r['corrected']}", stated_)
    same("runs", len(bench["runs"]), 15)
    same("words out in all runs", sum(r["words"] for r in bench["runs"]), 281663)
    same("symbols out in all runs", sum(r["symbols"] for r in bench["runs"]), 4619040)
    same("wrong outputs in all runs",
         sum(r[k] for r in bench["runs"] for k in ("frame", "mark", "verdict", "data")), 0)
    each = {k: by["byte255", "random"]["kinds"][k] for k in
            ("weight 0, no pause", "weight 16, with pauses", "burst beyond t, no pause")}
    same("byte255: words of a weight, and of one kind of burst", " ".join(map(str, each.values())), "50 50 100")
    each = by["small7", "random"]["kinds"]
    same("small7: words of a weight, and of one kind of burst",
         f"{each['weight 0, no pause']} {each['burst beyond t, no pause']}", "300 600")
    same("small7: words refused by the random run", 7800 - 6195, 1605)

    section("Planted faults")
    for fault, stated_ in zip(bench["faults"], (
            "patterns syndromes small3 short10 framing", "patterns syndromes small3 short10 framing",
            "small3", "short10", "alone patterns syndromes small3 short10 framing", "none",
            "syndromes short10", "patterns syndromes small3 short10 framing", "framing")):
        same(fault["name"], " ".join(fault["caught"]) or "none", stated_)

    section("Proofs")
    for task, verdict in zip(proof["tasks"], ("PASS", "PASS", "PASS", "PASS", "FAIL", "FAIL", "FAIL", "PASS")):
        same(f"{task['task']}, {task['engine']}", task["verdict"], verdict)

    section("Gates")
    rows = {(r["code"], r["unit"]): r for r in synth["rows"]}
    s, l = "RS(15,11)", "RS(255,239)"
    for key, stated_ in {
            (s, "multiplier"): "16 15 0 4", (s, "inverter"): "20 3 0 5", (s, "syndrome"): "16 26 16 4",
            (s, "solver, 7 cells"): "304 178 66 7", (s, "solver, 3 cells"): "271 94 92 8",
            (s, "search"): "129 50 47 7", (s, "decoder, 7 cells"): "765 301 198 13",
            (l, "multiplier"): "64 77 0 7", (l, "inverter"): "280 349 0 40", (l, "syndrome"): "272 345 128 6",
            (l, "solver, 2 cells"): "1029 291 450 14", (l, "solver, 25 cells"): "3760 2930 414 12",
            (l, "search"): "917 767 185 47", (l, "decoder, 2 cells"): "4136 1503 1082 51"}.items():
        r = rows[key]
        same(f"{key[0]} {key[1]}: AND, XOR, flip-flops, path",
             f"{r['AND']} {r['XOR']} {r['FF']} {r['depth']}", stated_)
    for f, name, tt, bb, stated_ in ((small, s, 2, 1, "27 25"), (big, l, 8, 0, "386 396")):
        synd = sum(xors(f, bb + i) + f.m for i in range(2 * tt))
        chien = (sum(xors(f, j) for j in range(tt + 1)) + tt * f.m
                 + sum(xors(f, j + bb + 2 * tt) for j in range(tt)) + (tt - 1) * f.m)
        same(f"{name}: XOR gates of syndromes and search by formula", f"{synd} {chien}", stated_)
    same("2 cells of 8 bits by formula, AND and XOR", f"{4 * 64} {4 * 77 + 2 * 8}", "256 324")
    same("25 cells of 8 bits by formula, AND and XOR", f"{50 * 64} {50 * 77 + 25 * 8}", "3200 4050")
    same("7 cells of 4 bits by formula, AND and XOR", f"{14 * 16} {14 * 15 + 7 * 4}", "224 238")
    same("3 cells of 4 bits by formula, AND and XOR", f"{6 * 16} {6 * 15 + 3 * 4}", "96 102")
    r2, r25, whole = rows[l, "solver, 2 cells"], rows[l, "solver, 25 cells"], rows[l, "decoder, 2 cells"]
    same("gates of the solver with 2 and with 25 cells", f"{r2['AND'] + r2['XOR']} {r25['AND'] + r25['XOR']}", "1320 6690")
    same("the first as a percentage of the second",
         f"{100 * (r2['AND'] + r2['XOR']) / (r25['AND'] + r25['XOR']):.1f}", "19.7")
    same("gates of the byte decoder", whole["AND"] + whole["XOR"], 5639)
    same("registers of two rows of 26 bytes", 2 * 26 * 8, 416)
    same("lists of corrections of the byte decoder, bits", 2 * 8 * 16, 256)
    same("path of the inverter and the multiplier after it", 40 + 7, 47)

    section("Worked examples")
    word = [0] * n
    word[0], word[1], word[2] = 1, small.a(2), small.a(1)
    s3 = syndromes(small, word, b, t)[-1]
    end = solve(small, s3, t)[-1]
    _, length, degree, zeros = search(small, end[0], end[3], n, t, b)
    same("errors 1, a^2, a at 0, 1, 2: length, degree, zeros", f"{length} {degree} {zeros}", "2 1 1")
    gen = [1]
    for i in range(1, 5):
        gen = [x ^ small.mul(small.a(i), y) for x, y in zip([0] + gen, gen + [0])]
    same("exponents of the generator, x^4 first", " ".join(str(small.log[x]) for x in reversed(gen)), "0 13 6 3 10")
    word = [0, 0] + gen[2:] + [0] * 10
    end = solve(small, syndromes(small, word, b, t)[-1], t)[-1]
    rows3, length, degree, zeros = search(small, end[0], end[3], n, t, b)
    same("errors a^6, a^13, 1 at 2, 3, 4: length, degree, zeros", f"{length} {degree} {zeros}", "2 2 2")
    same("positions and exponents that the decoder adds",
         " ".join(f"{i}:{small.log[v]}" for i, total, v, _ in rows3 if total == 0), "1:3 0:10")
    same("share of syndrome sets accepted, small code, percent", f"{100 * 23851 / 65536:.1f}", "36.4")
    count = sum(comb(255, w) * 255 ** w for w in range(9))
    same("one accepted syndrome set in how many, RS(255,239)", round(256 ** 16 / count), 47954)
    same("clocks for 1000 words of 255 without a pause", 999 * 255 + 721 + 255, 255721)
    same("bits a second at 100 million clocks, in millions", round(100 * 8 * 239 / 255), 750)
    print("\nAll chapter 70 numbers reproduced.")


if __name__ == "__main__":
    main()
