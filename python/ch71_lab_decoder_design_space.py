"""Reproduce the numbers in chapter 71 of Error Correction Coding,
"Lab: Decoder Design Space".

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees.

Latencies, memory sizes, the limits on the number of cells, the model rates and
the comparison of the designs are computed here. Gate counts, flip-flops, paths
and the totals of the simulation and of the proofs are read from the records in
data/ch71/, which synth/sweep_rs.py, tb/rs/run_rs_space.py and
formal/rs/run_formal_rs_space.py write.

Usage: python3 python/ch71_lab_decoder_design_space.py
Needs Python 3.10 or later and the standard library only.
"""

import json
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data" / "ch71"
N, T, M = 255, 8, 8
LEVEL = {0: "none", 2: "one", 15: "all"}


def same(label, computed, stated):
    computed, stated = str(computed), str(stated)
    print(f"  {label:<62} {computed:<24} {stated}")
    if computed != stated:
        print(f"MISMATCH in '{label}': computed {computed}, the chapter states {stated}")
        sys.exit(1)


def section(title):
    print(f"\n{title}")


def join(values):
    return " ".join(str(v) for v in values)


def solver_clocks(p, t=T):
    return 2 * t * -(-(3 * t + 1) // p)


def latency(p, w, t=T):
    return 2 * (N // w) + solver_clocks(p, t) + 3


def fewest_cells(w, t=T):
    """The fewest cells that let words follow without a gap, or 0 if none do."""
    for p in range(1, 3 * t + 2):
        if solver_clocks(p, t) + 3 <= N // w:
            return p
    return 0


def load(name):
    return json.loads((DATA / name).read_text())


def designs():
    """The 56 decoders: the one of chapter 70 with eight numbers of cells, and the new one."""
    out = []
    for r in load("sweep.json")["rows"]:
        if r["group"] in ("unit", "plain"):
            continue
        old = r["group"] == "base"
        w = 1 if old else r["w"]
        name = f"old {r['p']}" if old else f"{w}/{r['p']}/{LEVEL[r['cut']]}"
        d = latency(r["p"], w)
        out.append({"name": name, "w": w, "p": r["p"], "level": "old" if old else LEVEL[r["cut"]],
                    "gates": r["AND"] + r["XOR"], "ff": r["FF"], "path": r["depth"], "d": d,
                    "mem": 3 * N * M if old else d * w * M})
    return out


def unit(name, **key):
    for r in load("sweep.json")["rows"]:
        if r.get("unit") == name and all(r[k] == v for k, v in key.items()):
            return [r["AND"] + r["XOR"], r["FF"], r["depth"]]
    raise KeyError(name)


def faster(a, b, c):
    """The model rate of a minus that of b, up to a positive factor."""
    return a["w"] * (b["path"] + c) - b["w"] * (a["path"] + c)


def wait(a, c):
    return a["d"] * (a["path"] + c)


def beats(a, b, c, axes):
    """a is no worse than b on every axis and better on at least one."""
    gains = []
    for x in axes:
        if x == "rate":
            gains.append(faster(a, b, c))
        elif x == "wait":
            gains.append(wait(b, c) - wait(a, c))
        else:
            gains.append(b[x] - a[x])
    return min(gains) >= 0 and max(gains) > 0


def unbeaten(all_, c, axes):
    return [b["name"] for b in all_ if not any(beats(a, b, c, axes) for a in all_)]


def settled(all_, front, top):
    """True if the front in gates, rate and wait is the same for every overhead from 0 to top.

    Both differences are linear in the overhead, so a sign that holds at both ends holds between.
    """
    ends = (0, top)
    for b in all_:
        if b["name"] in front:
            for a in all_:
                if a is b or a["gates"] > b["gates"]:
                    continue
                quick = all(faster(b, a, c) > 0 for c in ends)
                short = all(wait(b, c) < wait(a, c) for c in ends)
                if not quick and not short:
                    return False
        elif not any(a["gates"] < b["gates"] and all(faster(a, b, c) >= 0 and wait(a, c) <= wait(b, c) for c in ends)
                     for a in all_):
            return False
    return True


FIVE = ["gates", "ff", "mem", "rate", "wait"]
THREE = ["gates", "rate", "wait"]
TWO = ["gates", "rate"]


def main():
    all_ = designs()
    get = {x["name"]: x for x in all_}
    new = [x for x in all_ if x["level"] != "old"]

    section("The value unit with rows of registers")
    for cut, stated in ((0b0000, "774 0 43"), (0b0001, "749 24 36"), (0b0010, "763 24 28"), (0b0100, "768 24 29"),
                        (0b1000, "762 16 41"), (0b0110, "757 48 18"), (0b0101, "765 48 20"), (0b1111, "760 88 11")):
        same(f"gates, flip-flops, path with rows {cut:04b}", join(unit("divider", cut=cut)), stated)
    paths = [unit("divider", cut=k)[2] for k in range(16)]
    ones = [f"{k:b}".count("1") for k in range(16)]
    for k, stated in ((1, "28 41"), (2, "18 30"), (3, "16 23")):
        got = [v for v, o in zip(paths, ones) if o == k]
        same(f"shortest and longest path with {k} row{'s' if k > 1 else ''}", join([min(got), max(got)]), stated)
    same("paths with rows 0111, 1111, 0110 and 1110", join([paths[k] for k in (7, 15, 6, 14)]), "16 11 18 18")
    same("fewest and most gates over the 16 units",
         join([f([unit("divider", cut=k)[0] for k in range(16)]) for f in (min, max)]), "749 774")

    section("The solver, the syndrome unit and the search unit")
    for p, a, b in ((2, "1320 450 14", "1334 460 10"), (5, "2131 433 13", "2147 443 10"),
                    (13, "4300 448 13", "4315 458 12")):
        same(f"solver with {p} cells, as in chapter 70", join(unit("solver", p=p, fast=0)), a)
        same(f"solver with {p} cells, early decision", join(unit("solver", p=p, fast=1)), b)
    same("solver with 25 cells", join(unit("solver", p=25, fast=0)), "6690 414 12")
    for w, a, b in ((1, "612 128 6", "1671 275 12"), (3, "923 128 6", "3757 485 13"), (5, "1400 128 7", "5785 695 15")):
        same(f"syndrome unit, {w} symbols a clock", join(unit("syndrome", w=w)), a)
        same(f"search unit with all rows, {w} symbols a clock", join(unit("search", w=w, cut=15)), b)
    same("search gates for 5 symbols over those for 1",
         f"{unit('search', w=5, cut=15)[0] / unit('search', w=1, cut=15)[0]:.2f}", "3.46")
    same("syndrome gates for 5 symbols over those for 1",
         f"{unit('syndrome', w=5)[0] / unit('syndrome', w=1)[0]:.2f}", "2.29")

    section("Clocks, memory and the limit on the cells")
    for w, rows, cells, clocks in ((1, 255, 2, 208), (3, 85, 5, 80), (5, 51, 9, 48)):
        p = fewest_cells(w)
        same(f"rows of a word, fewest cells, solver clocks, W = {w}", join([N // w, p, solver_clocks(p)]),
             join([rows, cells, clocks]))
    same("fewest cells for W = 15 (0 means none)", fewest_cells(15), 0)
    same("solver clocks with one cell, and with all 25", join([solver_clocks(1), solver_clocks(25)]), "400 16")
    same("solver clocks with 8 and with 9 cells", join([solver_clocks(8), solver_clocks(9)]), "64 48")
    for w, p, stated in ((1, 2, "721 5768"), (1, 5, "593 4744"), (1, 25, "529 4232"), (3, 5, "253 6072"),
                         (3, 7, "237 5688"), (3, 13, "205 4920"), (3, 25, "189 4536"), (5, 9, "153 6120"),
                         (5, 13, "137 5480"), (5, 25, "121 4840")):
        d = latency(p, w)
        same(f"latency in clocks and memory in bits, W = {w}, P = {p}", join([d, d * w * M]), stated)
    same("memory of chapter 70 in bits", 3 * N * M, 6120)

    section("Simulation and proof")
    b = load("bench.json")
    runs = b["small"] + b["space"]
    same("decoder runs, all passed", join([len(runs), all(r["passed"] for r in runs)]), "114 True")
    same("words sent", f"{sum(r['words'] for r in runs):,}", "179,208")
    same("runs of RS(255,239) and words in them", join([len(b["space"]), sum(r["words"] for r in b["space"])]), "96 34728")
    same("different RS(255,239) decoders in the runs",
         len({(r["p"], r["w"], r["cut"], r["fast"]) for r in b["space"]}), 48)
    same("words for each RS(255,239) decoder", join(sorted({r["words"] for r in b["space"] if r["run"] == "random"})), "680")
    more = b["base"] + b["plain"]
    same("runs and words of the eleven other decoders",
         join([len(more), sum(r["words"] for r in more), all(r["passed"] for r in more)]), "22 7960 True")
    same("measured latency equals 2N/W + O + 3 in every run",
         all(r["latency"] == latency(r["p"], r["w"]) for r in b["space"]), True)
    same("quotients compared for each of the 16 value units", join(sorted({r["compared"] for r in b["divider"]})), 65536)
    same("wrong quotients", sum(r["wrong"] for r in b["divider"]), 0)
    same("planted faults, and those that a run caught",
         join([len(b["faults"]), sum(1 for f in b["faults"] if f["failed"])]), "10 10")
    same("runs that a ring one row shorter fails", sum(len(f["failed"]) for f in b["harmless"]), 0)
    f = load("formal.json")
    tasks = next(v for v in f.values() if isinstance(v, list))
    same("proofs that passed, and faults that they refused",
         join([sum(1 for r in tasks if not r["fault"] and r["verdict"] == "PASS"),
               sum(1 for r in tasks if r["fault"] and r["verdict"] == "FAIL")]), "9 2")

    section("Whole decoders: gates, flip-flops, path")
    for name, stated in (("old 2", "5639 1082 51"), ("old 5", "6454 1065 51"), ("old 25", "11010 1046 50"),
                         ("1/2/none", "5503 1087 52"), ("1/2/one", "5513 1116 33"), ("1/2/all", "5528 1205 18"),
                         ("1/5/all", "6349 1188 18"), ("1/25/all", "10865 1159 18"),
                         ("3/5/none", "11061 1130 58"), ("3/5/one", "10988 1215 35"), ("3/5/all", "10984 1456 19"),
                         ("3/13/all", "13124 1471 19"), ("3/25/all", "15541 1427 19"),
                         ("5/9/none", "17675 1211 61"), ("5/9/one", "17761 1352 39"), ("5/9/all", "17431 1745 26"),
                         ("5/13/all", "18811 1729 26"), ("5/25/all", "21085 1682 27")):
        x = get[name]
        same(f"decoder {name}", join([x["gates"], x["ff"], x["path"]]), stated)
    plain = [r for r in load("sweep.json")["rows"] if r["group"] == "plain"]
    same("all rows but the solver of chapter 70: gates and paths, W = 1, 3, 5",
         join(f"{r['AND'] + r['XOR']}/{r['depth']}" for r in plain), "5518/18 10914/19 17784/25")
    for w, stated in ((1, "52 53 33 35 18 18"),(3, "55 58 34 36 19 19"), (5, "60 64 36 39 26 27")):
        got = []
        for level in LEVEL.values():
            v = [x["path"] for x in new if x["w"] == w and x["level"] == level]
            got += [min(v), max(v)]
        same(f"shortest and longest path for no, one, all rows, W = {w}", join(got), stated)

    section("Rate and wait in the gate model")
    for c, rate, stay in ((0, "19.6 55.6 157.9 192.3", "36771 12978 4807 3978"),
                          (5, "17.9 43.5 125.0 161.3", "40376 16583 6072 4743"),
                          (20, "14.1 26.3 76.9 108.7", "51191 27398 9867 7038")):
        four = [get[k] for k in ("old 2", "1/2/all", "3/5/all", "5/9/all")]
        same(f"symbols per 1,000 gate times, overhead {c}",
             join(f"{1000 * x['w'] / (x['path'] + c):.1f}" for x in four), rate)
        same(f"wait in gate times, overhead {c}", join(wait(x, c) for x in four), stay)
    a, z = get["1/2/all"], get["old 2"]
    same("rate of 1/2/all over that of chapter 70, overhead 5", f"{(z['path'] + 5) / (a['path'] + 5):.2f}", "2.43")
    same("gates saved, flip-flops added, memory bits saved",
         join([z["gates"] - a["gates"], a["ff"] - z["ff"], z["mem"] - a["mem"]]), "111 123 352")

    section("Which designs are beaten")
    same("designs compared", len(all_), 56)
    for c, stated in ((0, 52), (5, 55), (20, 55)):
        same(f"unbeaten on five axes, overhead {c}", len(unbeaten(all_, c, FIVE)), stated)
    same("beaten on five axes at overhead 5",
         join(x["name"] for x in all_ if x["name"] not in unbeaten(all_, 5, FIVE)), "old 7")
    for c in (0, 5, 20):
        front = unbeaten(all_, c, THREE)
        rows = [n for n in front if n.endswith("all")]
        same(f"unbeaten on gates, rate, wait, overhead {c}: all, with all rows", join([len(front), len(rows)]), "18 16")
        same(f"unbeaten on gates and rate, overhead {c}", join(unbeaten(all_, c, TWO)),
             "1/2/none 1/2/one 1/2/all 3/5/all 5/9/all")
    same("the 18 are the same for every overhead from 0 to 50", settled(all_, unbeaten(all_, 5, THREE), 50), True)
    same("all 16 decoders with all rows are among the 18",
         sum(1 for x in new if x["level"] == "all"), 16)

    section("The three choices, overhead 5")

    def cheapest(ok):
        x = min((x for x in all_ if ok(x)), key=lambda x: x["gates"])
        return join([x["name"], x["gates"]])

    same("a symbol in at most 60 gate times, fewest gates",
         cheapest(lambda x: x["path"] + 5 <= 60 * x["w"]), "1/2/none 5503")
    same("a symbol in at most 10 gate times, fewest gates",
         cheapest(lambda x: x["path"] + 5 <= 10 * x["w"]), "3/5/all 10984")
    same("the same request at overhead 20", cheapest(lambda x: x["path"] + 20 <= 10 * x["w"]), "5/9/all 17431")
    same("wait at most 5,000 gate times, fewest gates", cheapest(lambda x: wait(x, 5) <= 5000), "3/13/all 13124")
    same("wait at most 4,000 gate times, fewest gates", cheapest(lambda x: wait(x, 5) <= 4000), "5/25/all 21085")
    same("the waits of these two", join([wait(get["3/13/all"], 5), wait(get["5/25/all"], 5)]), "4920 3872")
    for name, stated in (("old 2", "6 33834"), ("1/2/all", "3 16584")):
        x = get[name]
        copies = -(-(x["path"] + 5) // 10)
        same(f"copies of {name} for a symbol in 10 gate times, gates", join([copies, copies * x["gates"]]), stated)
    same("memory of three copies of 1/2/all, and of 3/5/all", join([3 * a["mem"], get["3/5/all"]["mem"]]), "17304 6072")

    section("Two cells or five")
    y = get["1/5/all"]
    diff = [y["gates"] - a["gates"], a["ff"] - y["ff"], a["mem"] - y["mem"]]
    same("gates added, flip-flops saved, bits saved", join(diff), "821 17 1024")
    for phi, stated in ((4, "0.74"), (6, "0.70"), (8, "0.67")):
        same(f"price of a bit in gates at which they tie, flip-flop {phi}", f"{(diff[0] - phi * diff[1]) / diff[2]:.2f}", stated)
    same("gates that chapter 70 adds from two cells to five", get["old 5"]["gates"] - z["gates"], 815)

    section("Worked examples and exercises")
    same("rates of 5/9/none and 3/5/one tie at overhead",
         next(c for c in range(100) if faster(get["5/9/none"], get["3/5/one"], c) == 0), 4)
    for c, stated in ((0, "82.0 85.7"), (20, "61.7 54.5")):
        same(f"their rates at overhead {c}",
             join(f"{1000 * get[k]['w'] / (get[k]['path'] + c):.1f}" for k in ("5/9/none", "3/5/one")), stated)
    same("t = 16: fewest cells for W = 1, 3, 5", join(fewest_cells(w, 16) for w in (1, 3, 5)), "7 25 49")
    same("t = 16: solver clocks for these", join(solver_clocks(p, 16) for p in (7, 25, 49)), "224 64 32")
    same("t = 16, W = 3, P = 25: latency, memory bits",
         join([latency(25, 3, 16), latency(25, 3, 16) * 24]), "237 5688")
    same("solver clocks with 4 and with 5 cells", join([solver_clocks(4), solver_clocks(5)]), "112 80")

    print("\nAll chapter 71 numbers reproduced.")


if __name__ == "__main__":
    main()
