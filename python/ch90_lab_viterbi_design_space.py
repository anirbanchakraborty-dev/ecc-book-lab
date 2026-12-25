"""Recompute the numbers of chapter 90 of Error Correction Coding, "Lab: Viterbi Design Space".

    python3 python/ch90_lab_viterbi_design_space.py

Each number is computed again, or read from the record of a run, and compared with the value that
data/ch90/stated.txt gives for the chapter. The program prints every line and exits with 1 if one
differs. The records are steps.txt, rates.txt and short.txt of ch90_simulation.py, bench.json of
tb/viterbi/run_space.py and gates.json of synth/synth_viterbi_space.py, all in data/ch90/.

A design q/T has received values of q bits and groups of T ticks. The area of a design is its gates, plus
4 gates for each flip-flop, plus a price in gates for each memory bit. Inverters are left out of it,
except where a line says otherwise. A loss is the extra Eb/N0 in dB against the decoder with unrounded
values and the whole walk, at a stated bit error rate, on straight lines through the logarithms of
the rates of neighboring points. Every +- is half of a 95 % interval from the scatter between messages.
It needs Python 3.10 or later and its standard library.
"""

import json
import math
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data" / "ch90"
STATED, USED = {}, set()
WRONG = []
WIDTHS, DEPTHS = (2, 3, 4, 5), (32, 48, 64, 96)
DESIGNS = [(q, t) for q in WIDTHS for t in DEPTHS]
FLIP_FLOP, PRICES, GOALS = 4, (0.25, 1), (1e-3, 1e-4)


def show(label, value):
    stated = STATED.get(label, "nothing")
    USED.add(label)
    good = value == stated
    print(f"{label}: {value} (chapter: {stated}) {'ok' if good else 'DIFFERS'}")
    if not good:
        WRONG.append(label)


def head(title):
    print(f"== {title}")


def read_stated():
    for row in (DATA / "stated.txt").read_text().splitlines():
        if row and row[0] != "#":
            label, value = row.rsplit(": ", 1)
            STATED[label] = value


def numbers(name):
    return [[float(x) for x in row.split()] for row in (DATA / name).read_text().splitlines() if row[0] != "#"]


def metric_width(q, weight=10):
    w = 2
    while 2 ** (w - 1) - 1 < weight * (2 ** (q - 1) - 1):
        w += 1
    return w


def least_weights(m, generators):
    """The least weight of a path from state 0 to state 0 whose difference drops yx in its last two ticks."""
    size = 2 ** m
    labels = [sum((w & g).bit_count() % 2 for g in generators) for w in range(2 * size)]
    best = [math.inf] * size            # least weight from state 0 to a state, by a path that left it
    best[size // 2] = labels[size]
    changed = True
    while changed:
        changed = False
        for s in range(1, size):
            for bit in (0, 1):
                contents = bit * size + s
                t = contents // 2
                if t and best[s] + labels[contents] < best[t]:
                    best[t] = best[s] + labels[contents]
                    changed = True
    # state 1 drops its 1 at the next tick, state 2 at the one after it, and state 3 at both
    return best[2] + labels[2] + labels[1], best[1] + labels[1], best[3] + labels[3] + labels[1]


def grid():
    head("The grid")
    for q in WIDTHS:
        top = 2 ** (q - 1) - 1
        w = metric_width(q)
        show(f"{q} bits, largest value, bound, metric width, its limit", f"{top} {10 * top} {w} {2 ** (w - 1) - 1}")
    for t in DEPTHS:
        show(f"groups of {t} ticks, memory bits for one and two ticks per clock, clocks to the message bit",
             f"{3 * t * 64 + 8 * t} {3 * t * 64 + 4 * t} {4 * t + 3} {2 * t + 3}")
    show("171/133, least weights into state 0 for the dropped bits 01, 10, 11",
         "{} {} {}".format(*least_weights(6, (0o171, 0o133))))
    show("5/7, least weights into state 0 for the dropped bits 01, 10, 11",
         "{} {} {}".format(*least_weights(2, (5, 7))))


def sweep():
    """For each width the rows (step in hundredths, wrong bits, sums of products with the eight steps)."""
    out = {q: [] for q in WIDTHS}
    for row in numbers("steps.txt"):
        out[int(row[0])].append((int(row[1]), row[2], row[3:]))
    return out


def best_step(rows):
    return min(range(len(rows)), key=lambda i: rows[i][1])


def more(rows, i, j, n=400000):
    """The extra wrong bits of step i against step j in percent of those of j, with half the interval."""
    extra = rows[i][1] - rows[j][1]
    squares = rows[i][2][i] + rows[j][2][j] - 2 * rows[i][2][j]
    return 100 * extra / rows[j][1], 196 * math.sqrt(squares - extra * extra / n) / rows[j][1]


def steps():
    head("The steps")
    for q, rows in sweep().items():
        b = best_step(rows)
        show(f"{q} bits, best step, wrong bits, largest value times step",
             f"{rows[b][0] / 100:.2f} {rows[b][1]:.0f} {(2 ** (q - 1) - 1) * rows[b][0] / 100:.2f}")
        show(f"{q} bits, more wrong bits in percent at the other steps", " ".join(
            "{:.2f} {:.1f}+-{:.1f}".format(row[0] / 100, *more(rows, i, b)) for i, row in enumerate(rows) if i != b))


def rates(name="rates.txt"):
    out = []
    for row in numbers(name):
        if row[2] == 0:
            out.append({"db": row[0], "words": row[1], "wrong": [], "bits": [], "events": [], "products": []})
        for name, value in zip(("wrong", "bits", "events"), row[3:6]):
            out[-1][name].append(value)
        out[-1]["products"].append(row[6:])
    return out


def number(q, t):
    """The place of a decoder in the record. Depth 0 is the whole walk."""
    return 1 + 5 * WIDTHS.index(q) + (0 if t == 0 else 1 + DEPTHS.index(t))


def rate(point, d):
    """The bit error rate and half of its interval, in units of 1e-5."""
    n, b = point["words"], point["bits"][d]
    return 100 * b / n, 196 * math.sqrt((point["products"][d][d] / n - (b / n) ** 2) / n)


def crossing(points, d, goal):
    """Eb/N0 at the goal and how it moves with the logarithm of each of the two neighboring rates."""
    logs = [math.log(p["bits"][d] / p["words"] / 1000) for p in points]
    want = math.log(goal)
    i = next(i for i in range(len(logs) - 1) if logs[i] >= want > logs[i + 1])
    gap, drop = points[i + 1]["db"] - points[i]["db"], logs[i] - logs[i + 1]
    where = points[i]["db"] + gap * (logs[i] - want) / drop
    return where, {i: gap * (want - logs[i + 1]) / drop ** 2, i + 1: gap * (logs[i] - want) / drop ** 2}


def loss(points, a, b, goal):
    """How much more Eb/N0 decoder b needs than decoder a, and half of the interval, on the same noise."""
    xa, ga = crossing(points, a, goal)
    xb, gb = crossing(points, b, goal)
    variance = 0
    for i in sorted(set(ga) | set(gb)):
        p = points[i]
        n, bits, products = p["words"], p["bits"], p["products"]
        u, v = -ga.get(i, 0) * n / bits[a], gb.get(i, 0) * n / bits[b]

        def together(c, d):
            return products[c][d] / n - bits[c] / n * bits[d] / n
        variance += (u * u * together(a, a) + v * v * together(b, b) + 2 * u * v * together(a, b)) / n
    return xb - xa, 1.96 * math.sqrt(variance)


def curved(points, d, goal):
    """Eb/N0 at the goal on the parabola through the three logarithms nearest to it on the low side."""
    logs = [math.log(p["bits"][d] / p["words"] / 1000) for p in points]
    want = math.log(goal)
    i = next(i for i in range(len(logs) - 1) if logs[i] >= want > logs[i + 1])
    j = min(i, len(logs) - 3)
    c = (logs[j + 2] - 2 * logs[j + 1] + logs[j]) / 2
    b = logs[j + 1] - logs[j] - c
    low, high = 0.0, 2.0
    for _ in range(50):
        middle = (low + high) / 2
        if logs[j] + b * middle + c * middle * middle > want:
            low = middle
        else:
            high = middle
    return points[j]["db"] + 0.5 * low


def losses(points, goal):
    return {k: loss(points, 0, number(*k), goal)[0] for k in DESIGNS}


def simulation(points):
    head("Error rates")
    show("messages at each point", " ".join(f"{p['words']:.0f}" for p in points))
    show("wrong bits with unrounded values", " ".join(f"{p['bits'][0]:.0f}" for p in points))
    show("error events with unrounded values", " ".join(f"{p['events'][0]:.0f}" for p in points))
    for db in (3, 4):
        p = next(p for p in points if p["db"] == db)
        show(f"{db} dB, unrounded, rate in 1e-5", "{:.2f} +- {:.2f}".format(*rate(p, 0)))
        for q in WIDTHS:
            show(f"{db} dB, {q} bits, rates in 1e-5 for groups of 32, 48, 64, 96",
                 " ".join("{:.2f}+-{:.2f}".format(*rate(p, number(q, t))) for t in DEPTHS))
        show(f"{db} dB, fewest wrong bits and error events of a design",
             f"{min(p['bits'][number(*k)] for k in DESIGNS):.0f} {min(p['events'][number(*k)] for k in DESIGNS):.0f}")
    show("groups of 96 against the whole walk, largest change of a rate in percent, by width", " ".join(
        f"{max(100 * abs(p['bits'][number(q, 96)] / p['bits'][number(q, 0)] - 1) for p in points):.2f}"
        for q in WIDTHS))
    head("Losses")
    for goal in GOALS:
        name = "1e-3" if goal == 1e-3 else "1e-4"
        show(f"{name}, unrounded, Eb/N0", f"{crossing(points, 0, goal)[0]:.2f}")
        for q in WIDTHS:
            show(f"{name}, {q} bits, loss with the whole walk and for groups of 32, 48, 64, 96", " ".join(
                "{:.3f}+-{:.3f}".format(*loss(points, 0, number(q, t), goal)) for t in (0, *DEPTHS)))
            show(f"{name}, {q} bits, loss of groups of 32, 48, 64 above the whole walk", " ".join(
                "{:.4f}+-{:.4f}".format(*loss(points, number(q, 0), number(q, t), goal)) for t in DEPTHS[:3]))
        for a, b in (((4, 64), (5, 48)), ((3, 48), (4, 32)), ((4, 64), (5, 64)), ((3, 64), (4, 48))):
            value, half = loss(points, number(*a), number(*b), goal)
            show(f"{name}, loss of {b[0]}/{b[1]} above {a[0]}/{a[1]}", f"{value:.4f} +- {half:.4f}")
        show(f"{name}, loss of 5/48 above 4/64 by a parabola",
             f"{curved(points, number(5, 48), goal) - curved(points, number(4, 64), goal):.4f}")
        apart = max(abs(loss(points, 0, number(*k), goal)[0]
                        - (curved(points, number(*k), goal) - curved(points, 0, goal))) for k in DESIGNS)
        show(f"{name}, largest change of a loss by a parabola", f"{apart:.4f}")


def smaller_steps(points):
    """The designs with the steps 0.75, 0.35, 0.16 and 0.08, on part of the noise of the other record."""
    head("Smaller steps")
    show("smaller steps, messages at each point", " ".join(f"{p['words']:.0f}" for p in points))
    p = next(p for p in points if p["db"] == 4)
    for q in WIDTHS:
        show(f"smaller steps, 4 dB, {q} bits, rates in 1e-5 for groups of 32, 48, 64, 96",
             " ".join("{:.2f}+-{:.2f}".format(*rate(p, number(q, t))) for t in DEPTHS))
    for q in WIDTHS[1:]:
        show(f"smaller steps, 1e-4, {q} bits, loss for groups of 32, 48, 64, 96", " ".join(
            "{:.3f}+-{:.3f}".format(*loss(points, 0, number(q, t), 1e-4)) for t in DEPTHS))


def cost(designs, form, q, t):
    return designs[f"{form} q={q} depth={t}"]


def area(found, price, inverters=0, flip_flop=FLIP_FLOP):
    return (found["two_input"] + flip_flop * found["flip_flops"] + price * found["memory_bits"]
            + inverters * found["not"])


def unbeaten(areas, lost):
    """The designs that no other one beats, from the smallest area to the largest."""
    return [k for k in sorted(DESIGNS, key=lambda k: areas[k])
            if not any(j != k and areas[j] <= areas[k] and lost[j] <= lost[k] for j in DESIGNS)]


def names(keys):
    return " ".join(f"{q}/{t}" for q, t in keys)


def netlists(designs):
    head("Netlists")
    kinds = ("two_input", "not", "flip_flops", "memory_bits", "depth")
    print("(each netlist as gates/inverters/flip-flops/memory bits/levels)")
    for form in ("one", "tree", "six"):
        for q in WIDTHS:
            show(f"{form}, {q} bits, groups of 32, 48, 64, 96",
                 " ".join("/".join(str(cost(designs, form, q, t)[k]) for k in kinds) for t in DEPTHS))
    for name in ("branch_metrics", "path_metrics_block", "survivor_traceback", "path_metrics4_block tree",
                 "path_metrics4_block six", "survivor_traceback4"):
        show(f"part {name}", "/".join(str(designs[f"part {name}"][k]) for k in kinds))
    show("register bits at the memory outputs, one and two ticks per clock",
         f"{cost(designs, 'one', 4, 64)['memory_outputs']} {cost(designs, 'six', 4, 64)['memory_outputs']}")
    base = cost(designs, "one", 4, 64)
    for q, t in ((3, 64), (5, 64), (4, 48), (4, 96), (4, 32)):
        f = cost(designs, "one", q, t)
        show(f"net change from 4/64 to {q}/{t}, gates, flip-flops, memory bits",
             f"{f['two_input'] - base['two_input']} {f['flip_flops'] - base['flip_flops']} "
             f"{f['memory_bits'] - base['memory_bits']}")


def charts(points, designs):
    head("Loss against area")
    for price in PRICES:
        areas = {k: area(cost(designs, "one", *k), price) for k in DESIGNS}
        for q in WIDTHS:
            show(f"price {price:g}, {q} bits, areas for groups of 32, 48, 64, 96",
                 " ".join(f"{areas[q, t]:.0f}" for t in DEPTHS))
        for goal in GOALS:
            name = "1e-3" if goal == 1e-3 else "1e-4"
            show(f"price {price:g}, {name}, unbeaten", names(unbeaten(areas, losses(points, goal))))
    lost = losses(points, 1e-4)
    lists = [unbeaten({k: area(cost(designs, "one", *k), price, inverters, flip_flop) for k in DESIGNS},
                      losses(points, goal))
             for goal in GOALS for price in PRICES for inverters in (0, 1) for flip_flop in (0, 4, 8)]
    show("lists for all prices tried", str(len(lists)))
    show("designs that are in every list", names(k for k in DESIGNS if all(k in found for found in lists)))
    show("designs that are in no list", names(k for k in DESIGNS if not any(k in found for found in lists)))
    a, b = cost(designs, "one", 5, 48), cost(designs, "one", 4, 64)
    even = (area(a, 0) - area(b, 0)) / (b["memory_bits"] - a["memory_bits"])
    show("price of a memory bit at which 5/48 and 4/64 have equal areas", f"{even:.3f}")
    a, b = cost(designs, "one", 4, 32), cost(designs, "one", 3, 48)
    even = (area(a, 0) - area(b, 0)) / (b["memory_bits"] - a["memory_bits"])
    show("price of a memory bit at which 4/32 and 3/48 have equal areas", f"{even:.3f}")
    for price in PRICES:
        row = unbeaten({k: area(cost(designs, "one", *k), price) for k in DESIGNS}, lost)
        parts = []
        for i in range(1, len(row)):
            gain = lost[row[i - 1]] - lost[row[i]]
            paid = area(cost(designs, "one", *row[i]), price) - area(cost(designs, "one", *row[i - 1]), price)
            parts.append(f"{gain:.3f}/{paid:.0f}")
        show(f"price {price:g}, 1e-4, loss saved and area paid at each step", " ".join(parts))


def first_depth(lost, q, target):
    return next((t for t in DEPTHS if lost[q, t] <= target), 0)


def chosen(areas, lost, target):
    """The rule: the narrowest width that can meet the target and the next one, each with its least depth."""
    q = next((q for q in WIDTHS if first_depth(lost, q, target)), 0)
    if not q:
        return None
    pair = [(q, first_depth(lost, q, target))]
    if q < 5:
        pair.append((q + 1, first_depth(lost, q + 1, target)))
    return min(pair, key=lambda k: areas[k]), pair


def rule(points, designs):
    head("The rule")
    for goal in GOALS:
        name, lost = "1e-3" if goal == 1e-3 else "1e-4", losses(points, goal)
        for price in PRICES:
            areas = {k: area(cost(designs, "one", *k), price) for k in DESIGNS}
            tried = right = narrow = 0
            stairs = []
            for thousandths in range(1, 1501):
                target = thousandths / 1000
                found = chosen(areas, lost, target)
                if found is None:
                    continue
                best = min((k for k in DESIGNS if lost[k] <= target), key=lambda k: areas[k])
                tried += 1
                right += found[0] == best
                narrow += found[1][0] == best
                if not stairs or stairs[-1][0] != best:
                    stairs.append((best, thousandths))
            show(f"price {price:g}, {name}, targets, right with both, right with the narrowest width alone",
                 f"{tried} {right} {narrow}")
            show(f"price {price:g}, {name}, cheapest design from each target in dB",
                 " ".join(f"{k[0]}/{k[1]}@{s / 1000:.3f}" for k, s in stairs))


def radix(designs):
    head("Two ticks per clock")
    for q in WIDTHS:
        one, tree, six = (cost(designs, form, q, 64) for form in ("one", "tree", "six"))
        show(f"{q}/64, gates of tree and six against one", f"{tree['two_input'] / one['two_input']:.2f} "
             f"{six['two_input'] / one['two_input']:.2f}")
        for price in PRICES:
            show(f"{q}/64, price {price:g}, area of two copies, tree, six",
                 f"{2 * area(one, price):.0f} {area(tree, price):.0f} {area(six, price):.0f}")
        show(f"{q}/64, ticks per level in thousandths, one, two copies, tree, six",
             f"{1000 / one['depth']:.1f} {2000 / one['depth']:.1f} {2000 / tree['depth']:.1f} "
             f"{2000 / six['depth']:.1f}")
    one, tree, six = (cost(designs, form, 4, 64) for form in ("one", "tree", "six"))
    for name, f in (("tree", tree), ("six", six)):
        even = (area(f, 0) - 2 * area(one, 0)) / (2 * one["memory_bits"] - f["memory_bits"])
        show(f"4/64, price of a memory bit at which two copies equal {name}", f"{even:.3f}")


def bench():
    head("The bench")
    record = json.loads((DATA / "bench.json").read_text())
    points = list(record["points"].values())
    on_grid = points[1:]
    show("cases, circuits, of them on the grid", f"{len(points)} {3 * len(points)} {3 * len(on_grid)}")
    show("clocks with one tick, with two ticks", f"{sum(p['one']['clocks'] for p in points)} "
         f"{sum(p['two']['clocks'] for p in points)}")
    show("clocks with a difference", str(sum(sum(p["totals"].values()) for p in points)))
    show("bits of the simulated link in each circuit, and in all points",
         f"{on_grid[0]['one']['link_bits']} {sum(p['one']['link_bits'] for p in on_grid)}")
    show("wrong bits among them, at all points together", str(sum(p["link_wrong"] for p in on_grid)))
    show("largest difference of two metrics at one unit on the grid, by width",
         " ".join(str(max(p[k]["widest"] for p in on_grid[4 * i:4 * i + 4] for k in ("one", "two")))
                  for i in range(4)))
    seen = sum(f["tree_" + f["seen_in"]] > 0 and f["six_" + f["seen_in"]] > 0 for f in record["faults"])
    show("faults planted, caught in both forms", f"{len(record['faults'])} {seen}")
    for kind in ("start", "order", "end", "gap", "reset", "marks"):
        show(f"faults of the kind {kind}", str(sum(f["kind"] == kind for f in record["faults"])))
    for label, f in record["one_bit_less"].items():
        show(f"{label}, clocks with a wrong bit, one, tree, six", f"{f['one_bits']} {f['tree_bits']} {f['six_bits']}")


def main():
    read_stated()
    points = rates()
    designs = json.loads((DATA / "gates.json").read_text())["designs"]
    grid()
    steps()
    bench()
    simulation(points)
    smaller_steps(rates("short.txt"))
    netlists(designs)
    charts(points, designs)
    rule(points, designs)
    radix(designs)
    for label in STATED:
        if label not in USED:
            print(f"{label}: stated but never computed")
            WRONG.append(label)
    if WRONG:
        print(f"{len(WRONG)} of the chapter 90 numbers differ.")
        sys.exit(1)
    print("All chapter 90 numbers reproduced.")


if __name__ == "__main__":
    main()
