"""Test every point of the grid of "Lab: Viterbi Design Space" against a Python model with Verilator.

    python3 tb/viterbi/run_space.py            # run and compare with data/ch90/bench.json
    python3 tb/viterbi/run_space.py --write    # run and write that record

A point has values of 2, 3, 4 or 5 bits and groups of 32, 48, 64 or 96 ticks, and each point is tested
in three circuits: viterbi_decoder with one tick per clock and viterbi_decoder4 with two, with either
form of its units. A seventeenth case is the code 5/7 with 3 bits, metrics of 6 bits and groups of 6
ticks. The model is that of run_decoder.py, extended to two ticks per clock. It walks back tick by
tick with metrics that are whole numbers without a limit. It shares with the circuits the groups of
ticks counted from the reset, the words owed after a block, and the delay that their headers state.

Each case gets a mixed stream for each number of ticks per clock, with the kinds of blocks, idle clocks
and resets of run_decoder.py. A block for two ticks per clock has an even number of pairs. The points
of the grid then get the first 40 messages that ch90_simulation.c makes at 2 dB, without a gap. There the
bits of that program, of the model and of the three circuits all have to agree. Every register and memory
starts with random contents.

Then one fault at a time is planted in a copy of the sources of viterbi_decoder4, at the point with 4 bits
and groups of 32 ticks, and both forms must report it in the named counter. At last the metrics
lose one bit, for each width of the values at groups of 32 ticks and for the code 5/7, and what happens
is recorded without a verdict. Seed 9000.
The program exits with 0 when the circuits pass, every fault is caught and the record agrees, 1
when one of these fails, and 2 when Verilator or a C compiler is missing.
"""

import argparse
import json
import random
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from run_decoder import HDL, KINDS, LAB, Code, block, pack

BENCH = LAB / "tb" / "viterbi" / "space_bench.sv"
LINK = LAB / "python" / "ch90_simulation.c"
RECORD = LAB / "data" / "ch90" / "bench.json"
FILES = ("branch_metrics.sv", "acs2.sv", "acs4.sv", "path_metrics_block.sv", "path_metrics4_block.sv",
         "decision_bank.sv", "survivor_traceback.sv", "survivor_traceback4.sv", "viterbi_decoder.sv",
         "viterbi_decoder4.sv")
SEED = 9000
WIDTHS, DEPTHS, METRIC = (2, 3, 4, 5), (32, 48, 64, 96), {2: 5, 3: 6, 4: 8, 5: 9}
STEPS = ("85", "45", "24", "14")
LINK_MESSAGES, LINK_DECIBELS = 40, 2
MIXED = 16000

ARRAY, MEMORY, TOP = "path_metrics4_block.sv", "survivor_traceback4.sv", "viterbi_decoder4.sv"
# name, kind, file, text that occurs once, text put in its place, counter that must show it in both forms
FAULTS = [
    ("no clock of a block is forced", "start", ARRAY, "forced <= known;", "forced <= 1'b0;", "bits"),
    ("the first clock of a block is not forced", "start", TOP,
     "known = age != C'(M / 2);", "known = age != C'(M / 2) & age != '0;", "bits"),
    ("a forced unit replaces the metrics and keeps the costs", "start", ARRAY,
     "= forced ? price_0 : held", "= held", "bits"),
    ("the forced path drops a 1 at the first tick", "start", ARRAY,
     "EARLIER_0 = 2 * (LATER_0 % S);", "EARLIER_0 = 2 * (LATER_0 % S) + 1;", "bits"),
    ("the values of the two ticks are exchanged", "order", TOP,
     ".y1a, .y2a, .y1b, .y2b, .ready(real_word)", ".y1a(y1b), .y2a(y2b), .y1b(y1a), .y2b(y2a), .ready(real_word)",
     "bits"),
    ("the trace takes the two dropped bits in the wrong order", "order", MEMORY,
     "M'({trace_now, q[trace_from][trace_now]})",
     "M'({trace_now, q[trace_from][trace_now][0], q[trace_from][trace_now][1]})", "bits"),
    ("the two message bits of a clock are exchanged", "order", MEMORY,
     "{decode_now[M-2], decode_now[M-1]}", "{decode_now[M-1], decode_now[M-2]}", "bits"),
    ("a bank is read in the direction in which it was written", "order", MEMORY,
     "traced_down ? place : LAST - place", "traced_down ? LAST - place : place", "bits"),
    ("the last pairs do not close the block", "end", TOP, "age <= last ? '0 : known", "age <= known", "time"),
    ("last closes a block on a clock without valid", "end", TOP,
     "else if (pad) owed", "else if (last) age <= '0; else if (pad) owed", "time"),
    ("padding stores the last decisions of the array", "end", TOP,
     "word = pad_2 ? '0 : dropped;", "word = dropped;", "bits"),
    ("one word of padding is missing", "end", TOP, "owed <= O'(DELAY);", "owed <= O'(DELAY - 1);", "time"),
    ("a second block does not renew the count of padding", "end", TOP,
     "if (last) owed <=", "if (last & owed == '0) owed <=", "time"),
    ("the traces start in state 1", "end", TOP, ".start('0)", ".start(M'(1))", "bits"),
    ("padding fills the gaps inside a block", "gap", TOP,
     "~valid & age == '0 & owed != '0", "~valid & owed != '0", "time"),
    ("padding comes one clock early and covers the last pairs", "gap", TOP,
     "pad_2  <= pad_1 & ~reset;", "pad_2  <= pad & ~reset;", "time"),
    ("a reset does not close the block", "reset", TOP,
     "if (reset) begin\n      age  <= '0;", "if (reset) begin", "bits"),
    ("a reset leaves the padding running", "reset", TOP, "      owed <= '0;\n", "", "bits"),
    ("the marks come out one word early", "marks", TOP,
     "out_valid = turned_out & mark[1]", "out_valid = turned_out & mark_q[1]", "time"),
    ("padding is marked as pairs", "marks", TOP, ".d({real_word, last_2})", ".d({take, last_2})", "time"),
]


class Model(Code):
    """The model of run_decoder.py with one or two ticks in each clock and each word."""

    def __init__(self, m, generators, top, depth, per):
        super().__init__(m, generators, top, depth)
        self.per, self.delay = per, 4 * depth // per + 1

    def outputs(self, clocks):
        """(out_valid, out_last, bit, ...) after each clock (valid, last, y1, y2, ...) of a run."""
        per, depth, mask = self.per, self.depth, (1 << self.m) - 1
        words, blocks, pairs, newest = [], [], None, None
        for clock, (valid, last, *values) in enumerate(clocks):
            if valid:
                if pairs is None:
                    pairs = []
                    blocks.append([len(words) * per, None, pairs])
                pairs += [tuple(values[2 * i:2 * i + 2]) for i in range(per)]
                words.append((clock, last))
                if last:
                    newest = len(words) - 1
                    blocks[-1][1], pairs = len(words) * per - 1, None
            elif pairs is None and newest is not None and len(words) - 1 < newest + self.delay:
                words.append((clock, 0))
        found = [[0, 0] + [0] * per for _ in clocks]
        for first, end, pairs in blocks:
            decisions, tick, stop = self.words(pairs), first, first + len(pairs)
            while tick < stop:
                limit = min((tick // depth + 1) * depth, stop)
                start = (tick // depth + 2) * depth - 1
                if end is not None and start > end:
                    start = end
                if start >= stop:
                    break
                state = 0
                for t in range(start, tick - 1, -1):
                    word = t // per
                    if t < limit and word + self.delay < len(words):
                        clock = words[word + self.delay][0] + 2
                        if clock < len(clocks):
                            found[clock][:2] = 1, words[word][1]
                            found[clock][2 + t % per] = state >> (self.m - 1)
                    state = (2 * state + decisions[t - first][state]) & mask
                tick = limit
        return found


def runs(code, rng, clocks, longest):
    """Runs of clocks, each after a reset, and the places and messages of the clean blocks."""
    per, top = code.per, code.top

    def idle():
        return (0, rng.getrandbits(1), *[rng.randint(-top, top) for _ in range(2 * per)])

    def grouped(pairs):
        size = len(pairs) // per
        return [(1, int(i == size - 1), *sum(pairs[per * i:per * i + per], ())) for i in range(size)]

    run, shortest = [], code.m // per + 1
    for _ in range(6 * code.depth // per):
        run += grouped(block(code, rng, "levels", shortest * per)[0])
    yield run + [idle() for _ in range(code.delay + 5)], []
    total = len(run)
    while total < clocks:
        run, clean = [idle() for _ in range(rng.choice((0, rng.randrange(1, 2 * code.depth))))], []
        length = rng.randrange(clocks // 20, clocks // 5)
        while len(run) < length:
            size = rng.randrange(shortest, longest if rng.random() < 0.4 else 8 * code.m)
            pairs, message = block(code, rng, rng.choice(KINDS), size * per)
            wait = rng.choice((0, 0, 0.1, 0.5))
            clean.append((sum(row[0] for row in run) * per, message))
            for i, row in enumerate(grouped(pairs)):
                while i and rng.random() < wait:
                    run.append(idle())
                run.append(row)
            if rng.random() < 0.5:
                run += [idle() for _ in range(rng.randrange(1, 2 * code.delay))]
        run = run[:length] if rng.random() < 0.5 else run + [idle() for _ in range(rng.randrange(code.delay))]
        yield run, clean
        total += len(run)


def rows(code, run, outputs, rng, resets):
    q, per = code.top.bit_length() + 1, code.per
    for _ in range(resets):
        yield pack([(1, 1), (rng.getrandbits(2), 2), *[(rng.randint(-code.top, code.top), q)] * (2 * per),
                    (0, 2 + per)])
    for (valid, last, *values), want in zip(run, outputs):
        yield pack([(0, 1), (valid, 1), (last, 1), *[(y, q) for y in values], *[(b, 1) for b in want]])


def vectors(code, rng, link):
    """All vectors for one number of ticks per clock, and what they hold."""
    out, counts = [], {"clocks": 0, "resets": 0, "blocks": 0, "ticks": 0, "link_bits": 0}
    for run, clean in runs(code, rng, MIXED, 300):
        expected = code.outputs(run)
        given = [bit for row in expected if row[0] for bit in row[2:]]
        for place, message in clean:
            if message is not None:
                seen = given[place:place + len(message)]
                if seen != message[:len(seen)]:
                    sys.exit("the model does not return a clean message")
        out += rows(code, run, expected, rng, rng.choice((1, 2)))
        counts["resets"] += 1
        counts["blocks"] += sum(row[0] & row[1] for row in run)
        counts["ticks"] += code.per * sum(row[0] for row in run)
    if link:
        levels, bits = link
        size, per = len(levels) // LINK_MESSAGES, code.per
        run = [(1, int((t + per) % size == 0), *sum(levels[t:t + per], ())) for t in range(0, len(levels), per)]
        run += [(0, 0) + (0, 0) * per] * (code.delay + 2)
        expected = code.outputs(run)
        if [bit for row in expected if row[0] for bit in row[2:]] != bits:
            sys.exit("the model and ch90_simulation.c do not agree")
        out += rows(code, run, expected, rng, 1)
        counts["link_bits"] = len(bits)
    counts["clocks"] = len(out)
    return out, counts


def write_vectors(folder, case, links):
    """The two vector files of a case, in its folder, and their contents."""
    label, m, generators, q, depth = case
    folder.mkdir()
    rng, contents = random.Random(f"{SEED} {label}"), {}
    for name, per in (("one", 1), ("two", 2)):
        code = Model(m, generators, 2 ** (q - 1) - 1, depth, per)
        lines, contents[name] = vectors(code, rng, links.get((q, depth)) if m == 6 else None)
        contents[name]["widest"] = code.widest
        (folder / f"{name}.hex").write_text("\n".join(f"{v:x}" for v in lines) + "\n")
    return contents


def run_bench(sources, folder, case, metric, contents):
    label, m, (g1, g2), q, depth = case
    values = {"M": m, "G1": g1, "G2": g2, "Q": q, "W": metric, "DEPTH": depth, "ONE": contents["one"]["clocks"],
              "TWO": contents["two"]["clocks"]}
    shutil.rmtree(folder / "obj", ignore_errors=True)
    build = subprocess.run(
        ["verilator", "--binary", "--timing", "-Wall", "-Wno-DECLFILENAME", "-Wno-BLKSEQ", "-Wno-UNUSEDSIGNAL",
         "--x-initial", "unique", *[f"-G{k}={v}" for k, v in values.items()], "--top-module", "space_bench",
         "--Mdir", str(folder / "obj"), "-o", "bench", "-j", "2", *map(str, sources), str(BENCH)],
        capture_output=True, text=True, cwd=folder)
    if build.returncode:
        sys.exit(f"Verilator failed at {label}:\n" + build.stderr[:3000])
    done = subprocess.run([str(folder / "obj" / "bench"), "+verilator+rand+reset+2", f"+verilator+seed+{SEED}"],
                          capture_output=True, text=True, cwd=folder)
    if done.returncode:
        sys.exit("the bench stopped:\n" + done.stdout + done.stderr)
    return {key: int(value) for key, value in re.findall(r"(\w+_(?:time|bits)) (\d+)", done.stdout)}


def read_links(folder):
    """For each point the levels and the bits that ch90_simulation.c gives, and its counts."""
    program = folder / "link"
    subprocess.run(["cc", "-O2", "-ffp-contract=off", "-o", str(program), str(LINK), "-lm"], check=True)
    text = subprocess.run([str(program), "dump", str(LINK_MESSAGES), str(LINK_DECIBELS), str(SEED), *STEPS],
                          capture_output=True, text=True, check=True).stdout
    ticks = [tuple(map(int, line.split())) for line in text.splitlines()]
    links, wrong = {}, {}
    for i, q in enumerate(WIDTHS):
        for k, depth in enumerate(DEPTHS):
            bits = [t[6 * i + 2 + k] for t in ticks]
            links[q, depth] = [t[6 * i:6 * i + 2] for t in ticks], bits
            wrong[q, depth] = sum(b != t[-1] for b, t in zip(bits, ticks))
    return links, wrong


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch90/bench.json")
    write = parser.parse_args().write
    for tool in ("verilator", "cc"):
        if shutil.which(tool) is None:
            print(f"{tool} is not installed")
            sys.exit(2)
    cases = [("small", 2, (0o5, 0o7), 3, 6)]
    cases += [(f"q={q} depth={depth}", 6, (0o171, 0o133), q, depth) for q in WIDTHS for depth in DEPTHS]
    sources, good = [HDL / f for f in FILES], True
    record = {"seed": SEED, "points": {}, "faults": [], "one_bit_less": {}}
    with tempfile.TemporaryDirectory() as name, ThreadPoolExecutor(6) as pool:
        top = Path(name)
        links, wrong = read_links(top)

        def test(case):
            folder = top / case[0].replace(" ", "_").replace("=", "")
            contents = write_vectors(folder, case, links)
            return contents, run_bench(sources, folder, case, 6 if case[1] == 2 else METRIC[case[3]], contents)

        for case, (contents, totals) in zip(cases, pool.map(test, cases)):
            clean = len(totals) == 6 and not any(totals.values())
            good = good and clean
            record["points"][case[0]] = {**contents, "link_wrong": wrong.get(case[3:]) if case[1] == 6 else None,
                                         "totals": totals}
            print(f"{case[0]}: clocks {contents['one']['clocks']} and {contents['two']['clocks']}, "
                  + ("no difference" if clean else f"DIFFERENT {totals}"))

        point = next(c for c in cases if c[3:] == (4, 32))

        def plant(number):
            label, kind, file, old, new, where = FAULTS[number]
            folder = top / f"fault{number}"
            folder.mkdir()
            for f in ("one.hex", "two.hex"):
                shutil.copy(top / "q4_depth32" / f, folder / f)
            text = (HDL / file).read_text()
            if text.count(old) != 1:
                sys.exit(f"the text of the fault '{label}' does not occur exactly once")
            for f in FILES:
                (folder / f).write_text(text.replace(old, new) if f == file else (HDL / f).read_text())
            result = run_bench([folder / f for f in FILES], folder, point, METRIC[4], record["points"][point[0]])
            return {"fault": label, "kind": kind, "file": file, "seen_in": where, **result}

        for result in pool.map(plant, range(len(FAULTS))):
            where = result["seen_in"]
            seen = result[f"tree_{where}"] > 0 and result[f"six_{where}"] > 0
            good = good and seen and result["one_time"] == result["one_bits"] == 0
            record["faults"].append(result)
            print(f"fault: {result['fault']}: tree_{where} {result[f'tree_{where}']}, six_{where} "
                  f"{result[f'six_{where}']} {'caught' if seen else 'MISSED'}")

        tight = [(cases[0], 5)] + [(c, METRIC[c[3]] - 1) for c in cases if c[1] == 6 and c[4] == 32]

        def narrow(item):
            case, metric = item
            label = case[0].replace(" ", "_").replace("=", "")
            folder = top / f"narrow_{label}"
            folder.mkdir()
            for f in ("one.hex", "two.hex"):
                shutil.copy(top / label / f, folder / f)
            return run_bench(sources, folder, case, metric, record["points"][case[0]])

        for (case, metric), result in zip(tight, pool.map(narrow, tight)):
            record["one_bit_less"][f"{case[0]} w={metric}"] = result
            print(f"{case[0]} with metrics of {metric} bits: clocks with a wrong bit {result['one_bits']}, "
                  f"{result['tree_bits']}, {result['six_bits']}")
    caught = sum(f[f"tree_{f['seen_in']}"] > 0 and f[f"six_{f['seen_in']}"] > 0 for f in record["faults"])
    print(f"{len(cases)} cases, {3 * len(cases)} circuits, {caught} of {len(FAULTS)} faults caught")
    if write:
        RECORD.parent.mkdir(parents=True, exist_ok=True)
        RECORD.write_text(json.dumps(record, indent=1) + "\n")
        print("wrote data/ch90/bench.json")
    elif not RECORD.exists() or json.loads(RECORD.read_text()) != record:
        print("data/ch90/bench.json DIFFERS")
        good = False
    else:
        print("data/ch90/bench.json agrees")
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()
