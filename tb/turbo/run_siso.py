"""Drive the SISO unit of hdl/turbo/ clock by clock and compare it with the model in siso_model.py.

The program makes three streams of input clocks, computes with the model what the unit must show on
every clock, writes both to files, compiles siso_bench.sv with Verilator and runs it.

  small  a unit with windows of 4 places, values v of 4 bits and q of 3 bits and metrics of 7 bits
  large  the unit of the chapter, with windows of 32 places and metrics of 11 bits
  link   the unit of the chapter on every half iteration that ch99_simulation.c makes on eight
         blocks of 40 and eight blocks of 1024 message bits

Runs of the first two streams follow a reset each. They mix blocks of all lengths from one place up,
with gaps and without, some cut by the next reset, with values that an encoder and a noisy channel
make, with random values, with equal values and with values that favor one path as far as the ranges
permit. The link stream also checks the C program: from the levels that it prints, the model must
make the same extrinsic values and decisions.

Afterwards the runner puts each mistake of FAULTS into a copy of the sources and runs the streams
again. A mistake is caught when a counter of the bench rises. Two are known to change nothing at the
pins, and the record shows them as missed.

The record is data/ch99/bench.json. Without options the program compares its result with the record,
and with --write it replaces the record. It needs Verilator 5 and a C compiler. It exits 0 when all
agrees, 1 when something differs and 2 when a tool is missing.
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

from siso_model import BRANCHES, Clocks, bounds, encode, needed_start, step, turbo

LAB = Path(__file__).resolve().parent.parent.parent
HDL = LAB / "hdl" / "turbo"
BENCH = LAB / "tb" / "turbo" / "siso_bench.sv"
LINK = LAB / "python" / "ch99_simulation.c"
RECORD = LAB / "data" / "ch99" / "bench.json"
FILES = ("two_port_bank.sv", "metric_step.sv", "extrinsic_value.sv", "siso_unit.sv")
SEED = 9900
ROUNDS = 8

UNIT, STEP, VALUE, TEST = "siso_unit.sv", "metric_step.sv", "extrinsic_value.sv", "siso_bench.sv"
# name, kind, file, text that occurs once, text put in its place
FAULTS = [
    ("the forward metrics start at 0 in every state", "start", UNIT, "open ? alpha_q : KNOWN", "open ? alpha_q : '0"),
    ("the last window starts like the others", "start", UNIT, "last_1 ? KNOWN : ", ""),
    ("a fresh block takes the kept metrics", "start", UNIT, "fresh_1 ? '0 : ", ""),
    ("fresh is read on every place", "start", UNIT, "open ? fresh_q : fresh", "fresh"),
    ("the kept metrics are read while they are written", "start", UNIT, "same_1 ? beta_q : ", ""),
    ("both halves store their metrics in one place", "start", UNIT,
     "{now.number[K-2:0] - 1'b1, now.half}", "{now.number[K-2:0] - 1'b1, 1'b0}"),
    ("the metrics are stored one window too late", "start", UNIT, "now.number[K-2:0] - 1'b1", "now.number[K-2:0]"),
    ("the first window stores its metrics too", "start", UNIT, " & now.number != '0", ""),
    ("the bank is written in one direction only", "window", UNIT, "flip ^ ends", "flip"),
    ("the bank is read in one direction only", "window", UNIT, "count ^ {I{now.flip}}", "count"),
    ("ready stays high", "window", UNIT, "assign ready = ~waiting", "assign ready = 1'b1"),
    ("places are taken without ready", "window", UNIT, "accept = valid & ready", "accept = valid"),
    ("a waiting window is read with the next window's count", "window", UNIT, "waiting ? held.top : made.top", "made.top"),
    ("a waiting window is lost", "window", UNIT, "(ends | waiting) & ~load", "1'b0"),
    ("last does not end a window", "window", UNIT, "(last | place == I'(WINDOW - 1))", "(place == I'(WINDOW - 1))"),
    ("out_last marks the first value of the last window", "marks", UNIT, "last_1 & end_1", "last_1 & first_1"),
    ("the tags leave one clock early", "marks", UNIT, "{out_tag, tag_q}     <= {tag_q, tag_1}",
     "{tag_q[2], out_tag, tag_q[1:0]} <= {tag_q, tag_1}"),
    ("the decision uses the value of the next place", "marks", VALUE, "(W + 1)'(v_3)", "(W + 1)'(v_2)"),
    ("halves are rounded upward", "arithmetic", VALUE, "(W + 2)'(1) :", "(W + 2)'(2) :"),
    ("the lower limit is the lowest number of V bits", "arithmetic", VALUE, "< -TOP ? V'(-TOP)", "< -TOP ? V'(-TOP - 1)"),
    ("a sum of 0 is decided as 1", "arithmetic", VALUE, "bit_out <= total[W]", "bit_out <= total <= 0"),
    ("of two equal paths the other one is taken", "arithmetic", STEP, "path[s][0] - path[s][1]", "path[s][0] - path[s][1] - 1'b1"),
    ("the metrics have 10 bits", "arithmetic", TEST, "WIDTH = 11", "WIDTH = 10"),
    ("the start value is 1 too small", "start", TEST, "FIRST = 344", "FIRST = 343"),
    ("a reset does not close the block", "reset", UNIT, "      open   <= 1'b0;\n", ""),
    ("a reset leaves a waiting window", "reset", UNIT, "      waiting <= 1'b0;\n", ""),
    ("a reset does not empty the pipeline", "reset", UNIT, "busy & ~reset", "busy"),
]
HARMLESS = {"the first window stores its metrics too", "of two equal paths the other one is taken"}


class Unit:
    def __init__(self, v, q, t, w, window, windows):
        self.v, self.q, self.t, self.w, self.window, self.windows = v, q, t, w, window, windows
        self.top, self.top_q = (1 << v - 1) - 1, (1 << q - 1) - 1
        self.start = needed_start(self.top, self.top_q)[0]
        found = bounds(self.start, self.top, self.top_q)
        if max(found.values(), key=lambda x: x if isinstance(x, int) else 0) >= 1 << w - 1:
            sys.exit("the metrics are too narrow")
        self.clocks = Clocks(window, self.start, self.top)


def pack(fields):
    value = 0
    for number, bits in fields:
        value = value << bits | number & (1 << bits) - 1
    return value


def favored(unit, rng, size):
    """Values that favor a random path from any state as far as the ranges permit."""
    state, out = rng.randrange(8), []
    for _ in range(size):
        u = rng.getrandbits(1)
        state, z = step(state, u)
        out.append((-unit.top if u else unit.top, -unit.top_q if z else unit.top_q))
    return out


def sent(unit, rng, size, sigma):
    """Values of an encoded message with its tail, with a random a priori value on every message bit."""
    message = [rng.getrandbits(1) for _ in range(size - 3)]
    parity, tail, tail_parity = encode(message)
    out = []
    for u, z in zip(message + tail, parity + tail_parity):
        q = round((1 - 2 * z + rng.gauss(0, sigma)) * unit.top_q / 4)
        v = round((1 - 2 * u + rng.gauss(0, sigma)) * unit.top / 4)
        out.append((max(-unit.top, min(unit.top, v)), max(-unit.top_q, min(unit.top_q, q))))
    return out


def values(unit, rng, size):
    kind = rng.choice(("sent", "sent", "noisy", "random", "signs", "favored", "favored", "zeros", "highest", "lowest"))
    if kind in ("sent", "noisy") and size > 3:
        return sent(unit, rng, size, 1.0 if kind == "sent" else 3.0)
    if kind == "favored":
        return favored(unit, rng, size)
    if kind == "signs":
        return [(rng.choice((-unit.top, unit.top)), rng.choice((-unit.top_q, unit.top_q))) for _ in range(size)]
    if kind in ("zeros", "highest", "lowest"):
        sign = ("zeros", "highest", "lowest").index(kind)
        sign = sign - 3 * (sign > 1)
        return [(sign * unit.top, sign * unit.top_q)] * size
    return [(rng.randint(-unit.top, unit.top), rng.randint(-unit.top_q, unit.top_q)) for _ in range(size)]


def offers(unit, rng, length, sizes, seen):
    """Blocks with and without gaps for at least length places."""
    known, places = [0, 0], 0
    while places < length:
        size = next(sizes, None) or random_size(unit, rng)
        half = rng.getrandbits(1)
        kept = (size - 1) // unit.window
        fresh = 1 if kept > known[half] else rng.choice((0, 0, 0, 1))
        for repeat in range(rng.choice((1, 1, 2))):
            wait = rng.choice((0, 0, 0.1, 0.5))
            for t, (v, q) in enumerate(values(unit, rng, size)):
                while t and rng.random() < wait:
                    yield None
                # fresh and half count on the first place alone and are random on the others
                yield (v, q, rng.getrandbits(unit.t), int(t == size - 1), *((fresh, half) if t == 0 else
                                                                            (rng.getrandbits(1), rng.getrandbits(1))))
            known[half] = max(known[half], kept)
            places += size
            seen["blocks"] += 1
            seen["not_fresh"] += not fresh
            seen["longest"] = max(seen["longest"], size)
            fresh = 0
        for _ in range(rng.choice((0, 0, 0, rng.randrange(1, 3 * unit.window)))):
            yield None


def random_size(unit, rng):
    w = unit.window
    if rng.random() < 0.4:
        return min(w * rng.randrange(1, 5) + rng.choice((-1, 0, 0, 1)), w * (unit.windows + 1))
    return rng.randrange(1, min(6, unit.windows + 1) * w + 1)


def rows(unit, inputs, ready, outputs, rng, resets):
    """The vectors of a run, behind clocks of reset on which the inputs are random."""
    def junk():
        return (rng.randint(-unit.top, unit.top), rng.randint(-unit.top_q, unit.top_q), *(rng.getrandbits(unit.t) for _ in "t"),
                rng.getrandbits(1), rng.getrandbits(1), rng.getrandbits(1))

    def row(check, reset, valid, place, wanted, output):
        v, q, tag, last, fresh, half = place
        out_last, e, bit, out_tag = output or (0, 0, 0, 0)
        return pack([(check, 1), (reset, 1), (valid, 1), (last, 1), (fresh, 1), (half, 1), (v, unit.v), (q, unit.q),
                     (tag, unit.t), (wanted, 1), (output is not None, 1), (out_last, 1), (e, unit.v), (bit, 1),
                     (out_tag, unit.t)])
    for i in range(resets):
        # from the second clock of a reset on, nothing may leave
        yield row(int(i > 0), 1, rng.getrandbits(1), junk(), 1, None)
    for offer, take, output in zip(inputs, ready, outputs):
        yield row(1, 0, int(offer is not None), offer or junk(), take, output)


def mixed(unit, rng, clocks, sizes):
    out, counts = [], {"clocks": 0, "resets": 0, "blocks": 0, "not_fresh": 0, "longest": 0}
    refused = 0
    while len(out) < clocks:
        places = rng.randrange(1, clocks // 12)
        first = list(sizes)
        if first:
            places = sum(first)
        plan = list(offers(unit, rng, places, iter(first), counts))
        sizes = ()
        length = len(plan) + rng.randrange(1, 4 * unit.window)
        if not first and rng.random() < 0.5:
            length = rng.randrange(1, len(plan) + 1)
        inputs, ready, outputs = unit.clocks.run(plan, length)
        refused += sum(offer is not None and not take for offer, take in zip(inputs, ready))
        counts["resets"] += 1
        counts["values"] = counts.get("values", 0) + sum(o is not None for o in outputs)
        out += rows(unit, inputs, ready, outputs, rng, rng.choice((1, 2)))
    counts["clocks"], counts["refused"] = len(out), refused
    return out, counts


def link(unit, rng, folder):
    """The vectors of the blocks of ch99_simulation.c, on which it and the model must agree."""
    program = folder / "link"
    subprocess.run(["cc", "-O3", "-o", str(program), str(LINK), "-lm"], check=True)
    out, counts = [], {"clocks": 0, "blocks": 0, "half_iterations": 0, "values": 0, "wrong_bits": 0}
    for k, dB in ((40, 2), (1024, 1)):
        text = subprocess.run([str(program), "dump", str(k), str(dB), str(SEED)], capture_output=True, text=True, check=True)
        lines = [list(map(int, line.split())) for line in text.stdout.splitlines()]
        plan, step_size = [], 8 + 4 * ROUNDS
        for first in range(0, len(lines), step_size):
            message, *levels = lines[first:first + 8]
            told = lines[first + 8:first + step_size]
            for i, (places, results, decisions) in enumerate(turbo(k, *levels, ROUNDS)):
                if [r[0] for r in results] != told[2 * i] or [r[1] for r in results] != told[2 * i + 1]:
                    sys.exit("the model and ch99_simulation.c do not agree")
                plan += [(v, q, t, int(t == k + 2), int(i < 2), i % 2) for t, (v, q) in enumerate(places)]
                counts["half_iterations"] += 1
            counts["blocks"] += 1
            counts["wrong_bits"] += sum(a != b for a, b in zip(message, decisions))
        length = len(plan) + 40 * counts["half_iterations"]
        inputs, ready, outputs = unit.clocks.run(plan, length)
        counts["values"] += sum(o is not None for o in outputs)
        out += rows(unit, inputs, ready, outputs, rng, 1)
    counts["clocks"] = len(out)
    return out, counts


def latencies(unit):
    """Clocks from the first place of a block alone, fed without a gap, to its last value, both counted."""
    found = {}
    for k in (40, 1024, 5056, 6144):
        plan = [(1, 1, t, int(t == k + 2), 1, 0) for t in range(k + 3)]
        _, _, outputs = unit.clocks.run(plan, k + 200)
        times = [clock for clock, o in enumerate(outputs) if o is not None]
        found[str(k)] = [times[0] + 1, times[-1] + 1]
    return found


def write_vectors(folder):
    rng, contents = random.Random(SEED), {}
    small, large = Unit(4, 3, 5, 7, 4, 5), Unit(8, 6, 13, 11, 32, 192)
    streams = (("small", *mixed(small, rng, 60000, ())),
               ("large", *mixed(large, rng, 100000, (6147, 6147, 6147, 6147))),
               ("link", *link(large, rng, folder)))
    for name, vectors, counts in streams:
        (folder / f"{name}.hex").write_text("\n".join(f"{v:x}" for v in vectors) + "\n")
        contents[name] = counts
    (folder / "lengths.svh").write_text(
        "".join(f"  localparam int {name.upper()} = {c['clocks']};\n" for name, c in contents.items()))
    return contents, latencies(large)


def run_bench(sources, vectors, folder):
    build = subprocess.run(
        ["verilator", "--binary", "--timing", "-Wall", "-Wno-DECLFILENAME", "-Wno-BLKSEQ", "-Wno-UNUSEDSIGNAL",
         "-Wno-WIDTHEXPAND", "-Wno-WIDTHTRUNC", "-Wno-UNDRIVEN", "-Wno-LATCH", "-Wno-UNSIGNED", "-Wno-CMPCONST",
         "--x-initial", "unique", f"-I{vectors}", "--top-module", "siso_bench", "--Mdir", str(folder / "obj"),
         "-o", "bench", "-j", "2", *map(str, sources)], capture_output=True, text=True, cwd=folder)
    if build.returncode:
        sys.exit("Verilator failed:\n" + build.stderr)
    done = subprocess.run([str(folder / "obj" / "bench"), "+verilator+rand+reset+2", f"+verilator+seed+{SEED}"],
                          capture_output=True, text=True, cwd=vectors)
    if done.returncode:
        sys.exit("the bench stopped:\n" + done.stdout + done.stderr)
    return {key: int(value) for key, value in re.findall(r"(\w+_(?:times|values)) (\d+)", done.stdout)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch99/bench.json")
    write = parser.parse_args().write
    for tool in ("verilator", "cc"):
        if shutil.which(tool) is None:
            print(f"{tool} is not installed")
            sys.exit(2)
    sources = {f: (HDL / f).read_text() for f in FILES} | {TEST: BENCH.read_text()}

    with tempfile.TemporaryDirectory() as name:
        vectors = Path(name)
        contents, latency = write_vectors(vectors)
        for stream, counts in contents.items():
            print(f"{stream}: " + "  ".join(f"{k} {v}" for k, v in counts.items()))
        print("first and last value after", latency)

        def trial(number, fault):
            folder = vectors / f"trial{number}"
            folder.mkdir()
            for f, text in sources.items():
                if fault and f == fault[2]:
                    if text.count(fault[3]) != 1:
                        sys.exit(f"the text of the fault '{fault[0]}' does not occur exactly once")
                    text = text.replace(fault[3], fault[4])
                (folder / f).write_text(text)
            result = run_bench([folder / f for f in sources], vectors, folder)
            shutil.rmtree(folder)
            return result

        with ThreadPoolExecutor(7) as pool:
            jobs = [pool.submit(trial, i, fault) for i, fault in enumerate([None, *FAULTS])]
            totals, *results = [job.result() for job in jobs]
    print("  ".join(f"{k} {v}" for k, v in totals.items()))
    good, caught = len(totals) == 6 and not any(totals.values()), []
    for (label, kind, file, _, _), result in zip(FAULTS, results):
        seen = any(result.values())
        good = good and seen == (label not in HARMLESS)
        caught.append({"fault": label, "kind": kind, "file": file, "caught": seen, **result})
        print(f"fault: {label}: {'caught' if seen else 'MISSED'} {list(result.values())}")
    print(f"{sum(f['caught'] for f in caught)} of {len(caught)} faults caught")

    record = {"seed": SEED, "streams": contents, "latency": latency, "totals": totals, "faults": caught}
    if write:
        RECORD.parent.mkdir(parents=True, exist_ok=True)
        RECORD.write_text(json.dumps(record, indent=2) + "\n")
        print("wrote data/ch99/bench.json")
    elif not RECORD.exists() or json.loads(RECORD.read_text()) != record:
        print("data/ch99/bench.json DIFFERS")
        good = False
    else:
        print("data/ch99/bench.json agrees")
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()
