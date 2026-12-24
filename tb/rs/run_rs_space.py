#!/usr/bin/env python3
"""Simulate every decoder of the design space against the Python model.

    python3 tb/rs/run_rs_space.py            compare with data/ch71/bench.json
    python3 tb/rs/run_rs_space.py --write    write that file
    python3 tb/rs/run_rs_space.py --only p5w3cut15fast1    one RS(255,239) design

The model is rs_model.py, which works by Euclid's algorithm, so that the decoder
and its judge do not share a method. The expected output holds the clock of every
row as well as its contents. Six parts are run:

    divider   all 65,536 quotients of GF(256) for the 16 register placements
    small     short codes: every error pattern or every syndrome value where that
              is possible, and random and framing runs
    space     random and framing runs of each RS(255,239) decoder that
              synth/sweep_rs.py measures
    base      the same runs on rs_decoder.sv of chapter 70 with each number of cells
    plain     the same runs on the three decoders that keep the solver of chapter 70
    faults    a few characters changed in a copy of one file, which must fail

The random run sends words with 0 to 2t errors, first with no pause and then with
pauses. The framing run mixes whole words with rows that are cut short, marked
wrongly or outside a word, and with resets. Exit status: 0 when everything passed
and agrees with the data file, 1 otherwise, 2 when Verilator is missing.

From "Lab: Decoder Design Space" in Error Correction Coding.
"""

import argparse
import json
import os
import random
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(LAB / "tb" / "rs"))
sys.path.insert(0, str(LAB / "synth"))
sys.dont_write_bytecode = True
from rs_model import Code, solver_clocks  # noqa: E402
from run_rs import answer, codeword, errors  # noqa: E402
from sweep_rs import CELLS, FILES, designs, jobs  # noqa: E402

DATA = LAB / "data" / "ch71" / "bench.json"
BUILD = LAB / "tb" / "rs" / "sim_build" / "space"
BENCH = LAB / "tb" / "rs"
SEED = 71

BYTE = (8, 0x11D, 255, 8, 0)
SMALL = {                       # name: (M, POLY, N, T, B), P, W, CUT, FAST, runs
    "RS(15,11) row 0": ((4, 0x13, 15, 2, 1), 7, 1, 1, 0, ("patterns", "random", "framing")),
    "RS(15,11) row 1": ((4, 0x13, 15, 2, 1), 7, 1, 2, 0, ("patterns", "random", "framing")),
    "RS(15,11) all": ((4, 0x13, 15, 2, 1), 3, 1, 3, 1, ("patterns", "syndromes", "random", "framing")),
    "RS(15,13) wide": ((4, 0x13, 15, 1, 1), 4, 3, 3, 0, ("patterns", "syndromes", "random", "framing")),
    "RS(33,29) wide": ((8, 0x11D, 33, 2, 0), 4, 3, 15, 1, ("random", "framing")),
    "RS(35,31) wide": ((8, 0x11D, 35, 2, 0), 7, 5, 2, 0, ("random", "framing")),
}

# name: (file, text, replacement, the small decoder that it is planted in)
FAULTS = {
    "high sum not delayed": (
        "rs_divider.sv", "h[j + 1] <= h[j];", "h[j + 1] <= h[0];", "RS(15,11) all"),
    "odd sum not delayed": (
        "rs_divider.sv", "a[j + 1] <= a[j];", "a[j + 1] <= a[0];", "RS(33,29) wide"),
    "value written to an early slot": (
        "rs_wide_decoder.sv", "IW'(late_slot[LATE][l])", "IW'(late_slot[0][l])", "RS(15,11) all"),
    "value written to the other list": (
        "rs_wide_decoder.sv", "late_fill[LATE]", "late_fill[0]", "RS(15,11) row 0"),
    "symbols of a row taken in reverse": (
        "rs_wide_syndrome.sv", "(W - 1 - l) * (B + i)", "l * (B + i)", "RS(15,13) wide"),
    "lanes search the wrong position": (
        "rs_wide_search.sv", ".G(power(j * (l + 1)))", ".G(power(j * (W - l)))", "RS(33,29) wide"),
    "two errors of a row share a slot": (
        "rs_wide_search.sv", "slot[l]  = count;", "slot[l]  = so_far;", "RS(33,29) wide"),
    "next d0 caught at the wrong time": (
        "rs_fast_solver.sv", "if (at_first) d0_next", "if (at_last) d0_next", "RS(15,11) all"),
    "sign of k ignored in the early swap": (
        "rs_fast_solver.sv", "d0_next != '0 && !k_new[$bits(k)-1]", "d0_next != '0", "RS(15,11) all"),
    "ring two rows shorter": (
        "rs_wide_decoder.sv", "2 * T * GROUPS + 3;   // rows", "2 * T * GROUPS + 1;   // rows",
        "RS(15,11) all"),
}
# One row less than the text's bound still works, because a row that is read and
# written in the same clock gives its old contents.
HARMLESS = {
    "ring one row shorter": (
        "rs_wide_decoder.sv", "2 * T * GROUPS + 3;   // rows", "2 * T * GROUPS + 2;   // rows",
        "RS(15,11) all"),
}


class Rows:
    """Input and expected output of a decoder that takes w symbols a clock."""

    def __init__(self, code, p, w, seed):
        self.code, self.w, self.n = code, w, code.n // w
        self.wait = self.n + solver_clocks(code.t, p) + 4     # last row in to first row out
        self.rng = random.Random(seed)
        self.inp, self.out = [], {}

    def bits(self):
        return self.rng.getrandbits(self.code.m)

    def clock(self, rst=0, valid=0, first=0, last=0, data=None):
        self.inp.append((rst, valid, first, last, data or [self.bits() for _ in range(self.w)]))

    def idle(self, clocks):
        for _ in range(clocks):
            self.clock(first=self.rng.getrandbits(1), last=self.rng.getrandbits(1))

    def rows(self, rows, gap=0.0, first=True, last=True):
        for i, row in enumerate(rows):
            while gap and self.rng.random() < gap:
                self.idle(1)
            self.clock(valid=1, first=int(first and i == 0),
                       last=int(last and i == len(rows) - 1), data=row)

    def junk(self, count, **kw):
        self.rows([[self.bits() for _ in range(self.w)] for _ in range(count)], **kw)

    def cut(self, word):
        """The rows of a word that is indexed by position, highest position first."""
        sent = word[::-1]
        return [sent[i:i + self.w] for i in range(0, len(sent), self.w)]

    def word(self, received, answer, gap=0.0):
        self.rows(self.cut(received), gap)
        start = len(self.inp) - 1 + self.wait
        good = answer is not None
        sent, count = answer if good else (received, 0)
        for i, row in enumerate(self.cut(sent)):
            self.out[start + i] = (int(i == 0), int(i == self.n - 1), int(good), count, row)

    def reset(self):
        now = len(self.inp)
        self.clock(rst=1)
        self.out = {k: v for k, v in self.out.items() if k <= now}

    def narrow_lines(self):
        """The same clocks in the format of rs_bench.sv, for one symbol a clock."""
        self.idle(self.wait + self.n + 4)
        for i, (rst, valid, first, last, data) in enumerate(self.inp):
            x = rst << 31 | valid << 30 | first << 29 | last << 28 | data[0] << 20
            if i in self.out:
                f, e, good, count, row = self.out[i]
                x |= 1 << 19 | f << 18 | e << 17 | good << 16 | count << 8 | row[0]
            yield f"{x:08x}\n"

    def lines(self):
        self.idle(self.wait + self.n + 4)

        def pack(row):
            return sum(x << (8 * l) for l, x in enumerate(row))

        for i, (rst, valid, first, last, data) in enumerate(self.inp):
            head, tail = rst << 15 | valid << 14 | first << 13 | last << 12, 0
            if i in self.out:
                f, e, good, count, row = self.out[i]
                head |= 1 << 11 | f << 10 | e << 9 | good << 8 | count
                tail = pack(row)
            yield f"{head << 80 | pack(data) << 40 | tail:024x}\n"


KEPT = {}


def words(shape, run):
    """The (received, answer, pause rate) of a run, the same for every design."""
    if (shape, run) in KEPT:
        return KEPT[shape, run]
    code, rng, out = Code(*shape), random.Random(f"{SEED} {shape} {run}"), []
    n, t, m = code.n, code.t, code.m
    table = code.table() if m == 4 else None

    def send(e, gap=0.0):
        sent = codeword(code, rng)
        out.append((*answer(code, sent, e, table), gap))

    if run == "patterns":
        for pattern in table.values():
            send([pattern.get(i, 0) for i in range(n)])
    elif run == "syndromes":
        for v in range(1 << (2 * t * m)):
            send([v >> (m * i) & code.q1 for i in range(2 * t)] + [0] * (n - 2 * t))
    elif run == "random":
        for gap in (0.0, 0.15):
            for w in range(2 * t + 1):
                for _ in range(20 if n > 100 else 100):
                    send(errors(code, rng, rng.sample(range(n), w)), gap)
    else:                                     # whole words between the damaged ones
        for _ in range(60 if n > 100 else 300):
            send(errors(code, rng, rng.sample(range(n), rng.randint(0, t))))
    KEPT[shape, run] = out
    return out


def stream(shape, p, w, run):
    code = Code(*shape)
    st = Rows(code, p, w, SEED)
    if run != "framing":
        for received, out, gap in words(shape, run):
            st.word(received, out, gap)
        return st
    todo, rng, n = list(words(shape, run)), st.rng, st.n
    while todo:
        for kind in range(6):
            st.word(*todo.pop())
            if kind == 0:
                st.junk(rng.randrange(1, n), last=False)      # cut short by the next word
            elif kind == 1:
                st.junk(rng.randrange(1, n))                  # last mark too early
                st.junk(rng.randrange(1, 5), first=False)     # rows outside a word
            elif kind == 2:
                st.junk(n + 4)                                # last mark too late
            elif kind == 3:
                st.junk(n, last=False)                        # last mark missing
            elif kind == 4:
                st.junk(rng.randrange(1, n), last=False)
                st.reset()                                    # reset inside a word
            else:
                st.idle(rng.randrange(1, st.wait + n))
                st.reset()                                    # reset during the work
    return st


def build(top, out, files, params):
    cmd = ["verilator", "--binary", "--timing", "-Wall", "-Wno-DECLFILENAME", "-Wno-UNUSEDSIGNAL",
           "-Wno-UNUSEDPARAM", "-Wno-BLKSEQ", "--top-module", top, "--Mdir", str(out), "-o", top,
           "-j", "2"]
    cmd += [f"-G{k}={v}" for k, v in params.items()]
    cmd += [str(f) for f in files] + [str(BENCH / f"{top}.sv")]
    got = subprocess.run(cmd, capture_output=True, text=True)
    if got.returncode:
        raise RuntimeError(f"verilator failed on {params}:\n{(got.stderr + got.stdout)[-1800:]}")
    return out / top


def simulate(binary, path):
    got = subprocess.run([str(binary), f"+stimulus={path}"], capture_output=True, text=True)
    found = re.search(r"RESULT (.*)", got.stdout)
    if not found:
        raise RuntimeError(f"no result from {binary}:\n{got.stdout[-600:]}{got.stderr[-600:]}")
    return {k: int(v) for k, v in (x.split("=") for x in found[1].split())}


def decoder(slot, shape, p, w, cut, fast, runs, files=None):
    """Build one decoder and send it the runs. Returns one record for each run."""
    m, poly, n, t, b = shape
    home = BUILD / slot
    home.mkdir(parents=True, exist_ok=True)
    binary = build("rs_wide_bench", home, files or FILES, {
        "M": m, "POLY": f"64'h{poly:x}", "N": n, "T": t, "B": b, "P": p, "W": w,
        "CUT": cut, "FAST": fast})
    out = []
    for run in runs:
        st = stream(shape, p, w, run)
        path = home / f"{run}.hex"
        with path.open("w") as f:
            f.writelines(st.lines())
        r = simulate(binary, path)
        path.unlink()
        r["passed"] = (r["frame"] + r["mark"] + r["verdict"] + r["data"] == 0
                       and r["rows"] == len(st.out))
        out.append({"p": p, "w": w, "cut": cut, "fast": fast, "run": run, "words": r["words"],
                    "corrected": r["corrected"], "rows": r["rows"],
                    "latency": r["first_out"] - r["first_in"], "passed": r["passed"]})
    return out


def base(p):
    """The decoder of chapter 70 with p cells, on the runs of the new decoders."""
    m, poly, n, t, b = BYTE
    home = BUILD / f"base{p}"
    home.mkdir(parents=True, exist_ok=True)
    binary = build("rs_bench", home, FILES, {
        "M": m, "POLY": f"64'h{poly:x}", "N": n, "T": t, "B": b, "P": p})
    out = []
    for run in ("random", "framing"):
        st = stream(BYTE, p, 1, run)
        path = home / f"{run}.hex"
        with path.open("w") as f:
            f.writelines(st.narrow_lines())
        r = simulate(binary, path)
        path.unlink()
        passed = r["frame"] + r["mark"] + r["verdict"] + r["data"] == 0 and r["symbols"] == len(st.out)
        out.append({"p": p, "w": 1, "run": run, "words": r["words"], "corrected": r["corrected"],
                    "rows": r["symbols"], "latency": r["first_out"] - r["first_in"], "passed": passed})
    return out


def divider(cut, path):
    binary = build("rs_divider_bench", BUILD / f"divider{cut}", FILES, {"CUT": cut})
    r = simulate(binary, path)
    return {"cut": cut, "compared": r["compared"], "wrong": r["wrong"]}


def jobs_of(group):
    return [job for job in jobs() if job[0]["group"] == group]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--only", help="one RS(255,239) design, such as p3w1cut2fast0")
    args = ap.parse_args()
    if not shutil.which("verilator"):
        print("verilator is not installed")
        sys.exit(2)
    version = subprocess.run(["verilator", "--version"], capture_output=True, text=True).stdout.strip()
    print(version)
    BUILD.mkdir(parents=True, exist_ok=True)
    space = {f"p{p}w{w}cut{cut}fast{fast}": (p, w, cut, fast) for p, w, cut, fast in designs()}
    if args.only:
        p, w, cut, fast = space[args.only]
        for r in decoder(args.only, BYTE, p, w, cut, fast, ("random", "framing")):
            print(r)
        return

    # The words are made before the threads start, so that no two make them twice.
    for shape, *_, runs in SMALL.values():
        for run in runs:
            words(shape, run)
    for run in ("random", "framing"):
        words(BYTE, run)
    code = Code(*BYTE)
    quotients = BUILD / "quotients.hex"
    quotients.write_text("".join(f"{code.div(h, d) if d else 0:02x}\n"
                                 for h in range(256) for d in range(256)))

    record = {"tool": version, "divider": [], "small": [], "space": [], "base": [], "plain": [],
              "faults": [], "harmless": []}
    bad = 0
    with ThreadPoolExecutor(max(1, (os.cpu_count() or 2) // 2)) as pool:
        record["divider"] = list(pool.map(lambda c: divider(c, quotients), range(16)))
        sent = [(name, pool.submit(decoder, re.sub(r"\W+", "_", name), shape, p, w, cut, fast, runs))
                for name, (shape, p, w, cut, fast, runs) in SMALL.items()]
        for name, job in sent:
            record["small"] += [{"code": name, **r} for r in job.result()]
        sent = [pool.submit(decoder, slot, BYTE, *d, ("random", "framing")) for slot, d in space.items()]
        for job in sent:
            record["space"] += job.result()
        for got in pool.map(base, CELLS):
            record["base"] += got
        plain = [key for key, *_ in jobs_of("plain")]
        todo = [pool.submit(decoder, f"plain{k['p']}w{k['w']}", BYTE, k["p"], k["w"], k["cut"], k["fast"],
                            ("random", "framing")) for k in plain]
        for job in todo:
            record["plain"] += job.result()

        def plant(name, table, i):
            file, text, change, host = table[name]
            home = BUILD / f"fault{i}"
            home.mkdir(parents=True, exist_ok=True)
            source = next(f for f in FILES if f.name == file)
            old = source.read_text()
            if old.count(text) != 1:
                raise RuntimeError(f"{file} does not hold the text of the fault once: {name}")
            copy = home / file
            copy.write_text(old.replace(text, change))
            files = [copy if f == source else f for f in FILES]
            shape, p, w, cut, fast, runs = SMALL[host]
            got = decoder(f"fault{i}/build", shape, p, w, cut, fast, runs, files)
            return {"fault": name, "file": file, "decoder": host, "runs": len(got),
                    "failed": [r["run"] for r in got if not r["passed"]]}

        record["faults"] = list(pool.map(lambda x: plant(x[1], FAULTS, x[0]), enumerate(FAULTS)))
        record["harmless"] = list(pool.map(lambda x: plant(x[1], HARMLESS, 100 + x[0]),
                                           enumerate(HARMLESS)))

    for r in record["divider"]:
        bad += r["wrong"] != 0 or r["compared"] != 65536
        print(f"divider  cut {r['cut']:04b}  quotients {r['compared']}  wrong {r['wrong']}")
    for part in ("small", "space"):
        for r in record[part]:
            p, w = r["p"], r["w"]
            shape = SMALL[r["code"]][0] if part == "small" else BYTE
            due = 2 * shape[2] // w + solver_clocks(shape[3], p) + 3
            bad += not r["passed"] or r["latency"] != due
            print(f"{r.get('code', 'RS(255,239)'):16} P {p:2} W {w} cut {r['cut']:04b} fast {r['fast']} "
                  f"{r['run']:9} words {r['words']:6} corrected {r['corrected']:6} latency {r['latency']:4} "
                  f"{'pass' if r['passed'] else 'FAIL'}")
    for part in ("base", "plain"):
        for r in record[part]:
            bad += not r["passed"] or r["latency"] != 2 * BYTE[2] // r["w"] + solver_clocks(BYTE[3], r["p"]) + 3
            print(f"{part:16} P {r['p']:2} W {r['w']} {r['run']:9} words {r['words']:6} corrected "
                  f"{r['corrected']:6} latency {r['latency']:4} {'pass' if r['passed'] else 'FAIL'}")
    for r in record["faults"]:
        bad += not r["failed"]
        print(f"fault    {r['fault']:36} failed {len(r['failed'])} of {r['runs']}: {' '.join(r['failed'])}")
    for r in record["harmless"]:
        bad += bool(r["failed"])
        print(f"harmless {r['fault']:36} failed {len(r['failed'])} of {r['runs']}")
    both = record["small"] + record["space"]
    print(f"{len(both)} runs, {sum(r['words'] for r in both)} words, "
          f"{sum(r['rows'] for r in both)} rows, {bad} disagreements")
    more = record["base"] + record["plain"]
    print(f"{len(more)} runs, {sum(r['words'] for r in more)} words of the decoders that they are compared with")
    if args.write and not bad:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        parts = [f' "{k}": [\n' + ",\n".join("  " + json.dumps(r) for r in v) + "\n ]"
                 for k, v in record.items() if k != "tool"]
        DATA.write_text(f'{{\n "tool": {json.dumps(version)},\n' + ",\n".join(parts) + "\n}\n")
        print(f"written to {DATA.relative_to(LAB)}")
    elif not args.write:
        kept = json.loads(DATA.read_text())
        same = all(kept[k] == record[k] for k in record if k != "tool")
        print("the results agree with" if same else "the results differ from", DATA.relative_to(LAB))
        bad += not same
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
