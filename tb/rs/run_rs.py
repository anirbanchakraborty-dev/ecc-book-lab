"""Simulate the Reed-Solomon decoder of hdl/rs against the Python model.

    python3 tb/rs/run_rs.py                 all runs, then the planted faults
    python3 tb/rs/run_rs.py --only small7   the runs of one decoder
    python3 tb/rs/run_rs.py --trace         print the two-error word clock by clock
    python3 tb/rs/run_rs.py --record        write data/ch70/rs_bench.json as well

run_rs.py writes one line for each clock: the inputs, and the outputs that the
model in rs_model.py expects in that same clock. rs_bench.sv compares them, so
the time of every output is checked together with its value. Verilator builds
the bench, and no other tool is needed. cocotb is not used.

A planted fault is a change of a few characters in a copy of one design file.
Each faulty decoder goes through six runs, and the program checks that the runs
that fail are the ones listed beside the fault below. It stops with 1 at any
disagreement and with 2 when Verilator is missing.

From "Project: A Reed-Solomon Decoder" in Error Correction Coding.
"""

import argparse
import json
import os
import random
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
from rs_model import Code, Stream  # noqa: E402

BUILD = os.path.join(HERE, "sim_build")
RECORD = os.path.join(ROOT, "data", "ch70", "rs_bench.json")
GF = [os.path.join(ROOT, "hdl", "gf", f) for f in
      ("gf_pkg.sv", "gf_mul.sv", "gf_sqr.sv", "gf_cmul.sv", "gf_inv.sv")]
RS = ("rs_syndrome.sv", "rs_solver.sv", "rs_search.sv", "rs_decoder.sv")

# name: (M, POLY, N, T, B, P)
DECODERS = {
    "small7": (4, 0x13, 15, 2, 1, 7),          # RS(15,11), all seven cells
    "small3": (4, 0x13, 15, 2, 1, 3),          # the same code, three cells
    "short10": (4, 0x13, 10, 2, 1, 7),         # RS(10,6), shortened
    "cd32": (8, 0x11D, 32, 2, 0, 7),           # RS(32,28) over bytes, shortened
    "byte255": (8, 0x11D, 255, 8, 0, 2),       # RS(255,239), two cells
}
RUNS = {
    "small7": ("patterns", "syndromes", "random", "framing"),
    "small3": ("patterns", "syndromes", "random", "framing"),
    "short10": ("syndromes", "random", "framing"),
    "cd32": ("random", "framing"),
    "byte255": ("random", "framing"),
}

# name: (file, text, replacement, the runs that must fail)
CHECKS = [("small7", "alone"), ("small7", "patterns"), ("small7", "syndromes"),
          ("small3", "patterns"), ("short10", "random"), ("small7", "framing")]
FAULTS = {
    "syndrome cells not restarted": (
        "rs_syndrome.sv", "(first ? '0 : fed)", "fed", "patterns syndromes small3 short10 framing"),
    "sign of k ignored": (
        "rs_solver.sv", "(delta[0] != '0 && !k[$bits(k)-1])", "(delta[0] != '0)",
        "patterns syndromes small3 short10 framing"),
    "d0 not kept": (
        "rs_solver.sv", "first_group ? delta[0] : d0_kept", "delta[0]", "small3"),
    "load constant left out": (
        "rs_search.sv", ".G(power(-j * N))", ".G(power(0))", "short10"),
    "value constant off by one": (
        "rs_search.sv", "(power(j + B + 2 * T))", "(power(j + B + 2 * T + 1))",
        "alone patterns syndromes small3 short10 framing"),
    "early tests left out": (
        "rs_search.sv", "early_kept <= early_next;", "early_kept <= 1'b1;", ""),
    "zeros not counted": (
        "rs_search.sv", "early_kept && count == len_kept", "early_kept", "syndromes short10"),
    "two words of memory": (
        "rs_decoder.sv", "(base == AW'(2 * N))", "(base == AW'(N))",
        "patterns syndromes small3 short10 framing"),
    "length of the word not checked": (
        "rs_decoder.sv", "take && in_last && idx_now == M'(N - 1)", "take && in_last", "framing"),
}


def errors(code, rng, places):
    e = [0] * code.n
    for i in places:
        e[i] = rng.randrange(1, code.q1 + 1)
    return e


def answer(code, sent, e, table):
    """The model's answer, checked against the table and the word that was sent."""
    received = [x ^ y for x, y in zip(sent, e)]
    out = code.decode(received)
    if table is not None:
        p = table.get(tuple(code.syndromes(received)))
        if out != (None if p is None else ([u ^ p.get(i, 0) for i, u in enumerate(received)], len(p))):
            sys.exit("the model and the table disagree")
    weight = sum(1 for y in e if y)
    if weight <= code.t and out != (sent, weight):
        sys.exit("the model fails to correct a word it must correct")
    return received, out


def codeword(code, rng):
    return code.encode([rng.getrandbits(code.m) for _ in range(code.n - 2 * code.t)])


def stream(name, run, seed=70):
    """The input of one run, with the number of words of each kind."""
    m, poly, n, t, b, p = DECODERS[name]
    code, rng, kinds = Code(m, poly, n, t, b), random.Random(seed), {}
    st = Stream(code, p)
    table = code.table() if name.startswith("small") else None

    def send(kind, places=None, gap=0.0, e=None):
        sent = codeword(code, rng)
        received, out = answer(code, sent, e or errors(code, rng, places), table)
        st.word(received, out, rng, gap)
        kinds[kind] = kinds.get(kind, 0) + 1

    if run == "alone":
        e = [0] * n
        e[3], e[10] = code.a(5), code.a(9)
        received, out = answer(code, [0] * n, e, table)
        st.word(received, out)
        kinds["the two-error word"] = 1
    elif run == "patterns":
        for pattern in table.values():
            e = [pattern.get(i, 0) for i in range(n)]
            send(f"weight {len(pattern)}", e=e)
    elif run == "syndromes":
        for v in range(1 << (4 * m)):
            e = [v >> (m * i) & code.q1 for i in range(4)] + [0] * (n - 4)
            sent = codeword(code, rng)
            received, out = answer(code, sent, e, table)
            st.word(received, out)
            kind = "corrected" if out else "refused"
            kinds[kind] = kinds.get(kind, 0) + 1
    elif run == "random":
        each = 50 if n > 100 else 300
        for gap, how in ((0.0, "no pause"), (0.15, "with pauses")):
            for w in range(2 * t + 1):
                for _ in range(each):
                    send(f"weight {w}, {how}", rng.sample(range(n), w), gap)
            for _ in range(2 * each):
                w = rng.randint(1, t)
                send(f"check symbols only, {how}", rng.sample(range(2 * t), w), gap)
                inner = rng.sample(range(1, n - 1), rng.randint(0, t - 2))
                send(f"first and last symbol, {how}", [0, n - 1] + inner, gap)
                w = rng.randint(2, t)
                at = rng.randrange(n - w + 1)
                send(f"burst up to t, {how}", range(at, at + w), gap)
                w = rng.randint(t + 1, 2 * t)
                at = rng.randrange(n - w + 1)
                send(f"burst beyond t, {how}", range(at, at + w), gap)
    elif run == "framing":
        def good():
            send("whole word", rng.sample(range(n), rng.randint(0, t)))

        def count(kind):
            kinds[kind] = kinds.get(kind, 0) + 1

        each = 25 if n > 100 else 200
        for _ in range(each):
            good()
            junk = [rng.getrandbits(m) for _ in range(n + 4)]
            st.symbols(junk[:rng.randrange(1, n)], last=False)
            count("cut short by the next word")
            good()
            st.symbols(junk[:rng.randrange(1, n)])
            count("last mark too early")
            st.symbols(junk[:rng.randrange(1, 5)], first=False)
            count("symbols outside a word")
            good()
            st.symbols(junk)
            count("last mark too late")
            good()
            st.symbols(junk[:n], last=False)
            count("last mark missing")
            good()
            st.symbols(junk[:rng.randrange(1, n)], last=False)
            st.reset(rng)
            count("reset inside a word")
            good()
            st.idle(rng.randrange(1, st.wait + n), rng)
            st.reset(rng)
            count("reset while the decoder works")
    return st, kinds


def build(name, out, files):
    m, poly, n, t, b, p = DECODERS[name]
    cmd = ["verilator", "--binary", "--timing", "-Wall", "-Wno-DECLFILENAME", "-Wno-UNUSEDSIGNAL",
           "-Wno-BLKSEQ", "--top-module", "rs_bench", "--Mdir", out, "-o", "rs_bench", "-j", "0",
           f"-GM={m}", f"-GPOLY=64'h{poly:x}", f"-GN={n}", f"-GT={t}", f"-GB={b}", f"-GP={p}",
           *GF, *files, os.path.join(HERE, "rs_bench.sv")]
    got = subprocess.run(cmd, capture_output=True, text=True)
    if got.returncode:
        sys.exit(f"verilator could not build {name}:\n{got.stderr[:3000]}")
    return os.path.join(out, "rs_bench")


def write_stimulus(name, run):
    path = os.path.join(BUILD, f"{name}_{run}.hex")
    st, kinds = stream(name, run)
    with open(path, "w") as f:
        f.writelines(st.lines())
    return path, st, kinds


def simulate(binary, path, *more):
    got = subprocess.run([binary, f"+stimulus={path}", *more], capture_output=True, text=True)
    result = re.search(r"RESULT (.*)", got.stdout)
    if not result:
        sys.exit(f"no result from {binary}:\n{got.stdout[-800:]}{got.stderr[-800:]}")
    return {k: int(v) for k, v in re.findall(r"(\w+)=(-?\d+)", result.group(1))}, got.stdout


def wrong(r):
    return r["frame"] + r["mark"] + r["verdict"] + r["data"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", choices=sorted(DECODERS))
    ap.add_argument("--trace", action="store_true")
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not shutil.which("verilator"):
        print("verilator is not installed")
        sys.exit(2)
    version = subprocess.run(["verilator", "--version"], capture_output=True, text=True).stdout.strip()
    os.makedirs(BUILD, exist_ok=True)
    design = [os.path.join(ROOT, "hdl", "rs", f) for f in RS]
    record = {"tool": version, "runs": [], "faults": [], "trace": []}
    bad = 0

    if args.trace:
        binary = build("small7", os.path.join(BUILD, "small7"), design)
        path, _, _ = write_stimulus("small7", "alone")
        print("\n".join(re.findall(r"TRACE .*", simulate(binary, path, "+trace")[1])))
        return

    print(version)
    stimulus = {}
    for name in [args.only] if args.only else DECODERS:
        binary = build(name, os.path.join(BUILD, name), design)
        for run in RUNS[name]:
            path, st, kinds = stimulus[name, run] = write_stimulus(name, run)
            r, _ = simulate(binary, path)
            fine = wrong(r) == 0 and r["symbols"] == len(st.out)
            bad += not fine
            latency = r["first_out"] - r["first_in"]
            print(f"{name:8} {run:9} words {r['words']:6} corrected {r['corrected']:6} "
                  f"clocks {r['clocks']:8} first out after {latency:4}  {'ok' if fine else 'WRONG ' + str(r)}")
            record["runs"].append({"decoder": name, "run": run, "latency": latency, "sent": st.words,
                                   "kinds": kinds, **r})

    if not args.only:
        stimulus["small7", "alone"] = write_stimulus("small7", "alone")
        for fault, (file, old, new, expect) in FAULTS.items():
            text = open(os.path.join(ROOT, "hdl", "rs", file)).read()
            if text.count(old) != 1:
                sys.exit(f"the text of the fault '{fault}' occurs {text.count(old)} times in {file}")
            folder = os.path.join(BUILD, "fault")
            shutil.rmtree(folder, ignore_errors=True)
            os.makedirs(folder)
            files = []
            for f, path in zip(RS, design):
                copy = os.path.join(folder, f)
                body = open(path).read()
                with open(copy, "w") as h:
                    h.write(body.replace(old, new) if f == file else body)
                files.append(copy)
            row = {}
            for name in ("small7", "small3", "short10"):
                binary = build(name, os.path.join(folder, name), files)
                for d, run in CHECKS:
                    if d == name:
                        r, _ = simulate(binary, stimulus[d, run][0])
                        row[f"{d} {run}"] = {k: r[k] for k in ("frame", "mark", "verdict", "data")}
            short = {"small7 " + r: r for r in ("alone", "patterns", "syndromes", "framing")}
            short.update({"small3 patterns": "small3", "short10 random": "short10"})
            caught = [short[f"{d} {run}"] for d, run in CHECKS if sum(row[f"{d} {run}"].values())]
            fine = sorted(caught) == sorted(expect.split())
            bad += not fine
            print(f"fault: {fault}: caught by {', '.join(caught) or 'no run'}"
                  f"{'' if fine else '   NOT AS LISTED'}")
            record["faults"].append({"name": fault, "file": file, "caught": caught, "errors": row})

    if args.record and not args.only and not bad:
        binary = os.path.join(BUILD, "small7", "rs_bench")
        out = simulate(binary, stimulus["small7", "alone"][0], "+trace")[1]
        record["trace"] = [" ".join(x.split()) for x in re.findall(r"TRACE (.*)", out)]
        os.makedirs(os.path.dirname(RECORD), exist_ok=True)
        with open(RECORD, "w") as f:
            json.dump(record, f, indent=1)
            f.write("\n")
        print(f"wrote {os.path.relpath(RECORD, ROOT)}")
    print("all runs as expected" if not bad else f"{bad} runs or faults not as expected")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
