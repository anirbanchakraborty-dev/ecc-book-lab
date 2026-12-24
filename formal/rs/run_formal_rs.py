"""Prove properties of the Reed-Solomon decoder with SymbiYosys.

    python3 formal/rs/run_formal_rs.py
    python3 formal/rs/run_formal_rs.py --limit 600 --only timing7
    python3 formal/rs/run_formal_rs.py --record     write data/ch70/rs_formal.json

Each task has an expected verdict. A task with a fault runs on a copy of the
design with a few characters changed, as in tb/rs/run_rs.py, and must fail. The
program ends with 1 when a verdict differs and with 2 when sby is missing.

The number in a task's name is the number of cells P, or the bits of a symbol.

timing7, timing3 a word leaves when, and only when, N symbols with correct marks
                 went in, at the clock the timing formula gives, with its first
                 and last marks in place. Each symbol is read from the address
                 where it was stored, and nothing is written there in between.
                 RS(15,11), seven cells and three.
linear4, linear8 the syndrome unit is linear, for RS(15,11) and RS(255,239).

No task reaches the arithmetic of the solver and of the search. No assertion of
the timing tasks depends on it, so Yosys removes it before the proof, and
run_rs.py simulates it.

From "Project: A Reed-Solomon Decoder" in Error Correction Coding.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
RECORD = os.path.join(ROOT, "data", "ch70", "rs_formal.json")
GF = ("gf_pkg.sv", "gf_mul.sv", "gf_sqr.sv", "gf_cmul.sv", "gf_inv.sv")
RS = ("rs_syndrome.sv", "rs_solver.sv", "rs_search.sv", "rs_decoder.sv")

ENGINES = {"prove": "abc pdr", "cover": "smtbmc z3"}
JOIN = ["connect -set write dut.take", "connect -set write_at dut.write_at",
        "connect -set read_at dut.read_at"]
LONG = ("rs_decoder.sv", "take && in_last && idx_now == M'(N - 1)", "take && in_last")
BANKS = ("rs_decoder.sv", "(base == AW'(2 * N))", "(base == AW'(N))")
FED = ("rs_syndrome.sv", "(first ? '0 : fed)", "fed")

# name: (top, parameters, mode, fault, expected verdict)
TASKS = {
    "timing7": ("rs_timing_formal", {"P": 7}, "prove", None, "PASS"),
    "timing3": ("rs_timing_formal", {"P": 3}, "prove", None, "PASS"),
    "linear4": ("rs_linear_formal", {}, "prove", None, "PASS"),
    "linear8": ("rs_linear_formal", {"M": 8, "POLY": "64'h11D", "T": 8, "B": 0}, "prove", None, "PASS"),
    "timing7, length not checked": ("rs_timing_formal", {"P": 7}, "prove", LONG, "FAIL"),
    "timing7, two words of memory": ("rs_timing_formal", {"P": 7}, "prove", BANKS, "FAIL"),
    "linear4, cells not restarted": ("rs_linear_formal", {}, "prove", FED, "FAIL"),
    "timing7, both events happen": ("rs_timing_formal", {"P": 7}, "cover", None, "PASS"),
}


def run(name, limit):
    top, params, mode, fault, _ = TASKS[name]
    work = tempfile.mkdtemp(prefix="rs_formal_")
    try:
        for folder, names in (("gf", GF), ("rs", RS)):
            for f in names:
                body = open(os.path.join(ROOT, "hdl", folder, f)).read()
                if fault and fault[0] == f:
                    if body.count(fault[1]) != 1:
                        sys.exit(f"the text of the fault is not in {f} once")
                    body = body.replace(fault[1], fault[2])
                with open(os.path.join(work, f), "w") as h:
                    h.write(body)
        shutil.copy(os.path.join(HERE, "rs_formal.sv"), work)
        files = [*GF, *RS, "rs_formal.sv"]
        engine = ENGINES[mode]
        script = ["[options]", f"mode {mode}", *(["depth 60"] if mode == "cover" else []),
                  "[engines]", engine, "[script]",
                  *(f"read -formal {f}" for f in files),
                  *(f"chparam -set {k} {v} {top}" for k, v in params.items()),
                  f"hierarchy -top {top}", "proc", "flatten",
                  *(JOIN if top == "rs_timing_formal" else []),
                  f"prep -top {top}",
                  "[files]", *files]
        with open(os.path.join(work, "task.sby"), "w") as h:
            h.write("\n".join(script) + "\n")
        start = time.time()
        try:
            got = subprocess.run(["sby", "-f", "task.sby"], cwd=work, capture_output=True,
                                 text=True, timeout=limit)
        except subprocess.TimeoutExpired:
            return "TIMEOUT", time.time() - start, ""
        done = re.search(r"DONE \((\w+)", got.stdout)
        verdict = done.group(1) if done else "ERROR"
        if verdict == "ERROR" and re.search(r"engine_\d+.*returned FAIL", got.stdout):
            verdict = "FAIL"
        return verdict, time.time() - start, got.stdout
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=float, default=900, help="seconds for one task")
    ap.add_argument("--only")
    ap.add_argument("--log", action="store_true", help="print the end of sby's log")
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not shutil.which("sby"):
        print("sby is not installed")
        sys.exit(2)
    tools = [subprocess.run([t, a], capture_output=True, text=True).stdout.strip().splitlines()[0]
             for t, a in (("sby", "--version"), ("yosys", "-V"), ("z3", "--version"))]
    print("\n".join(tools))
    rows, bad = [], 0
    for name, (top, params, mode, fault, expect) in TASKS.items():
        if args.only and args.only != name:
            continue
        verdict, seconds, log = run(name, args.limit)
        bad += verdict != expect
        print(f"{name:30} {mode:5} {verdict:7} {seconds:6.1f} s"
              f"{'' if verdict == expect else '   expected ' + expect}", flush=True)
        if args.log:
            print(log[-3000:])
        rows.append({"task": name, "top": top, "mode": mode, "engine": ENGINES[mode],
                     "fault": bool(fault), "verdict": verdict})
    if args.record and not args.only and not bad:
        os.makedirs(os.path.dirname(RECORD), exist_ok=True)
        with open(RECORD, "w") as f:
            json.dump({"tools": tools, "tasks": rows}, f, indent=1)
            f.write("\n")
        print(f"wrote {os.path.relpath(RECORD, ROOT)}")
    print("all verdicts as expected" if not bad else f"{bad} verdicts not as expected")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
