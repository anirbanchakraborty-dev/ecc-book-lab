"""Run the SymbiYosys tasks of gf.sby and check every verdict.

The tasks and the verdict each must give:

    all_gf16, all_gf32, all_aes,   PASS, all five guarantees in the four small fields
    all_raid6
    <check>_gf16, <check>_aes      PASS, each guarantee alone, timed
    <check>_wide16, <check>_wide32 PASS or TIMEOUT, each guarantee alone in the wide
                                   fields, stopped when it passes the time limit
    cover_aes                      PASS, both covers reached
    vacuous_prove_aes              PASS, which is the danger: the assumption forces a = 0
    vacuous_cover_aes              FAIL, both covers unreached, which exposes it
    bug_aes                        FAIL, the planted fault found, with a counterexample

It prints each task's verdict and time and exits with status 1 when any verdict
differs from the table in TASKS. When a proof fails, ABC's pdr engine has found
a counterexample, and SymbiYosys turns it into a trace with yosys-witness; a
missing Python module there makes the task end in ERROR, so a task whose log
shows the engine returning FAIL is reported as FAIL. SymbiYosys writes each
task's work folder, gf_<task>/, beside this file, and git ignores them.

With --record it writes data/ch45/gf_formal.json, the file the chapter's
numbers script reads. With --only it runs the named tasks and nothing else.

From "Project: GF Arithmetic Library" in Error Correction Coding.
Usage: python3 formal/gf/run_formal_gf.py [--record] [--limit SECONDS] [--only TASK ...]
Needs SymbiYosys, Yosys with yosys-abc and yosys-smtbmc, and z3. Python 3.10 or later.
"""

import argparse
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAB = HERE.parent.parent
WRAPPER = LAB / "hdl" / "gf" / "gf_formal.sv"

DONE = re.compile(r"DONE \((PASS|FAIL|ERROR|UNKNOWN|TIMEOUT), rc=(\d+)\)")
ENGINE_FAIL = re.compile(r"engine_\d+ \([^)]*\) returned FAIL")

WIDTH = {"gf16": 4, "gf32": 5, "aes": 8, "raid6": 8, "wide16": 16, "wide32": 32}
CHECKS = ("equiv", "comm", "inv", "sqr", "cmul")

# (task, expected verdict, what it shows). The GF(2^16) and GF(2^32) tasks are
# measurements: each may prove or run out of time, and whichever happens is
# recorded in data/ch45/, but a failed proof there is trouble like anywhere else.
TASKS = (
    ("all_gf16", "PASS", "all five guarantees, GF(2^4)"),
    ("all_gf32", "PASS", "all five guarantees, GF(2^5)"),
    ("all_aes", "PASS", "all five guarantees, AES field"),
    ("all_raid6", "PASS", "all five guarantees, RAID-6 field"),
    *((f"{c}_{f}", "PASS", f"{c} alone, m = {WIDTH[f]}") for c in CHECKS for f in ("gf16", "aes")),
    *((f"{c}_{f}", "PASS|TIMEOUT", f"{c} alone, m = {WIDTH[f]}") for c in CHECKS for f in ("wide16", "wide32")),
    ("cover_aes", "PASS", "a nonzero pair and an element unequal to its inverse, reached"),
    ("vacuous_prove_aes", "PASS", "the assumption forces a = 0, so every assertion holds"),
    ("vacuous_cover_aes", "FAIL", "the same assumption leaves both covers unreached"),
    ("bug_aes", "FAIL", "the dropped a_0 b_0 term found by the equivalence check"),
)


def cover_lines() -> list:
    """The source lines of the cover statements in the wrapper."""
    return [n for n, text in enumerate(WRAPPER.read_text().splitlines(), start=1)
            if re.match(r"\s*cover\s*\(", text)]


def run_task(task: str, limit: float) -> tuple:
    """Run one task; return (status, seconds, its log text). A task past the limit is killed."""
    shutil.rmtree(HERE / f"gf_{task}", ignore_errors=True)
    start = time.perf_counter()
    proc = subprocess.Popen(["sby", "-f", "gf.sby", task], cwd=HERE, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, start_new_session=True)
    try:
        log, _ = proc.communicate(timeout=limit)
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGKILL)
        log, _ = proc.communicate()
        return "TIMEOUT", time.perf_counter() - start, log
    seconds = time.perf_counter() - start
    found = DONE.search(log)
    status = found.group(1) if found else "NO VERDICT"
    if status == "ERROR" and ENGINE_FAIL.search(log):
        status = "FAIL"
    return status, seconds, log


def unreached_covers(log: str) -> set:
    """Source lines of the cover statements the summary lists as unreached."""
    lines, in_list = set(), False
    for line in log.splitlines():
        if "unreached cover statements:" in line:
            in_list = True
            continue
        if in_list:
            found = re.search(r"gf_formal\.sv:(\d+)\.", line)
            if "summary:" in line and found and "reached cover statement" not in line:
                lines.add(int(found.group(1)))
            else:
                in_list = False
    return lines


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--record", action="store_true", help="write data/ch45/gf_formal.json")
    parser.add_argument("--limit", type=float, default=300.0, help="seconds before a task is stopped")
    parser.add_argument("--only", nargs="+", metavar="TASK", help="run only these tasks")
    args = parser.parse_args()
    if shutil.which("sby") is None:
        print("sby is not on the PATH")
        return 2
    covers = cover_lines()
    version = subprocess.run(["yosys", "-V"], capture_output=True, text=True).stdout.strip()
    print(version)
    print(f"SymbiYosys tasks for the GF(2^m) library: proofs on abc pdr, covers on smtbmc z3, "
          f"limit {args.limit:g} s")
    trouble, results = [], {}
    for task, want, note in TASKS:
        if args.only and task not in args.only:
            continue
        status, seconds, log = run_task(task, args.limit)
        ok = status in want.split("|")
        if task == "vacuous_cover_aes" and ok and unreached_covers(log) != set(covers):
            ok = False
        if task == "cover_aes" and ok and unreached_covers(log):
            ok = False
        verdict = "as expected" if ok else f"EXPECTED {want}"
        print(f"  {task:<20} {status:<7} {seconds:>7.1f} s  {verdict}  {note}", flush=True)
        results[task] = {"status": status, "seconds": round(seconds, 2), "expected": want}
        if not ok:
            trouble.append(f"{task}: {status}, expected {want}")
    if args.record and not trouble and not args.only:
        path = LAB / "data" / "ch45" / "gf_formal.json"
        record = {"yosys": version, "engine_prove": "abc pdr", "engine_cover": "smtbmc z3",
                  "limit_seconds": args.limit, "tasks": results}
        path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        print(f"wrote {path}")
    if trouble:
        for line in trouble:
            print(f"FAIL {line}")
        return 1
    print("Every task gave the expected verdict.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
