#!/usr/bin/env python3
"""Prove that the retimed solver equals the plain one, clock for clock.

    python3 formal/rs/run_formal_rs_space.py            compare with data/ch71/formal.json
    python3 formal/rs/run_formal_rs_space.py --write    write that file

Each task runs SymbiYosys on rs_space_formal.sv by induction, so a PASS holds for
runs of any length. The planted faults are changes of a few characters in a copy
of rs_fast_solver.sv, and a task with a fault must not pass. FAIL means that the
tool found a run from reset that breaks a statement, and UNKNOWN that the
induction does not close. Exit status: 0 when every verdict is as listed, 1
otherwise, 2 when SymbiYosys is missing.

From "Lab: Decoder Design Space" in Error Correction Coding.
"""

import argparse
import json
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent.parent
DATA = LAB / "data" / "ch71" / "formal.json"
FILES = [LAB / "hdl" / "gf" / "gf_mul.sv", LAB / "hdl" / "rs" / "rs_solver.sv",
         LAB / "hdl" / "rs" / "rs_fast_solver.sv", LAB / "formal" / "rs" / "rs_space_formal.sv"]
JOIN = {f"p_{x}": f"plain.{x}" for x in
        ("delta", "theta", "gamma", "group", "round", "busy", "d0_kept", "swap_kept")}
JOIN |= {f"f_{x}": f"fast.{x}" for x in
         ("delta", "theta", "gamma", "group", "round", "busy", "d0", "swap", "d0_next",
          "at_first", "at_last")}

SMALL = {"M": 4, "POLY": "64'h13", "T": 2}
BYTE = {"M": 8, "POLY": "64'h11D", "T": 8}
CAUGHT = ("if (at_first) d0_next", "if (at_last) d0_next")
SIGN = ("d0_next != '0 && !k_new[$bits(k)-1]", "d0_next != '0")
TASKS = [                                     # name, parameters, fault
    ("RS(15,11), 3 cells", {**SMALL, "P": 3}, None),
    ("RS(15,11), 4 cells", {**SMALL, "P": 4}, None),
    *((f"RS(255,239), {p} cells", {**BYTE, "P": p}, None) for p in (2, 3, 4, 5, 7, 9, 13)),
    ("d0 caught at the wrong time", {**SMALL, "P": 3}, CAUGHT),
    ("sign of k ignored", {**SMALL, "P": 3}, SIGN),
]


def run(params, fault, log=False):
    top = "rs_space_formal"
    with tempfile.TemporaryDirectory() as tmp:
        for f in FILES:
            text = f.read_text()
            if fault and f.name == "rs_fast_solver.sv":
                if text.count(fault[0]) != 1:
                    sys.exit("the text of a fault is not in the file once")
                text = text.replace(*fault)
            (Path(tmp) / f.name).write_text(text)
        names = [f.name for f in FILES]
        lines = ["[options]", "mode prove", f"depth {20 if fault else 3}", "[engines]", "smtbmc bitwuzla", "[script]",
                 *(f"read -formal {f}" for f in names),
                 *(f"chparam -set {k} {v} {top}" for k, v in params.items()),
                 f"hierarchy -top {top}", "proc", "flatten",
                 f"select -module {top}", *(f"connect -set {k} {v}" for k, v in JOIN.items()),
                 "select -clear", "setattr -mod -unset keep_hierarchy *", "flatten", f"prep -top {top}","[files]", *names]
        (Path(tmp) / "task.sby").write_text("\n".join(lines) + "\n")
        start = time.time()
        got = subprocess.run(["sby", "-f", "task.sby"], cwd=tmp, capture_output=True, text=True)
        if log:
            print(got.stdout[-3000:])
        done = re.search(r"DONE \((\w+)", got.stdout)
        return done[1] if done else "ERROR", time.time() - start


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--only", help="one task by name, with the end of its log")
    args = ap.parse_args()
    if not shutil.which("sby"):
        print("SymbiYosys is not installed")
        sys.exit(2)
    if args.only:
        for name, params, fault in TASKS:
            if name == args.only:
                print(name, run(params, fault, log=True))
        return
    rows, bad = [], 0
    for name, params, fault in TASKS:
        verdict, seconds = run(params, fault)
        right = verdict == "PASS" if fault is None else verdict in ("FAIL", "UNKNOWN")
        bad += not right
        print(f"{'fault   ' if fault else 'solver  '} {name:30} {verdict:8} {seconds:6.1f} s"
              f"{'' if right else '   unexpected'}", flush=True)
        rows.append({"task": name, "fault": fault is not None, "verdict": verdict})
    print(f"{sum(not r['fault'] for r in rows)} proofs, {sum(r['fault'] for r in rows)} faults, "
          f"{bad} unexpected verdicts")
    if args.write and not bad:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text('{\n "engine": "smtbmc bitwuzla",\n "tasks": [\n'
                        + ",\n".join("  " + json.dumps(r) for r in rows) + "\n ]\n}\n")
        print(f"written to {DATA.relative_to(LAB)}")
    elif not args.write:
        same = json.loads(DATA.read_text())["tasks"] == rows
        print("the verdicts agree with" if same else "the verdicts differ from", DATA.relative_to(LAB))
        bad += not same
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
