"""Simulate the Karatsuba and digit-serial multipliers of the area and delay lab.

Builds tb/gf/gf_lab_bench.sv with Verilator once per field and digit size and
runs it. The three smaller fields try every pair of operands, and the two wide
fields try 100,000 random pairs. A last run builds the multipliers for 0x11B
while the bench reduces by 0x11D, and it must find wrong products, which shows
that the bench can fail.

From "Lab: Area and Delay of GF Multipliers" in Error Correction Coding.
Usage: python3 tb/gf/run_gf_lab.py
Needs Verilator 5 on the PATH. Python 3.10 or later, standard library only.
"""

import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
HDL = HERE.parent.parent / "hdl" / "gf"
SOURCES = [HDL / f for f in ("gf_pkg.sv", "gf_mul_kara.sv", "gf_mul_digit_step.sv", "gf_mul_digit.sv")]
SOURCES.append(HERE / "gf_lab_bench.sv")
RUNS = [("gf16", 4, 0x13, (1, 2, 4), True), ("aes", 8, 0x11B, (1, 2, 4, 8), True),
        ("raid6", 8, 0x11D, (1, 2, 4, 8), True), ("wide16", 16, 0x1100B, (2, 4), False),
        ("wide32", 32, 0x10000008D, (4, 8), False)]


def simulate(work: Path, m: int, poly: int, d: int, full: bool, ref: int) -> dict:
    out = work / f"m{m}_{poly:x}_{ref:x}_{d}"
    cmd = ["verilator", "--binary", "--timing", "-j", "0", "-Wno-fatal", "-Wno-lint",
           "--top-module", "gf_lab_bench", "--Mdir", str(out), f"-GM={m}", f"-GPOLY=64'h{poly:x}",
           f"-GREF=64'h{ref:x}", f"-GD={d}", f"-GFULL=1'b{int(full)}", *map(str, SOURCES)]
    built = subprocess.run(cmd, capture_output=True, text=True)
    if built.returncode:
        sys.exit(built.stderr[-2000:])
    run = subprocess.run([str(out / "Vgf_lab_bench")], capture_output=True, text=True, check=True)
    line = re.search(r"RESULT (.*)", run.stdout)
    if not line:
        sys.exit(f"no RESULT line: {run.stdout[-500:]}")
    return {k: int(v) for k, v in (f.split("=") for f in line.group(1).split())}


def main() -> None:
    if not shutil.which("verilator"):
        sys.exit("Verilator is not on the PATH")
    failed = 0
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name, m, poly, digits, full in RUNS:
            for d in digits:
                r = simulate(work, m, poly, d, full, poly)
                ok = r["pairs"] == (4 ** m if full else 100000) and not (r["kara"] or r["digit"] or r["clocks"])
                failed += not ok
                print(f"{'ok  ' if ok else 'FAIL'}  {name:6} D = {d}: {r['pairs']} pairs, wrong products "
                      f"{r['kara']} Karatsuba, {r['digit']} digit-serial, wrong clock counts {r['clocks']}")
        r = simulate(work, 8, 0x11B, 2, True, 0x11D)
        ok = r["kara"] > 0 and r["kara"] == r["digit"]
        failed += not ok
        print(f"{'ok  ' if ok else 'FAIL'}  wrong polynomial: {r['kara']} of {r['pairs']} products reported wrong")
    print("all runs passed" if not failed else f"{failed} runs failed")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
