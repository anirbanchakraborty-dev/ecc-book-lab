"""Simulate the (15,7) decoders of the chapter "Majority Logic and Finite-Geometry
Codes" in Error Correction Coding.

    python3 tb/majority/run_majority.py            # compare with the record
    python3 tb/majority/run_majority.py --write    # write data/ch74/majority_sim.json

The testbench drives the parallel majority decoder, the serial majority decoder
and the parallel table decoder with every codeword and every pattern of up to two
errors, 128 times 121 words, and then with every pattern of three errors.

A testbench that cannot fail proves nothing, so the runner also builds copies of
the sources with one planted fault each, in a temporary folder, and requires the
same bench to count wrong outputs in the decoder that carries the fault.

Needs Verilator 5. Exits 1 on any wrong output, on a planted fault that is not
caught or on a difference from the record, and 2 when Verilator is missing.
"""

import argparse
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent.parent
HDL = LAB / "hdl" / "majority"
BENCH = LAB / "tb" / "majority" / "majority15_bench.sv"
DATA = LAB / "data" / "ch74" / "majority_sim.json"
FILES = ("vote4.sv", "majority15_parallel.sv", "majority15_serial.sv", "table15_parallel.sv")

# name, file, text to replace, replacement, decoders in which the bench must find wrong outputs
FAULTS = (
    ("a vote that treats a tie as a yes", "vote4.sv",
     "(a[0] & a[1] & (a[2] | a[3])) | (a[2] & a[3] & (a[0] | a[1]))",
     "(a[0] & a[1]) | (a[2] & a[3]) | ((a[0] | a[1]) & (a[2] | a[3]))", ("parallel", "serial")),
    ("a vote that asks for all four", "vote4.sv",
     "(a[0] & a[1] & (a[2] | a[3])) | (a[2] & a[3] & (a[0] | a[1]))",
     "a[0] & a[1] & a[2] & a[3]", ("parallel", "serial")),
    ("a check that reads position s+2 for s+3", "majority15_parallel.sv",
     "word[(s + 3) % 15]", "word[(s + 2) % 15]", ("parallel",)),
    ("a vote wired to the wrong check", "majority15_parallel.sv",
     "fails[(i + 8) % 15]", "fails[(i + 7) % 15]", ("parallel",)),
    ("a register that feeds back the bit uncorrected", "majority15_serial.sv",
     "state[0] ^ flip, state[14:1]", "state[0], state[14:1]", ("serial",)),
    ("a serial check with one tap moved", "majority15_serial.sv",
     "state[9]  ^ state[11]", "state[9]  ^ state[10]", ("serial",)),
    ("a table built from the wrong polynomial", "table15_parallel.sv",
     "8'hD1", "8'hD3", ("table",)),
)


def build_and_run(sources: Path) -> dict:
    """Build the bench over the sources in a temporary folder, run it and read its two lines."""
    with tempfile.TemporaryDirectory() as tmp:
        cmd = ["verilator", "--binary", "--timing", "-Wall", "-Wno-DECLFILENAME", "-Wno-BLKSEQ",
               "-Wno-UNUSEDSIGNAL", "--top-module", "majority15_bench", "--Mdir", tmp,
               "-o", "bench", "-j", "0", *(str(sources / f) for f in FILES), str(BENCH)]
        got = subprocess.run(cmd, capture_output=True, text=True)
        if got.returncode:
            sys.exit(f"verilator could not build the bench:\n{got.stderr[:3000]}")
        out = subprocess.run([str(Path(tmp) / "bench")], capture_output=True, text=True).stdout
    # Verilator prints its own report after the bench, with run times in it, so only the two lines count.
    lines = [x for x in out.splitlines() if x.startswith(("words ", "triples "))]
    if len(lines) != 2:
        sys.exit(f"the bench printed {len(lines)} result lines instead of two:\n{out[:2000]}")
    return {name: int(value) for name, value in re.findall(r"(\w+) (\d+)", " ".join(lines))}


def main() -> int:
    args = argparse.ArgumentParser()
    args.add_argument("--write", action="store_true")
    write = args.parse_args().write
    if not shutil.which("verilator"):
        print("verilator is not installed")
        return 2

    bad = 0
    good = build_and_run(HDL)
    print(f"words with up to two errors: {good['words']}")
    for name in ("parallel", "serial", "table"):
        wrong = good[f"wrong_{name}"]
        print(f"  {name:9} wrong outputs {wrong}")
        bad += wrong != 0
    print(f"words with three errors: {good['triples']}")
    for name in ("parallel", "serial", "table"):
        print(f"  {name:9} brought back {good[f'right_{name}']}")

    caught = []
    print("planted faults, wrong outputs on the words with up to two errors")
    for name, file, old, new, where in FAULTS:
        with tempfile.TemporaryDirectory() as tmp:
            for f in FILES:
                shutil.copy(HDL / f, Path(tmp) / f)
            text = (HDL / file).read_text(encoding="utf-8")
            if text.count(old) != 1:
                sys.exit(f"FAIL the text to replace is not there once: {old}")
            (Path(tmp) / file).write_text(text.replace(old, new), encoding="utf-8")
            result = build_and_run(Path(tmp))
        counts = {d: result[f"wrong_{d}"] for d in ("parallel", "serial", "table")}
        ok = all((counts[d] > 0) == (d in where) for d in counts)
        bad += not ok
        caught.append({"fault": name, "file": file, "wrong": counts})
        print(f"  {'caught' if ok else 'FAIL  '} {name}: {counts}")

    record = {"totals": good, "faults": caught}
    if write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
        print(f"wrote {DATA.relative_to(LAB)}")
    elif json.loads(DATA.read_text(encoding="utf-8")) != record:
        print("FAIL the totals differ from the record")
        bad += 1
    else:
        print("the totals match the record")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
