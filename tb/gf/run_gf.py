"""Build the GF(2^m) bench with Verilator, run it on every field, and check the counts.

The reference model tb/gf/gf_model.py first checks itself and writes the hex
files. Each run below then builds tb/gf/gf_bench.sv with one set of parameters,
runs it, reads its RESULT line and compares every count with what the model
predicts:

  gf16          m = 4,  x^4 + x + 1 (0x13), every pair and element, no mismatch
  gf32          m = 5,  x^5 + x^2 + 1 (0x25), every pair and element, no mismatch
  aes           m = 8,  0x11B, every pair and element, no mismatch
  raid6         m = 8,  0x11D, every pair and element, no mismatch
  aes_bug       m = 8,  0x11B with the planted fault in gf_mul_school.sv,
                which must fail on exactly the pairs with a_0 = b_0 = 1
  wrong_poly    the library built for 0x11B but checked against the 0x11D
                files, as a design that ignored its POLY parameter would be,
                which must fail on exactly the pairs the model counts
  wide16        m = 16, 0x1100B, 2^24 sampled pairs, timed
  wide32        m = 32, 0x10000008D, 2^24 sampled pairs, timed

With --record it also writes data/ch45/gf_bench.json, the file the chapter's
numbers script reads.

From "Project: GF Arithmetic Library" in Error Correction Coding.
Usage: python3 tb/gf/run_gf.py [--record]
Needs Verilator 5 on the PATH. Python 3.10 or later, standard library only.
"""

import argparse
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import gf_model  # noqa: E402

SOURCES = [os.path.join(ROOT, "hdl", "gf", f) for f in
           ("gf_pkg.sv", "gf_mul.sv", "gf_mul_school.sv", "gf_sqr.sv", "gf_cmul.sv", "gf_inv.sv")]
SOURCES.append(os.path.join(HERE, "gf_bench.sv"))
BUILD = os.path.join(HERE, "sim_build")
VECTORS = os.path.join(BUILD, "vectors")
RESULT = re.compile(r"RESULT (.*)$", re.M)


def build(name: str, params: dict) -> str:
    out = os.path.join(BUILD, name)
    shutil.rmtree(out, ignore_errors=True)
    cmd = ["verilator", "--binary", "--timing", "-Wall", "--top-module", "gf_bench", "--Mdir", out,
           "-o", "gf_bench", "-j", "0"]
    cmd += [f"-G{k}={v}" for k, v in params.items()]
    proc = subprocess.run(cmd + SOURCES, capture_output=True, text=True)
    if proc.returncode != 0:
        sys.stderr.write(proc.stdout + proc.stderr)
        raise SystemExit(f"{name}: Verilator build failed")
    return os.path.join(out, "gf_bench")


def run(binary: str, files: dict | None) -> tuple:
    args = [binary] + ([f"+{op}={path}" for op, path in files.items()] if files else [])
    start = time.perf_counter()
    proc = subprocess.run(args, capture_output=True, text=True)
    seconds = time.perf_counter() - start
    found = RESULT.search(proc.stdout)
    if proc.returncode != 0 or not found:
        sys.stderr.write(proc.stdout + proc.stderr)
        raise SystemExit(f"{binary}: no RESULT line")
    counts = {}
    for item in found.group(1).split():
        k, v = item.split("=")
        counts[k] = v if k == "poly" else int(v)
    return counts, seconds


def sv_hex(v: int) -> str:
    return f"64'h{v:X}"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--record", action="store_true", help="write data/ch45/gf_bench.json")
    args = parser.parse_args()
    if shutil.which("verilator") is None:
        print("verilator is not on the PATH")
        return 2
    version = subprocess.run(["verilator", "--version"], capture_output=True, text=True).stdout.strip()
    print(version)

    tables = {}
    for name, (m, p, g) in gf_model.FIELDS.items():
        tables[name] = gf_model.check_field(name, m, p, g)
        tables[name]["files"] = gf_model.write_vectors(VECTORS, name, tables[name])
    print("reference model: every product, square, constant product and inverse agrees two or three ways")

    q = 1 << 8
    aes, raid = tables["aes"]["mul"], tables["raid6"]["mul"]
    wrong_poly = sum(1 for i in range(q * q) if aes[i] != raid[i])
    bug_pairs = sum(1 for a in range(q) for b in range(q) if a & b & 1)

    plan = [
        ("gf16", "gf16", tables["gf16"], 0, {}),
        ("gf32", "gf32", tables["gf32"], 0, {}),
        ("aes", "aes", tables["aes"], 0, {}),
        ("raid6", "raid6", tables["raid6"], 0, {}),
        ("aes_bug", "aes", tables["aes"], 1, {"mul_school_bad": bug_pairs}),
        ("wrong_poly", "aes", tables["raid6"], 0, {"mul_matrix_bad": wrong_poly, "mul_school_bad": wrong_poly}),
    ]
    runs, trouble = {}, False
    print(f"\n  {'run':<11} {'m':>2}  {'pairs':>8}  {'elems':>5}  {'matrix':>6}  {'school':>6}  {'sqr':>4}  "
          f"{'cmul':>4}  {'inv':>4}  {'a*inv':>5}  {'seconds':>7}  verdict")
    for run_name, build_as, check, bug, expect in plan:
        t = tables[build_as]
        binary = build(run_name, {"M": t["m"], "POLY": sv_hex(t["p"]), "G": sv_hex(t["g"]), "BUG": bug, "SELF": 0})
        counts, seconds = run(binary, check["files"])
        if run_name == "wrong_poly":
            # The squarer, constant multiplier and inverter are wrong for the other field too:
            # count what the model says they should get wrong and expect exactly that.
            other = tables["aes"]
            for op, key in (("sqr", "sqr_bad"), ("cmul", "cmul_bad"), ("inv", "inv_bad")):
                expect[key] = sum(1 for x, y in zip(other[op], check[op]) if x != y)
        want = {"pairs": (1 << t["m"]) ** 2, "elems": 1 << t["m"], "mul_matrix_bad": 0, "mul_school_bad": 0,
                "sqr_bad": 0, "cmul_bad": 0, "inv_bad": 0, "inv_check_bad": 0}
        want.update(expect)
        ok = all(counts[k] == v for k, v in want.items())
        trouble |= not ok
        runs[run_name] = {"m": t["m"], "poly": t["p"], "checked_against": check["p"], "bug": bug,
                          "counts": {k: counts[k] for k in want}, "seconds": round(seconds, 3)}
        print(f"  {run_name:<11} {t['m']:>2}  {counts['pairs']:>8}  {counts['elems']:>5}  "
              f"{counts['mul_matrix_bad']:>6}  {counts['mul_school_bad']:>6}  {counts['sqr_bad']:>4}  "
              f"{counts['cmul_bad']:>4}  {counts['inv_bad']:>4}  {counts['inv_check_bad']:>5}  {seconds:>7.3f}  "
              f"{'as predicted' if ok else 'NOT AS PREDICTED'}")

    print(f"\n  {'run':<11} {'m':>2}  {'pairs':>9}  {'school':>6}  {'a*inv':>5}  {'seconds':>7}  {'pairs/s':>11}")
    for name, (m, p) in gf_model.WIDE.items():
        run_name = "wide" + str(m)
        slice_a, span_b = 256, 65536
        binary = build(run_name, {"M": m, "POLY": sv_hex(p), "G": sv_hex(2), "BUG": 0, "SELF": 1,
                                  "SLICE": slice_a, "BSPAN": span_b})
        counts, seconds = run(binary, None)
        ok = counts["pairs"] == slice_a * span_b and counts["mul_school_bad"] == 0 and counts["inv_check_bad"] == 0
        trouble |= not ok
        runs[run_name] = {"m": m, "poly": p, "slice_a": slice_a, "span_b": span_b,
                          "counts": {k: counts[k] for k in ("pairs", "elems", "mul_school_bad", "inv_check_bad")},
                          "seconds": round(seconds, 3)}
        print(f"  {run_name:<11} {m:>2}  {counts['pairs']:>9}  {counts['mul_school_bad']:>6}  "
              f"{counts['inv_check_bad']:>5}  {seconds:>7.3f}  {counts['pairs'] / seconds:>11.0f}  "
              f"{'as predicted' if ok else 'NOT AS PREDICTED'}")

    if args.record and not trouble:
        path = os.path.join(ROOT, "data", "ch45", "gf_bench.json")
        record = {"verilator": version, "python": platform.python_version(), "machine": platform.machine(),
                  "system": platform.system(), "runs": runs}
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            json.dump(record, f, indent=2)
            f.write("\n")
        print(f"\nwrote {path}")
    print("\nevery count as predicted" if not trouble else "\nSOME COUNTS NOT AS PREDICTED")
    return 1 if trouble else 0


if __name__ == "__main__":
    sys.exit(main())
