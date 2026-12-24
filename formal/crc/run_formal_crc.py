"""Prove the generated CRC modules against bit-serial division, and check every verdict.

Each task writes a SymbiYosys file and its work folder in a temporary directory,
so nothing is left behind. The checks:

    step      crc_step_formal.sv, the step equals BITS turns of the shift
              register for every register and every word
    units     the same, with the inputs held to zero and the vectors with a
              single 1. The step is made of XOR gates alone, so this fixes it
              for every input (the theorem "One Bit at a Time")
    trim8 ... crc_step_formal.sv, a trimming stage undoes its own zero bits,
              for the same single-1 inputs
    module    crc_module_formal.sv, the whole module against a serial reference
              over every sequence of beats
    cover     two messages finished on neighbouring clocks can happen

A step on a wide word may run out of time, because a proof engine handles long
XOR sums badly. Those tasks have the verdict PASS or TIMEOUT and are recorded as
they come out. The faulty modules are written by gen_crc.py into the temporary
directory, and every one of them must fail, except the one whose wrong
polynomial is handed to both sides.

With --record it writes data/ch57/crc_formal.json, which the chapter's numbers
script reads. With --only it runs the named tasks and nothing else.

From "Project: Parallel CRC Generator" in Error Correction Coding.
Usage: python3 formal/crc/run_formal_crc.py [--record] [--limit SECONDS] [--only TASK ...]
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
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAB = HERE.parent.parent
sys.path.insert(0, str(LAB / "hdl" / "crc"))
sys.dont_write_bytecode = True
import gen_crc  # noqa: E402

DONE = re.compile(r"DONE \((PASS|FAIL|ERROR|UNKNOWN|TIMEOUT), rc=(\d+)\)")
ENGINE_FAIL = re.compile(r"engine_\d+ \([^)]*\) returned FAIL")
DESIGNS = {spec.name: spec for spec in gen_crc.DESIGNS}
CRC32C = 0x1EDC6F41


def tasks() -> list:
    """(name, design, check, fault, expected verdict)."""
    out = []
    for name in ("crc5_token_d4", "crc5_usb_d11", "crc8_smbus_d16", "crc32_d8"):
        out.append((f"step_{name}", name, "step", "none", "PASS"))
    for name in ("crc8_smbus_d32", "crc16_t10dif_d32", "crc32_d64"):
        out.append((f"step_{name}", name, "step", "none", "PASS|TIMEOUT"))
    for name, spec in DESIGNS.items():
        out.append((f"units_{name}", name, "units", "none", "PASS"))
        for k in range(gen_crc.stages(spec)):
            if name not in ("crc32_d64_rows", "crc32_d64_ahead"):
                out.append((f"trim{8 << k}_{name}", name, f"trim{8 << k}", "none", "PASS"))
    for name in ("crc5_token_d4", "crc5_usb_d11", "crc8_smbus_d16", "crc32_d8"):
        out.append((f"module_{name}", name, "module", "none", "PASS"))
        out.append((f"cover_{name}", name, "cover", "none", "PASS"))
    out += [
        ("fault_term", "crc32_d64", "units", "term", "FAIL"),
        ("fault_lane", "crc32_d64", "units", "lane", "FAIL"),
        ("fault_trim", "crc32_d64", "trim16", "trim", "FAIL"),
        ("fault_mask", "crc8_smbus_d16", "module", "mask", "FAIL"),
        ("fault_poly", "crc32_d64", "units", "poly", "FAIL"),
        ("fault_poly_both", "crc32_d64", "units_both", "poly", "PASS"),
    ]
    return out


def sby_text(spec, check: str) -> str:
    """The SymbiYosys file of one task. The sources lie beside it."""
    n, r = spec.name, spec.r
    poly = CRC32C if check == "units_both" else spec.poly
    params = {"R": r, "POLY": f"{r}'h{poly:X}", "REFIN": int(spec.refin), "REFOUT": int(spec.refout),
              "UNIT": gen_crc.unit(spec)}
    if check in ("module", "cover"):
        top = "crc_module_formal"
        init = gen_crc.reflect(spec.init, r) if spec.refout else spec.init
        stages = gen_crc.stages(spec)
        params |= {"INIT": f"{r}'h{init:X}", "XOROUT": f"{r}'h{spec.xorout:X}",
                   "LANES": gen_crc.lanes(spec), "EW": gen_crc.empty_bits(spec),
                   "LATENCY": 1 + stages + int(spec.ahead)}
        defines = f"-DMODULE={n}" + (" -DCOVER" if check == "cover" else "")
    else:
        top = "crc_step_formal"
        params |= {"BITS": int(check[4:]) if check.startswith("trim") else spec.bits,
                   "UNITS": int(check != "step")}
        if check.startswith("trim"):
            defines = f"-DTRIM_MODULE={n}_{check}"
        elif spec.ahead:
            defines = f"-DDATA_MODULE={n}_data -DLOOP_MODULE={n}_loop"
        else:
            defines = f"-DSTEP_MODULE={n}_step"
    sets = " ".join(f"-set {k} {v}" for k, v in params.items())
    cover = check == "cover"
    return "\n".join([
        "[options]", "mode cover" if cover else "mode prove", "depth 12" if cover else "depth 2",
        "[engines]", "smtbmc z3" if cover else "abc pdr",
        "[script]", f"read -formal {defines} {top}.sv", f"read -formal crc_serial.sv {n}.sv",
        f"chparam {sets} {top}", f"prep -top {top}",
        "[files]", f"{top}.sv", "crc_serial.sv", f"{n}.sv", ""])


def run_task(work: Path, spec, check: str, fault: str, limit: float) -> tuple:
    """Run one task in its own folder and return (verdict, seconds, log). Past the limit it is killed."""
    work.mkdir()
    for source in (HERE / "crc_step_formal.sv", HERE / "crc_module_formal.sv",
                   LAB / "hdl" / "crc" / "crc_serial.sv"):
        shutil.copy(source, work)
    if fault == "none":
        shutil.copy(LAB / "hdl" / "crc" / f"{spec.name}.sv", work)
    else:
        (work / f"{spec.name}.sv").write_text(gen_crc.write(spec, gen_crc.Equations(spec, fault)))
    (work / "crc.sby").write_text(sby_text(spec, check))
    start = time.perf_counter()
    proc = subprocess.Popen(["sby", "-f", "crc.sby"], cwd=work, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, start_new_session=True)
    try:
        log, _ = proc.communicate(timeout=limit)
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGKILL)
        log, _ = proc.communicate()
        return "TIMEOUT", time.perf_counter() - start, log
    seconds = time.perf_counter() - start
    found = DONE.search(log)
    verdict = found.group(1) if found else "NO VERDICT"
    if verdict == "ERROR" and ENGINE_FAIL.search(log):
        verdict = "FAIL"
    return verdict, seconds, log


def version(*command) -> str:
    return subprocess.run(command, capture_output=True, text=True).stdout.strip().splitlines()[0]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--record", action="store_true", help="write data/ch57/crc_formal.json")
    parser.add_argument("--limit", type=float, default=120.0, help="seconds before a task is stopped")
    parser.add_argument("--only", nargs="+", metavar="TASK", help="run only these tasks")
    args = parser.parse_args()
    unknown = set(args.only or []) - {task[0] for task in tasks()}
    if unknown:
        parser.error("no such task: " + " ".join(sorted(unknown)))
    if shutil.which("sby") is None:
        print("sby is not on the PATH")
        return 2
    tools = {"yosys": version("yosys", "-V"), "sby": version("sby", "--version"),
             "z3": version("z3", "--version")}
    print(", ".join(tools.values()))
    print(f"proofs on abc pdr, covers on smtbmc z3, limit {args.limit:g} s")
    trouble, results = [], {}
    with tempfile.TemporaryDirectory() as tmp:
        for name, design, check, fault, want in tasks():
            if args.only and name not in args.only:
                continue
            verdict, seconds, log = run_task(Path(tmp) / name, DESIGNS[design], check, fault, args.limit)
            ok = verdict in want.split("|")
            print(f"  {name:<24} {verdict:<8} {seconds:>6.1f} s  "
                  f"{'as expected' if ok else 'EXPECTED ' + want}", flush=True)
            results[name] = {"design": design, "check": check, "fault": fault, "verdict": verdict,
                             "seconds": round(seconds, 1), "expected": want}
            if not ok:
                trouble.append(name)
                if args.only:
                    print(log[-3000:])
    if trouble:
        print("UNEXPECTED: " + ", ".join(trouble))
        return 1
    if args.record and not args.only:
        path = LAB / "data" / "ch57" / "crc_formal.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(tools | {"limit_seconds": args.limit, "tasks": results}, indent=1) + "\n",
                        encoding="utf-8")
        print(f"wrote {path.relative_to(LAB)}")
    print("Every task gave the expected verdict.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
