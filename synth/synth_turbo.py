"""Count the gates of the SISO unit of "Project: A Max-Log-MAP SISO Decoder".

Yosys maps the unit and its two parts in hdl/turbo/ to two-input AND, OR and XOR gates, inverters and
D flip-flops, optimized by ABC with its default script in Yosys's place, as synth_viterbi_decoder.py
does. The two memories stay memories: two_port_bank is read as a black box and counted in bits. For
each design the script counts the cells, and the depth is the largest number of two-input gates on a
path from a register, a memory output or an input to a register, a memory input or an output. For the
unit it also gives the depth of the two loops, from the registers of the state metrics through one
step back to the same registers. Inverters count as gates of their own and not in the depth. These
are counts of generic gates and no areas or times of a real process.

The record is data/ch99/gates.json. Without options the script runs everything again and compares the
result with the record, and with --write it replaces the record. It needs Yosys on the PATH. It exits 0
when everything agrees, 1 when something differs and 2 when Yosys is missing.
"""

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
HDL = LAB / "hdl" / "turbo"
DATA = LAB / "data" / "ch99" / "gates.json"
FILES = "metric_step.sv extrinsic_value.sv siso_unit.sv"
DESIGNS = [
    ("siso_unit", {}),
    ("siso_unit", {"W": 12}),
    ("metric_step", {}),
    ("extrinsic_value", {}),
]
CELL_NAMES = {"$_AND_": "and", "$_OR_": "or", "$_XOR_": "xor", "$_NOT_": "not", "$_DFF_P_": "flip_flops"}


def netlist(top, parameters, folder):
    out = folder / "net.json"
    sets = " ".join(f"-set {k} {v}" for k, v in parameters.items())
    # the abc script holds semicolons, so the commands go in as a file with one per line
    lines = ["read_verilog -sv -lib two_port_bank.sv",
             f"read_verilog -sv {FILES}",
             *([f"chparam {sets} {top}"] if sets else []),
             f"synth -flatten -noabc -top {top}",
             "dfflegalize -cell $_DFF_P_ x",
             "simplemap",
             "abc -g AND,OR,XOR -script +strash;balance,-x;map",
             "opt_clean",
             "delete t:$scopeinfo",
             f"write_json {out}"]
    file = folder / "run.ys"
    file.write_text("\n".join(lines) + "\n")
    done = subprocess.run(["yosys", "-q", "-s", str(file)], cwd=HDL, capture_output=True, text=True)
    if done.returncode:
        sys.exit("Yosys failed:\n" + done.stdout + done.stderr)
    modules = json.loads(out.read_text())["modules"]
    tops = [m for m in modules.values() if int(m["attributes"].get("top", "0"), 2)]
    if len(tops) != 1:
        sys.exit("the top module was not found")
    return tops[0]


def measure(net):
    count = dict.fromkeys(CELL_NAMES.values(), 0)
    driver, ends, memory, flops = {}, [], [], {}
    for cell in net["cells"].values():
        if cell["type"] == "two_port_bank":
            sizes = {k: int(v, 2) for k, v in cell["parameters"].items()}
            memory.append(sizes["WIDTH"] * sizes["WORDS"])
            for port, bits in cell["connections"].items():
                if port != "q":
                    ends += bits
            continue
        if cell["type"] not in CELL_NAMES:
            sys.exit(f"unexpected cell {cell['type']}")
        kind = CELL_NAMES[cell["type"]]
        count[kind] += 1
        pins = {p: bits[0] for p, bits in cell["connections"].items()}
        if kind == "flip_flops":
            ends.append(pins["D"])
            flops[pins["Q"]] = pins["D"]
        else:
            driver[pins["Y"]] = (kind, [b for p, b in pins.items() if p != "Y"])
    for port in net["ports"].values():
        if port["direction"] == "output":
            ends += port["bits"]

    def longest(targets, sources):
        """The most two-input gates on a path to a target, from any bit or from the sources alone."""
        known = {}

        def depth(bit):
            if bit not in driver:
                return 0 if sources is None or bit in sources else -1000
            if bit not in known:
                kind, inputs = driver[bit]
                known[bit] = max(map(depth, inputs)) + (kind != "not")
            return known[bit]
        return max(map(depth, targets))

    found = {"two_input": count["and"] + count["or"] + count["xor"], **count, "memory_bits": sorted(memory),
             "depth": longest(ends, None)}
    for name in ("alpha_q", "beta_q"):
        bits = {b for b in net["netnames"].get(name, {"bits": []})["bits"] if b in flops}
        if bits:
            found[f"{name}_bits"] = len(bits)
            found[f"{name}_loop"] = longest([flops[b] for b in bits], bits)
    return found


def main():
    sys.setrecursionlimit(10000)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch99/gates.json")
    write = parser.parse_args().write
    if shutil.which("yosys") is None:
        print("yosys is not installed")
        sys.exit(2)
    version = subprocess.run(["yosys", "-V"], capture_output=True, text=True).stdout.split(" (")[0].strip()
    results = {}
    for top, parameters in DESIGNS:
        with tempfile.TemporaryDirectory() as name:
            found = measure(netlist(top, parameters, Path(name)))
        label = top + "".join(f" {k}={v}" for k, v in parameters.items())
        results[label] = found
        print(f"{label}: " + "  ".join(f"{k} {v}" for k, v in found.items()))
    record = {"tool": version, "designs": results}
    if write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(record, indent=2) + "\n")
        print("wrote data/ch99/gates.json")
        return
    if not DATA.exists():
        print("data/ch99/gates.json is missing")
        sys.exit(1)
    stored = json.loads(DATA.read_text())
    if stored["designs"] != results:
        print("data/ch99/gates.json DIFFERS")
        sys.exit(1)
    print("data/ch99/gates.json agrees"
          + ("" if stored["tool"] == version else f", written with {stored['tool']}"))


if __name__ == "__main__":
    main()
