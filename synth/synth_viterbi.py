"""Count the gates and the levels of the circuits of hdl/viterbi/ with Yosys.

    python3 synth/synth_viterbi.py            # measure and compare with data/ch86/viterbi_gates.json
    python3 synth/synth_viterbi.py --write    # measure and write that record

Every circuit is mapped to two-input AND, OR and XOR gates, inverters and plain
D flip-flops, in the same way as in synth_soft.py. An enable or a reset is
turned into gates in front of the flip-flop. A level is one two-input gate, and
inverters are not counted as levels. The depth is the longest path from a
flip-flop or an input to a flip-flop or an output. The loop is the longest path
from a flip-flop that holds a path metric back to such a flip-flop, and it is
measured in the two arrays only. The adders have the form that Yosys gives them
when no option asks for another.

The program exits with 0 when the measurement agrees with the record, 1 when it
does not, and 2 when Yosys is missing.
"""

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
HDL = LAB / "hdl" / "viterbi"
DATA = LAB / "data" / "ch86" / "viterbi_gates.json"
SOURCES = ("branch_metrics.sv", "acs2.sv", "acs4.sv", "path_metrics2.sv", "path_metrics4.sv")
SMALL = {"M": 2, "G1": 5, "G2": 7}
DESIGNS = [
    ("branch_metrics", {"Q": 3}),
    ("branch_metrics", {"Q": 4}),
    ("acs2", {"W": 6, "B": 3}),
    ("acs2", {"W": 7, "B": 3}),
    ("acs2", {"W": 8, "B": 4}),
    ("acs2", {"W": 9, "B": 5}),
    ("acs4", {"W": 6, "B": 4, "PARALLEL": 1}),
    ("acs4", {"W": 6, "B": 4, "PARALLEL": 0}),
    ("acs4", {"W": 8, "B": 5, "PARALLEL": 1}),
    ("acs4", {"W": 8, "B": 5, "PARALLEL": 0}),
    ("path_metrics2", {**SMALL, "Q": 3, "W": 5}),
    ("path_metrics2", {"Q": 3, "W": 6}),
    ("path_metrics2", {"Q": 4, "W": 8}),
    ("path_metrics4", {"Q": 3, "W": 6, "PARALLEL": 1}),
    ("path_metrics4", {"Q": 3, "W": 6, "PARALLEL": 0}),
    ("path_metrics4", {"Q": 4, "W": 8, "PARALLEL": 1}),
    ("path_metrics4", {"Q": 4, "W": 8, "PARALLEL": 0}),
]
CELL_NAMES = {"$_AND_": "and", "$_OR_": "or", "$_XOR_": "xor", "$_NOT_": "not", "$_DFF_P_": "flip_flops"}


def netlist(top, parameters, folder):
    out = folder / "net.json"
    sets = " ".join(f"-set {k} {v}" for k, v in parameters.items())
    # the abc script holds semicolons, so the commands go in as a file with one per line
    lines = [f"read_verilog -sv {' '.join(SOURCES)}",
             f"chparam {sets} {top}",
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
    driver, ends, held = {}, [], []
    metrics = set(net["ports"]["metrics"]["bits"]) if "ready" in net["ports"] else set()
    for cell in net["cells"].values():
        if cell["type"] not in CELL_NAMES:
            sys.exit(f"unexpected cell {cell['type']}")
        kind = CELL_NAMES[cell["type"]]
        count[kind] += 1
        pins = {p: bits[0] for p, bits in cell["connections"].items()}
        if kind == "flip_flops":
            ends.append(pins["D"])
            if pins["Q"] in metrics:
                held.append(pins["D"])
        else:
            driver[pins["Y"]] = (kind, [b for p, b in pins.items() if p != "Y"])
    for port in net["ports"].values():
        if port["direction"] == "output":
            ends += port["bits"]

    def longest(finishes, starts):
        """The most two-input gates on a path to one of the finishes, from the given bits or from any."""
        known = {}

        def depth(bit):
            if starts is not None and bit in starts:
                return 0
            if bit not in driver:
                return 0 if starts is None else None
            if bit not in known:
                kind, inputs = driver[bit]
                before = [d for d in map(depth, inputs) if d is not None]
                known[bit] = max(before) + (kind != "not") if before else None
            return known[bit]

        return max(d for d in map(depth, finishes) if d is not None)

    found = {"two_input": count["and"] + count["or"] + count["xor"], **count, "depth": longest(ends, None)}
    if held:
        if len(held) != len(metrics):
            sys.exit("a path metric bit has no flip-flop of its own")
        found["loop"] = longest(held, metrics)
    return found


def main():
    sys.setrecursionlimit(10000)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch86/viterbi_gates.json")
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
        print(f"{label}: two-input {found['two_input']} (AND {found['and']}, OR {found['or']}, XOR {found['xor']}), "
              f"NOT {found['not']}, flip-flops {found['flip_flops']}, depth {found['depth']}"
              + (f", loop {found['loop']}" if "loop" in found else ""))
    record = {"tool": version, "designs": results}
    if write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(record, indent=2) + "\n")
        print("wrote data/ch86/viterbi_gates.json")
        return
    if not DATA.exists():
        print("data/ch86/viterbi_gates.json is missing")
        sys.exit(1)
    stored = json.loads(DATA.read_text())
    if stored["designs"] != results:
        print("data/ch86/viterbi_gates.json DIFFERS")
        sys.exit(1)
    print("data/ch86/viterbi_gates.json agrees"
          + ("" if stored["tool"] == version else f", written with {stored['tool']}"))


if __name__ == "__main__":
    main()
