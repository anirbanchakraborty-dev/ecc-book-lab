"""Count the gates and the levels of the complete Viterbi decoder of hdl/viterbi/ with Yosys.

    python3 synth/synth_viterbi_decoder.py            # measure and compare with data/ch89/decoder_gates.json
    python3 synth/synth_viterbi_decoder.py --write    # measure and write that record

The decoder and its parts are mapped to two-input AND, OR and XOR gates, inverters and plain D
flip-flops, in the same way as in synth_viterbi.py and synth_survivor.py, with the values that the
chapter uses. These are the generic cells of Yosys and no cell library, so no area in square
micrometres follows. An enable or a reset is turned into gates in front of the flip-flop.

The banks of decision_bank stay as they are. Their bits are counted from their parameters, and nothing
inside them is counted as a gate or a level. The buffer of the survivor memory is built from flip-flops.

A level is one two-input gate, and inverters are not counted as levels. depth is the longest path from
a flip-flop, a memory output or an input to a flip-flop, a memory input or an output. loop is the
longest path between two registers of path metrics, which are the flip-flops that Yosys names metrics.

path_metrics2, the array of chapter 86, is measured beside the new array for a comparison.

The program exits with 0 when the measurement agrees with the record, 1 when it does not, and 2 when
Yosys is missing.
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
DATA = LAB / "data" / "ch89" / "decoder_gates.json"
FILES = "branch_metrics.sv acs2.sv path_metrics2.sv path_metrics_block.sv survivor_traceback.sv viterbi_decoder.sv"
DESIGNS = [
    ("viterbi_decoder", {}),
    ("branch_metrics", {"Q": 4}),
    ("path_metrics_block", {}),
    ("path_metrics2", {"Q": 4, "W": 8}),
    ("survivor_traceback", {"M": 6, "DEPTH": 64}),
]
CELL_NAMES = {"$_AND_": "and", "$_OR_": "or", "$_XOR_": "xor", "$_NOT_": "not", "$_DFF_P_": "flip_flops"}


def netlist(top, parameters, folder):
    out = folder / "net.json"
    sets = " ".join(f"-set {k} {v}" for k, v in parameters.items())
    # the abc script holds semicolons, so the commands go in as a file with one per line
    lines = ["read_verilog -sv -lib decision_bank.sv",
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
    driver, ends, memory = {}, [], 0
    metric_bits = {b for name, n in net["netnames"].items()
                   if name.split(".")[-1].split("[")[0] == "metrics" for b in n["bits"]}
    metric_ends = []
    for cell in net["cells"].values():
        if cell["type"] == "decision_bank":
            sizes = {k: int(v, 2) for k, v in cell["parameters"].items()}
            memory += sizes["WIDTH"] * sizes["WORDS"]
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
            if pins["Q"] in metric_bits:
                metric_ends.append(pins["D"])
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

    found = {"two_input": count["and"] + count["or"] + count["xor"], **count, "memory_bits": memory,
             "depth": longest(ends, None)}
    if metric_ends:
        found["metric_registers"] = len(metric_ends)
        found["loop"] = longest(metric_ends, metric_bits)
    return found


def main():
    sys.setrecursionlimit(10000)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch89/decoder_gates.json")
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
              f"NOT {found['not']}, flip-flops {found['flip_flops']}, memory bits {found['memory_bits']}, "
              f"depth {found['depth']}" + (f", loop {found['loop']}" if "loop" in found else ""))
    record = {"tool": version, "designs": results}
    if write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(record, indent=2) + "\n")
        print("wrote data/ch89/decoder_gates.json")
        return
    if not DATA.exists():
        print("data/ch89/decoder_gates.json is missing")
        sys.exit(1)
    stored = json.loads(DATA.read_text())
    if stored["designs"] != results:
        print("data/ch89/decoder_gates.json DIFFERS")
        sys.exit(1)
    print("data/ch89/decoder_gates.json agrees"
          + ("" if stored["tool"] == version else f", written with {stored['tool']}"))


if __name__ == "__main__":
    main()
