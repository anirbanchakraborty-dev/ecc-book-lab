"""Count the gates and the levels of the Chase decoder of hdl/chase/ with Yosys.

    python3 synth/synth_chase.py            # measure and compare with data/ch79/chase_gates.json
    python3 synth/synth_chase.py --write    # measure and write that record

Every circuit is mapped to two-input AND, OR and XOR gates, inverters and plain
D flip-flops, in the same way as in synth_soft.py. An enable or a reset is turned
into gates in front of the flip-flop. A level is one two-input gate, and inverters
are not counted as levels. The depth is the longest path from a flip-flop, an input
or a memory output to a flip-flop, an output or a memory input.

The two word memories of the whole decoder are left out of the gate count. Their
bits are listed on their own, and the time of a memory read is not in the depth.

The whole decoder is measured for P = 2, 3 and 4, and its parts as it uses them at
P = 3. The parts do not add up to the whole, because Yosys simplifies across their
borders and the control, the columns, the winner and the output are not parts.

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
HDL = LAB / "hdl"
DATA = LAB / "data" / "ch79" / "chase_gates.json"
FILES = ["gf/gf_pkg.sv", "gf/gf_sqr.sv", "gf/gf_mul.sv", "gf/gf_cmul.sv", "gf/gf_inv.sv",
         "soft/least_reliable.sv", "soft/gray_syndrome.sv",
         "chase/locator_sequence.sv", "chase/syndrome_extended.sv",
         "chase/two_error_decoder.sv", "chase/flip_weight.sv",
         "chase/word_memory.sv", "chase/chase_decoder.sv"]
DESIGNS = [
    ("chase_decoder", {"P": 2}),
    ("chase_decoder", {"P": 3}),
    ("chase_decoder", {"P": 4}),
    ("least_reliable", {"P": 3, "RW": 4, "IW": 5}),
    ("gray_syndrome", {"P": 3, "M": 11}),
    ("two_error_decoder", {}),
    ("flip_weight", {"P": 3}),
    ("syndrome_extended", {}),
    ("locator_sequence", {}),
]
CELL_NAMES = {"$_AND_": "and", "$_OR_": "or", "$_XOR_": "xor", "$_NOT_": "not", "$_DFF_P_": "flip_flops"}
MEMORY = "word_memory"


def netlist(top, parameters, folder):
    out = folder / "net.json"
    lines = [f"read_verilog -sv {name}" for name in FILES]
    if parameters:
        lines.append("chparam " + " ".join(f"-set {k} {v}" for k, v in parameters.items()) + f" {top}")
    lines += [
        f"blackbox {MEMORY}",
        f"synth -flatten -noabc -top {top}",
        "dfflegalize -cell $_DFF_P_ x",
        "simplemap",
        "abc -g AND,OR,XOR -script +strash;balance,-x;map",
        "opt_clean",
        "delete t:$scopeinfo",
        f"write_json {out}",
    ]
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
    driver, ends, memory_bits = {}, [], 0
    for cell in net["cells"].values():
        if cell["type"].lstrip("\\") == MEMORY:
            memory_bits += 64 * len(cell["connections"]["write_data"])
            for pin in ("write", "write_at", "write_data", "read_at"):
                ends += cell["connections"][pin]
            continue
        if cell["type"] not in CELL_NAMES:
            sys.exit(f"unexpected cell {cell['type']}")
        kind = CELL_NAMES[cell["type"]]
        count[kind] += 1
        pins = {p: bits[0] for p, bits in cell["connections"].items()}
        if kind == "flip_flops":
            ends.append(pins["D"])
        else:
            driver[pins["Y"]] = (kind, [b for p, b in pins.items() if p != "Y"])
    for port in net["ports"].values():
        if port["direction"] == "output":
            ends += port["bits"]
    known = {}

    def depth(bit):
        if bit not in driver:
            return 0
        if bit not in known:
            kind, inputs = driver[bit]
            known[bit] = max(depth(b) for b in inputs) + (kind != "not")
        return known[bit]

    return {"two_input": count["and"] + count["or"] + count["xor"], **count,
            "depth": max(depth(b) for b in ends), "memory_bits": memory_bits}


def main():
    sys.setrecursionlimit(10000)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch79/chase_gates.json")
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
              f"NOT {found['not']}, flip-flops {found['flip_flops']}, depth {found['depth']}, "
              f"memory bits {found['memory_bits']}")
    record = {"tool": version, "designs": results}
    if write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(record, indent=2) + "\n")
        print("wrote data/ch79/chase_gates.json")
        return
    if not DATA.exists():
        print("data/ch79/chase_gates.json is missing")
        sys.exit(1)
    stored = json.loads(DATA.read_text())
    if stored["designs"] != results:
        print("data/ch79/chase_gates.json DIFFERS")
        sys.exit(1)
    print("data/ch79/chase_gates.json agrees" + ("" if stored["tool"] == version else f", written with {stored['tool']}"))


if __name__ == "__main__":
    main()
