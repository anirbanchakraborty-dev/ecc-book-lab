"""Count the gates and the levels of the circuits of hdl/soft/ with Yosys.

    python3 synth/synth_soft.py            # measure and compare with data/ch77/soft_gates.json
    python3 synth/synth_soft.py --write    # measure and write that record

Every circuit is mapped to two-input AND, OR and XOR gates, inverters and plain
D flip-flops, in the same way as in synth_majority.py. An enable or a reset is
turned into gates in front of the flip-flop. A level is one two-input gate, and
inverters are not counted as levels. The depth is the longest path from a
flip-flop or an input to a flip-flop or an output.

The two pattern generators are measured for syndromes of 4, 8 and 16 bits. The
least-reliable-positions circuit is measured with 2, 4 and 6 cells, and the
combiner with a stored sum of 5 and of 6 bits.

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
HDL = LAB / "hdl" / "soft"
DATA = LAB / "data" / "ch77" / "soft_gates.json"
DESIGNS = [
    ("least_reliable", {"P": 2}),
    ("least_reliable", {"P": 4}),
    ("least_reliable", {"P": 6}),
    ("gray_syndrome", {"M": 4}),
    ("count_syndrome", {"M": 4}),
    ("gray_syndrome", {"M": 8}),
    ("count_syndrome", {"M": 8}),
    ("gray_syndrome", {"M": 16}),
    ("count_syndrome", {"M": 16}),
    ("saturating_combiner", {"S": 5}),
    ("saturating_combiner", {"S": 6}),
]
CELL_NAMES = {"$_AND_": "and", "$_OR_": "or", "$_XOR_": "xor", "$_NOT_": "not", "$_DFF_P_": "flip_flops"}


def netlist(top, parameters, folder):
    out = folder / "net.json"
    sets = " ".join(f"-set {k} {v}" for k, v in parameters.items())
    script = "; ".join([
        f"read_verilog -sv {top}.sv",
        f"chparam {sets} {top}",
        f"synth -flatten -noabc -top {top}",
        "dfflegalize -cell $_DFF_P_ x",
        "simplemap",
        "abc -g AND,OR,XOR -script +strash;balance,-x;map",
        "opt_clean",
        "delete t:$scopeinfo",
        f"write_json {out}",
    ])
    # the abc script holds semicolons, so the commands go in as a file with one per line
    file = folder / "run.ys"
    file.write_text(script.replace("; ", "\n") + "\n")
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
    driver, ends = {}, []
    for cell in net["cells"].values():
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

    return {"two_input": count["and"] + count["or"] + count["xor"], **count, "depth": max(depth(b) for b in ends)}


def main():
    sys.setrecursionlimit(10000)
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch77/soft_gates.json")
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
              f"NOT {found['not']}, flip-flops {found['flip_flops']}, depth {found['depth']}")
    record = {"tool": version, "designs": results}
    if write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(record, indent=2) + "\n")
        print("wrote data/ch77/soft_gates.json")
        return
    if not DATA.exists():
        print("data/ch77/soft_gates.json is missing")
        sys.exit(1)
    stored = json.loads(DATA.read_text())
    if stored["designs"] != results:
        print("data/ch77/soft_gates.json DIFFERS")
        sys.exit(1)
    print("data/ch77/soft_gates.json agrees" + ("" if stored["tool"] == version else f", written with {stored['tool']}"))


if __name__ == "__main__":
    main()
