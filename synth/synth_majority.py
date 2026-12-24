"""Count the gates of the (15,7) decoders of the chapter "Majority Logic and
Finite-Geometry Codes" in Error Correction Coding.

    python3 synth/synth_majority.py            # compare with the record
    python3 synth/synth_majority.py --write    # write data/ch74/majority_gates.json

Yosys maps each module to two-input AND, OR and XOR gates and inverters with the
same abc script as synth/synth_secded72.py, and to plain flip-flops for the serial
decoder. The depth is the largest number of two-input gates between a flip-flop or
an input and a flip-flop or an output, and an inverter adds no level, as in the
earlier runners. The counts say nothing of area or time in a cell library.

Exits 0 when the counts match the record, 1 when they differ and 2 without Yosys.
"""

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
HDL = LAB / "hdl" / "majority"
DATA = LAB / "data" / "ch74" / "majority_gates.json"
DESIGNS = {
    "vote4": ("vote4.sv",),
    "majority15_parallel": ("vote4.sv", "majority15_parallel.sv"),
    "majority15_data": ("vote4.sv", "majority15_parallel.sv", "majority15_data.sv"),
    "majority15_serial": ("vote4.sv", "majority15_serial.sv"),
    "table15_parallel": ("table15_parallel.sv",),
}
CELL_NAMES = {"$_AND_": "and", "$_OR_": "or", "$_XOR_": "xor", "$_NOT_": "not", "$_DFF_P_": "flip_flops"}


def synthesize(top: str, files: tuple) -> dict:
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "net.json"
        script = "; ".join([
            "read_verilog -sv " + " ".join(files),
            f"synth -flatten -noabc -top {top}",
            "abc -g AND,OR,XOR -script +strash;balance,-x;map",
            "opt_clean", "delete t:$scopeinfo", f"write_json {out}"])
        got = subprocess.run(["yosys", "-q", "-p", script], cwd=HDL, capture_output=True, text=True)
        if got.returncode:
            sys.exit(f"yosys failed on {top}:\n{got.stderr[-2000:]}")
        return json.loads(out.read_text())["modules"][top]


def measure(net: dict) -> dict:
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
            driver[pins["Y"]] = (kind != "not", [pins[p] for p in ("A", "B") if p in pins])
    for port in net["ports"].values():
        if port["direction"] == "output":
            ends += port["bits"]
    depth = {}

    def levels(wire):
        if wire not in depth:
            if wire in driver:
                gate, pins = driver[wire]
                depth[wire] = gate + max(levels(p) for p in pins)
            else:
                depth[wire] = 0
        return depth[wire]

    longest = max(levels(w) for w in ends)
    return {"two_input": count["and"] + count["or"] + count["xor"], **count, "depth": longest}


def main() -> int:
    args = argparse.ArgumentParser()
    args.add_argument("--write", action="store_true")
    write = args.parse_args().write
    if not shutil.which("yosys"):
        print("yosys is not installed")
        return 2
    version = subprocess.run(["yosys", "-V"], capture_output=True, text=True).stdout.split("(")[0].strip()
    results = {}
    for top, files in DESIGNS.items():
        results[top] = row = measure(synthesize(top, files))
        print(f"{top:20} two-input {row['two_input']:4}  AND {row['and']:4}  OR {row['or']:4}  XOR {row['xor']:4}"
              f"  NOT {row['not']:3}  flip-flops {row['flip_flops']:3}  depth {row['depth']:3}")
    if write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps({"tool": version, "designs": results}, indent=1) + "\n", encoding="utf-8")
        print(f"wrote {DATA.relative_to(LAB)}")
        return 0
    record = json.loads(DATA.read_text(encoding="utf-8"))
    if record["designs"] != results:
        print(f"FAIL the counts differ from the record, which was written with {record['tool']}")
        return 1
    print(f"{len(results)} designs match the record")
    return 0


if __name__ == "__main__":
    sys.exit(main())
