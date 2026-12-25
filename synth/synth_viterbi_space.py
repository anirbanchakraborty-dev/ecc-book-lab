"""Count the gates and the levels of every point of the grid of "Lab: Viterbi Design Space" with Yosys.

    python3 synth/synth_viterbi_space.py            # measure and compare with data/ch90/gates.json
    python3 synth/synth_viterbi_space.py --write    # measure and write that record

The grid has values of 2, 3, 4 and 5 bits, groups of 32, 48, 64 and 96 ticks, and three forms:
viterbi_decoder with one tick per clock, and viterbi_decoder4 with two ticks per clock, whose units
compare in a tree or with six differences at once. The metric width of a point is the least w with
2^(w-1) - 1 >= 10 A, where A = 2^(q-1) - 1 is the largest level and 10 the free distance of the code.

Every design is mapped as in synth_viterbi_decoder.py, whose functions this program uses: two-input
AND, OR and XOR gates, inverters and plain D flip-flops, the generic cells of Yosys and no cell
library. A level is one two-input gate, and inverters are not levels. The memories of decision_bank
stay whole. Their bits are counted from their parameters, and the registers at their outputs appear in
no column but in memory_outputs, which is the sum of their word widths.

After the grid come the parts of the points with 4 bits and 64 ticks, each measured alone.

The program exits with 0 when the measurement agrees with the record, 1 when it does not, and 2 when
Yosys is missing.
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import synth_viterbi_decoder as mapping

DATA = mapping.LAB / "data" / "ch90" / "gates.json"
mapping.FILES = ("branch_metrics.sv acs2.sv acs4.sv path_metrics_block.sv path_metrics4_block.sv"
                 " survivor_traceback.sv survivor_traceback4.sv viterbi_decoder.sv viterbi_decoder4.sv")
FREE_DISTANCE = 10
WIDTHS, DEPTHS = (2, 3, 4, 5), (32, 48, 64, 96)


def metric_width(q):
    w = 2
    while 2 ** (w - 1) - 1 < FREE_DISTANCE * (2 ** (q - 1) - 1):
        w += 1
    return w


def designs():
    for form, top, extra in (("one", "viterbi_decoder", {}), ("tree", "viterbi_decoder4", {"PARALLEL": 0}),
                             ("six", "viterbi_decoder4", {"PARALLEL": 1})):
        for q in WIDTHS:
            for depth in DEPTHS:
                yield f"{form} q={q} depth={depth}", top, {"Q": q, "W": metric_width(q), "DEPTH": depth, **extra}
    yield "part branch_metrics", "branch_metrics", {"Q": 4}
    yield "part path_metrics_block", "path_metrics_block", {"Q": 4, "W": 8}
    yield "part survivor_traceback", "survivor_traceback", {"M": 6, "DEPTH": 64}
    yield "part path_metrics4_block tree", "path_metrics4_block", {"Q": 4, "W": 8, "PARALLEL": 0}
    yield "part path_metrics4_block six", "path_metrics4_block", {"Q": 4, "W": 8, "PARALLEL": 1}
    yield "part survivor_traceback4", "survivor_traceback4", {"M": 6, "DEPTH": 64}


def work(design):
    label, top, parameters = design
    with tempfile.TemporaryDirectory() as name:
        net = mapping.netlist(top, parameters, Path(name))
    found = mapping.measure(net)
    found["memory_outputs"] = sum(int(cell["parameters"]["WIDTH"], 2) for cell in net["cells"].values()
                                  if cell["type"] == "decision_bank")
    return label, {"parameters": parameters, **found}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--write", action="store_true", help="write data/ch90/gates.json")
    write = parser.parse_args().write
    sys.setrecursionlimit(10000)
    if shutil.which("yosys") is None:
        print("yosys is not installed")
        sys.exit(2)
    version = subprocess.run(["yosys", "-V"], capture_output=True, text=True).stdout.split(" (")[0].strip()
    with ThreadPoolExecutor(max(1, os.cpu_count() // 2)) as pool:
        results = dict(pool.map(work, designs()))
    for label, found in results.items():
        print(f"{label}: gates {found['two_input']}, NOT {found['not']}, flip-flops {found['flip_flops']},"
              f" memory bits {found['memory_bits']}, levels {found['depth']}")
    if write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps({"tool": version, "designs": results}, indent=1) + "\n")
        print("wrote data/ch90/gates.json")
        return
    if not DATA.exists():
        print("data/ch90/gates.json is missing")
        sys.exit(1)
    stored = json.loads(DATA.read_text())
    if stored["designs"] != results:
        print("data/ch90/gates.json DIFFERS")
        sys.exit(1)
    print("data/ch90/gates.json agrees"
          + ("" if stored["tool"] == version else f", written with {stored['tool']}"))


if __name__ == "__main__":
    main()
