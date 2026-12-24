"""Synthesize the generated CRC modules with Yosys and ABC, count gates and logic levels.

The chapter is "Project: Parallel CRC Generator" in Error Correction Coding. The
generator hdl/crc/gen_crc.py counts the XOR gates it writes. This script asks
Yosys what it builds from the written files, in three ways, each a script run
after "synth -flatten -noabc":

    written   nothing more. The netlist keeps the structure of the source, except
              that Yosys joins two gates with the same inputs into one.
    area      "abc -g AND,XOR", the script Yosys gives ABC by default.
    delay     "abc -g AND,XOR -script +strash;balance,-x;map", which rebuilds every
              sum as a balanced tree before mapping.

Each combinational part (the step or its two halves, and every trimming stage)
is measured alone, and every netlist is evaluated on zero, on every single 1 and
on 256 random inputs against the bitwise model. Depth is the largest number of
two-input gates on a path. For the whole modules the script counts flip-flops.
Yosys knows nothing here about wire length, fan-out or a real gate library, so
the figures compare structures and predict no clock rate.

    python3 synth/synth_crc.py            measure and compare with the data file
    python3 synth/synth_crc.py --write    measure and rewrite the data file

The data file is data/ch57/crc_synth.json. Exit status 2 means yosys is missing,
1 means a netlist is wrong or the measurement differs from the file.
"""

import argparse
import concurrent.futures
import json
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
HDL = LAB / "hdl" / "crc"
DATA = LAB / "data" / "ch57" / "crc_synth.json"
sys.path.insert(0, str(HDL))
sys.dont_write_bytecode = True
import gen_crc  # noqa: E402

FLOWS = {
    "written": "",
    "area": "abc -g AND,XOR;",
    "delay": "abc -g AND,XOR -script +strash;balance,-x;map;",
}


def synthesize(spec, top, flow, tmp):
    """The netlist of one module, as Yosys writes it in JSON."""
    out = Path(tmp) / f"{top}_{flow}.json"
    script = (f"read_verilog -sv {HDL / (spec.name + '.sv')}; synth -flatten -noabc -top {top}; {FLOWS[flow]} "
              f"opt_clean; delete t:$scopeinfo; write_json {out}")
    r = subprocess.run(["yosys", "-q", "-p", script], capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"yosys failed on {top} {flow}:\n{r.stderr[-2000:]}")
    return json.loads(out.read_text())["modules"][top]


def kind(cell):
    return cell["type"].strip("$_")


def evaluate(netlist, inputs):
    """(outputs by port, largest depth) for one input value a port."""
    value, depth = {"0": 0, "1": 1}, {"0": 0, "1": 0}
    for name, v in inputs.items():
        for i, bit in enumerate(netlist["ports"][name]["bits"]):
            value[bit], depth[bit] = v >> i & 1, 0
    waiting = list(netlist["cells"].values())
    while waiting:
        later = []
        for cell in waiting:
            pins = {p: b[0] for p, b in cell["connections"].items()}
            ins = [pins[p] for p in ("A", "B") if p in pins]
            if any(b not in value for b in ins):
                later.append(cell)
                continue
            a, b = value[ins[0]], value[ins[-1]]
            value[pins["Y"]] = {"XOR": a ^ b, "XNOR": 1 ^ a ^ b, "AND": a & b, "NOT": 1 ^ a}[kind(cell)]
            depth[pins["Y"]] = max(depth[x] for x in ins) + (kind(cell) != "NOT")
        waiting = later
    outs = {n: sum(value[b] << i for i, b in enumerate(p["bits"]))
            for n, p in netlist["ports"].items() if p["direction"] == "output"}
    deepest = max(depth[b] for p in netlist["ports"].values() if p["direction"] == "output" for b in p["bits"])
    return outs, deepest


def reference(spec, part, given):
    """What a part must give, by the bit-at-a-time division."""
    r, zero = spec.r, [0] * spec.bits

    def turn(v):
        return gen_crc.reflect(v, r) if spec.refout else v
    if part == "step":
        return turn(gen_crc.serial(spec, turn(given["s"]), gen_crc.beat_bits(spec, given["d"])))
    if part == "data":
        return turn(gen_crc.serial(spec, 0, gen_crc.beat_bits(spec, given["d"])))
    if part == "loop":
        return turn(gen_crc.serial(spec, turn(given["s"]), zero)) ^ given["q"]
    raise ValueError(part)


def right(spec, part, netlist):
    """Zero, every single 1 and 256 random inputs."""
    ports = {n: len(p["bits"]) for n, p in netlist["ports"].items() if p["direction"] == "input"}
    total, rng = sum(ports.values()), random.Random(57)
    for v in [0] + [1 << i for i in range(total)] + [rng.getrandbits(total) for _ in range(256)]:
        given, at = {}, v
        for name, width in ports.items():
            given[name], at = at & (1 << width) - 1, at >> width
        outs, _ = evaluate(netlist, given)
        if part.startswith("trim"):                    # its zero bits lead back to where it began
            def turn(x):
                return gen_crc.reflect(x, spec.r) if spec.refout else x
            back = gen_crc.serial(spec, turn(outs["u"]), [0] * int(part[4:]))
            if turn(back) != given["t"]:
                return False
        elif list(outs.values())[0] != reference(spec, part, given):
            return False
    return True


def measure(job):
    spec, part, flow, tmp = job
    netlist = synthesize(spec, spec.name if part == "module" else f"{spec.name}_{part}", flow, tmp)
    cells = {}
    for cell in netlist["cells"].values():
        cells[kind(cell)] = cells.get(kind(cell), 0) + 1
    row = {"design": spec.name, "part": part, "flow": flow}
    if part == "module":
        row["flops"] = sum(n for k, n in cells.items() if "DFF" in k)
        return row, True
    ports = {n: 0 for n, p in netlist["ports"].items() if p["direction"] == "input"}
    row |= {"cells": dict(sorted(cells.items())), "gates": sum(n for k, n in cells.items() if k != "NOT"),
            "levels": evaluate(netlist, ports)[1]}
    return row, right(spec, part, netlist)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true", help="rewrite data/ch57/crc_synth.json")
    args = ap.parse_args()
    if shutil.which("yosys") is None:
        print("yosys is not on the PATH")
        return 2
    version = subprocess.run(["yosys", "-V"], capture_output=True, text=True).stdout.strip()
    print(version)
    with tempfile.TemporaryDirectory() as tmp:
        jobs = []
        for spec in gen_crc.DESIGNS:
            parts = ["data", "loop"] if spec.ahead else ["step"]
            parts += [f"trim{8 << k}" for k in range(gen_crc.stages(spec))]
            jobs += [(spec, part, flow, tmp) for part in parts for flow in FLOWS]
            jobs.append((spec, "module", "written", tmp))
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            measured = list(pool.map(measure, jobs))
    rows = [row for row, _ in measured]
    wrong = [f"{row['design']} {row['part']} {row['flow']}" for row, ok in measured if not ok]
    print(f"  {'design':<17} {'part':<7} " + " ".join(f"{f:>12}" for f in FLOWS) + "   gates/levels")
    table = {}
    for row in rows:
        table.setdefault((row["design"], row["part"]), []).append(row)
    for (design, part), found in table.items():
        cells = [f"{r['flops']} flip-flops" if part == "module" else f"{r['gates']}/{r['levels']}" for r in found]
        print(f"  {design:<17} {part:<7} " + " ".join(f"{c:>12}" for c in cells))
    if wrong:
        print("WRONG NETLIST: " + ", ".join(wrong))
        return 1
    print(f"{len(rows)} netlists, every combinational one right on zero, each single 1 and 256 random inputs")
    data = {"yosys": version, "flows": FLOWS, "runs": rows}
    if args.write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
        print(f"wrote {DATA.relative_to(LAB)}")
        return 0
    if json.loads(DATA.read_text()) != data:
        print(f"the measurement differs from {DATA.relative_to(LAB)}")
        return 1
    print(f"the measurement matches {DATA.relative_to(LAB)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
