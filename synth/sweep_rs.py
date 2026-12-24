#!/usr/bin/env python3
"""Size and longest path of many Reed-Solomon decoders and of their units.

    python3 synth/sweep_rs.py            compare with data/ch71/sweep.json
    python3 synth/sweep_rs.py --write    write that file

The code is RS(255,239) over bytes throughout. Every design is synthesized by
Yosys down to flip-flops, inverters and two-input AND and XOR gates, by the steps
that synth/synth_rs.py uses, so its numbers stand beside the ones recorded there.
The path is counted in AND and XOR gates between flip-flops or ports. The memory
of received symbols is left out of the gates and its bits are counted instead.

Four groups of rows are measured:

    unit      one unit alone, with a name that says which
    base      rs_decoder.sv with P cells
    decoder   rs_wide_decoder.sv with P, W, CUT and FAST
    plain     three of these with all register rows and the solver of rs_solver.sv

Exit status: 0 when every row agrees with the data file (or it was written),
1 when one differs, 2 when Yosys is missing.

From "Lab: Decoder Design Space" in Error Correction Coding.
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

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch71" / "sweep.json"
FILES = [LAB / "hdl" / "gf" / f for f in
         ("gf_pkg.sv", "gf_mul.sv", "gf_sqr.sv", "gf_cmul.sv", "gf_inv.sv")]
FILES += [LAB / "hdl" / "rs" / f for f in
          ("rs_syndrome.sv", "rs_solver.sv", "rs_search.sv", "rs_decoder.sv",
           "rs_divider.sv", "rs_wide_syndrome.sv", "rs_fast_solver.sv",
           "rs_wide_search.sv", "rs_wide_decoder.sv")]

M, POLY, N, T, B = 8, "64'h11D", 255, 8, 0
CELLS = (2, 3, 4, 5, 7, 9, 13, 25)            # one P for each value of ceil(25/P)
ONE_ROW, ALL_ROWS = 0b0010, 0b1111            # the places of the register rows


def groups(p):
    return -(-(3 * T + 1) // p)


def solver_clocks(p):
    return 2 * T * groups(p)


def designs():
    """(P, W, CUT, FAST) of every whole decoder that is built."""
    out = []
    for w in (1, 3, 5):
        for p in CELLS:
            if solver_clocks(p) + 3 <= N // w:
                out.append((p, w, 0, 0))
                out.append((p, w, ONE_ROW, 0))
                out.append((p, w, ALL_ROWS, int(groups(p) > 1)))
    return out


def jobs():
    field = {"M": M, "POLY": POLY}
    out = [({"group": "unit", "unit": "divider", "cut": cut}, "rs_divider", {**field, "CUT": cut})
           for cut in range(16)]
    for w in (1, 3, 5):
        out.append(({"group": "unit", "unit": "syndrome", "w": w}, "rs_wide_syndrome",
                    {**field, "T": T, "B": B, "W": w}))
        for cut in (0, ONE_ROW, ALL_ROWS):
            out.append(({"group": "unit", "unit": "search", "w": w, "cut": cut}, "rs_wide_search",
                        {**field, "N": N, "T": T, "B": B, "W": w, "CUT": cut}))
    for p in CELLS:
        out.append(({"group": "unit", "unit": "solver", "p": p, "fast": 0}, "rs_solver",
                    {**field, "T": T, "P": p}))
        if groups(p) > 1:
            out.append(({"group": "unit", "unit": "solver", "p": p, "fast": 1}, "rs_fast_solver",
                        {**field, "T": T, "P": p}))
    for p in CELLS:
        out.append(({"group": "base", "p": p}, "rs_decoder",
                    {**field, "N": N, "T": T, "B": B, "P": p}))
    for p, w, cut, fast in designs():
        out.append(({"group": "decoder", "p": p, "w": w, "cut": cut, "fast": fast},
                    "rs_wide_decoder",
                    {**field, "N": N, "T": T, "B": B, "P": p, "W": w, "CUT": cut, "FAST": fast}))
    for p, w in ((2, 1), (5, 3), (9, 5)):
        out.append(({"group": "plain", "p": p, "w": w, "cut": ALL_ROWS, "fast": 0}, "rs_wide_decoder",
                    {**field, "N": N, "T": T, "B": B, "P": p, "W": w, "CUT": ALL_ROWS, "FAST": 0}))
    return out


def netlist(top, params):
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "net.json"
        script = "; ".join([
            "read_verilog -sv " + " ".join(str(f) for f in FILES),
            *(f"chparam -set {k} {v} {top}" for k, v in params.items()),
            f"hierarchy -top {top}", "proc", "flatten", "opt", "memory -nomap",
            *(["expose -evert c:store"] if top.endswith("decoder") else []),
            "synth -noabc", "abc -g AND,XOR", "opt_clean",
            "delete t:$scopeinfo", f"write_json {out}"])
        got = subprocess.run(["yosys", "-q", "-p", script], capture_output=True, text=True)
        if got.returncode:
            sys.exit(f"yosys failed on {top} {params}:\n{got.stderr[-1500:]}")
        modules = json.loads(out.read_text())["modules"]
    (net,) = [v for v in modules.values() if v["cells"]]
    return net


def measure(top, params, where=False):
    net = netlist(top, params)
    count, drives, ends = {"AND": 0, "XOR": 0, "NOT": 0, "FF": 0}, {}, []
    for cell in net["cells"].values():
        kind = cell["type"].strip("$_")
        pins = {p: bits[0] for p, bits in cell["connections"].items()}
        if "DFF" in kind:
            count["FF"] += 1
            ends += [v for p, v in pins.items() if p not in ("Q", "C")]
        elif kind in ("AND", "XOR", "NOT"):
            count[kind] += 1
            drives[pins["Y"]] = (kind != "NOT", [pins[p] for p in ("A", "B") if p in pins])
        else:
            sys.exit(f"unexpected cell {cell['type']} in {top}")
    ends += [x for p in net["ports"].values() if p["direction"] == "output" for x in p["bits"]]
    depth = {}

    def path(wire):
        stack = [wire]
        while stack:
            w = stack[-1]
            if w in depth:
                stack.pop()
            elif w not in drives:
                depth[w] = 0
            else:
                gate, ins = drives[w]
                missing = [i for i in ins if i not in depth]
                if missing:
                    stack += missing
                else:
                    depth[w] = gate + max(depth[i] for i in ins)
        return depth[wire]

    longest = max(path(w) for w in ends)
    if where:                                 # where the longest paths begin
        names = {}
        for name, item in net["netnames"].items():
            for i, bit in enumerate(item["bits"]):
                names.setdefault(bit, f"{name}[{i}]")
        for end in sorted(set(ends), key=lambda w: -depth[w])[:where]:
            w = end
            while w in drives:
                w = max(drives[w][1], key=lambda i: depth[i])
            print(depth[end], names.get(w, w), "->", names.get(end, end))
    return {**count, "depth": longest}


def run(job):
    key, top, params = job
    return {**key, **measure(top, params)}


def show(row):
    key = " ".join(f"{k}={v:04b}" if k == "cut" else f"{k}={v}" for k, v in row.items()
                   if k not in ("AND", "XOR", "NOT", "FF", "depth", "group"))
    print(f"{row['group']:8} {key:34} AND {row['AND']:6} XOR {row['XOR']:6} "
          f"gates {row['AND'] + row['XOR']:6} NOT {row['NOT']:5} FF {row['FF']:5} path {row['depth']:3}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--only", help="print the rows of one group or unit and compare nothing")
    ap.add_argument("--where", type=int, default=0, help="with --only, name the longest paths")
    args = ap.parse_args()
    if not shutil.which("yosys"):
        print("yosys is not installed")
        sys.exit(2)
    todo = jobs()
    if args.only:
        for key, top, params in todo:
            if args.only in (key["group"], key.get("unit")):
                show({**key, **measure(top, params, args.where)})
        return
    version = subprocess.run(["yosys", "--version"], capture_output=True, text=True).stdout.strip()
    print(version)
    with ThreadPoolExecutor(max(1, (os.cpu_count() or 2) - 2)) as pool:
        rows = list(pool.map(run, todo))
    for row in rows:
        show(row)
    record = {"tool": version, "code": "RS(255,239)", "rows": rows}
    if args.write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        lines = ",\n".join("  " + json.dumps(r) for r in rows)
        DATA.write_text(f'{{\n "tool": {json.dumps(version)},\n "code": "RS(255,239)",\n'
                        f' "rows": [\n{lines}\n ]\n}}\n')
        print(f"{len(rows)} rows written to {DATA.relative_to(LAB)}")
        return
    kept = json.loads(DATA.read_text())
    differ = sum(a != b for a, b in zip(rows, kept["rows"])) + abs(len(rows) - len(kept["rows"]))
    print(f"{len(rows)} rows measured, {differ} differ from {DATA.relative_to(LAB)}")
    if record["tool"] != kept["tool"]:
        print(f"the file was written by {kept['tool']}")
    sys.exit(1 if differ else 0)


if __name__ == "__main__":
    main()
