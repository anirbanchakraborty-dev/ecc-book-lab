"""Gates, flip-flops and longest paths of the Reed-Solomon decoder, from Yosys.

    python3 synth/synth_rs.py            measure and compare with the data file
    python3 synth/synth_rs.py --write    measure and rewrite the data file

Each unit of hdl/rs is flattened and mapped onto two-input AND and XOR gates,
inverters and flip-flops. A flip-flop may have an enable and a synchronous reset
of its own, which cost no gate here. The delay memory is taken out of the
decoder first, so that its bits are not turned into flip-flops, and its size is
counted from the parameters. The longest path is counted in AND and XOR gates
between flip-flops, inputs and outputs, and inverters are not counted.

Beside each measured number stands the count that the chapters on the units give
by formula, for the arithmetic alone: constant multipliers cost (ones - 1) XOR
gates a row, a multiplier m^2 AND gates and the XOR gates of its schoolbook form,
an adder m XOR gates.

The data file is data/ch70/rs_synth.json. Exit status 2 means yosys is missing,
1 means that the measurement differs from the file.

From "Project: A Reed-Solomon Decoder" in Error Correction Coding.
"""

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch70" / "rs_synth.json"
FILES = [LAB / "hdl" / "gf" / f for f in
         ("gf_pkg.sv", "gf_mul.sv", "gf_sqr.sv", "gf_cmul.sv", "gf_inv.sv")]
FILES += [LAB / "hdl" / "rs" / f for f in
          ("rs_syndrome.sv", "rs_solver.sv", "rs_search.sv", "rs_decoder.sv")]
sys.path.insert(0, str(LAB / "tb" / "rs"))
sys.dont_write_bytecode = True
from rs_model import Code  # noqa: E402

CODES = {"RS(15,11)": (4, 0x13, 15, 2, 1), "RS(255,239)": (8, 0x11D, 255, 8, 0)}
UNITS = [
    ("RS(15,11)", "multiplier", "gf_mul", "MP"),
    ("RS(15,11)", "inverter", "gf_inv", "MP"),
    ("RS(15,11)", "syndrome", "rs_syndrome", "MPTB"),
    ("RS(15,11)", "solver, 7 cells", "rs_solver", "MPT", 7),
    ("RS(15,11)", "solver, 3 cells", "rs_solver", "MPT", 3),
    ("RS(15,11)", "search", "rs_search", "MPNTB"),
    ("RS(15,11)", "decoder, 7 cells", "rs_decoder", "MPNTB", 7),
    ("RS(255,239)", "multiplier", "gf_mul", "MP"),
    ("RS(255,239)", "inverter", "gf_inv", "MP"),
    ("RS(255,239)", "syndrome", "rs_syndrome", "MPTB"),
    ("RS(255,239)", "solver, 2 cells", "rs_solver", "MPT", 2),
    ("RS(255,239)", "solver, 25 cells", "rs_solver", "MPT", 25),
    ("RS(255,239)", "search", "rs_search", "MPNTB"),
    ("RS(255,239)", "decoder, 2 cells", "rs_decoder", "MPNTB", 2),
]


def measure(code, top, wants, cells=None):
    m, poly, n, t, b = CODES[code]
    values = {"M": ("M", m), "P": ("POLY", f"64'h{poly:x}"), "N": ("N", n), "T": ("T", t), "B": ("B", b)}
    params = [values[w] for w in wants] + ([("P", cells)] if cells else [])
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "net.json"
        script = "; ".join([
            "read_verilog -sv " + " ".join(str(f) for f in FILES),
            *(f"chparam -set {k} {v} {top}" for k, v in params),
            f"hierarchy -top {top}", "proc", "flatten", "opt", "memory -nomap",
            *(["expose -evert c:store"] if top == "rs_decoder" else []),
            "synth -noabc", "abc -g AND,XOR", "opt_clean",
            "delete t:$scopeinfo", f"write_json {out}"])
        got = subprocess.run(["yosys", "-q", "-p", script], capture_output=True, text=True)
        if got.returncode:
            sys.exit(f"yosys failed on {top}:\n{got.stderr[-1500:]}")
        modules = json.loads(out.read_text())["modules"]
    (net,) = [v for v in modules.values() if v["cells"]]
    count, comb, drives = {"AND": 0, "XOR": 0, "NOT": 0, "FF": 0}, [], {}
    ends = []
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

    return {**count, "depth": max(path(w) for w in ends)}


def formula(code, unit, cells):
    """(AND, XOR) of the arithmetic, as the chapters on the units count it."""
    m, poly, n, t, b = CODES[code]
    c = Code(m, poly, n, t, b)

    def times(e):
        """XOR gates of a multiplier by alpha^e."""
        columns = [c.a(e + j) for j in range(m)]
        return sum(sum(x >> i & 1 for x in columns) - 1 for i in range(m))

    # Schoolbook: m^2 products, (m-1)^2 XOR gates to add them, then the reduction.
    # The gates of the reduction are counted on the 2m-1 sums.
    high = [c.a(j) for j in range(m, 2 * m - 1)]
    mult = (m * m, (m - 1) ** 2 + sum(bin(x).count("1") for x in high))
    if unit == "multiplier":
        return mult
    if unit == "syndrome":
        return 0, sum(times(b + i) + m for i in range(2 * t))
    if unit.startswith("solver"):
        return 2 * cells * mult[0], cells * (2 * mult[1] + m)
    if unit == "search":
        return 0, (sum(times(j) for j in range(t + 1)) + t * m
                   + sum(times(j + b + 2 * t) for j in range(t)) + (t - 1) * m)
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    if not shutil.which("yosys"):
        print("yosys is not installed")
        return 2
    version = subprocess.run(["yosys", "-V"], capture_output=True, text=True).stdout.strip()
    print(version)
    rows = []
    for code, unit, top, wants, *cells in UNITS:
        cells = cells[0] if cells else None
        row = {"code": code, "unit": unit, **measure(code, top, wants, cells)}
        by = formula(code, unit, cells)
        row["formula"] = by
        if top == "rs_decoder":
            m, _, n, _, _ = CODES[code]
            row["memory"] = 3 * n * m
        rows.append(row)
        print(f"{code:12} {unit:17} AND {row['AND']:5} XOR {row['XOR']:5} NOT {row['NOT']:4} "
              f"FF {row['FF']:4} path {row['depth']:3}  "
              + (f"by formula AND {by[0]} XOR {by[1]}" if by else "")
              + (f"memory {row['memory']} bits" if "memory" in row else ""), flush=True)
    data = json.loads(json.dumps({"tool": version, "rows": rows}))
    if args.write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(data, indent=1) + "\n")
        print(f"wrote {DATA.relative_to(LAB)}")
        return 0
    if json.loads(DATA.read_text()) != data:
        print(f"the measurement differs from {DATA.relative_to(LAB)}")
        return 1
    print(f"the measurement matches {DATA.relative_to(LAB)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
