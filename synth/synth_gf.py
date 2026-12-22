"""Synthesize the GF(2^m) library with Yosys and ABC, count gates and logic levels.

The chapter is "Lab: Area and Delay of GF Multipliers" in Error Correction Coding.
"GF Multiplier Architectures" and "Project: GF Arithmetic Library" count the gates
of each multiplier by hand. This script asks Yosys what it builds from hdl/gf/ in
three ways, each a script run after "synth -flatten -noabc", which leaves a netlist
of one-bit gates in the shape the source describes:

    written   nothing more. The netlist keeps the source's own structure, so its
              gates are the ones the source spells out and its depth is the
              depth of the source's XOR chains.
    area      "abc -g AND,XOR". ABC maps onto two-input AND and XOR gates plus
              the NOT gate Yosys always allows, with the script Yosys runs by
              default for a gate list: strash; &get -n; &fraig -x; &put; scorr;
              dc2; dretime; strash; &get -n; &dch -f; &nf; &put.
    delay     "abc -g AND,XOR -script +strash;balance,-x;map", the flow of the
              SEC-DED project chapter. balance rebuilds the logic as a graph of
              minimum depth, balancing XORs of many inputs, and map maps it.

A fourth flow, price, runs "abc -g AND,NAND,OR,NOR,XOR,XNOR,MUX" on the designs with
registers, and on the combinational designs they are set against, because a register
that loads or holds needs a multiplexer in front of it, which AND and XOR alone build
clumsily. Its gates are priced in transistors and its depth is not used.

Depth is counted on every path from an input, or a flip-flop output, to an output,
or a flip-flop input, as a pair (AND levels, XOR levels). NOT gates add no level.
The file keeps, for each netlist, the pairs that no other pair matches or beats in
both places, so a delay of T_A + 6 T_X reads as the pair [1, 6].

Every netlist is simulated here, bit-sliced, against a field model written in
Python: every input combination when there are at most 2^20 of them, and 2048
random ones otherwise. Yosys's "stat -tech cmos" prices each cell in transistors,
and the script measures those prices too, one cell at a time. It also records the
area ABC is told each gate has, read from the gate library Yosys writes for ABC in
the area and delay flows.

    python3 synth/synth_gf.py            measure and compare with the data file
    python3 synth/synth_gf.py --write    measure and rewrite the data file

The data file is data/ch46/gf_synth.json. Exit status 2 means yosys is missing,
1 means a netlist failed its simulation or the measurement differs from the file.
"""
import argparse
import concurrent.futures
import json
import platform
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time
import uuid
import zlib
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
HDL = LAB / "hdl" / "gf"
DATA = LAB / "data" / "ch46" / "gf_synth.json"
FILES = ("gf_pkg.sv", "gf_mul.sv", "gf_mul_school.sv", "gf_mul_kara.sv", "gf_sqr.sv",
         "gf_cmul.sv", "gf_inv.sv", "gf_mul_digit_step.sv", "gf_mul_digit.sv")

# the six fields of the project chapter: name, m, p(x)
FIELDS = (("gf16", 4, 0x13), ("gf32", 5, 0x25), ("aes", 8, 0x11B), ("raid6", 8, 0x11D),
          ("wide16", 16, 0x1100B), ("wide32", 32, 0x10000008D))

# the 14 generator coefficients of RS(528,514) over GF(2^10), p(x) = 0x409
RS528 = (432, 290, 945, 265, 592, 391, 614, 900, 925, 656, 32, 701, 6, 904)

FLOWS = {
    "written": "",
    "area": "abc -g AND,XOR;",
    "delay": "abc -g AND,XOR -script +strash;balance,-x;map;",
    "price": "abc -g AND,NAND,OR,NOR,XOR,XNOR,MUX;",
}

KIND = {"AND": "a", "NAND": "a", "OR": "a", "NOR": "a", "MUX": "a", "XOR": "x", "XNOR": "x", "NOT": None}

ONE_CELL = """
module one_and (input logic a, b, output logic y); assign y = a & b; endmodule
module one_nand (input logic a, b, output logic y); assign y = ~(a & b); endmodule
module one_or (input logic a, b, output logic y); assign y = a | b; endmodule
module one_nor (input logic a, b, output logic y); assign y = ~(a | b); endmodule
module one_xor (input logic a, b, output logic y); assign y = a ^ b; endmodule
module one_xnor (input logic a, b, output logic y); assign y = ~(a ^ b); endmodule
module one_not (input logic a, output logic y); assign y = ~a; endmodule
module one_mux (input logic a, b, s, output logic y); assign y = s ? b : a; endmodule
module one_dff (input logic clk, d, output logic q); always_ff @(posedge clk) q <= d; endmodule
"""


# ---------------------------------------------------------------- the field model

def clmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def pmod(v, p):
    dp = p.bit_length() - 1
    while v.bit_length() - 1 >= dp:
        v ^= p << (v.bit_length() - 1 - dp)
    return v


def fmul(a, b, p):
    return pmod(clmul(a, b), p)


def fpow(a, e, p):
    r = 1
    while e:
        if e & 1:
            r = fmul(r, a, p)
        a = fmul(a, a, p)
        e >>= 1
    return r


def finv(a, m, p):
    return 0 if a == 0 else fpow(a, (1 << m) - 2, p)


def pgcd(a, b):
    while b:
        while a and a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length() - b.bit_length())
        a, b = b, a
    return a


def irreducible(p):
    """Rabin's test over GF(2): p of degree m is irreducible exactly when x^(2^m) = x
    mod p and gcd(x^(2^(m/q)) - x, p) = 1 for every prime q dividing m."""
    m = p.bit_length() - 1

    def x_to_2_to(k):
        r = 2
        for _ in range(k):
            r = fmul(r, r, p)
        return r

    if x_to_2_to(m) != 2:
        return False
    primes = [q for q in range(2, m + 1) if m % q == 0 and all(q % r for r in range(2, q))]
    return all(pgcd(p, x_to_2_to(m // q) ^ 2) == 1 for q in primes)


def sweep_poly(m):
    """The trinomial x^m + x^k + 1 with the smallest k that is irreducible, else the
    pentanomial x^m + x^k1 + x^k2 + x^k3 + 1 with the smallest (k1, k2, k3)."""
    for k in range(1, m):
        p = (1 << m) | (1 << k) | 1
        if irreducible(p):
            return p
    for k1 in range(3, m):
        for k2 in range(2, k1):
            for k3 in range(1, k2):
                p = (1 << m) | (1 << k1) | (1 << k2) | (1 << k3) | 1
                if irreducible(p):
                    return p
    raise ValueError(m)


# ---------------------------------------------------------------- synthesis

def yosys_version():
    return subprocess.run(["yosys", "-V"], capture_output=True, text=True).stdout.strip()


def synth(top, params, flow, tmp, seq=False):
    out = Path(tmp) / f"{top}_{uuid.uuid4().hex}.json"
    ch = " ".join(f"-set {k} {v}" for k, v in params.items())
    legal = "dfflegalize -cell $_DFF_P_ x;" if seq else ""
    script = (f"read_verilog -sv {' '.join(FILES)}; chparam {ch} {top}; "
              f"synth -flatten -noabc -top {top}; rename -top {top}; {legal} {FLOWS[flow]} "
              f"opt_clean; delete t:$scopeinfo; write_json {out}")
    r = subprocess.run(["yosys", "-q", "-p", script], cwd=HDL, capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"yosys failed on {top} {params} {flow}:\n{r.stderr[-3000:]}")
    nl = json.loads(out.read_text())
    out.unlink()
    return nl["modules"][top]


def prices(tmp):
    src = Path(tmp) / "one.sv"
    src.write_text(ONE_CELL)
    found = {}
    for t in ("and", "nand", "or", "nor", "xor", "xnor", "not", "mux", "dff"):
        rep = Path(tmp) / f"one_{t}.txt"
        script = (f"read_verilog -sv {src}; synth -flatten -noabc -top one_{t}; "
                  f"abc -g AND,NAND,OR,NOR,XOR,XNOR,MUX; opt_clean; tee -q -o {rep} stat -tech cmos")
        subprocess.run(["yosys", "-q", "-p", script], capture_output=True, text=True, check=True)
        text = rep.read_text()
        cells = re.findall(r"^\s+1\s+\$_(\w+?)_\s*$", text, re.M)
        n = re.search(r"transistors:\s+(\d+)", text)
        if len(cells) != 1 or not n:
            sys.exit(f"could not price the {t} cell:\n{text}")
        found[cells[0]] = int(n.group(1))
    return found


def abc_library(tmp):
    """The gate library Yosys writes for "abc -g AND,XOR": each gate's area in ABC's own units.
    Yosys writes it to a folder of its own and names it in the ABC script, which -nocleanup keeps."""
    work = Path(tmp) / "genlib"
    work.mkdir()
    (work / "one.sv").write_text(ONE_CELL)
    script = "read_verilog -sv one.sv; synth -flatten -noabc -top one_xor; abc -g AND,XOR -nocleanup"
    subprocess.run(["yosys", "-q", "-p", script], cwd=work, capture_output=True, text=True, check=True)
    kept = sorted(work.glob("_tmp_yosys-abc-*"))
    m = re.search(r"read_library\s+([^\s;]+)", (kept[0] / "abc.script").read_text()) if kept else None
    if not m:
        sys.exit("could not find the gate library Yosys wrote for ABC")
    lib = Path(m.group(1))
    gates = {g: int(a) for g, a in re.findall(r"^GATE\s+(\w+)\s+(\d+)", lib.read_text(), re.M)}
    if lib.parent.name.startswith("yosys-abc-"):
        shutil.rmtree(lib.parent, ignore_errors=True)
    return {g: gates[g] for g in ("NOT", "AND", "XOR")}


# ---------------------------------------------------------------- measurement

def cell_type(c):
    return c["type"][2:-1]                    # "$_AND_" -> "AND"


def pareto(pairs):
    return {p for p in pairs if not any(q != p and q[0] >= p[0] and q[1] >= p[1] for q in pairs)}


def measure(mod):
    cells = list(mod["cells"].values())
    count, drv = {}, {}
    for c in cells:
        t = cell_type(c)
        count[t] = count.get(t, 0) + 1
        if t == "DFF_P":
            continue
        if t not in KIND:
            sys.exit(f"unexpected cell type {t}")
        for b in c["connections"]["Y"]:
            drv[b] = c
    memo = {}

    def front(bit):
        if not isinstance(bit, int) or bit not in drv:
            return {(0, 0)}
        if bit in memo:
            return memo[bit]
        c = drv[bit]
        s = set()
        for k in ("A", "B", "S"):
            for x in c["connections"].get(k, []):
                s |= front(x)
        kind = KIND[cell_type(c)]
        if kind == "a":
            s = {(a + 1, x) for a, x in s}
        elif kind == "x":
            s = {(a, x + 1) for a, x in s}
        memo[bit] = s = pareto(s)
        return s

    sinks = [b for name, p in mod["ports"].items() if p["direction"] == "output" for b in p["bits"]]
    sinks += [b for c in cells if cell_type(c) == "DFF_P" for b in c["connections"]["D"]]
    fr = set()
    for b in sinks:
        fr |= front(b)
    fr = pareto(fr)
    out = {"cells": dict(sorted(count.items())), "front": sorted([list(p) for p in fr]),
           "levels": max(a + x for a, x in fr)}
    # for a register file, also the depth into the result register c_r alone
    if "c_r" in mod.get("netnames", {}):
        qbits = set(mod["netnames"]["c_r"]["bits"])
        fc = set()
        for c in cells:
            if cell_type(c) == "DFF_P" and c["connections"]["Q"][0] in qbits:
                fc |= front(c["connections"]["D"][0])
        out["front_c"] = sorted([list(p) for p in pareto(fc)])
    return out


# ---------------------------------------------------------------- simulation

def evaluate(mod, given, mask):
    """Values of every bit, bit-sliced: bit t of a value is test case t."""
    drv = {}
    for c in mod["cells"].values():
        if cell_type(c) != "DFF_P":
            drv[c["connections"]["Y"][0]] = c
    val = dict(given)
    stack = []

    def get(bit):
        if bit == "0":
            return 0
        if bit == "1":
            return mask
        if bit in val:
            return val[bit]
        if bit not in drv:
            raise KeyError(bit)
        stack.append(bit)
        while stack:
            b = stack[-1]
            c = drv[b]
            ins = [x for k in ("A", "B", "S") for x in c["connections"].get(k, [])]
            pending = [x for x in ins if isinstance(x, int) and x not in val]
            if pending:
                for x in pending:
                    if x not in drv:
                        raise KeyError(x)
                    stack.append(x)
                continue
            v = [0 if x == "0" else mask if x == "1" else val[x] for x in ins]
            t = cell_type(c)
            r = {"AND": lambda: v[0] & v[1], "NAND": lambda: ~(v[0] & v[1]) & mask,
                 "OR": lambda: v[0] | v[1], "NOR": lambda: ~(v[0] | v[1]) & mask,
                 "XOR": lambda: v[0] ^ v[1], "XNOR": lambda: ~(v[0] ^ v[1]) & mask,
                 "NOT": lambda: ~v[0] & mask, "MUX": lambda: (v[0] & ~v[2]) | (v[1] & v[2])}[t]()
            val[b] = r
            stack.pop()
        return val[bit]

    return get


def pack(values, bit):
    return int("".join("1" if (v >> bit) & 1 else "0" for v in reversed(values)), 2)


def periodic(j, n):
    """Bit t of the result is bit j of t, for t < 2^n."""
    block = ((1 << (1 << j)) - 1) << (1 << j)
    period = 1 << (j + 1)
    return block * (((1 << (1 << n)) - 1) // ((1 << period) - 1))


def cases(widths, seed):
    """Test inputs: every combination if there are at most 2^20, else 2048 at random."""
    total = sum(widths)
    if total <= 20:
        n = 1 << total
        cols, shift = [], 0
        for w in widths:
            cols.append([periodic(shift + i, total) for i in range(w)])
            shift += w
        rows = [[(t >> sum(widths[:k])) & ((1 << widths[k]) - 1) for k in range(len(widths))]
                for t in range(n)]
        return n, cols, rows, f"all {n}"
    rng = random.Random(seed)
    n = 2048
    rows = [[rng.getrandbits(w) for w in widths] for _ in range(n)]
    cols = [[pack([r[k] for r in rows], i) for i in range(w)] for k, w in enumerate(widths)]
    return n, cols, rows, f"random {n}"


def check_comb(mod, ins, model, seed, out="c"):
    widths = [len(mod["ports"][name]["bits"]) for name in ins]
    n, cols, rows, how = cases(widths, seed)
    mask = (1 << n) - 1
    given = {}
    for name, col in zip(ins, cols):
        for b, v in zip(mod["ports"][name]["bits"], col):
            given[b] = v
    get = evaluate(mod, given, mask)
    want = [model(*r) for r in rows]
    for i, b in enumerate(mod["ports"][out]["bits"]):
        if get(b) != pack(want, i):
            return f"FAILED on output bit {i}"
    return how


def check_digit(mod, m, p, d, seed):
    """Load a and b, run m/D clocks, and check c and done after each one."""
    widths = [m, m]
    n, cols, rows, how = cases(widths, seed)
    mask = (1 << n) - 1
    port = {k: v["bits"] for k, v in mod["ports"].items()}
    flops = [c for c in mod["cells"].values() if cell_type(c) == "DFF_P"]
    state = {c["connections"]["Q"][0]: 0 for c in flops}
    want = [fmul(a, b, p) for a, b in rows]

    def inputs(start):
        given = dict(state)
        given[port["start"][0]] = mask if start else 0
        for k, col in (("a", cols[0]), ("b", cols[1])):
            for b, v in zip(port[k], col):
                given[b] = v
        return given

    def clock(start):
        """One rising edge, then the outputs as they stand after it with start at 0."""
        get = evaluate(mod, inputs(start), mask)
        nxt = {c["connections"]["Q"][0]: get(c["connections"]["D"][0]) for c in flops}
        state.update(nxt)
        return evaluate(mod, inputs(False), mask)

    clock(True)
    steps = m // d
    for k in range(steps):
        get = clock(False)
        done = get(port["done"][0])
        if done != (mask if k == steps - 1 else 0):
            return f"FAILED: done wrong after clock {k + 1}"
    for i, b in enumerate(port["c"]):
        if get(b) != pack(want, i):
            return f"FAILED on output bit {i}"
    get = clock(False)
    for i, b in enumerate(port["c"]):
        if get(b) != pack(want, i):
            return f"FAILED: c moved after done, bit {i}"
    return how


# ---------------------------------------------------------------- the runs

def plan():
    jobs = []

    def add(design, field, m, p, flows, extra=None, seq=False):
        params = {"M": m, "POLY": f"64'h{p:X}"}
        params.update(extra or {})
        for f in flows:
            jobs.append({"design": design, "field": field, "m": m, "poly": f"0x{p:X}",
                         "params": params, "flow": f, "seq": seq})

    three = ("written", "area", "delay")
    for name, m, p in FIELDS:
        add("gf_mul", name, m, p, three)
        add("gf_mul_school", name, m, p, three)
        if m % 2 == 0:
            add("gf_mul_kara", name, m, p, three)
        add("gf_sqr", name, m, p, three)
    for name, m, p in FIELDS[:4]:
        add("gf_inv", name, m, p, three)
    for name in ("aes", "raid6"):
        m, p = 8, dict((f[0], f[2]) for f in FIELDS)[name]
        for g in (0x02, 0x03):
            add("gf_cmul", name, m, p, three, {"G": f"64'h{g:02X}"})
    for g in RS528:
        add("gf_cmul", "rs528", 10, 0x409, three, {"G": f"64'h{g:X}"})
    for name, m, p, ds in (("gf16", 4, 0x13, (1, 2, 4)), ("raid6", 8, 0x11D, (1, 2, 4, 8))):
        for d in ds:
            add("gf_mul_digit_step", name, m, p, three, {"D": d})
            add("gf_mul_digit_step", name, m, p, ("price",), {"D": d})
            add("gf_mul_digit", name, m, p, ("price",), {"D": d}, seq=True)
        for design in ("gf_mul", "gf_mul_school", "gf_mul_kara"):
            add(design, name, m, p, ("price",))
    for m in range(2, 33):
        p = sweep_poly(m)
        add("gf_mul", f"sweep{m}", m, p, three)
        add("gf_mul_school", f"sweep{m}", m, p, three)
    return jobs


def run(job, tmp):
    t0 = time.time()
    mod = synth(job["design"], job["params"], job["flow"], tmp, job["seq"])
    res = measure(mod)
    m = job["m"]
    p = int(job["poly"], 16)
    seed = zlib.crc32(json.dumps(job, sort_keys=True).encode())
    d = job["design"]
    if d in ("gf_mul", "gf_mul_school", "gf_mul_kara"):
        how = check_comb(mod, ("a", "b"), lambda a, b: fmul(a, b, p), seed)
    elif d == "gf_sqr":
        how = check_comb(mod, ("a",), lambda a: fmul(a, a, p), seed)
    elif d == "gf_inv":
        how = check_comb(mod, ("a",), lambda a: finv(a, m, p), seed)
    elif d == "gf_cmul":
        g = int(job["params"]["G"].split("h")[1], 16)
        how = check_comb(mod, ("b",), lambda b: fmul(g, b, p), seed)
    elif d == "gf_mul_digit_step":
        dd = job["params"]["D"]

        def step(ci, a, dig):
            r = fmul(ci, 1 << dd, p)
            for i in range(dd):
                if (dig >> i) & 1:
                    r ^= fmul(a, 1 << i, p)
            return r
        how = check_comb(mod, ("c_in", "a", "digit"), step, seed, "c_out")
    else:
        how = check_digit(mod, m, p, job["params"]["D"], seed)
    out = {k: job[k] for k in ("design", "field", "m", "poly", "flow")}
    for k in ("G", "D"):
        if k in job["params"]:
            out[k.lower()] = job["params"][k] if k == "D" else "0x" + job["params"][k].split("h")[1]
    out.update(res)
    out["checked"] = how
    return out, time.time() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true", help="rewrite data/ch46/gf_synth.json")
    args = ap.parse_args()
    if shutil.which("yosys") is None:
        print("yosys is not on the PATH; install the OSS CAD Suite or Yosys first")
        return 2
    sys.setrecursionlimit(100000)
    t0 = time.time()
    jobs = plan()
    results = [None] * len(jobs)
    failed = 0
    with tempfile.TemporaryDirectory() as tmp:
        cost = prices(tmp)
        units = abc_library(tmp)
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            futs = {pool.submit(run, j, tmp): i for i, j in enumerate(jobs)}
            for f in concurrent.futures.as_completed(futs):
                i = futs[f]
                results[i], _ = f.result()
                if results[i]["checked"].startswith("FAILED"):
                    failed += 1
                    print("simulation", results[i]["checked"], json.dumps(jobs[i]))
    for r in results:
        r["transistors"] = sum(cost[t] * n for t, n in r["cells"].items())
    data = {
        "chapter": "Lab: Area and Delay of GF Multipliers",
        "yosys": yosys_version(),
        "machine": platform.machine(),
        "system": platform.system(),
        "flows": FLOWS,
        "prices": cost,
        "abc_area": units,
        "runs": results,
    }
    elapsed = time.time() - t0
    print(f"{len(results)} netlists synthesized and simulated in {elapsed:.0f} s, {failed} failed")
    if failed:
        return 1
    if args.write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(data, indent=1) + "\n")
        print(f"wrote {DATA.relative_to(LAB)}")
        return 0
    old = json.loads(DATA.read_text())
    differ = [(a["design"], a["field"], a["flow"]) for a, b in zip(results, old["runs"]) if a != b]
    if len(old["runs"]) != len(results) or differ or old["prices"] != cost or old.get("abc_area") != units:
        print(f"the measurement differs from {DATA.relative_to(LAB)}: {differ[:5]}")
        return 1
    print(f"the measurement matches {DATA.relative_to(LAB)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
