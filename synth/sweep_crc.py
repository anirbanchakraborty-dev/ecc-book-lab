"""Generate CRC modules from 8 to 512 bits a clock, check them, synthesize them, count.

The chapter is "Lab: CRC Throughput and Coverage" in Error Correction Coding. The
generator is hdl/crc/gen_crc.py, used as it stands. Four CRCs are written at
seven widths in two forms, with common pairs shared and with every row built
alone, and CRC-32 is written once more with the data sums registered ahead of
the loop. The files go to a temporary directory and are not kept.

Checks, before any count is recorded:

    equations   the generator's own self-check, which includes the published check
                value and 200 random messages against the bitwise division.
    step        each netlist on zero, on every single 1 and on 256 random inputs,
                against the bitwise division.
    module      the netlist of the whole module, flip-flops included, run for 400
                clocks on 32 random streams of messages at once, with gaps.

Flows, each run after "synth -flatten -noabc":

    written   nothing more. Yosys still joins two gates with the same inputs.
    area      "abc -g AND,XOR", with the script Yosys gives ABC by default.
    delay     "abc -g AND,XOR -script +strash;balance,-x;map".

Gates are two-input gates, and levels are the largest number of them on a path.
No cell library is used, so no area, delay or clock rate comes out.

    python3 synth/sweep_crc.py            measure and compare with the data file
    python3 synth/sweep_crc.py --write    measure and rewrite the data file

The data file is data/ch58/sweep.json. Exit status 2 means yosys is missing, 1
means a check failed or the measurement differs from the file.
"""

import argparse
import concurrent.futures
import json
import random
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch58" / "sweep.json"
sys.path.insert(0, str(LAB / "hdl" / "crc"))
sys.dont_write_bytecode = True
import gen_crc  # noqa: E402

F32 = 0xFFFFFFFF
CRCS = {                       # r, poly, init, refin, refout, xorout
    "crc8_smbus": (8, 0x07, 0, False, False, 0),
    "crc16_t10dif": (16, 0x8BB7, 0, False, False, 0),
    "crc32": (32, 0x04C11DB7, F32, True, True, F32),
    "crc32c": (32, 0x1EDC6F41, F32, True, True, F32),
}
WIDTHS = [8, 16, 32, 64, 128, 256, 512]
FLOWS = {
    "written": "",
    "area": "abc -g AND,XOR;",
    "delay": "abc -g AND,XOR -script +strash;balance,-x;map;",
}
STREAMS, CLOCKS, SEED = 32, 400, 58


def yosys(source, top, commands, out):
    """One module after synthesis, as Yosys writes it in JSON."""
    script = (f"read_verilog -sv {source}; synth -flatten -noabc -top {top}; {commands} "
              f"opt_clean; delete t:$scopeinfo; write_json {out}")
    r = subprocess.run(["yosys", "-q", "-p", script], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f"yosys failed on {top}: {r.stderr[-1000:]}")
    netlist = json.loads(out.read_text())["modules"][top]
    out.unlink()
    return netlist


class Netlist:
    """A netlist sorted once, then evaluated on many inputs at a time, one a bit."""

    def __init__(self, data):
        self.ports, self.flops, self.order = data["ports"], [], []
        self.depth = {"0": 0, "1": 0}
        for p in self.ports.values():
            if p["direction"] == "input":
                self.depth.update(dict.fromkeys(p["bits"], 0))
        waiting = []
        for cell in data["cells"].values():
            kind = cell["type"].strip("$_")
            pins = {k: b[0] for k, b in cell["connections"].items()}
            if "DFF" in kind:
                if kind != "DFF_P":
                    raise RuntimeError(f"unexpected cell {kind}")
                self.flops.append((pins["D"], pins["Q"]))
                self.depth[pins["Q"]] = 0
            else:
                waiting.append((kind, [pins[k] for k in ("A", "B", "S") if k in pins], pins["Y"]))
        while waiting:
            later = []
            for kind, ins, out in waiting:
                if all(b in self.depth for b in ins):
                    self.order.append((kind, ins, out))
                    self.depth[out] = max(self.depth[b] for b in ins) + (kind != "NOT")
                else:
                    later.append((kind, ins, out))
            if len(later) == len(waiting):
                raise RuntimeError("a loop of gates")
            waiting = later

    def count(self):
        cells = {}
        for kind, _, _ in self.order:
            cells[kind] = cells.get(kind, 0) + 1
        ends = [b for p in self.ports.values() if p["direction"] == "output" for b in p["bits"]]
        return {"gates": sum(n for k, n in cells.items() if k != "NOT"), "nots": cells.get("NOT", 0),
                "levels": max(self.depth[b] for b in ends)}

    def run(self, ports, width, state=None):
        """Port values in, as one integer of width bits for every wire of a port."""
        mask = (1 << width) - 1
        v = {"0": 0, "1": mask, **(state or {})}
        for name, bits in ports.items():
            v.update(zip(self.ports[name]["bits"], bits))
        for kind, ins, out in self.order:
            a, b = v[ins[0]], v[ins[-1]]
            if kind == "XOR":
                v[out] = a ^ b
            elif kind == "AND":
                v[out] = a & b
            elif kind == "OR":
                v[out] = a | b
            elif kind == "NOT":
                v[out] = a ^ mask
            elif kind == "XNOR":
                v[out] = a ^ b ^ mask
            elif kind == "NAND":
                v[out] = (a & b) ^ mask
            elif kind == "NOR":
                v[out] = (a | b) ^ mask
            elif kind == "ANDNOT":
                v[out] = a & (b ^ mask)
            elif kind == "ORNOT":
                v[out] = a | (b ^ mask)
            elif kind == "MUX":
                v[out] = (a & (b ^ mask)) | (v[ins[1]] & b)
            else:
                raise RuntimeError(f"unexpected cell {kind}")
        return v


def turned(columns, width):
    """Integers with one test a bit from a list of tests, or the other way about."""
    return [sum((c >> i & 1) << t for t, c in enumerate(columns)) for i in range(width)]


def turn(spec, v):
    return gen_crc.reflect(v, spec.r) if spec.refout else v


def part_right(spec, part, net):
    """Zero, every single 1 and 256 random inputs, against the bitwise division."""
    ports = {n: len(p["bits"]) for n, p in net.ports.items() if p["direction"] == "input"}
    total, rng = sum(ports.values()), random.Random(SEED)
    tests = [0] + [1 << i for i in range(total)] + [rng.getrandbits(total) for _ in range(256)]
    given, at = {}, 0
    for name, width in ports.items():
        given[name] = [t >> at & (1 << width) - 1 for t in tests]
        at += width
    v = net.run({n: turned(given[n], ports[n]) for n in ports}, len(tests))
    (out,) = [p["bits"] for p in net.ports.values() if p["direction"] == "output"]
    got = turned([v[b] for b in out], len(tests))
    zeros = [0] * spec.bits
    for t in range(len(tests)):
        if part == "step":
            want = turn(spec, gen_crc.serial(spec, turn(spec, given["s"][t]), gen_crc.beat_bits(spec, given["d"][t])))
        elif part == "data":
            want = turn(spec, gen_crc.serial(spec, 0, gen_crc.beat_bits(spec, given["d"][t])))
        elif part == "loop":
            want = turn(spec, gen_crc.serial(spec, turn(spec, given["s"][t]), zeros)) ^ given["q"][t]
        else:                                          # a trim: its zero bits lead back to where it began
            back = gen_crc.serial(spec, turn(spec, got[t]), [0] * int(part[4:]))
            if turn(spec, back) != given["t"][t]:
                return False
            continue
        if got[t] != want:
            return False
    return True


def module_right(spec, net):
    """Random messages on every stream, with gaps. Returns the number of CRCs compared, or 0."""
    rng, size = random.Random(SEED), gen_crc.lanes(spec)
    state = {q: 0 for _, q in net.flops}
    expected = [[] for _ in range(STREAMS)]
    seen, register = [0] * STREAMS, [spec.init] * STREAMS
    empty_width = len(net.ports["empty"]["bits"])
    for clock in range(CLOCKS):
        reset = clock < 12
        valid, last, empty, data = [], [], [], []
        for s in range(STREAMS):
            go = not reset and clock < CLOCKS - 20 and rng.random() < 0.8
            end = go and rng.random() < 0.35
            gap = rng.randrange(size) if end else 0
            word = rng.getrandbits(spec.bits)
            valid.append(int(go)), last.append(int(end)), empty.append(gap), data.append(word)
            if go:
                register[s] = gen_crc.serial(spec, register[s], gen_crc.beat_bits(spec, word, gap))
            if end:
                expected[s].append(gen_crc.finish(spec, register[s]))
                register[s] = spec.init
        one = lambda bits: [sum(b << s for s, b in enumerate(bits))]
        v = net.run({"clk": [0], "rst_n": [0 if reset else (1 << STREAMS) - 1], "valid": one(valid), "last": one(last),
                     "empty": turned(empty, empty_width), "data": turned(data, spec.bits)}, STREAMS, state)
        if not reset:
            ready = v[net.ports["crc_valid"]["bits"][0]]
            crc = turned([v[b] for b in net.ports["crc"]["bits"]], STREAMS)
            for s in range(STREAMS):
                if ready >> s & 1:
                    if seen[s] >= len(expected[s]) or crc[s] != expected[s][seen[s]]:
                        return 0
                    seen[s] += 1
        state = {q: v[d] for d, q in net.flops}
    return sum(seen) if seen == [len(e) for e in expected] else 0


def design(job):
    """Everything about one module: written, checked, synthesized and counted."""
    crc, bits, form = job
    spec = gen_crc.Spec(f"{crc}_d{bits}", *CRCS[crc], bits, share=form != "rows", ahead=form == "ahead")
    eq = gen_crc.Equations(spec)
    gen_crc.self_check(eq)
    row = {"crc": crc, "bits": bits, "form": form, "parts": {}}
    with tempfile.TemporaryDirectory() as tmp:
        source, out = Path(tmp) / f"{spec.name}.sv", Path(tmp) / "netlist.json"
        source.write_text(gen_crc.write(spec, eq), encoding="utf-8")
        halves = {"data": eq.data, "loop": eq.loop} if spec.ahead else {"step": eq}
        parts = {n: {"generator": {"gates": e.gates, "levels": e.depth}} for n, e in halves.items()}
        if form == "shared" and bits == max(WIDTHS):   # a trim does not depend on the width
            for k, sums in enumerate(eq.trims):
                parts[f"trim{8 << k}"] = {"generator": {"gates": sums.gates, "levels": sums.depth}}
        for part, counts in parts.items():
            for flow, commands in FLOWS.items():
                net = Netlist(yosys(source, f"{spec.name}_{part}", commands, out))
                if not part_right(spec, part, net):
                    raise RuntimeError(f"wrong netlist: {spec.name} {form} {part} {flow}")
                counts[flow] = net.count()
        row["parts"] = parts
        net = Netlist(yosys(source, spec.name, "dfflegalize -cell $_DFF_P_ x; simplemap;", out))
        row["flops"], row["crcs_compared"] = len(net.flops), module_right(spec, net)
        if not row["crcs_compared"]:
            raise RuntimeError(f"the module {spec.name} {form} gives a wrong CRC")
    return row


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true", help="rewrite data/ch58/sweep.json")
    args = ap.parse_args()
    if shutil.which("yosys") is None:
        print("yosys is not on the PATH")
        return 2
    start = time.time()
    version = subprocess.run(["yosys", "-V"], capture_output=True, text=True).stdout.strip()
    print(version)
    jobs = [(crc, bits, form) for crc in CRCS for form in ("shared", "rows") for bits in WIDTHS]
    jobs += [("crc32", bits, "ahead") for bits in WIDTHS if bits >= 32]
    heavy = sorted(jobs, key=lambda j: -j[1] * CRCS[j[0]][0])
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
            rows = dict(zip(heavy, pool.map(design, heavy)))
    except (RuntimeError, AssertionError, SystemExit) as e:
        print(f"FAILED: {e}")
        return 1
    runs = [rows[j] for j in jobs]
    print("  gates/levels of each part: as the generator counts, then after each flow")
    for row in runs:
        for part, counts in row["parts"].items():
            cells = " ".join(f"{c['gates']:>6}/{c['levels']:<2}" for c in counts.values())
            print(f"  {row['crc']:<12} {row['bits']:>4} {row['form']:<7} {part:<8} {cells}   {row['flops']} flip-flops")
    parts = sum(len(r["parts"]) * len(FLOWS) for r in runs)
    print(f"{len(runs)} modules and {parts} netlists of their parts, all right, "
          f"{sum(r['crcs_compared'] for r in runs)} CRCs compared, {time.time() - start:.0f} s")
    data = {"yosys": version, "flows": FLOWS, "seed": SEED, "streams": STREAMS, "clocks": CLOCKS, "runs": runs}
    if args.write:
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8")
        print(f"wrote {DATA.relative_to(LAB)}")
        return 0
    if json.loads(DATA.read_text(encoding="utf-8")) != data:
        print(f"the measurement differs from {DATA.relative_to(LAB)}")
        return 1
    print(f"the measurement matches {DATA.relative_to(LAB)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
