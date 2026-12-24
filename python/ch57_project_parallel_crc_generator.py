"""Reproduce every number in chapter 57 of Error Correction Coding,
"Project: Parallel CRC Generator".

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees.

The generated SystemVerilog in hdl/crc/ is read here as text. Every wire and every
assign of a step or a trimming stage becomes the set of inputs it adds up, the XOR
gates and levels are counted from the same text, and the result is compared with a
division that takes one message bit at a time. Nothing is imported from the
generator, so a mistake shared with it is unlikely. The counts that come from
Verilator, SymbiYosys and Yosys are read from the records in data/ch57/.

Usage: python3 python/ch57_project_parallel_crc_generator.py
Needs Python 3.10 or later and the standard library only.
"""

import json
import re
import sys
import zlib
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
HDL = LAB / "hdl" / "crc"
F32 = 0xFFFFFFFF

# name, r, polynomial, initial value, reflected in and out, final XOR, W
DESIGNS = [
    ("crc5_token_d4", 5, 0x05, 0, False, 0, 4),
    ("crc5_usb_d11", 5, 0x05, 0x1F, True, 0x1F, 11),
    ("crc8_smbus_d16", 8, 0x07, 0, False, 0, 16),
    ("crc8_smbus_d32", 8, 0x07, 0, False, 0, 32),
    ("crc16_t10dif_d32", 16, 0x8BB7, 0, False, 0, 32),
    ("crc32_d8", 32, 0x04C11DB7, F32, True, F32, 8),
    ("crc32_d64", 32, 0x04C11DB7, F32, True, F32, 64),
    ("crc32_d64_rows", 32, 0x04C11DB7, F32, True, F32, 64),
    ("crc32_d64_ahead", 32, 0x04C11DB7, F32, True, F32, 64),
    ("crc32c_d64", 32, 0x1EDC6F41, F32, True, F32, 64),
]


def same(label, computed, stated):
    computed, stated = str(computed), str(stated)
    print(f"  {label:<62} {computed:<18} {stated}")
    if computed != stated:
        print(f"MISMATCH in '{label}': computed {computed}, the chapter states {stated}")
        sys.exit(1)


def require(label, holds):
    print(f"  {label:<62} {'holds' if holds else 'FAILS'}")
    if not holds:
        print(f"MISMATCH: '{label}' does not hold")
        sys.exit(1)


def section(name):
    print(f"\n{name}")


# ------------------------------------------------------- polynomials and division

def timesx(v, r, poly):
    v <<= 1
    return v ^ (1 << r | poly) if v >> r else v


def times(a, b, r, poly):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a, b = timesx(a, r, poly), b >> 1
    return out


def reverse(v, n):
    return int(format(v, f"0{n}b")[::-1], 2)


def lanes_of(w):
    return w // 8 if w % 8 == 0 else 1


def stages_of(w):
    return (lanes_of(w) - 1).bit_length()


def serial(design, s, d, count):
    """count wire bits of the word d through the shift register, s as the module holds it."""
    _, r, poly, _, ref, _, w = design
    unit = w // lanes_of(w)
    s = reverse(s, r) if ref else s
    for k in range(count):
        at = k if ref else k // unit * unit + unit - 1 - k % unit
        s = timesx(s ^ (d >> at & 1) << (r - 1), r, poly)
    return reverse(s, r) if ref else s


# --------------------------------------------------- the generated text as equations

def read(design, part):
    """(rows, inputs, XOR gates, levels) of one module of a generated file. Row i is the
    set of inputs that output i adds up, one bit each, the first port lowest."""
    text = (HDL / f"{design[0]}.sv").read_text()
    body = re.search(rf"module {design[0]}_{part} \((.*?)endmodule", text, re.S).group(1)
    signal, inputs = {}, 0
    for high, name in re.findall(r"input\s+logic \[(\d+):0\] (\w+)", body):
        for i in range(int(high) + 1):
            signal[f"{name}[{i}]"] = (1 << inputs, 0)
            inputs += 1
    rows, gates, levels = [], 0, 0
    for left, right in re.findall(r"(?:wire|assign) (\S+) = ([^;]*);", body):
        stack = []
        for token in re.findall(r"[()]|[\w\[\]]+", right) + [")"]:
            if token == "(":
                continue
            if token != ")":
                stack.append(signal[token])
            elif len(stack) > 1:
                b, a = stack.pop(), stack.pop()
                stack.append((a[0] ^ b[0], max(a[1], b[1]) + 1))
                gates += 1
        signal[left] = stack[0]
        if "[" in left:
            rows.append(stack[0][0])
            levels = max(levels, stack[0][1])
    return rows, inputs, gates, levels


def apply(rows, v):
    return sum(((row & v).bit_count() & 1) << i for i, row in enumerate(rows))


class Module:
    """One generated module, run from the equations in its text."""

    def __init__(self, design):
        self.design = design
        name, self.r, _, _, _, _, self.w = design
        if name.endswith("ahead"):
            data, self.data_gates = read(design, "data"), read(design, "data")[2]
            loop = read(design, "loop")
            mask = (1 << self.r) - 1
            self.step = [(row & mask) | data[0][i] << self.r for i, row in enumerate(loop[0])]
            require(f"{name}: output i of the loop adds q[i] once",
                    all(row >> self.r == 1 << i for i, row in enumerate(loop[0])))
            self.gates, self.levels = data[2] + loop[2], loop[3]
            self.loop_gates, self.data_levels = loop[2], data[3]
        else:
            self.step, _, self.gates, self.levels = read(design, "step")
        self.trims = [read(design, f"trim{8 << k}") for k in range(stages_of(self.w))]

    def next(self, s, d):
        return apply(self.step, s | d << self.r)

    def beats(self, data):
        size = lanes_of(self.w)
        return [(int.from_bytes(data[i:i + size], "little"), max(0, size - len(data) + i))
                for i in range(0, len(data), size)]

    def trace(self, beats):
        """The register after every beat, then after every trimming stage, then the CRC."""
        _, r, _, init, ref, xorout, _ = self.design
        s = reverse(init, r) if ref else init
        out = []
        for d, empty in beats:
            s = self.next(s, d)
            out.append(s)
        for k, trim in enumerate(self.trims):
            if empty >> k & 1:
                s = apply(trim[0], s)
            out.append(s)
        return out + [s ^ xorout]

    def crc(self, data):
        return self.trace(self.beats(data))[-1]


def flops(r, w, ahead=False):
    """The register, then a register, a valid bit and the empty bits still needed at each stage."""
    stages = stages_of(w)
    return r + sum(r + 1 + stages - k for k in range(stages + 1)) + (r + 2 + stages if ahead else 0)


def main():
    modules = {}
    section("The generated files against the division, one input at a time")
    stated = {"crc5_token_d4": "8, 3, 9", "crc5_usb_d11": "23, 5, 16", "crc8_smbus_d16": "44, 5, 24",
              "crc8_smbus_d32": "79, 6, 40", "crc16_t10dif_d32": "142, 7, 48", "crc32_d8": "71, 5, 40",
              "crc32_d64": "452, 7, 96", "crc32_d64_rows": "937, 6, 96", "crc32_d64_ahead": "669, 5, 96",
              "crc32c_d64": "454, 7, 96"}
    for design in DESIGNS:
        name, r, _, _, _, _, w = design
        m = modules[name] = Module(design)
        same(f"{name}: XOR gates, levels in the loop, inputs", f"{m.gates}, {m.levels}, {r + w}", stated[name])
        ok = all(m.next(s, d) == serial(design, s, d, w) for s, d in
                 [(0, 0)] + [(1 << i, 0) for i in range(r)] + [(0, 1 << i) for i in range(w)])
        ok &= all(serial(design, apply(t[0], 1 << i), 0, 8 << k) == 1 << i
                  for k, t in enumerate(m.trims) for i in range(r))
        require(f"{name}: right for zero and every single 1", ok)
    big, rows, ahead = modules["crc32_d64"], modules["crc32_d64_rows"], modules["crc32_d64_ahead"]

    section("The frame that opens the chapter")
    arp = bytes.fromhex("ffffffffffff0050b607865a080600010800060400010050b607865ac0a86401"
                        "ffffffffffffc0a86402") + bytes(18)
    same("bytes and bits of the ARP frame", f"{len(arp)}, {8 * len(arp)}", "60, 480")
    beats = big.beats(arp)
    same("beats of eight bytes, empty lanes in the last", f"{len(beats)}, {beats[-1][1]}", "8, 4")
    same("its CRC from the generated module", f"{big.crc(arp):08X}", "47ED1E58")
    same("the same from zlib", f"{zlib.crc32(arp):08X}", "47ED1E58")
    same("the register before trimming, inverted", f"{big.trace(beats)[len(beats) - 1] ^ F32:08X}", "3A2D2FB9")
    same("clocks from the last beat to the CRC", 1 + stages_of(64), 4)
    record = json.loads((LAB / "data" / "ch57" / "crc_bench.json").read_text())
    checks = {row["fault"]: row for row in record["self_checks"]}
    nine = big.trace(big.beats(b"123456789"))
    slip = apply(big.trims[2][0], apply(big.trims[0][0], apply(big.trims[0][0], nine[1]))) ^ F32
    same("123456789 with the second stage a copy of the first", f"{slip:08X}", "00C49E49")
    same("the same from the record of the planted faults", checks["trim"]["check_value"], "00C49E49")

    section("Places in the word and in the register")
    same("lane and place of wire bit 0, lowest bit first", 0, 0)
    same("place of wire bit 0, highest bit first", 0 // 8 * 8 + 7 - 0 % 8, 7)
    same("place of wire bit 13, highest bit first", 13 // 8 * 8 + 7 - 13 % 8, 10)

    section("The equations of the four-bit step")
    columns = []
    v = 1
    for _ in range(5):
        v = timesx(v, 5, 0x05)
    for _ in range(4):
        columns.append(format(v, "05b"))
        v = timesx(v, 5, 0x05)
    same("x^5 to x^8 modulo x^5 + x^2 + 1", " ".join(columns), "00101 01010 10100 01101")
    ones = sum(c.count("1") for c in columns) + 1
    same("ones in the columns and in the kept register bit", ones, 10)
    same("gates with every sum alone, merges and sums", f"{ones - 5} + 4 = {ones - 1}", "5 + 4 = 9")
    token = modules["crc5_token_d4"]
    s, path = 0, []
    for word in (0b0101, 0b0000, 0b1000):
        s = token.next(s, word)
        path.append(format(s, "05b"))
    same("register after the words 0101, 0000 and 1000", " ".join(path), "10001 11101 01110")

    section("Sharing, and the sums that wait outside the loop")
    require("each register bit enters every sum beside one and the same data bit",
            all((row & F32) == reverse(row >> 32 & F32, 32) or (row & F32) == row >> 32 & F32 for row in rows.step))
    joined = sum((row >> 32).bit_count() - 1 for row in rows.step)
    same("gates with every sum alone, sums and merges", f"{joined} + 32 = {joined + 32}", "905 + 32 = 937")
    same("the same counted in the text of crc32_d64_rows", rows.gates, 937)
    same("share of them left by the greedy pass", f"{big.gates / rows.gates:.3f}", "0.482")
    same("gates of the data sums and of the loop", f"{ahead.data_gates} + {ahead.loop_gates} = {ahead.gates}",
         "420 + 249 = 669")
    same("levels of the data sums and of the loop", f"{ahead.data_levels}, {ahead.levels}", "7, 5")
    same("gates added by the data register, in percent", f"{100 * (ahead.gates / big.gates - 1):.1f}", "48.0")

    section("Trimming")
    same("inverse of x modulo the CRC-32 polynomial", f"{(1 << 32 | 0x04C11DB7) >> 1:08X}", "82608EDB")
    same("x times it", times(2, (1 << 32 | 0x04C11DB7) >> 1, 32, 0x04C11DB7), 1)
    same("XOR gates of the three stages", " + ".join(str(t[2]) for t in big.trims)
         + f" = {sum(t[2] for t in big.trims)}", "61 + 121 + 210 = 392")
    same("levels of the three stages", ", ".join(str(t[3]) for t in big.trims), "5, 5, 6")
    same("the same with every sum alone", " + ".join(str(t[2]) for t in rows.trims)
         + f" = {sum(t[2] for t in rows.trims)}", "128 + 242 + 455 = 825")
    same("register of 123456789 after two beats", f"{nine[0]:08X} {nine[1]:08X}", "651F2550 F173E5D8")
    same("after the three stages", " ".join(f"{v:08X}" for v in nine[2:5]), "A7079AD1 0C3E319F 340BC6D9")
    same("inverted, the CRC", f"{nine[5]:08X}", "CBF43926")

    section("Published frames through the generated text")
    up = bytes(range(256))
    read_command = bytes.fromhex("01c000000000000000000000000000001400000000000400"
                                 "000000140000001828000000000000000200000000000000")
    for label, name, data, want in [
            ("CRC-8/SMBUS of 123456789, 16 bits a clock", "crc8_smbus_d16", b"123456789", "F4"),
            ("CRC-8/SMBUS of 123456789, 32 bits a clock", "crc8_smbus_d32", b"123456789", "F4"),
            ("CRC-16/T10-DIF of 123456789", "crc16_t10dif_d32", b"123456789", "D0DB"),
            ("CRC-16/T10-DIF of a sector counting up", "crc16_t10dif_d32", up * 2, "4F10"),
            ("CRC-32 of 123456789, 8 bits a clock", "crc32_d8", b"123456789", "CBF43926"),
            ("CRC-32 of 123456789, data sums ahead", "crc32_d64_ahead", b"123456789", "CBF43926"),
            ("CRC-32C of 123456789", "crc32c_d64", b"123456789", "E3069283"),
            ("CRC-32C of 32 bytes of zeros", "crc32c_d64", bytes(32), "8A9136AA"),
            ("CRC-32C of the iSCSI read command", "crc32c_d64", read_command, "D9963A56"),
            ("CRC-32C of 4,096 bytes of 00", "crc32c_d64", bytes(4096), "98F94189"),
            ("CRC-32C of 4,096 bytes of FF", "crc32c_d64", b"\xff" * 4096, "25C1FE13"),
            ("CRC-32C of 4,096 bytes counting up", "crc32c_d64", up * 16, "9C71FE32"),
            ("CRC-32C of 4,096 bytes counting down", "crc32c_d64", up[::-1] * 16, "214941A8")]:
        m = modules[name]
        same(label, f"{m.crc(data):0{m.r // 4}X}", want)
    usb = modules["crc5_usb_d11"]
    for label, sent, want in [("USB SETUP token", "10101000111", "10111"), ("USB IN token", "00001110010", "01110"),
                              ("USB SOF token", "00001000111", "10100")]:
        crc = usb.trace([(int(sent[::-1], 2), 0)])[-1]
        same(f"{label}, check bits in the order of the wire", format(crc, "05b")[::-1], want)

    section("What the self-checks see")
    table = {"none": "yes yes yes CBF43926", "term": "no yes no CBF43926", "lane": "no no no 1898913F",
             "trim": "no no no 00C49E49", "mask": "yes yes no CBF43926", "poly": "no no no E3069283",
             "typed": "yes no no E3069283"}
    for fault, want in table.items():
        row = checks[fault]
        got = " ".join("yes" if row[k] else "no" for k in ("units", "published", "messages"))
        same(f"{fault}: single 1s, check value, messages", f"{got} {row['check_value']}", want)

    section("The simulation record")
    runs = record["runs"]
    same("messages of one, two and three four-bit words", 16 + 16 ** 2 + 16 ** 3, 4368)
    for name, want in {"crc5_token_d4": "4368 12816 0", "crc5_usb_d11": "2048 2048 0",
                       "crc8_smbus_d16": "1781 58667 0", "crc8_smbus_d32": "1781 29747 0",
                       "crc16_t10dif_d32": "1782 29831 0", "crc32_d8": "1782 116209 0",
                       "crc32_d64": "1782 15149 0", "crc32_d64_rows": "1782 15376 0",
                       "crc32_d64_ahead": "1782 15258 0", "crc32c_d64": "1787 17014 0",
                       "fault_term": "1782 15149 1594", "fault_lane": "1782 15149 1781",
                       "fault_trim": "1782 15149 893", "fault_mask": "1782 15149 1560",
                       "fault_poly": "1782 15149 1782"}.items():
        run = runs[name]
        same(f"{name}: messages, beats, wrong", f"{run['messages']} {run['beats']} {run['mismatches']}", want)
    require("every count is the one predicted", all(r["mismatches"] == r["predicted"] for r in runs.values()))
    good = [r for name, r in runs.items() if not name.startswith("fault")]
    same("messages and published values over the ten modules",
         f"{sum(r['messages'] for r in good)}, {sum(r['published'] for r in good)}", "20675, 22")

    section("The proof record")
    proof = json.loads((LAB / "data" / "ch57" / "crc_formal.json").read_text())
    tasks = proof["tasks"]
    count = {}
    for t in tasks.values():
        count[t["verdict"]] = count.get(t["verdict"], 0) + 1
    same("tasks", len(tasks), 42)
    same("passed, failed, out of time", f"{count['PASS']}, {count['FAIL']}, {count['TIMEOUT']}", "34, 5, 3")
    timed_out = " ".join(t["design"] for t in tasks.values() if t["verdict"] == "TIMEOUT")
    same("out of time", timed_out, "crc8_smbus_d32 crc16_t10dif_d32 crc32_d64")
    same("limit in seconds", f"{proof['limit_seconds']:g}", 120)
    same("cases that settle the 64-bit step", big.r + big.w, 96)

    section("The synthesis record")
    synth = json.loads((LAB / "data" / "ch57" / "crc_synth.json").read_text())["runs"]
    found = {}
    for row in synth:
        key = (row["design"], row["part"])
        cell = str(row["flops"]) if row["part"] == "module" else f"{row['gates']}/{row['levels']}"
        found[key] = (found[key] + " " if key in found else "") + cell
    for (name, part), want in {
            ("crc5_token_d4", "step"): "8/3 8/3 8/3", ("crc32_d8", "step"): "71/5 71/5 72/5",
            ("crc32_d64", "step"): "452/7 458/7 474/7", ("crc32_d64_rows", "step"): "684/6 669/6 674/6",
            ("crc32_d64_ahead", "data"): "420/7 423/7 426/7", ("crc32_d64_ahead", "loop"): "249/5 250/5 255/5",
            ("crc32c_d64", "step"): "454/7 458/7 482/7"}.items():
        same(f"{name} {part}: written, area, delay", found[name, part], want)
    for name, want in {"crc5_token_d4": 11, "crc8_smbus_d16": 27, "crc32_d8": 65, "crc32_d64": 170,
                       "crc32_d64_ahead": 207, "crc32c_d64": 170}.items():
        design = modules[name].design
        same(f"{name}: flip-flops by the formula", flops(design[1], design[6], name.endswith("ahead")), want)
        same(f"{name}: flip-flops in the netlist", found[name, "module"], want)
    require("the written netlists have the gates of the text, sums alone excepted",
            all(row["gates"] == {"step": modules[row["design"]].gates}.get(row["part"], row["gates"])
                for row in synth if row["part"] != "module" and row["flow"] == "written"
                and row["design"] != "crc32_d64_rows"))
    same("gates Yosys joins in crc32_d64_rows", rows.gates - 684, 253)
    same("share of the shared step in the best netlist of the rows", f"{669 / 452:.2f}", "1.48")

    section("Worked examples and exercises")
    sent = "10101000111"
    first = "".join(str(int(b) ^ 1) for b in sent[:5]) + sent[5:]
    same("SETUP token with the register of ones added", first, "01010000111")
    powers = []
    for i, bit in enumerate(first):
        if bit == "1":
            v = 1
            for _ in range(15 - i):
                v = timesx(v, 5, 0x05)
            powers.append(f"{15 - i}:{v:05b}")
    same("powers of x it selects", " ".join(powers), "14:11101 12:01110 7:10100 6:01010 5:00101")
    total = 0
    for p in powers:
        total ^= int(p.split(":")[1], 2)
    same("their sum, and its inverse", f"{total:05b} {total ^ 31:05b}", "01000 10111")
    same("stages, clocks and flip-flops at 256 bits", f"{stages_of(256)}, {1 + stages_of(256)}, {flops(32, 256)}",
         "5, 6, 245")
    same("stages, clocks and flip-flops at 128 bits", f"{stages_of(128)}, {1 + stages_of(128)}, {flops(32, 128)}",
         "4, 5, 207")
    same("flip-flops left at 64 bits with full beats only, saved", f"{32 + 33}, {flops(32, 64) - 65}", "65, 105")
    inverse = (1 << 8 | 0x07) >> 1
    same("inverse of x modulo x^8 + x^2 + x + 1", f"{inverse:02X}", "83")
    v = 1
    for _ in range(8):
        v = times(v, inverse, 8, 0x07)
    same("its eighth power, and that times x^8", f"{v:02X}, {times(v, 0x07, 8, 0x07):02X}", "D9, 01")
    arc = 0
    for byte in b"123456789":
        for i in range(8):
            arc = timesx(arc ^ (byte >> i & 1) << 15, 16, 0x8005)
    same("CRC-16/ARC of 123456789", f"{reverse(arc, 16):04X}", "BB3D")
    print("\nAll chapter 57 numbers reproduced.")


if __name__ == "__main__":
    main()
