#!/usr/bin/env python3
"""Generator of parallel CRC modules, from "Project: Parallel CRC Generator" in
Error Correction Coding.

A CRC of r bits with generator g(x) keeps a register S(x), and a word of W message
bits M(x), first bit on the wire highest, moves it to

    S'(x) = (x^W S(x) + x^r M(x)) mod g(x).

The generator writes the r sums of that step from the powers of x modulo g(x),
builds the pairs of signals that several sums use only once, checks its own
equations, and writes a SystemVerilog module around them.

    python3 hdl/crc/gen_crc.py            write every module of DESIGNS beside this file
    python3 hdl/crc/gen_crc.py --check    write nothing, exit 1 when a file differs
    python3 hdl/crc/gen_crc.py --faults   plant each mistake and show which check sees it
    python3 hdl/crc/gen_crc.py --stdout --name crc8_d24 --crc-width 8 --poly 07 --bits 24

Byte 0 of a word is the first byte on the wire and sits in data[7:0]. A CRC with
refin set takes bit 0 of each byte first, and one without takes bit 7 first.
When --bits is no multiple of 8 the whole word is one unit and every beat is full.
Standard library only, Python 3.10 or newer.
"""

import argparse
import heapq
import random
import sys
import textwrap
import zlib
from collections import namedtuple
from pathlib import Path

HERE = Path(__file__).resolve().parent

# init is written with the coefficient of x^(r-1) first, as catalogues print it.
Spec = namedtuple("Spec", "name r poly init refin refout xorout bits share ahead what",
                  defaults=(True, False, ""))

F32 = 0xFFFFFFFF
DESIGNS = [
    Spec("crc5_token_d4", 5, 0x05, 0, False, False, 0, 4, True, False,
         "the CRC of the worked example, four bits a clock"),
    Spec("crc5_usb_d11", 5, 0x05, 0x1F, True, True, 0x1F, 11, True, False,
         "CRC-5/USB, a whole token in one clock"),
    Spec("crc8_smbus_d16", 8, 0x07, 0, False, False, 0, 16, True, False,
         "CRC-8/SMBUS, two bytes a clock"),
    Spec("crc8_smbus_d32", 8, 0x07, 0, False, False, 0, 32, True, False,
         "CRC-8/SMBUS, four bytes a clock"),
    Spec("crc16_t10dif_d32", 16, 0x8BB7, 0, False, False, 0, 32, True, False,
         "CRC-16/T10-DIF, four bytes a clock"),
    Spec("crc32_d8", 32, 0x04C11DB7, F32, True, True, F32, 8, True, False,
         "CRC-32, one byte a clock"),
    Spec("crc32_d64", 32, 0x04C11DB7, F32, True, True, F32, 64, True, False,
         "CRC-32, eight bytes a clock"),
    Spec("crc32_d64_rows", 32, 0x04C11DB7, F32, True, True, F32, 64, False, False,
         "CRC-32, eight bytes a clock, every sum built alone"),
    Spec("crc32_d64_ahead", 32, 0x04C11DB7, F32, True, True, F32, 64, True, True,
         "CRC-32, eight bytes a clock, data sums registered ahead of the loop"),
    Spec("crc32c_d64", 32, 0x1EDC6F41, F32, True, True, F32, 64, True, False,
         "CRC-32C, eight bytes a clock"),
]

# Published check values, the CRC of the nine bytes 123456789. They are found by the
# name of the CRC, the part of a module's name before _d, and never by its polynomial,
# so that a polynomial typed wrongly cannot choose the answer it is judged by.
CHECK_VALUES = {
    "crc8_smbus": 0xF4,
    "crc16_t10dif": 0xD0DB,
    "crc32": 0xCBF43926,
    "crc32c": 0xE3069283,
}

# Mistakes a generator can make, planted on request so that the checks can be
# seen to catch them. Nothing planted is ever written into this folder.
FAULTS = {
    "none": "the generator as it is",
    "term": "one sum loses the last signal added to it",
    "lane": "the bits of every byte are taken in the wrong order",
    "trim": "the second trimming stage repeats the first",
    "mask": "the empty lanes are not cleared",
    "poly": "the polynomial of CRC-32C under the name of CRC-32",
}


# --------------------------------------------------------------- arithmetic

def reflect(v, n):
    return int(format(v, f"0{n}b")[::-1], 2)


def timesx(v, g):
    v <<= 1
    return v ^ g if v >> (g.bit_length() - 1) else v


def mulmod(a, b, g):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a, b = timesx(a, g), b >> 1
    return out


def xpow(e, g):
    """x^e mod g. A negative e uses the inverse of x, which is (g + 1) / x."""
    base, e = (2, e) if e >= 0 else (g >> 1, -e)
    out = 1
    while e:
        if e & 1:
            out = mulmod(out, base, g)
        base, e = mulmod(base, base, g), e >> 1
    return out


def generator(spec):
    return 1 << spec.r | spec.poly


def unit(spec):
    return 8 if spec.bits % 8 == 0 else spec.bits


def lanes(spec):
    return spec.bits // unit(spec)


def stages(spec):
    return (lanes(spec) - 1).bit_length()


def empty_bits(spec):
    return max(1, stages(spec))


def wire(spec, k, swapped=False):
    """The place in the data word of the bit that comes k-th on the wire."""
    u = unit(spec)
    lane, within = divmod(k, u)
    return lane * u + (within if spec.refin != swapped else u - 1 - within)


def place(spec, i):
    """The place in the register of the coefficient of x^i."""
    return spec.r - 1 - i if spec.refout else i


# ------------------------------------------------------------ bitwise model

def serial(spec, s, bits):
    """The division, one message bit at a time, on the register with x^(r-1) first."""
    g = generator(spec)
    for b in bits:
        s = timesx(s ^ b << (spec.r - 1), g)
    return s


def beat_bits(spec, word, empty=0):
    """The message bits of one word in the order of the wire, empty lanes left out."""
    return [word >> wire(spec, k) & 1 for k in range(spec.bits - unit(spec) * empty)]


def finish(spec, s):
    return (reflect(s, spec.r) if spec.refout else s) ^ spec.xorout


def model(spec, beats):
    """The CRC of a message given as beats (word, empty), by the division alone."""
    s = spec.init
    for word, empty in beats:
        s = serial(spec, s, beat_bits(spec, word, empty))
    return finish(spec, s)


def pack(spec, data, rng=None):
    """Bytes as beats. The lanes past the end hold zeros, or random bits from rng."""
    size, out = lanes(spec), []
    for i in range(0, len(data), size):
        chunk = data[i:i + size]
        empty = size - len(chunk)
        if rng:
            chunk = chunk + rng.randbytes(empty)
        out.append((int.from_bytes(chunk, "little"), empty))
    return out


# ------------------------------------------------------------ the equations

class Sums:
    """XOR sums over named inputs: columns[i] holds the outputs that use input i.
    With share set, the pair of signals that occurs in the most sums is built
    once and becomes a signal of its own, until no pair occurs twice."""

    def __init__(self, names, columns, rows, arrival=None, share=True):
        self.names = list(names)
        self.level = list(arrival or [0] * len(names))
        self.pairs = []
        cols = list(columns)
        count = [[(cols[i] & cols[j]).bit_count() for j in range(i)] for i in range(len(cols))]
        while share:
            best = [max(c, default=0) for c in count]
            top = max(best)
            if top < 2:
                break
            i, j = min((count[j].index(top), j) for j in range(len(cols)) if best[j] == top)
            both = cols[i] & cols[j]
            cols[i] ^= both
            cols[j] ^= both
            cols.append(both)
            self.pairs.append((f"p{len(self.pairs)}", self.names[i], self.names[j]))
            self.names.append(self.pairs[-1][0])
            self.level.append(max(self.level[i], self.level[j]) + 1)
            count.append([0] * (len(cols) - 1))
            for k in (i, j, len(cols) - 1):
                for q in range(len(cols)):
                    if q != k:
                        count[max(k, q)][min(k, q)] = (cols[k] & cols[q]).bit_count()
        self.trees, self.depth, self.gates = [], 0, len(self.pairs)
        for row in range(rows):
            heap = [(self.level[i], i, self.names[i]) for i in range(len(cols)) if cols[i] >> row & 1]
            heapq.heapify(heap)
            order = len(cols)
            while len(heap) > 1:                       # the two earliest signals first
                a, b = heapq.heappop(heap), heapq.heappop(heap)
                heapq.heappush(heap, (max(a[0], b[0]) + 1, order, (a[2], b[2])))
                order += 1
                self.gates += 1
            self.trees.append(heap[0][2] if heap else "0")
            self.depth = max(self.depth, heap[0][0] if heap else 0)

    def value(self, inputs):
        """Every output for the given inputs."""
        now = dict(inputs)
        now["0"] = 0
        for name, a, b in self.pairs:
            now[name] = now[a] ^ now[b]

        def walk(t):
            return now[t] if isinstance(t, str) else walk(t[0]) ^ walk(t[1])
        return [walk(t) for t in self.trees]


def named(letter, v, n):
    return {f"{letter}[{i}]": v >> i & 1 for i in range(n)}


def number(bits):
    return sum(b << i for i, b in enumerate(bits))


class Equations:
    """The step and the trims of one module, in the places its registers use."""

    def __init__(self, spec, fault="none"):
        self.spec, self.fault = spec, fault
        r, w = spec.r, spec.bits
        g = 1 << 32 | 0x1EDC6F41 if fault == "poly" else generator(spec)
        powers = [xpow(r, g)]
        while len(powers) < w:
            powers.append(timesx(powers[-1], g))

        def spread(poly):                              # a polynomial as a set of outputs
            return sum(1 << place(spec, i) for i in range(r) if poly >> i & 1)

        def data(k):                                   # the k-th bit on the wire
            return f"d[{wire(spec, k, fault == 'lane')}]"
        self.merge = {}                                # e_k is wire bit k plus a register bit
        self.data = self.loop = self.step = None
        if spec.ahead:
            self.data = Sums([data(w - 1 - i) for i in range(w)],
                             [spread(p) for p in powers], r, share=spec.share)
            across = xpow(w, g)
            self.loop = Sums([f"s[{place(spec, i)}]" for i in range(r)] + [f"q[{i}]" for i in range(r)],
                             [spread(mulmod(across, 1 << i, g)) for i in range(r)]
                             + [1 << i for i in range(r)], r, share=spec.share)
            self.gates = self.data.gates + self.loop.gates
            self.depth = self.loop.depth
        else:
            names, cols, late = [], [], []
            for i in range(w):                         # the column x^(r+i), the wire bit w-1-i
                k = w - 1 - i
                if k < r:
                    self.merge[f"e{k}"] = (data(k), f"s[{place(spec, r - 1 - k)}]")
                names.append(f"e{k}" if k < r else data(k))
                cols.append(spread(powers[i]))
                late.append(int(k < r))
            for i in range(max(0, r - w)):             # register bits the word does not reach
                names.append(f"s[{place(spec, i)}]")
                cols.append(1 << place(spec, i + w))
                late.append(0)
            self.step = Sums(names, cols, r, late, spec.share)
            self.gates = self.step.gates + len(self.merge)
            self.depth = self.step.depth
        if fault == "term":
            sums = self.data or self.step
            sums.trees[0] = sums.trees[0][0]
        self.trims = []
        for k in range(stages(spec)):
            inverse = xpow(-8 * 2 ** (0 if fault == "trim" and k == 1 else k), g)
            cols = [spread(mulmod(inverse, 1 << i, g)) for i in range(r)]
            self.trims.append(Sums([f"t[{place(spec, i)}]" for i in range(r)], cols, r,
                                   share=spec.share))

    def next(self, s, d):
        now = {**named("s", s, self.spec.r), **named("d", d, self.spec.bits)}
        if self.data:
            now.update(named("q", number(self.data.value(now)), self.spec.r))
            return number(self.loop.value(now))
        now.update({name: now[a] ^ now[b] for name, (a, b) in self.merge.items()})
        return number(self.step.value(now))

    def trim(self, k, t):
        return number(self.trims[k].value(named("t", t, self.spec.r)))

    def run(self, beats):
        """What the written module returns for a message, clearing and trims included."""
        spec = self.spec
        s = reflect(spec.init, spec.r) if spec.refout else spec.init
        for word, empty in beats:
            if self.fault != "mask":
                word &= (1 << spec.bits - unit(spec) * empty) - 1
            s = self.next(s, word)
        for k in range(stages(spec)):
            if empty >> k & 1:
                s = self.trim(k, s)
        return s ^ spec.xorout


# ------------------------------------------------------------- self-checks

def check_units(eq):
    """The step and the trims against the division, for zero and every single bit.
    Both sides are sums of their inputs, so agreement there is agreement everywhere."""
    spec = eq.spec
    r, w = spec.r, spec.bits

    def straight(s):                                   # register places to x^(r-1) first
        return reflect(s, r) if spec.refout else s
    cases = [(0, 0)] + [(1 << i, 0) for i in range(r)] + [(0, 1 << i) for i in range(w)]
    for s, d in cases:
        if straight(eq.next(s, d)) != serial(spec, straight(s), beat_bits(spec, d)):
            return False
    for k in range(stages(spec)):
        for s in [0] + [1 << i for i in range(r)]:
            if serial(spec, straight(eq.trim(k, s)), [0] * (8 << k)) != straight(s):
                return False
    return True


def crc_name(spec):
    """crc32_d64_ahead computes the CRC called crc32."""
    return spec.name.split("_d")[0]


def check_published(eq):
    """The published check value. None where the word holds no bytes or no value is known."""
    want = CHECK_VALUES.get(crc_name(eq.spec))
    if want is None or unit(eq.spec) != 8:
        return None
    return eq.run(pack(eq.spec, b"123456789")) == want


def check_messages(eq, count=200, seed=57):
    """Random messages, one of every length from 1 to count bytes, against zlib for
    CRC-32 and against the division for the rest. The empty lanes hold random bits."""
    spec, rng = eq.spec, random.Random(seed)
    is_crc32 = crc_name(spec) == "crc32"
    for n in range(1, count + 1):
        if unit(spec) == 8:
            data = rng.randbytes(n)
            beats = pack(spec, data, rng)
        else:
            beats = [(rng.getrandbits(spec.bits), 0) for _ in range(n % 20 + 1)]
        want = zlib.crc32(data) if is_crc32 else model(spec, beats)
        if eq.run(beats) != want:
            return False
    return True


def self_check(eq):
    if not check_units(eq):
        raise SystemExit(f"{eq.spec.name}: the equations disagree with the division")
    if check_published(eq) is False:
        raise SystemExit(f"{eq.spec.name}: the published check value is not reproduced")
    if not check_messages(eq):
        raise SystemExit(f"{eq.spec.name}: a random message is wrong")


def fault_table():
    """Which self-check catches which mistake, on the 64-bit CRC-32 module. The last row
    is no slip of the generator: the polynomial of CRC-32C was typed into the table."""
    spec = next(s for s in DESIGNS if s.name == "crc32_d64")
    typed = spec._replace(poly=0x1EDC6F41)
    rows = []
    for name, eq in [(f, Equations(spec, f)) for f in FAULTS] + [("typed", Equations(typed))]:
        shown = eq.run(pack(spec, b"123456789"))
        rows.append({"fault": name, "units": check_units(eq), "published": check_published(eq),
                     "messages": check_messages(eq), "check_value": f"{shown:08X}"})
    return rows


# -------------------------------------------------------------- the writer

def text(tree, outer=True):
    if isinstance(tree, str):
        return "1'b0" if tree == "0" else tree
    body = f"{text(tree[0], False)} ^ {text(tree[1], False)}"
    return body if outer else f"({body})"


def assign(left, right):
    return textwrap.fill(f"assign {left} = {right};", 100, initial_indent="    ",
                         subsequent_indent="        ", break_long_words=False,
                         break_on_hyphens=False)


def sums_body(sums, out):
    lines = [f"    wire {name} = {a} ^ {b};" for name, a, b in sums.pairs]
    return lines + [assign(f"{out}[{i}]", text(t)) for i, t in enumerate(sums.trees)]


def module(name, note, ports, body):
    return [f"// {line}" for line in note] + [f"module {name} ("] + ports + [");"] + body \
        + ["endmodule", ""]


def port(kind, bits, name, tail=","):
    return f"    {kind:<6} logic [{bits - 1}:0] {name}{tail}"


def write(spec, eq=None):
    """The SystemVerilog file of one design."""
    eq = eq or Equations(spec)
    r, w, n = spec.r, spec.bits, spec.name
    size, u, ew, trims = lanes(spec), unit(spec), empty_bits(spec), stages(spec)
    digits = (r + 3) // 4
    init = reflect(spec.init, r) if spec.refout else spec.init
    what = spec.what or f"a CRC of {r} bits, {w} bits a clock"
    out = [f"// {n}.sv", "//", f"// {what[0].upper()}{what[1:]}.",
           "// Written by gen_crc.py. Change the generator and run it again, not this file.", "//",
           f"//   width {r}, polynomial {spec.poly:0{digits}X}, initial value {spec.init:0{digits}X},",
           f"//   refin {str(spec.refin).lower()}, refout {str(spec.refout).lower()}, "
           f"final XOR {spec.xorout:0{digits}X}, {w} bits a clock",
           f"//   {eq.gates} XOR gates in the step, {eq.depth} levels of them in the loop", "//",
           '// From "Project: Parallel CRC Generator" in Error Correction Coding.', ""]

    if spec.ahead:
        out += module(f"{n}_data", ["What the word adds to the register: q = x^r M(x) mod g(x)."],
                      [port("input", w, "d"), port("output", r, "q", "")], sums_body(eq.data, "q"))
        out += module(f"{n}_loop", ["The rest of the step: n = x^W S(x) mod g(x) + q."],
                      [port("input", r, "s"), port("input", r, "q"), port("output", r, "n", "")],
                      sums_body(eq.loop, "n"))
    else:
        body = [f"    wire {e} = {a} ^ {b};" for e, (a, b) in
                sorted(eq.merge.items(), key=lambda kv: int(kv[0][1:]))]
        out += module(f"{n}_step", ["One word of the division: n = (x^W S(x) + x^r M(x)) mod g(x).",
                                    "e0 is the first bit on the wire plus the register bit it meets."],
                      [port("input", r, "s"), port("input", w, "d"), port("output", r, "n", "")],
                      body + sums_body(eq.step, "n"))
    for k, trim in enumerate(eq.trims):
        out += module(f"{n}_trim{8 << k}",
                      [f"Takes {8 << k} zero bits back out: u = x^-{8 << k} T(x) mod g(x)."],
                      [port("input", r, "t"), port("output", r, "u", "")], sums_body(trim, "u"))

    top = [f"    localparam logic [{r - 1}:0] INIT   = {r}'h{init:0{digits}X};",
           f"    localparam logic [{r - 1}:0] XOROUT = {r}'h{spec.xorout:0{digits}X};", "",
           f"    logic [{r - 1}:0] s, n;                // the register and its next value"]
    if size > 1:
        top += ["", "    // The lanes past the end of the message read as zeros.",
                f"    logic [{size - 1}:0] keep;", f"    logic [{w - 1}:0] d;",
                "    assign keep[0] = 1'b1;"]
        for i in range(1, size):
            right = "1'b1" if eq.fault == "mask" else f"!(last && empty >= {ew}'d{size - i})"
            top += [f"    assign keep[{i}] = {right};"]
        top += [f"    assign d[{u * i + u - 1}:{u * i}] = data[{u * i + u - 1}:{u * i}] & {{{u}{{keep[{i}]}}}};"
                for i in range(size)]
    else:
        top += [f"    wire  [{w - 1}:0] d = data;"]
    v, l, z = "valid", "last", "empty"
    if spec.ahead:
        v, l, z = "valid_q", "last_q", "empty_q"
        top += ["", "    // The data sums, registered outside the loop.",
                f"    logic [{r - 1}:0] q, q_now;", "    logic        valid_q, last_q;"]
        top += [f"    logic [{ew - 1}:0]  empty_q;"] * bool(trims)
        top += [f"    {n}_data data_sums (.d(d), .q(q_now));", "    always_ff @(posedge clk) begin",
                "        valid_q <= rst_n && valid;", "        last_q  <= last;",
                "        q       <= q_now;"]
        top += ["        empty_q <= empty;"] * bool(trims)
        top += ["    end", f"    {n}_loop loop (.s(s), .q(q), .n(n));"]
    else:
        top += ["", f"    {n}_step step (.s(s), .d(d), .n(n));"]
    top += ["", "    // The register starts again as soon as a message ends.",
            "    always_ff @(posedge clk) begin", "        if (!rst_n)     s <= INIT;",
            f"        else if ({v}) s <= {l} ? INIT : n;", "    end", "",
            "    // The finished register leaves the loop"
            + (", and each stage takes some zeros back out." if trims else "."),
            f"    logic [{r - 1}:0] t0;", "    logic        v0;"]
    top += [f"    logic [{ew - 1}:0]  z0;"] * bool(trims)
    top += ["    always_ff @(posedge clk) begin", f"        v0 <= rst_n && {v} && {l};", "        t0 <= n;"]
    top += [f"        z0 <= {z};"] * bool(trims)
    top += ["    end"]
    for k in range(trims):
        more = k + 1 < trims
        top += ["", f"    logic [{r - 1}:0] u{k}, t{k + 1};", f"    logic        v{k + 1};"]
        top += [f"    logic [{ew - 1}:{k + 1}]  z{k + 1};"] * more
        top += [f"    {n}_trim{8 << k} trim{8 << k} (.t(t{k}), .u(u{k}));",
                "    always_ff @(posedge clk) begin",
                f"        v{k + 1} <= rst_n && v{k};", f"        t{k + 1} <= z{k}[{k}] ? u{k} : t{k};"]
        top += [f"        z{k + 1} <= z{k}[{ew - 1}:{k + 1}];"] * more
        top += ["    end"]
    top += ["", f"    assign crc_valid = v{trims};", f"    assign crc       = t{trims} ^ XOROUT;"]
    latency = 1 + trims + spec.ahead
    if trims:
        gap = [f"    input  logic [{ew - 1}:0] empty,      // on the last beat, how many top lanes hold no message"]
    else:
        gap = ["    /* verilator lint_off UNUSEDSIGNAL */",
               "    input  logic [0:0] empty,      // unused, every beat is full",
               "    /* verilator lint_on UNUSEDSIGNAL */"]
    out += module(n, [f"The CRC appears {latency} clock{'s' if latency > 1 else ''} after the last beat is taken, "
                      "and the next message may start at once."],
                  ["    input  logic       clk,", "    input  logic       rst_n,",
                   "    input  logic       valid,      // a beat is present",
                   "    input  logic       last,       // it is the last beat of its message"] + gap +
                  [f"    input  logic [{w - 1}:0] data,      // byte 0, the first on the wire, in the lowest lane",
                   "    output logic       crc_valid,", f"    output logic [{r - 1}:0] crc"], top)
    return "\n".join(out)


def main():
    def hexa(v):
        return int(v, 16)
    ap = argparse.ArgumentParser(description="Write parallel CRC modules in SystemVerilog.")
    ap.add_argument("--check", action="store_true", help="exit 1 when a committed module differs")
    ap.add_argument("--faults", action="store_true", help="show which self-check catches which mistake")
    ap.add_argument("--stdout", action="store_true", help="print one module built from the options below")
    ap.add_argument("--name", default="crc_custom")
    ap.add_argument("--crc-width", type=int, default=32)
    ap.add_argument("--poly", type=hexa, default=0x04C11DB7)
    ap.add_argument("--init", type=hexa, default=0)
    ap.add_argument("--refin", action="store_true")
    ap.add_argument("--refout", action="store_true")
    ap.add_argument("--xorout", type=hexa, default=0)
    ap.add_argument("--bits", type=int, default=32)
    ap.add_argument("--rows", action="store_true", help="build every sum alone")
    ap.add_argument("--ahead", action="store_true", help="register the data sums ahead of the loop")
    a = ap.parse_args()
    if a.faults:
        print(f"{'mistake':<8} {'single 1s':<10} {'published':<10} {'messages':<10} CRC of 123456789")
        for row in fault_table():
            seen = ["passes" if row[k] else "FAILS" for k in ("units", "published", "messages")]
            print(f"{row['fault']:<8} " + " ".join(f"{s:<10}" for s in seen) + f" {row['check_value']}")
        return 0
    if a.stdout:
        if a.crc_width < 2 or a.bits < 2 or not a.poly & 1 or max(a.poly, a.init, a.xorout) >> a.crc_width:
            ap.error("widths are at least 2, the polynomial is odd, and every value fits the CRC width")
        spec = Spec(a.name, a.crc_width, a.poly, a.init, a.refin, a.refout, a.xorout, a.bits,
                    not a.rows, a.ahead)
        eq = Equations(spec)
        self_check(eq)
        print(write(spec, eq), end="")
        return 0
    stale = 0
    for spec in DESIGNS:
        eq = Equations(spec)
        self_check(eq)
        path, new = HERE / f"{spec.name}.sv", write(spec, eq)
        same = path.exists() and path.read_text() == new
        if not a.check and not same:
            path.write_text(new)
        stale += a.check and not same
        print(f"{spec.name:<17} {eq.gates:>4} XOR gates in the step, {eq.depth} levels in the loop, "
              + ("same as the file" if same else "DIFFERS from the file" if a.check else "written"))
    return 1 if stale else 0


if __name__ == "__main__":
    sys.exit(main())
