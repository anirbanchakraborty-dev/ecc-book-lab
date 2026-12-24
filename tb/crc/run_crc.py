"""Simulate every generated CRC module with Verilator, on published frames and on many messages.

For each module the script writes a file of beats and a file of expected CRCs,
builds tb/crc/crc_bench.sv around the module, and runs it twice, once with a beat
on every clock and once with random pauses. The messages:

  crc5_token_d4     every message of one, two and three words, 4,368 in all
  crc5_usb_d11      all 2,048 tokens, the three published ones among them
  the byte modules  the published frames of the module's CRC, the nine bytes
                    123456789, 20 messages of every length from 1 to 64 bytes, and
                    500 of random lengths up to 300, with random bits in the empty lanes

The expected CRC of a published frame is the published one. For CRC-32 every
other message is given to zlib, and the rest go to the bitwise model of
hdl/crc/gen_crc.py, which divides one bit at a time and uses no equations.

Then crc32_d64 is written five more times with one planted fault each, and the
bench must report exactly as many wrong CRCs as the generator's own evaluation of
the faulty equations predicts.

With --record it also writes data/ch57/crc_bench.json, which the chapter's
numbers script reads.

From "Project: Parallel CRC Generator" in Error Correction Coding.
Usage: python3 tb/crc/run_crc.py [--record]
Needs Verilator 5 on the PATH. Python 3.10 or later, standard library only.
"""

import argparse
import json
import random
import re
import shutil
import subprocess
import sys
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAB = HERE.parent.parent
HDL = LAB / "hdl" / "crc"
BUILD = HERE / "sim_build"
sys.path.insert(0, str(HDL))
sys.dont_write_bytecode = True
import gen_crc  # noqa: E402

RESULT = re.compile(r"RESULT (.*)$", re.M)
DESIGNS = {spec.name: spec for spec in gen_crc.DESIGNS}

ARP = bytes.fromhex("ffffffffffff0050b607865a080600010800060400010050b607865ac0a86401"
                    "ffffffffffffc0a86402") + bytes(18)
READ = bytes.fromhex("01c000000000000000000000000000001400000000000400"
                     "000000140000001828000000000000000200000000000000")
UP = bytes(range(256))

# Frames printed in "Case Study: CRC in Links and Storage", with the CRC as a number
# whose lowest byte goes out first for the reflected CRCs.
FRAMES = {
    "crc32": [("Ethernet ARP frame", ARP, 0x47ED1E58)],
    "crc32c": [("iSCSI, 32 bytes of zeros", bytes(32), 0x8A9136AA),
               ("iSCSI read command", READ, 0xD9963A56),
               ("NVMe, 4,096 bytes of 00", bytes(4096), 0x98F94189),
               ("NVMe, 4,096 bytes of FF", b"\xff" * 4096, 0x25C1FE13),
               ("NVMe, 4,096 bytes counting up", UP * 16, 0x9C71FE32),
               ("NVMe, 4,096 bytes counting down", UP[::-1] * 16, 0x214941A8)],
    "crc16_t10dif": [("T10 sector counting up", UP * 2, 0x4F10)],
    "crc8_smbus": [],
}
# The three published USB tokens, eleven bits in the order of the wire, and their CRC bits.
TOKENS = [("SETUP to 15, endpoint e", "10101000111", "10111"),
          ("IN to 70, endpoint 4", "00001110010", "01110"),
          ("SOF 710", "00001000111", "10100")]


def messages(spec):
    """(messages as lists of beats, their expected CRCs, how many are published)."""
    beats, wants, published = [], [], 0
    if spec.name == "crc5_token_d4":
        for n in (1, 2, 3):
            for v in range(1 << 4 * n):
                message = [(v >> 4 * i & 15, 0) for i in reversed(range(n))]
                beats.append(message)
                wants.append(gen_crc.model(spec, message))
        return beats, wants, 0
    if spec.name == "crc5_usb_d11":
        for v in range(1 << 11):
            beats.append([(v, 0)])
            wants.append(gen_crc.model(spec, beats[-1]))
        for _, sent, check in TOKENS:                  # the low bit of each field goes first
            wants[int(sent[::-1], 2)] = int(check[::-1], 2)
        return beats, wants, len(TOKENS)
    rng = random.Random(spec.name)
    family = spec.name.split("_d")[0]
    fixed = [(b"123456789", gen_crc.CHECK_VALUES[gen_crc.crc_name(spec)])]
    fixed += [(data, crc) for _, data, crc in FRAMES[family]]
    lengths = [n for n in range(1, 65) for _ in range(20)] + [rng.randint(1, 300) for _ in range(500)]
    data = [rng.randbytes(n) for n in lengths]
    for d in data:
        fixed.append((d, zlib.crc32(d) if family == "crc32" else
                      gen_crc.model(spec, gen_crc.pack(spec, d))))
    for d, crc in fixed:
        beats.append(gen_crc.pack(spec, d, rng))
        wants.append(crc)
    return beats, wants, 1 + len(FRAMES[family])


def simulate(name, spec, source, beats, wants):
    """Build the bench around one module and run it with and without pauses."""
    out = BUILD / name
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    ew, w, r = gen_crc.empty_bits(spec), spec.bits, spec.r
    lines = [f"{((i == len(m) - 1) << ew | empty) << w | word:x}"
             for m in beats for i, (word, empty) in enumerate(m)]
    (out / "beats.hex").write_text("\n".join(lines) + "\n")
    (out / "wants.hex").write_text("\n".join(f"{v:x}" for v in wants) + "\n")
    latency = 1 + gen_crc.stages(spec) + int(spec.ahead)
    cmd = ["verilator", "--binary", "--timing", "-Wall", "-Wno-DECLFILENAME", "--top-module", "crc_bench", "--Mdir", str(out),
           "-o", "crc_bench", "-j", "0", f"-DMODULE={spec.name}", f"-GR={r}", f"-GBITS={w}",
           f"-GEW={ew}", f"-GLATENCY={latency}", str(source), str(HERE / "crc_bench.sv")]
    if name.startswith("fault"):
        cmd.insert(4, "-Wno-UNUSEDSIGNAL")             # a missing term leaves a signal unused
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode:
        raise SystemExit(f"{name}: Verilator build failed\n{(proc.stdout + proc.stderr)[-2500:]}")
    found = []
    for gaps in (0, 1):
        proc = subprocess.run([str(out / "crc_bench"), f"+beats={out / 'beats.hex'}",
                               f"+wants={out / 'wants.hex'}", f"+nb={len(lines)}", f"+nw={len(wants)}",
                               f"+gaps={gaps}"], capture_output=True, text=True)
        line = RESULT.search(proc.stdout)
        if proc.returncode or not line:
            raise SystemExit(f"{name}: no RESULT line\n{(proc.stdout + proc.stderr)[-2500:]}")
        found.append({k: int(v) for k, v in (item.split("=") for item in line.group(1).split())})
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--record", action="store_true", help="write data/ch57/crc_bench.json")
    args = parser.parse_args()
    if shutil.which("verilator") is None:
        print("verilator is not on the PATH")
        return 2
    version = subprocess.run(["verilator", "--version"], capture_output=True, text=True).stdout.strip()
    print(version)
    print(f"  {'module':<17} {'messages':>8} {'published':>9} {'beats':>7} {'wrong':>6} {'with pauses':>11}  verdict")
    runs, trouble = {}, False

    def report(name, spec, source, beats, wants, published, predicted):
        nonlocal trouble
        straight, paused = simulate(name, spec, source, beats, wants)
        ok = all(run["mismatches"] == predicted and run["answers"] == len(wants) and run["mistimed"] == 0
                 for run in (straight, paused))
        trouble |= not ok
        runs[name] = {"messages": len(wants), "published": published, "beats": straight["beats"],
                      "mismatches": straight["mismatches"], "predicted": predicted,
                      "clocks": straight["clocks"], "clocks_with_pauses": paused["clocks"]}
        print(f"  {name:<17} {len(wants):>8} {published:>9} {straight['beats']:>7} "
              f"{straight['mismatches']:>6} {paused['mismatches']:>11}  "
              f"{'as predicted' if ok else f'NOT AS PREDICTED, {predicted} expected'}", flush=True)

    for name, spec in DESIGNS.items():
        report(name, spec, HDL / f"{name}.sv", *messages(spec), 0)
    spec = DESIGNS["crc32_d64"]
    beats, wants, published = messages(spec)
    for fault in gen_crc.FAULTS:
        if fault == "none":
            continue
        eq = gen_crc.Equations(spec, fault)
        predicted = sum(eq.run(m) != crc for m, crc in zip(beats, wants))
        source = BUILD / f"{spec.name}_{fault}.sv"
        source.write_text(gen_crc.write(spec, eq))
        report(f"fault_{fault}", spec, source, beats, wants, published, predicted)
    if trouble:
        print("SOME COUNTS NOT AS PREDICTED")
        return 1
    if args.record:
        path = LAB / "data" / "ch57" / "crc_bench.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps({"verilator": version, "self_checks": gen_crc.fault_table(), "runs": runs}, indent=1) + "\n", encoding="utf-8")
        print(f"wrote {path.relative_to(LAB)}")
    print("every count as predicted")
    return 0


if __name__ == "__main__":
    sys.exit(main())
