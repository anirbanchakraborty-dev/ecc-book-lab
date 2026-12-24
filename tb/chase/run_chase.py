"""Test the Chase decoder of hdl/chase/ against chase_model.py with Verilator.

    python3 tb/chase/run_chase.py            # run and compare with data/ch79/bench.json
    python3 tb/chase/run_chase.py --write    # run and write that record

The hard decoder is compared with a table on all 2,048 syndromes. The whole
decoder is compared with the model at P = 1, 2, 3 and 4, clock by clock, on random
words of five kinds: noisy codewords, words with small equal reliabilities, words
at the ends of the input range, words of uniform random values, and words for which
every test pattern fails. The words are random and not exhaustive. Half of them
follow the word before without a gap. The bench then resets the decoder in three
places of a word. Last, each planted fault is built into a copy of the circuit at
P = 3 and has to be seen.

Exit status: 0 when everything agrees, 1 when something differs, 2 when Verilator
is missing.
"""

import json
import random
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import chase_model as model

LAB = Path(__file__).resolve().parents[2]
HDL = LAB / "hdl"
BENCH = LAB / "tb" / "chase" / "chase_bench.sv"
RECORD = LAB / "data" / "ch79" / "bench.json"
SEED = 79
DEPTHS = (1, 2, 3, 4)
KINDS = {"noisy": 1000, "tied": 500, "ends": 500, "uniform": 500, "failing": 500}

FILES = ["gf/gf_pkg.sv", "gf/gf_sqr.sv", "gf/gf_mul.sv", "gf/gf_cmul.sv", "gf/gf_inv.sv",
         "soft/least_reliable.sv", "soft/gray_syndrome.sv",
         "chase/locator_sequence.sv", "chase/syndrome_extended.sv",
         "chase/two_error_decoder.sv", "chase/flip_weight.sv",
         "chase/word_memory.sv", "chase/chase_decoder.sv"]

# (what is wrong, file, text that occurs once, its replacement, counter that must show it)
FAULTS = [
    ("the value -16 gets the reliability 0", "chase/chase_decoder.sv",
     "if (in_value == 5'b10000)", "if (1'b0)", "wrong_bits"),
    ("the value 15 gets the reliability 14", "chase/chase_decoder.sv",
     ": in_value[3:0];", ": in_value[3:0] - 4'(in_value[3:0] == 4'd15);", "wrong_bits"),
    ("the discrepancy loses its top bit", "chase/chase_decoder.sv",
     "weight_3  <= weight_next;", "weight_3  <= weight_next & (DW'(1 << (DW - 1)) - DW'(1));",
     "wrong_bits"),
    ("a later candidate wins a tie", "chase/chase_decoder.sv",
     "weight_3 < best_weight", "weight_3 <= best_weight", "wrong_bits"),
    ("the winner of the word before is kept", "chase/chase_decoder.sv",
     "if (first_s[3] ||", "if ((first_s[3] && found_3) ||", "wrong_bits"),
    ("the output does not keep the bank of its word", "chase/chase_decoder.sv",
     ".read_at({send_bank, send_x})", ".read_at({!bank, send_x})", "wrong_bits"),
    ("the decisions are written in idle clocks", "chase/chase_decoder.sv",
     ".write(in_active), .write_at({bank, in_x}), .write_data(in_z)",
     ".write(1'b1), .write_at({bank, in_x}), .write_data(in_z)", "wrong_bits"),
    ("the second correction is not weighed", "chase/flip_weight.sv",
     "(flip2 ? DW'(r2) : '0)", "(flip2 ? '0 : '0)", "wrong_bits"),
    ("the reliabilities come from the bank being filled", "chase/chase_decoder.sv",
     "{{!bank, x2}, {!bank, x1}}", "{{bank, x2}, {bank, x1}}", "wrong_bits"),
    ("the syndrome moves in the clock of the parity bit", "chase/syndrome_extended.sv",
     "if (!last) begin", "if (1'b1) begin", "wrong_bits"),
    ("three errors pass as one", "chase/two_error_decoder.sv",
     "parity && (excess == '0)", "parity", "wrong_hard"),
    ("the trace is not tested", "chase/two_error_decoder.sv",
     "pair && !trace[0]", "pair", "wrong_hard"),
    ("the half-trace lacks its last term", "chase/two_error_decoder.sv",
     "k ^ k4 ^ k16", "k ^ k4", "wrong_hard"),
    ("a reset does not stop a word", "chase/locator_sequence.sv",
     "if (rst) running <= 1'b0;", "if (1'b0) running <= 1'b0;", "wrong_clocks"),
]


def codeword_values(rng, magnitudes, errors):
    """A random codeword with the given magnitudes and wrong signs in `errors` places."""
    bits = model.encode(rng.getrandbits(model.K))
    for i in rng.sample(range(model.N), errors):
        bits[i] ^= 1
    return [-m if b else min(m, 15) for b, m in zip(bits, magnitudes)]


def draw(rng, kind, p):
    if kind == "noisy":
        bits = model.encode(rng.getrandbits(model.K))
        out = []
        for b in bits:
            y = (-8 if b else 8) + rng.gauss(0, 5)
            out.append(max(-16, min(15, round(y))))
        return out
    if kind == "tied":
        return codeword_values(rng, [rng.randint(0, 3) for _ in range(32)], rng.randint(0, 6))
    if kind == "ends":
        return codeword_values(rng, [rng.randint(13, 16) for _ in range(32)], rng.randint(0, 6))
    while True:
        values = [rng.randint(-16, 15) for _ in range(32)]
        if kind == "uniform" or not model.decode(*model.split(values), p)[1]:
            return values


def make_words(p):
    rng = random.Random(SEED * 10 + p)
    kinds = [k for k, count in KINDS.items() for _ in range(count)]
    rng.shuffle(kinds)
    lines = []
    seen = {"failing": 0, "tied_place": 0, "tied_winner": 0, "restored": 0, "changed": 0,
            "over_half": 0}
    top = 1 << (((p + 2) * 15).bit_length() - 1)
    for kind in kinds:
        values = draw(rng, kind, p)
        z, r = model.split(values)
        bits, ok = model.decode(z, r, p)
        idle = 0 if rng.random() < 0.5 else rng.randint(1, 60)
        word = idle
        for v in values:
            word = word << 5 | v & 31
        for b in bits:
            word = word << 1 | b
        lines.append(f"{word << 1 | ok:051x}")

        order = sorted(r)
        tried = model.candidates(z, r, p)
        good = [(w, frozenset(f)) for _, f, w in tried if f is not None]
        places = model.least_reliable(r, p)
        seen["failing"] += not ok
        seen["tied_place"] += order[p - 1] == order[p]
        if good:
            low = min(w for w, _ in good)
            seen["tied_winner"] += len({f for w, f in good if w == low}) > 1
            seen["over_half"] += low >= top
        seen["restored"] += any(g >> j & 1 and places[j] not in f
                                for g, f, _ in tried if f is not None for j in range(p))
        seen["changed"] += bits != z
    return lines, seen


def hard_lines():
    lines = []
    for s in range(2048):
        places = model.TABLE.get(s)
        if places is None:
            lines.append("0000")
            continue
        labels = sorted(model.LABELS[i] for i in places)
        labels = [0] * (2 - len(labels)) + labels
        lines.append(f"{1 << 12 | len(places) << 10 | labels[0] << 5 | labels[1]:04x}")
    return lines


def run(sources, folder, p, words):
    build = subprocess.run(
        ["verilator", "--binary", "--timing", "-Wall", "-Wno-DECLFILENAME", "-Wno-BLKSEQ",
         "-Wno-UNUSEDSIGNAL", "--top-module", "chase_bench", f"-GP={p}", f"-GWORDS={words}",
         "--Mdir", str(folder / "obj"), "-o", "bench", "-j", "0", *map(str, sources), str(BENCH)],
        capture_output=True, text=True)
    if build.returncode:
        print(build.stderr[-3000:])
        sys.exit(1)
    out = subprocess.run([str(folder / "obj" / "bench")], cwd=folder, capture_output=True, text=True)
    kept = "\n".join(line for line in out.stdout.splitlines() if not line.startswith("-"))
    return {name: int(value) for name, value in re.findall(r"(\w+) (\d+)", kept)}


def write_vectors(folder, lines):
    (folder / "hard.hex").write_text("\n".join(hard_lines()) + "\n")
    (folder / "words.hex").write_text("\n".join(lines) + "\n")


def main():
    if shutil.which("verilator") is None:
        print("verilator is not installed")
        sys.exit(2)
    good, totals, vectors = True, {}, {}
    for p in DEPTHS:
        vectors[p], seen = make_words(p)
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            write_vectors(folder, vectors[p])
            result = run([HDL / f for f in FILES], folder, p, len(vectors[p]))
        wrong = {k: v for k, v in result.items() if k.startswith("wrong")}
        fine = len(wrong) == 5 and not any(wrong.values()) and result["words"] == result["finished"]
        good = good and fine
        totals[str(p)] = {"result": result, "drawn": seen}
        print(f"P = {p}: " + ", ".join(f"{k} {v}" for k, v in result.items()))
        print("       of the words: " + ", ".join(f"{k} {v}" for k, v in seen.items()))
    caught = []
    for label, file, old, new, where in FAULTS:
        text = (HDL / file).read_text()
        if text.count(old) != 1:
            sys.exit(f"the text of the fault '{label}' does not occur once")
        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            write_vectors(folder, vectors[3])
            sources = []
            for f in FILES:
                copy = folder / Path(f).name
                copy.write_text(text.replace(old, new) if f == file else (HDL / f).read_text())
                sources.append(copy)
            result = run(sources, folder, 3, len(vectors[3]))
        seen = result.get(where, 0) > 0
        good = good and seen
        caught.append({"fault": label, "file": file, "seen_in": where, "count": result.get(where, 0)})
        print(f"fault: {label}: {where} {result.get(where, 0)} {'caught' if seen else 'MISSED'}")
    record = {"seed": SEED, "kinds": KINDS, "totals": totals, "faults": caught}
    if "--write" in sys.argv[1:]:
        RECORD.parent.mkdir(parents=True, exist_ok=True)
        RECORD.write_text(json.dumps(record, indent=2) + "\n")
        print("wrote data/ch79/bench.json")
    elif not RECORD.exists() or json.loads(RECORD.read_text()) != record:
        print("data/ch79/bench.json DIFFERS")
        good = False
    else:
        print("data/ch79/bench.json agrees")
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()
