"""Repeat the simulations of chapter 88 of Error Correction Coding, "Case Study: Viterbi in
Standards and Read Channels".

It compiles ch88_simulation.c and runs one process for each point, each with its own fixed seed.
The noise is white and Gaussian and nothing is quantized. The records are

  satellite.txt   the five code rates of EN 300 421 at the ratio that its Table 3 leaves for the
                  inner code once the implementation margin and the outer code are taken off
  memory.txt      the generators 171 and 133, 753 and 561, and 557, 663 and 711
  speech.txt      the GSM full-rate speech frame with its classes, and the same 260 bits with one
                  protection for all, both in 456 sent bits
  response.txt    the targets 1 - D^2 and 1 + D - D^2 - D^3 with a decision on each sample alone
                  and with the Viterbi algorithm

Without options it compares the counts with the records in data/ch88/ and exits with an error if
they differ. With --write it rewrites the records. A full run took between three and seven
minutes on an 18-core laptop, depending on its other work. It needs Python 3.10 or later, its standard
library, and a C compiler called cc. The noise uses the C library's log and sqrt, so a library that
rounds a logarithm differently could change a count.
"""

import argparse
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LAB = Path(__file__).resolve().parent.parent
DATA = LAB / "data" / "ch88"
SOURCE = Path(__file__).resolve().with_name("ch88_simulation.c")

SEVEN = ["6", "2", "171", "133"]
PATTERNS = {"1/2": ["1", "1", "1"], "2/3": ["2", "10", "11"], "3/4": ["3", "101", "110"],
            "5/6": ["5", "10101", "11010"], "7/8": ["7", "1000101", "1111010"]}
RATIOS = {"1/2": "3.34", "2/3": "3.84", "3/4": "4.34", "5/6": "4.84", "7/8": "5.24"}
CODES = {"171,133": SEVEN + ["1", "1", "1"],
         "753,561": ["8", "2", "753", "561", "1", "1", "1"],
         "557,663,711": ["8", "3", "557", "663", "711", "1", "1", "1", "1"]}
TARGETS = {"four": ["2", "1", "0", "-1"], "extended": ["3", "1", "1", "-1", "-1"]}

HEADERS = {
    "satellite": "# rate decibels bits wrong squares",
    "memory": "# generators decibels bits wrong squares",
    "speech": "# plan decibels frames first_wrong first_squares second_wrong second_squares"
              " last_wrong last_squares all_wrong all_squares frames_first flagged missed"
              " then the wrong bits of ranks 0 to 259",
    "response": "# target decibels bits alone_wrong alone_squares joint_wrong joint_squares differ",
}


def points():
    """Every point as (record, first columns of its line, arguments of the program after the seed)."""
    out = []
    for name, pattern in PATTERNS.items():
        out.append(("satellite", [name, RATIOS[name]], "code", [RATIOS[name], "20000"] + SEVEN + pattern))
    for name, code in CODES.items():
        for ratio, blocks in (("1.5", "5000"), ("2.0", "10000"), ("2.5", "20000"), ("3.0", "30000")):
            out.append(("memory", [name, ratio], "code", [ratio, blocks] + code))
    for plan in ("0", "1"):
        for ratio in ("-1", "0", "1", "2", "3", "4"):
            out.append(("speech", [plan, ratio], "speech", [ratio, "1000000", plan]))
    for name, target in TARGETS.items():
        for ratio in ("6", "7", "8", "9", "10", "11", "12"):
            blocks = "50000" if float(ratio) >= 9 else "10000"
            out.append(("response", [name, ratio], "response", [ratio, blocks] + target))
    return out


def main():
    parser = argparse.ArgumentParser(description="Repeat the simulations of chapter 88.")
    parser.add_argument("--write", action="store_true", help="rewrite the records in data/ch88/")
    write = parser.parse_args().write
    begin = time.time()
    with tempfile.TemporaryDirectory() as folder:
        program = Path(folder) / "ch88_simulation"
        subprocess.run(["cc", "-O3", "-ffp-contract=off", "-o", str(program), str(SOURCE), "-lm"],
                       check=True)

        def run(item):
            index, (record, columns, mode, arguments) = item
            done = subprocess.run([str(program), mode, str(8800 + index)] + arguments,
                                  check=True, capture_output=True, text=True)
            return record, " ".join(columns) + " " + done.stdout.strip()

        with ThreadPoolExecutor(os.cpu_count()) as pool:
            lines = list(pool.map(run, enumerate(points())))
    bad = 0
    for name, header in HEADERS.items():
        text = header + "\n" + "".join(line + "\n" for record, line in lines if record == name)
        path = DATA / (name + ".txt")
        if write:
            DATA.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
            print(f"{path.name}: wrote")
        else:
            same = path.read_text(encoding="utf-8") == text
            bad += not same
            print(f"{path.name}: {'agrees' if same else 'DIFFERS'}")
    bits = sum(int(line.split()[2]) * (260 if record == "speech" else 1) for record, line in lines)
    print(f"{len(lines)} points, {bits} message bits")
    print(f"{time.time() - begin:.0f} seconds", file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
