# Bench and proof records for "Project: GF Arithmetic Library"

Two files here hold the measured results that the chapter "Project: GF Arithmetic Library" of *Error Correction Coding* quotes and charts. `gf_bench.json` holds the mismatch counts and times of the self-checking bench `tb/gf/gf_bench.sv`, simulated by Verilator and driven by `tb/gf/run_gf.py`. `gf_formal.json` holds the verdict and time of every SymbiYosys task in `formal/gf/gf.sby`, run by `formal/gf/run_formal_gf.py`. The recorded runs used these tools, stored in the files under the keys `verilator`, `python` and `yosys`:

```
Verilator 5.054 2026-11-01 rev vUNKNOWN-built20261101
Python 3.15.3
Yosys 0.71+post (git 5628c13)
```

The proofs ran on the abc `pdr` engine and the covers on `smtbmc` with Z3, as the keys `engine_prove` and `engine_cover` record.

## How it was measured

The bench runner first has the reference model `tb/gf/gf_model.py` work out, for each of four fields, every product of two elements, every square, every product by the field's constant G and every inverse, each by two or three independent methods that must agree, and write the four tables as hex files. It then builds the bench with Verilator once for each run, passing the field size `M`, the field polynomial `POLY` and the constant `G` as parameters, runs it, reads the counts from the bench's last line, which starts with `RESULT`, and compares every count with the one the model predicts. It exits non-zero at the first count that differs, so a file written by it always agrees with the model.

Six runs read vector files and check every pair and every element: `gf16`, `gf32`, `aes` and `raid6` check the library against its own field, `aes_bug` builds the schoolbook multiplier with `BUG=1`, which drops the term $a_0 b_0$, and `wrong_poly` builds the library for 0x11B and checks it against vectors written for 0x11D. Two runs, `wide16` and `wide32`, are too large to list and run the bench in its sampled mode instead: 256 values of a, each against 65,536 values of b, spread over the field by multiplying the loop counters by fixed odd constants, with the matrix multiplier compared with the schoolbook multiplier and $a \cdot a^{-1}$ compared with 1. Those two exist to time the simulator on a wide field.

The formal runner hands the wrapper `hdl/gf/gf_formal.sv` to SymbiYosys once for each task, with a limit of 300 seconds per task. A task that proves every assertion for every input reports `PASS`, one that finds a counterexample reports `FAIL`, and one stopped by the limit reports `TIMEOUT`. The runner writes the file only when every task in the run gave a verdict it lists as expected, and only on a full run.

## The fields

- `gf_bench.json`: `runs` holds one record for each run, with `m`, `poly` (the field polynomial as an integer), `checked_against` (the polynomial the vectors were written for), `bug`, `counts` and `seconds`. The counts are `pairs` and `elems` checked, then the mismatches `mul_matrix_bad`, `mul_school_bad`, `sqr_bad`, `cmul_bad`, `inv_bad` and `inv_check_bad`. The two sampled runs carry `slice_a` and `span_b` instead of `checked_against` and `bug`, and only the counts that mode measures.
- `gf_formal.json`: `limit_seconds` is the time limit of each task, and `tasks` holds one record for each task, with `status`, `seconds` and `expected`, the verdict or verdicts the runner accepts, separated by `|` where either is acceptable.

## Reproduce

```bash
python3 python/ch45_project_gf_arithmetic_library.py
python3 tb/gf/run_gf.py --record
python3 formal/gf/run_formal_gf.py --record
```

The first reads both files and checks every count, verdict and time the chapter quotes. The second, with Verilator on the PATH, measures the bench again and rewrites `gf_bench.json`. The third, with the OSS CAD Suite on the PATH, runs every proof again and rewrites `gf_formal.json`. The mismatch counts follow from the fields, the polynomials and the library alone, so a correct library gives the same counts on any machine.

## The run beside it

The times in both files are the times of one run on one arm64 Mac, as the keys `machine` and `system` of `gf_bench.json` record, and depend on the machine, the tool versions and what else was running. A faster or slower machine moves every time, and a different solver version can move a proof time by more than that, so the chapter treats them as the order of magnitude a reader should expect rather than as constants. The tasks on GF($2^{16}$) and GF($2^{32}$) are measurements in the same sense: each may prove or run out of time, and the file records whichever happened.
