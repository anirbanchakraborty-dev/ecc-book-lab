<div align="center">

<a href="https://dranirbanchakraborty.com/learn/error-correction-coding"><picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/anirbanchakraborty-dev/anirbanchakraborty-dev/output/repo-ecc-book-lab-banner-dark.svg"><img alt="ecc-book-lab, the companion code for Error Correction Coding. Beside the description, seven data bits gain an even-parity bit, one bit flips in the channel, and the XOR of all eight received bits comes out 1, so the checker reports an error." src="https://raw.githubusercontent.com/anirbanchakraborty-dev/anirbanchakraborty-dev/output/repo-ecc-book-lab-banner-light.svg" width="100%"></picture></a>

[The book](https://dranirbanchakraborty.com/learn/error-correction-coding) · [Running it](#running-it) · [In GNU Octave](#running-it-in-gnu-octave) · [Layout](#layout) · [The parity checker](hdl/parity)

</div>

Companion repository for *Error Correction Coding*, the online book at [dranirbanchakraborty.com/learn/error-correction-coding](https://dranirbanchakraborty.com/learn/error-correction-coding). Every number the book prints and every chart it draws is computed by a program in this repository, and every hardware listing the book supplies lives here in finished form, with the testbench that exercises it.

The book does not teach SystemVerilog or cocotb, and it teaches only as much Python as reading the scripts needs. It hands over each listing complete and explains what the hardware does. For the languages themselves, the *RTL Design and Verification* book, in preparation, and the HDL material in *Computer Architecture* on the same site start from nothing.

Each kind of file feeds the book its own way.

```mermaid
flowchart LR
  numbers["python/ scripts of numbers"] -->|"checked against the chapter"| text["every worked number in the book"]
  twins["octave/ twins of those scripts"] -->|"checked against the chapter"| text
  charts["python/ scripts of charts"] -->|"written as SVG"| figures["every chart in the book"]
  hdl["hdl/ SystemVerilog"] -->|"driven by cocotb under Verilator"| tb["tb/ testbenches"]
  hdl -->|"synthesised by Yosys"| synth["synth/ gate count and depth"]
```

## Running it

The chapter scripts need Python 3.10 or newer and nothing outside the standard library.

```bash
python3 python/ch01_why_codes_exist.py
```

That reproduces every worked number in Why Codes Exist, the first chapter of Part I, prints each one beside the value the chapter states, and stops with an error the moment any of them disagrees. A run that ends with `All chapter 1 numbers reproduced.` is a passing run. Script numbers count from that chapter, so they differ from the chapter numbers the website shows, and the three front-matter chapters before it have scripts named `chf1`, `chf2` and `chf3`.

```bash
python3 python/ch01_charts.py --out figures
```

That writes the chapter's two charts as SVG files into `figures/`. The book's copies are made the same way, so a chart is corrected by fixing the script and running it again, never by editing the SVG.

## Running it in GNU Octave

Every script of numbers in `python/` has a twin in `octave/` with the same name, which computes the same values in GNU Octave, prints the same lines and stops the same way when a value disagrees with the chapter. The twins need GNU Octave 7 or newer and no Octave package, and they have been run with Octave 11.3.0 on macOS. From the repository root:

```bash
octave --no-window-system --norc --quiet octave/ch01_why_codes_exist.m
```

The front-matter chapter "The Octave Route" installs Octave on macOS, Linux and Windows, teaches the parts of the language the twins use, and shows how to hand numbers between the two languages without losing a bit. Its own pair of scripts takes a `--handoff` option that runs the other language as a separate program and measures each crossing:

```bash
python3 python/chf3_ecc_octave_route.py --handoff
octave --no-window-system --norc --quiet octave/chf3_ecc_octave_route.m --handoff
```

The chart scripts have no twins, and the hardware labs stay in Python, because cocotb, which drives the simulations, is a Python library. An Octave reader runs those with Python, from Octave's `system` function or from a shell.

```bash
tools/compare-routes.sh
tools/compare-routes.sh ch05 chf2
```

That runs each chapter's Python script and its Octave twin and checks that the two print the same lines, ignoring only runs of spaces, and that both exit with status 0. It exits 0 when every chapter passes, 1 when any differs and 2 when Python or Octave is missing, and `PYTHON` and `OCTAVE` name other interpreters.

The hardware chapters also need Verilator 5.036 or newer and cocotb 2.1, and Yosys for the gate counts. The formal proofs also need SymbiYosys and a solver for it to call, z3 in the book's commands. The chapter "Setting Up the Lab Bench" gives the install steps for macOS, Linux and Windows, SymbiYosys and z3 included, and they end in a virtual environment holding cocotb. From the repository root, with that environment active, so that `python` names its interpreter:

```bash
python tb/parity/run_parity.py
python synth/synth_parity.py
python tb/secded/run_secded.py
python formal/secded/run_formal.py
```

The first builds the parity bench three times under Verilator and runs its cocotb tests, and the second synthesizes the parity generator and checker with Yosys and checks their gate counts and depths against the formulas the chapter proves. Simulation output, the waveform included, lands in `tb/parity/sim_build/`, which git ignores. The third builds the SEC-DED bench of "Verifying ECC Hardware" once for the correct decoder and once for each planted bug, and checks the cases each gets wrong against two software models. The fourth runs the SymbiYosys proofs of the same decoder and checks every verdict and every counterexample, including that each counterexample is the pair the chapter quotes. Those pairs are the ones z3 returned on the recorded run, and with `--any-counterexample` the runner accepts any pair the model agrees is wrong, as another solver build may choose. Their output lands in `tb/secded/sim_build/` and in the `secded_*` folders under `formal/secded/`, which git ignores too.

The project chapter "Project: A SEC-DED Encoder and Decoder" adds a third design, the (72,64) SEC-DED encoder and decoder a 64-bit memory port would use, and it runs from the repository root with the same virtual environment active:

```bash
python tb/secded72/check_secded72.py
python tb/secded72/run_secded72.py
python tb/secded72/run_secded72.py --flag parity
python synth/synth_secded72.py
python formal/secded72/run_formal72.py
```

The first checks that every check matrix the project uses is, column for column, the matrix the script of "SECDED and Hsiao Codes" builds, that each has minimum distance at least four, and that `hdl/secded72/secded72_pkg.sv` is exactly what `tb/secded72/gen_secded72_pkg.py` writes from the model today, so a matrix edited in one place and not the other stops the run. The second builds the bench under Verilator once for the balanced Hsiao code and once for the extended Hamming code, drives every error pattern of weight two or less onto the codeword of 1,066 data words, 2,802,514 cases for each code, and checks every case against the Python model and against the guarantee the code makes, and `--flag parity` repeats the sweep with the other form of the uncorrectable flag while `--code` picks one code, `hsiao_dictionary` and `hsiao_39_32` included. The third synthesizes the encoder, the syndrome stage and both forms of the decoder with Yosys and ABC for each code and checks every gate count and depth against `data/ch30/secded72_gates.json`, and `--write` records a new run there instead. The fourth runs nine SymbiYosys tasks, the four proofs that the Hsiao and the extended Hamming decoders meet the guarantee for all $2^{64}$ data words in both forms of the flag, two covers that show each weight of error is reachable, a deliberately narrowed assumption whose weight-2 cover must fail, and the proofs the exercises use, and it checks every verdict. The proofs run on ABC's pdr engine, which SymbiYosys starts as `yosys-abc` on an AIGER file that Yosys writes, and the covers on yosys-smtbmc with z3. Their output lands in `tb/secded72/sim_build/` and in the `secded72_*` folders under `formal/secded72/`, which git ignores.

The project chapter needs nothing beyond the earlier hardware chapters, Verilator 5.036 or newer, cocotb 2.1, Yosys with its `yosys-abc`, SymbiYosys and z3, and it was measured with Verilator 5.054, Yosys 0.71, SymbiYosys 0.71 and Z3 5.4.1, the versions "Setting Up the Lab Bench" records for 2026-11-14, with the Yosys build that `data/ch30/secded72_gates.json` names. On an installation where SymbiYosys's `yosys-witness` cannot import the Python `click` module, a failing pdr proof ends in ERROR rather than FAIL, and `run_formal72.py` reads the engine's own line to report it as FAIL.

The lab chapter "Lab: Measuring Miscorrection" drives random triples and quadruples through the (72,64) bench of the project chapter and measures how often each check matrix miscorrects them. From the repository root, with that environment active, so that `python` names its interpreter:

```bash
python3 python/ch31_lab_measuring_miscorrection.py
python tb/miscorrection/run_miscorrection.py
python3 python/ch31_charts.py --out figures
```

The first lists every triple and quadruple of the balanced Hsiao, dictionary Hsiao and extended Hamming codes, runs the same campaign in software, computes the Wilson intervals, the bounds and the burst layouts, and checks every value against the chapter and against `data/ch31/miscorrection_counts.json`. `--seed` and `--draws` change the software campaign, `--weight 5` adds five-bit errors and `--stride` reports one more burst layout. The second builds `secded72_bench` under Verilator once for each of the three matrices, with the no-match form of the uncorrectable flag, draws 100,000 patterns of weight three and 100,000 of weight four from seed 31, adds the 70 windows of three adjacent cells in each of three layouts, the natural order, stride 11 and the searched order, which for extended Hamming repeats stride 11 because no layout takes that code below 46 miscorrected windows, and checks every case against the Python model and against the outcome the error pattern alone predicts. It prints the counts and the time each build and each campaign took, and only the default run, seed 31 with 100,000 draws of weights three and four, writes its counts to `data/ch31/miscorrection_counts.json`. `--seed`, `--draws` and `--weights` change the campaign. The third draws the chapter's four charts from those counts into `figures/`. Simulation output lands in `tb/miscorrection/sim_build/`, which git ignores.

The lab chapter needs nothing beyond the earlier hardware chapters, Verilator 5.036 or newer, cocotb 2.1 and the Python standard library, and it was measured with Verilator 5.054 and cocotb 2.1.0, the versions "Setting Up the Lab Bench" records.

The project chapter "Project: GF Arithmetic Library" builds a multiplier, a constant multiplier, a squarer and an inverter for $\mathrm{GF}(2^m)$, each generic over the width `M` and the field polynomial `POLY`, and checks them in six fields, from $m = 4$ to $m = 32$. Its bench is plain SystemVerilog that Verilator builds as a program, so it needs no cocotb. From the repository root:

```bash
python3 tb/gf/gf_model.py
python3 tb/gf/run_gf.py
python3 formal/gf/run_formal_gf.py
python3 python/ch45_project_gf_arithmetic_library.py
python3 python/ch45_charts.py --out figures
```

The first checks the reference model on its own: the products of 0x57 by 0x83 and by 0x13 that the 2001 and 2023 editions of FIPS 197 work as examples, the inverse of 0x53 that "Bases, Composite Fields and Inversion" works out, that each wide polynomial is irreducible by Rabin's test and by trial division, and that every product and inverse in the four small fields agrees when computed two or three ways. `--write DIR` also writes the hex files the bench reads into `DIR`. The second writes those files into `tb/gf/sim_build/vectors/` and builds `tb/gf/gf_bench.sv` under Verilator eight times. Four runs check every pair and every element of the fields with $m = 4$, $m = 5$ and the two byte fields 0x11B and 0x11D against the model, two show the bench catching a planted fault in the schoolbook multiplier and a library built for the wrong polynomial, with exactly the mismatch counts the model predicts, and two time $2^{24}$ sampled pairs in the fields with $m = 16$ and $m = 32$. `--record` writes the counts and times to `data/ch45/gf_bench.json`. The third runs the SymbiYosys tasks of `formal/gf/gf.sby`, which prove the five guarantees of `hdl/gf/gf_formal.sv` for every input in the small fields, try each one alone in the wide fields with a limit of 300 seconds a task, reach both covers, show a proof that passes only because an assumption forces $a = 0$, and find the planted fault, and it checks every verdict. `--record` writes `data/ch45/gf_formal.json`, `--limit` changes the time limit and `--only` runs the named tasks. The fourth checks every number the chapter prints against those two files and its own arithmetic, and the fifth draws the chapter's seven charts. Simulation output lands in `tb/gf/sim_build/` and SymbiYosys output in the `gf_*` folders under `formal/gf/`, which git ignores.

The project chapter needs Verilator 5 or newer, Yosys with its `yosys-abc`, SymbiYosys and z3, and Python 3.10 or newer with nothing outside the standard library, and it was measured with Verilator 5.054, Yosys 0.71, SymbiYosys 0.71 and Z3 5.5.0.

The lab chapter "Lab: Area and Delay of GF Multipliers" adds a Karatsuba multiplier and a digit-serial multiplier to `hdl/gf/`, synthesizes the library under four flows, and compares gate counts, transistor estimates and logic depth.

```bash
python3 synth/synth_gf.py
python3 tb/gf/run_gf_lab.py
python3 python/ch46_lab_area_and_delay_of_gf_multipliers.py
python3 python/ch46_charts.py --out figures
```

The first repeats the synthesis in about a minute and needs Yosys with its `yosys-abc`. The second needs Verilator 5. It compares both new multipliers with a shift-and-add multiplier, on every pair of operands in the field of 16 elements and the two byte fields and on 100,000 random pairs in the two widest fields for each of two digit sizes, and shows that a bench reducing by the wrong polynomial reports wrong products. The last two read the recorded measurements in `data/ch46/`, so they need neither tool. The chapter was measured with Yosys 0.71 and Verilator 5.054.

"Cyclic Codes and Generator Polynomials" describes a code that is closed under rotation by one polynomial, builds both of its matrices and its encoder from that polynomial, and shows that every binary Hamming code has a cyclic form.

```bash
python3 python/ch47_cyclic_codes_and_generator_polynomials.py
octave --no-window-system --norc --quiet octave/ch47_cyclic_codes_and_generator_polynomials.m
python3 python/ch47_charts.py --out figures
```

The first two print the same lines and fail if a number in the chapter does not come out. They list the cyclic codes of lengths 3, 6, 7, 9 and 15, a ternary example of length 4 and the length-23 code with the parameters of the binary Golay code, and check the generator, the parity-check polynomial and the dual by going through the words. The third draws the chapter's seven figures.

"Encoding and Syndrome Circuits" builds the register that encodes a cyclic code while the message is being sent, computes the syndrome with the same register, and follows the Meggitt decoder and the error-trapping decoder clock by clock.

```bash
python3 python/ch48_encoding_and_syndrome_circuits.py
octave --no-window-system --norc --quiet octave/ch48_encoding_and_syndrome_circuits.m
python3 python/ch48_charts.py --out figures
```

The first two print the same lines and fail if a number in the chapter does not come out. They run both encoders on every message of the (7,4) code, compare the syndrome for the two places where the received bits can enter, and run the Meggitt decoder on every correctable error of the (7,4) and (15,7) codes. They also try every correctable pattern of six codes, the binary Golay code among them, in every rotation to count what error trapping catches. The third draws the chapter's eight figures.

"Shortened and Quasi-Cyclic Codes" leaves out message bits to fit a cyclic code to a given word size, finds what the syndrome register needs so that the Meggitt decoder still acts at the right clock, and builds codes from circulant matrices.

```bash
python3 python/ch49_shortened_and_quasi_cyclic_codes.py
octave --no-window-system --norc --quiet octave/ch49_shortened_and_quasi_cyclic_codes.m
python3 python/ch49_charts.py --out figures
```

The first two print the same lines and fail if a number in the chapter does not come out. They run the drawn decoder of the (12,8) code on all 4096 words of length 12, loading phase included, count what happens to double errors at every shortened length, compare circulant matrices with polynomials modulo x^m - 1, and search the rate-1/2 codes with two sections of up to 12 bits. The third draws the chapter's nine figures.

"Zeros, Idempotents and Cyclic Code Families" describes a cyclic code by the exponents at which all its codewords are 0, compares the bounds on the distance that can be read from them, and builds the quadratic-residue, duadic and simplex codes.

```bash
python3 python/ch50_zeros_idempotents_and_cyclic_code_families.py
octave --no-window-system --norc --quiet octave/ch50_zeros_idempotents_and_cyclic_code_families.m
python3 python/ch50_charts.py --out figures
```

The first two print the same lines and fail if a number in the chapter does not come out. They search for the best BCH, Hartmann–Tzeng and Roos bounds by brute force, compare them with true minimum distances, compute idempotents and their values, and list the splittings behind the duadic codes. The third draws the chapter's charts.

"CRC Codes" proves what a cyclic redundancy check catches at each frame length, shows how its polynomial is chosen, and computes CRC-32 and CRC-32C bit by bit.

```bash
python3 python/ch51_crc_codes.py
octave --no-window-system --norc --quiet octave/ch51_crc_codes.m
python3 python/ch51_charts.py --out figures
```

The first two print the same lines and fail if a number in the chapter does not come out. They count the bursts that escape, recompute the Hamming-distance breakpoints of three 32-bit and several shorter generators from their syndromes, and test the check values, residues and blind spots of the common parameter sets. The third draws the chapter's charts.

"ARQ and Retransmission Protocols" builds stop-and-wait, go-back-N and selective repeat with their timers, windows and sequence numbers, derives the throughput of each, and computes how often a CRC lets a corrupted frame through.

```bash
python3 python/ch52_arq_and_retransmission_protocols.py
octave --no-window-system --norc --quiet octave/ch52_arq_and_retransmission_protocols.m
python3 python/ch52_charts.py --out figures
```

The first two print the same lines and fail if a number in the chapter does not come out. They test the bound on window sizes for every modulus up to 16, simulate finite windows, lost replies and bursts of damaged frames with fixed seeds, and count the undetected errors of a 16-bit check exactly and of CRC-32 at weight 5. The third draws the chapter's charts.

"Parallel CRC Architectures" derives the logic that takes a whole word per clock, slices the same sum into tables for software, joins the CRCs of separate pieces, corrects for an incomplete last word, and shortens the feedback loop by a change of basis.

```bash
python3 python/ch53_parallel_crc_architectures.py
octave --no-window-system --norc --quiet octave/ch53_parallel_crc_architectures.m
python3 python/ch53_charts.py --out figures
```

The first two print the same lines and fail if a number in the chapter does not come out. They check every circuit against the catalog values of 14 CRCs and against 200 random messages with a fixed seed, count XOR gates for CRC-32 up to 512 bits per clock, and show what each common mistake in the bit order produces. The third draws the chapter's charts.

"Burst Errors and Fire Codes" proves how many check bits a burst needs, traps bursts with the syndrome register, builds the Fire codes and decodes them with two registers.

```bash
python3 python/ch54_burst_errors_and_fire_codes.py
octave --no-window-system --norc --quiet octave/ch54_burst_errors_and_fire_codes.m
python3 python/ch54_charts.py --out figures
```

The first two print the same lines and fail if a number in the chapter does not come out. They search every generator polynomial for the longest burst-correcting codes, decode every correctable burst of the small codes with both decoders, sort the longer bursts by outcome, and check that the 458,752 bursts of the shortened GSM code have different syndromes. The third draws the chapter's figures.

"Interleaving" proves how long a burst block and convolutional interleavers absorb, shows that an interleaved cyclic code is again cyclic, and compares the delay and memory of the two.

```bash
python3 python/ch55_interleaving.py
octave --no-window-system --norc --quiet octave/ch55_interleaving.m
python3 python/ch55_charts.py --out figures
```

The first two print the same lines and fail if a number in the chapter does not come out. They check the burst limit on every small array, find the limits of the interleaved cyclic codes by exhaustive search, compute the word failure probability on a Gilbert–Elliott channel, and count the symbols that each interleaver holds. The third draws the chapter's figures.

"Case Study: CRC in Links and Storage" computes the check fields of Ethernet, USB, PCI Express, iSCSI and protected disk sectors for whole frames, and shows what a link check cannot see.

```bash
python3 python/ch56_case_study_crc_in_links_and_storage.py
octave --no-window-system --norc --quiet octave/ch56_case_study_crc_in_links_and_storage.m
python3 python/ch56_charts.py --out figures
```

The first two print the same lines and fail if a number in the chapter does not come out. They check the fields against values published for an Ethernet frame, the USB packets, the iSCSI digests and the NVMe guards, find the lengths at which each generator loses distance, count the error patterns the shorter checks miss, and change data between two good links. The third draws the chapter's figures.

The project chapter "Project: Parallel CRC Generator" writes the SystemVerilog of a parallel CRC module for any width, polynomial and convention, and checks the ten modules it writes. From the repository root:

```bash
python3 hdl/crc/gen_crc.py --check
python3 tb/crc/run_crc.py
python3 formal/crc/run_formal_crc.py
python3 synth/synth_crc.py
python3 python/ch57_project_parallel_crc_generator.py
octave --no-window-system --norc --quiet octave/ch57_project_parallel_crc_generator.m
python3 python/ch57_charts.py --out figures
```

The first checks the equations of every module against division, published values and `zlib`, and fails when a module in `hdl/crc/` differs from a fresh run. Without `--check` it writes the modules, `--faults` shows which check notices which planted mistake, and `--stdout` with the options `--help` lists prints a module for a CRC of your own. The second runs every module under Verilator on known frames and random messages, with and without pauses, and requires the exact number of wrong answers the model predicts for five planted faults. `--record` writes `data/ch57/crc_bench.json`. The third runs 42 SymbiYosys tasks against a bit-serial register. The four small modules are proved whole, the wide steps and the trims are proved on zero and on every input with a single 1, and three tasks are expected to run out of the 120 seconds each task is given. `--record` writes `data/ch57/crc_formal.json`. The fourth counts gates, levels and flip-flops with Yosys and compares them with `data/ch57/crc_synth.json`, which `--write` rewrites. The fifth and sixth check every number the chapter prints, and the last draws its seven figures.

The project needs Verilator 5 or newer, Yosys with its `yosys-abc`, SymbiYosys and z3, and Python 3.10 or newer with nothing outside the standard library. It was measured with Verilator 5.054, Yosys 0.72, SymbiYosys 0.72, Z3 5.5.0 and Python 3.15.3.

The lab chapter "Lab: CRC Throughput and Coverage" synthesizes modules from that generator for four CRCs at seven widths from 8 to 512 bits, and sends frames through a simulated channel to count the errors that short CRCs miss. From the repository root:

```bash
python3 synth/sweep_crc.py
python3 synth/coverage_crc.py
python3 python/ch58_lab_crc_throughput_and_coverage.py
octave --no-window-system --norc --quiet octave/ch58_lab_crc_throughput_and_coverage.m
python3 python/ch58_charts.py --out figures
```

The first writes 61 modules to a temporary folder, turns their parts into 270 netlists with Yosys and ABC, checks each netlist against polynomial division, runs every whole module for 400 clocks, and compares the gates, levels and flip-flops with `data/ch58/sweep.json`. Inverters are not counted as gates or as levels, and the record gives their number for each netlist. It takes two to three minutes. The second sends 1,593,835,520 frames in 29 runs with fixed seeds, compares the counts with `data/ch58/coverage.json`, and takes about three and a half minutes. Either one exits with an error when its result differs from the record, and `--write` rewrites the record. The third and fourth print the same lines and fail if a number in the chapter does not come out, and the last draws its seven figures. These three read the recorded data and work without Yosys.

The lab needs Yosys with its `yosys-abc` and Python 3.10 or newer with nothing outside the standard library. It was measured with Yosys 0.72 and Python 3.15.3.

The chapter "BCH Codes" chooses the zeros of a cyclic code so that a wanted minimum distance is guaranteed, and compares the distance asked for with the true one at lengths from 15 to 73:

```bash
python3 python/ch59_bch_codes.py
octave --no-window-system --norc --quiet octave/ch59_bch_codes.m
python3 python/ch59_charts.py --out figures
```

The first two print the same lines and fail if a number in the chapter does not come out. Most of the true distances are found by counting the words of the code or of its dual by weight. For the length-63 codes with 39, 36, 30 and 24 message bits they check one codeword whose weight equals the bound. The third draws the chapter's charts.

The chapter "Syndromes and the Key Equation" finds the error positions from the syndromes, for up to three errors in the (15,5) code and in the binary (23,12) Golay code and for two symbol errors over $\mathrm{GF}(16)$:

```bash
python3 python/ch60_syndromes_and_the_key_equation.py
octave --no-window-system --norc --quiet octave/ch60_syndromes_and_the_key_equation.m
python3 python/ch60_charts.py --out figures
```

The first two print the same lines and fail if a number in the chapter does not come out. They run the (15,5) decoder on all 32,768 error patterns and the Golay decoder on every pattern of at most four errors. For the symbol errors they try every pair of positions with a fixed fifth of the value pairs. The third draws the chapter's charts.

The chapter "The Berlekamp-Massey Algorithm" builds the shortest shift register that generates the syndromes, one symbol at a time, for the (15,5) code and for a code over $\mathrm{GF}(16)$ that corrects two symbols:

```bash
python3 python/ch61_berlekamp_massey_algorithm.py
octave --no-window-system --norc --quiet octave/ch61_berlekamp_massey_algorithm.m
python3 python/ch61_charts.py --out figures
```

The first two print the same lines and fail if a number in the chapter does not come out. They compare the algorithm with a search over all registers for the 510 binary sequences of one to eight symbols, and they run it on all 1,024 syndromes of the binary code and on one of every 15 nonzero syndromes of the symbol code that differ by a constant factor, which settles all 65,536. They also count the multiplications and inversions. The third draws the chapter's charts.

The chapter "Decoding with the Euclidean Algorithm" divides $x^{2t}$ by the syndrome polynomial, repeats the division until the degree of the remainder falls below $t$, and reads the error locator and the error evaluator from the last row, for the same two codes:

```bash
python3 python/ch62_euclidean_algorithm_decoding.py
octave --no-window-system --norc --quiet octave/ch62_euclidean_algorithm_decoding.m
python3 python/ch62_charts.py --out figures
```

The first two print the same lines and fail if a number they check does not come out. Some intermediate values and exercise answers are worked by hand in the chapter and are not checked. They check the invariant, the degree relation and the single stopping step on all 1,024 syndromes of the binary code and on one of every 15 nonzero syndromes of the symbol code that differ by a constant factor, which settles all 65,536. They compare each result with the Berlekamp-Massey algorithm and count the multiplications and inversions. The third draws the chapter's charts.

The chapter "The Chien Search, Forney's Formula and Erasures" finds the roots of the locator position by position, computes the error values, and decodes errors together with erasures, for the (15,5) code and for codes over $\mathrm{GF}(16)$:

```bash
python3 python/ch63_chien_search_forney_and_erasures.py
octave --no-window-system --norc --quiet octave/ch63_chien_search_forney_and_erasures.m
python3 python/ch63_charts.py --out figures
```

The first two print the same lines and fail if a number they check does not come out. Some intermediate values are worked by hand in the chapter and are not checked. They decode 160 pseudo-random patterns, ten for each allowed number of errors and erasures with six syndromes, and they classify all 65,536 sequences of four syndromes for zero to four erasures. For fixed erased positions they also classify all patterns of one or two errors beyond the bound, trying one of every 15 that differ only by a constant factor. The third draws the chapter's charts.

The chapter "Reed-Solomon Codes" encodes one message in four ways, checks that the values of a polynomial and the zeros of a cyclic code describe the same words, and counts what a symbol code does with bursts, scattered bits and shortened words:

```bash
python3 python/ch64_reed_solomon_codes.py
octave --no-window-system --norc --quiet octave/ch64_reed_solomon_codes.m
python3 python/ch64_charts.py --out figures
```

The first two print the same lines and fail if a number they check does not come out. Some intermediate values are worked by hand in the chapter and are not checked. They list all 343 words of a code modulo 7 and all 4,096 words of a length-5 code over $\mathrm{GF}(16)$ and compare their weights with the formula for MDS codes. They also encode a made-up packet with the (204,188) code of digital television. The third draws the chapter's charts.

The chapter "Transform and Interpolation Decoding" decodes received values with a linear system, with an algorithm that takes one point at a time, with Gao's decoder and with Blahut's transform decoder, and compares their work with that of the syndrome decoder:

```bash
python3 python/ch65_transform_and_interpolation_decoding.py
octave --no-window-system --norc --quiet octave/ch65_transform_and_interpolation_decoding.m
python3 python/ch65_charts.py --out figures
```

The first two print the same lines and fail if a number they check does not come out. Some intermediate values are worked by hand in the chapter and are not checked. They run the four decoders on 343 received words of a code modulo 7, those that start with three zeros, and check that all four give the same answer. They also correct 120 patterns of one or two errors in one codeword of the (15,11) code over $\mathrm{GF}(16)$ with the three fast decoders. The multiplications and inversions are counted for that code and, without the linear system, for one word of the (255,239) code with eight errors. The third draws the chapter's charts.

The chapter "Reed-Solomon Encoder and Syndrome Architectures" follows the registers of an encoder and of a syndrome unit clock by clock, and counts the XOR gates and the length of the loops when both take several symbols at every clock:

```bash
python3 python/ch66_rs_encoder_and_syndrome_architectures.py
octave --no-window-system --norc --quiet octave/ch66_rs_encoder_and_syndrome_architectures.m
python3 python/ch66_charts.py --out figures
```

The first two print the same lines and fail if a number they check does not come out. Some intermediate values are worked by hand in the chapter and are not checked. They encode with one symbol per clock, with several, and from the values at the zeros of the generator, and check that the three agree on the 44 messages of length 11 over $\mathrm{GF}(16)$ with a single one bit. The gates are counted from the matrix of each constant multiplier, row by row and without sharing, for the Ethernet code RS(544,514) at 1 to 32 symbols per clock. These are counts from a model and not synthesis results. The third draws the chapter's charts.

The chapter "Key-Equation Solver Architectures" runs the Berlekamp-Massey and Euclidean algorithms without divisions as rows of cells, clock by clock, and counts their multipliers, adders, registers and clocks:

```bash
python3 python/ch67_key_equation_solver_architectures.py
octave --no-window-system --norc --quiet octave/ch67_key_equation_solver_architectures.m
python3 python/ch67_charts.py --out figures
```

The first two print the same lines and fail if a number they check does not come out. Some intermediate values are worked by hand in the chapter and are not checked. They run the circuits on all 65,536 sets of four syndromes over $\mathrm{GF}(16)$ and compare them with the algorithm that divides. They also correct 576 patterns of at most three errors in the (15,9) code and one pattern of 15 errors in RS(544,514), and run folded arrays with fewer cells. These are counts from a model and not synthesis results. The third draws the chapter's charts.

The chapter "Chien, Forney, and Pipelined Decoders" searches several positions per clock, computes the error values beside the search, and joins all stages to a decoder that works on several words at the same time:

```bash
python3 python/ch68_chien_forney_and_pipelined_decoders.py
octave --no-window-system --norc --quiet octave/ch68_chien_forney_and_pipelined_decoders.m
python3 python/ch68_charts.py --out figures
```

The first two print the same lines and fail if a number they check does not come out. Some values are worked by hand in the chapter and are not checked. They run the search on every pattern of at most two errors over $\mathrm{GF}(16)$ for word lengths 15 and 10, clock whole decoders for RS(255,239) and RS(544,514), and count accepted words with up to four erasures. A folded solver enters the clocked decoder only as a longer solving time, and shared gates are not counted. These are counts from a model and not synthesis results. The third draws the chapter's charts.

The chapter "Case Study: BCH and Reed-Solomon in Standards" reads the codes of the compact disc, the DVD, QR symbols, CCSDS telemetry, G.709, Ethernet and DVB-S2:

```bash
python3 python/ch69_case_study_bch_and_reed_solomon_in_standards.py
octave --no-window-system --norc --quiet octave/ch69_case_study_bch_and_reed_solomon_in_standards.m
python3 python/ch69_charts.py --out figures
```

The first two print the same lines and fail if a number they check does not come out. Some values are worked by hand in the chapter and are not checked. They build the generators, compare them with coefficients and test words printed in open documents, decode damaged words, move bursts over the interleaved words, and compute how often a word has more than $t$ errors when the symbol errors are independent. Python solves the key equation by Berlekamp-Massey and Octave by Euclid's algorithm. The third draws the chapter's charts.

The project chapter "Project: A Reed-Solomon Decoder" puts syndrome cells, a folded key-equation solver, a Chien search and a Forney unit together in one decoder, with RS(15,11) and RS(255,239) as its two main codes. From the repository root:

```bash
python3 tb/rs/run_rs.py
python3 formal/rs/run_formal_rs.py
python3 synth/synth_rs.py
python3 python/ch70_project_reed_solomon_decoder.py
octave --no-window-system --norc --quiet octave/ch70_project_reed_solomon_decoder.m
python3 python/ch70_charts.py --out figures
```

The first builds five decoders with Verilator, compares `out_valid` in every clock, and the other outputs while it is high, with the Python model in `tb/rs/rs_model.py`, and plants nine faults, of which one is expected to pass unseen. It takes about two minutes. The second proves the timing, the framing and the use of the memory for RS(15,11), and the linearity of the syndrome unit for both codes. The arithmetic of the solver and the search is simulated and not proved. The third maps the units to two-input gates with Yosys and compares the counts with `data/ch70/`. The fourth and the fifth print the same lines, recompute the two-error word clock by clock and read the recorded runs. Add `--record` to the first two or `--write` to the third to rewrite the records. They were measured with Verilator 5.054, SymbiYosys 0.72, Yosys 0.72, Z3 5.5.0 and Python 3.15.3.

The chapter "Lab: Decoder Design Space" builds 48 more decoders for RS(255,239), with one, three or five symbols in a clock, different numbers of solver cells and registers inside the value units, and compares them with the project's decoder. From the repository root:

```bash
python3 tb/rs/run_rs_space.py
python3 formal/rs/run_formal_rs_space.py
python3 synth/sweep_rs.py
python3 python/ch71_lab_decoder_design_space.py
octave --no-window-system --norc --quiet octave/ch71_lab_decoder_design_space.m
python3 python/ch71_charts.py --out figures
```

The first simulates the 48 decoders, the eleven that they are compared with and several smaller ones with Verilator, compares every row they send with the model in `tb/rs/rs_model.py`, and plants ten faults that must be caught. The second proves that the solver with the early decision agrees with `hdl/rs/rs_solver.sv` in every clock, and refuses two planted faults. The third maps 102 decoders and units to two-input gates with Yosys. Each of the three compares its results with `data/ch71/` and exits with an error if they differ, and `--write` rewrites the record. The fourth and the fifth print the same lines, and the last draws the figures. The records were measured with Verilator 5.054, SymbiYosys 0.72 and Yosys 0.72.

The chapter "Soft-Decision Decoding of Block Codes" builds decoders that use the reliability of every bit, and compares four of them on a (15,7) code. From the repository root:

```
python3 python/ch72_simulation.py
python3 python/ch72_soft_decision_decoding_of_block_codes.py
octave --no-window-system --norc --quiet octave/ch72_soft_decision_decoding_of_block_codes.m
python3 python/ch72_charts.py --out figures
```

The first sends a million words at each of six noise levels through hard-decision decoding, Chase's algorithm 2, ordered-statistics decoding of order 1 and a search through all codewords, and compares the counts with `data/ch72/simulation.txt`. It exits with an error if they differ, and `--write` rewrites the record. The run took about 47 seconds on an Apple M5 Pro. The second and the third print the same lines, and the last draws the figures.

The chapter "Trellises for Block Codes" draws a code as a graph whose paths are its codewords, counts the states of that graph, and finds a most likely codeword on it with the Viterbi algorithm. From the repository root:

```
python3 python/ch73_trellises_for_block_codes.py
octave --no-window-system --norc --quiet octave/ch73_trellises_for_block_codes.m
python3 python/ch73_charts.py --out figures
```

The first and the second print the same lines, and the last draws the figures.

The chapter "Majority Logic and Finite-Geometry Codes" lets several parity checks vote on one bit, takes the checks from difference sets and from the lines of finite planes, and counts the gates of the decoder. Its designs are in `hdl/majority/`: a parallel and a serial one-step decoder of the (15,7) code, the four-input majority element they share, the parallel decoder with only its seven data positions as outputs, and a parallel decoder that works from a table of syndromes. From the repository root:

```
python3 python/ch74_majority_logic_and_finite_geometry_codes.py
octave --no-window-system --norc --quiet octave/ch74_majority_logic_and_finite_geometry_codes.m
python3 python/ch74_charts.py --out figures
python3 tb/majority/run_majority.py
python3 synth/synth_majority.py
```

The first and the second print the same lines, and the third draws the figures. The fourth needs Verilator. It drives the three decoders with every codeword and every pattern of up to two errors, counts the patterns of three errors that each decoder corrects, and then plants seven faults that the bench has to catch. The fifth needs Yosys, and it counts two-input gates and logic levels. The last two compare their counts with `data/ch74/` and exit with an error if they differ, and `--write` rewrites the records.

The chapter "Product and Concatenated Codes" decodes the rows and the columns of an array in turn, places one code around another, and decodes nested sets level by level. From the repository root:

```
python3 python/ch75_product_and_concatenated_codes.py
octave --no-window-system --norc --quiet octave/ch75_product_and_concatenated_codes.m
python3 python/ch75_charts.py --out figures
python3 python/ch75_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth runs random error patterns through the iterated decoder and noisy words through the multistage and the joint decoder. It compares its counts with `data/ch75/` and exits with an error if they differ, and `--write` rewrites the record.

The chapter "Hybrid ARQ" counts the outcomes of a code that corrects and asks again, adds the copies of a word, and sends one short code in pieces. From the repository root:

```
python3 python/ch76_hybrid_arq.py
octave --no-window-system --norc --quiet octave/ch76_hybrid_arq.m
python3 python/ch76_charts.py --out figures
python3 python/ch76_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth sends random words of the short code through Gaussian noise, once with a repeated piece and once with a new piece. It compares its counts with `data/ch76/` and exits with an error if they differ, and `--write` rewrites the record.

The chapter "Soft and Product Decoder Architecture" gives the steps of a Chase decoder and of a product decoder their circuits, memories and clocks. From the repository root:

```
python3 python/ch77_soft_and_product_decoder_architecture.py
octave --no-window-system --norc --quiet octave/ch77_soft_and_product_decoder_architecture.m
python3 python/ch77_charts.py --out figures
python3 python/ch77_simulation.py
python3 tb/soft/run_soft.py
python3 synth/synth_soft.py
```

The first and the second print the same lines, and the third draws the figures. The fourth adds noisy copies of a word in stores of several widths and counts the words decoded wrongly. The fifth needs Verilator. It compares four small circuits with a direct calculation and then plants nine faults that the bench has to catch. The sixth needs Yosys, and it counts two-input gates, logic levels and flip-flops. The last three compare their counts with `data/ch77/` and exit with an error if they differ, and `--write` rewrites the records.

The chapter "Case Study: Concatenated Systems" follows the errors of an inner decoder to the outer code in the Voyager, CCSDS and staircase systems. From the repository root:

```
python3 python/ch78_case_study_concatenated_systems.py
octave --no-window-system --norc --quiet octave/ch78_case_study_concatenated_systems.m
python3 python/ch78_charts.py --out figures
python3 python/ch78_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth sends random bits through the rate-1/2 convolutional code and Gaussian noise, decodes them, and counts the bursts and the words that hold too many wrong symbols at seven interleaving depths. It compares its counts with `data/ch78/` and exits with an error if they differ, and `--write` rewrites the record.

The chapter "Project: A Chase Decoder" builds a complete Chase decoder for the extended (32,21) BCH code. From the repository root:

```
python3 tb/chase/run_chase.py
python3 synth/synth_chase.py
python3 python/ch79_simulation.py
python3 python/ch79_project_chase_decoder.py
octave --no-window-system --norc --quiet octave/ch79_project_chase_decoder.m
python3 python/ch79_charts.py --out figures
```

The first needs Verilator. It compares the decoder with a reference model on 3,003 words for each of one to four tested positions, and its two-error decoder on all 2,048 syndromes, and then plants fourteen faults that the bench has to catch. The second needs Yosys, and it counts two-input gates, logic levels and flip-flops. The third sends random codewords through Gaussian noise at 4 dB and counts the words decoded wrongly with hard decisions, with the Chase algorithm on real values and with a software model of the circuit. These three compare their counts with `data/ch79/` and exit with an error if they differ, and `--write` rewrites the records. The fourth and the fifth print the same lines, and the sixth draws the figures.

The chapter "Lab: Soft-Decision Gain" sends the same noisy words through hard-decision, Chase and ordered-statistics decoding and measures what each step toward soft decisions gains. From the repository root:

```
python3 python/ch80_lab_soft_decision_gain.py
octave --no-window-system --norc --quiet octave/ch80_lab_soft_decision_gain.m
python3 python/ch80_charts.py --out figures
python3 python/ch80_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth sends a million random codewords through Gaussian noise at each of eighteen points, ten for the extended Hamming (8,4) code and eight for the extended (32,21) BCH code, and counts the words each decoder gets wrong and the words on which two decoders disagree. It took about two minutes on eighteen processor cores. It compares its counts with `data/ch80/` and exits with an error if they differ, and `--write` rewrites the records.

The chapter "Convolutional Encoders and Trellises" sends short messages through two rate 1/2 convolutional codes, one with four states and the code with generators 171 and 133 in octal, and counts the paths of their trellises by weight. From the repository root:

```
python3 python/ch81_convolutional_encoders_and_trellises.py
octave --no-window-system --norc --quiet octave/ch81_convolutional_encoders_and_trellises.m
python3 python/ch81_charts.py --out figures
python3 tb/conv/run_conv.py
```

The first and the second print the same lines, and the third draws the figures. The fourth needs Verilator. It sends every message of one to eight bits, ended by its tail, through a feedforward and a recursive systematic encoder for each of the two codes, compares every output pair with polynomial products and quotients, and then plants four faults that the bench has to catch. It compares its counts with `data/ch81/` and exits with an error if they differ, and `--write` rewrites the record.

The chapter "Distance and Catastrophic Encoders" finds the free distance and the column distances of rate 1/2 convolutional codes, tests encoders for the catastrophic property, carries one rate 2/3 code through three generator matrices, and searches all pairs of generators up to constraint length 9 for the best ones. From the repository root:

```
python3 python/ch82_distance_and_catastrophic_encoders.py
octave --no-window-system --norc --quiet octave/ch82_distance_and_catastrophic_encoders.m
python3 python/ch82_charts.py --out figures
```

The first and the second print the same lines, and the third draws the figures.

The chapter "The Viterbi Algorithm" decodes the codes with generators 5 and 7 and with 171 and 133 in octal, checks the decoder against a comparison with every codeword on short messages, and sets bounds on its error rate beside simulated ones. From the repository root:

```
python3 python/ch83_the_viterbi_algorithm.py
octave --no-window-system --norc --quiet octave/ch83_the_viterbi_algorithm.m
python3 python/ch83_charts.py --out figures
python3 python/ch83_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program and sends 18,600,000 messages through Gaussian noise at 17 points, decoding each one with hard and with soft decisions. It took about three and a half minutes on eighteen processor cores. It compares its counts with `data/ch83/` and exits with an error if they differ, and `--write` rewrites the records.

The chapter "Puncturing and Tail-Biting" deletes output bits of the same two codes, searches the puncturing patterns for the best and the catastrophic ones, and compares three ways of ending a block, with an exact and a wrap-around decoder for the tail-biting one. From the repository root:

```
python3 python/ch84_puncturing_and_tail_biting.py
octave --no-window-system --norc --quiet octave/ch84_puncturing_and_tail_biting.m
python3 python/ch84_charts.py --out figures
python3 python/ch84_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program and sends 32,700,000 messages through Gaussian noise at 11 points, each one truncated, with a tail and tail-biting. It took about eight minutes on eighteen processor cores. It compares its counts with `data/ch84/` and exits with an error if they differ, and `--write` rewrites the records.

The chapter "Sequential and Threshold Decoding" searches the code tree with the stack and the Fano algorithm, compares both with maximum likelihood on short words, measures how the work of the stack algorithm is spread on both sides of the cutoff rate, and decodes a self-orthogonal code by majority votes, with single errors and with bursts. From the repository root:

```
python3 python/ch85_sequential_and_threshold_decoding.py
octave --no-window-system --norc --quiet octave/ch85_sequential_and_threshold_decoding.m
python3 python/ch85_charts.py --out figures
python3 python/ch85_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program and decodes 10,600,000 words from a binary symmetric channel with the stack algorithm. It took a little over a minute on eighteen processor cores. It compares its counts with `data/ch85/` and exits with an error if they differ, and `--write` rewrites the records.

The chapter "Viterbi Decoder Architecture" builds the add-compare-select loop of a Viterbi decoder in SystemVerilog, sizes its path metrics so that they can wrap, takes two trellis steps in one clock, measures what each number of bits per received value costs in errors, and shares a few units among many states. From the repository root:

```
python3 python/ch86_viterbi_decoder_architecture.py
octave --no-window-system --norc --quiet octave/ch86_viterbi_decoder_architecture.m
python3 python/ch86_charts.py --out figures
python3 python/ch86_simulation.py
python3 tb/viterbi/run_viterbi.py
python3 synth/synth_viterbi.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program, sends 200,000 messages through Gaussian noise for each of 27 quantizers, and decodes 4,000,000 messages over six points in four ways each. The fifth needs Verilator, compares the circuits with reference models and plants twelve faults that the bench has to catch. The sixth needs Yosys and counts two-input gates, logic levels and flip-flops. The last three compare their counts with `data/ch86/` and exit with an error if they differ, and `--write` rewrites the records.

The chapter "Survivor Memory and High-Speed Viterbi" builds the two ways of keeping the survivors of a Viterbi decoder in SystemVerilog, register exchange and traceback, measures what a short decision depth costs in errors, decodes one long stream in overlapping windows, and models look-ahead and most-significant-digit-first selection. From the repository root:

```
python3 python/ch87_survivor_memory_and_high_speed_viterbi.py
octave --no-window-system --norc --quiet octave/ch87_survivor_memory_and_high_speed_viterbi.m
python3 python/ch87_charts.py --out figures
python3 python/ch87_simulation.py
python3 tb/viterbi/run_survivor.py
python3 synth/synth_survivor.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program and decodes 382,080,000 bits sent through Gaussian noise. The fifth needs Verilator, compares the circuits with reference models and plants fifteen faults that the bench has to catch. The sixth needs Yosys and counts two-input gates, logic levels and flip-flops. The last three compare their counts with `data/ch87/` and exit with an error if they differ, and `--write` rewrites the records.

## Case Study: Viterbi in Standards and Read Channels

The numbers, the figures and the simulated error rates of the chapter "Case Study: Viterbi in Standards and Read Channels" come from one script each and a C program, and the chapter has no circuit of its own. From the repository root:

```
python3 python/ch88_case_study_viterbi_in_standards_and_read_channels.py
octave --no-window-system --norc --quiet octave/ch88_case_study_viterbi_in_standards_and_read_channels.m
python3 python/ch88_charts.py --out figures
python3 python/ch88_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program that sends 6,140,000,000 message bits through Gaussian noise at 43 points, for the satellite code, the cellular codes, the GSM speech frame and two partial-response targets, which took between three and seven minutes on an 18-core laptop, depending on its other work. It compares its counts with `data/ch88/` and exits with an error if they differ, and `--write` rewrites the records.

## Project: A Viterbi Decoder

The chapter "Project: A Viterbi Decoder" joins the branch metric unit, the add-compare-select unit and the traceback unit of the two architecture chapters, unchanged, into a soft-decision decoder in SystemVerilog for the code 171/133, which takes blocks of any length with or without gaps between them. From the repository root:

```
python3 python/ch89_project_viterbi_decoder.py
octave --no-window-system --norc --quiet octave/ch89_project_viterbi_decoder.m
python3 python/ch89_charts.py --out figures
python3 python/ch89_simulation.py
python3 tb/viterbi/run_decoder.py
python3 synth/synth_viterbi_decoder.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program that decodes 4,200,000,000 message bits sent through Gaussian noise in three ways, without rounding, with rounding and as the circuit does. The fifth needs Verilator, compares the circuit with a model of it on every clock and plants eighteen faults that the bench has to catch. The sixth needs Yosys and counts two-input gates, logic levels, flip-flops and memory bits. The last three compare their counts with `data/ch89/` and exit with an error if they differ, and `--write` rewrites the records.

## Lab: Viterbi Design Space

The chapter "Lab: Viterbi Design Space" varies the decoder of the project. It measures the error rate and the area for received values of 2 to 5 bits, for traceback groups of 32, 48, 64 and 96 ticks, and for one or two trellis ticks in each clock. From the repository root:

```
python3 python/ch90_lab_viterbi_design_space.py
octave --no-window-system --norc --quiet octave/ch90_lab_viterbi_design_space.m
python3 python/ch90_charts.py --out figures
python3 python/ch90_simulation.py
python3 tb/viterbi/run_space.py
python3 synth/synth_viterbi_space.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program that decodes the same 8,500,000 noisy messages with 21 decoders, and 1,600,000 of them again with smaller steps. The fifth needs Verilator, compares 51 circuits with a model on every clock and plants twenty faults in both forms of the decoder with two ticks per clock. The sixth needs Yosys and counts two-input gates, inverters, logic levels, flip-flops and memory bits. The fourth and the fifth take about ten minutes each. The last three compare their counts with `data/ch90/` and exit with an error if they differ, and `--write` rewrites the records.

The chapter "BCJR and MAP Decoding" computes the probability of every message bit with a forward and a backward pass through the trellis, and compares the algorithm with the Viterbi algorithm. From the repository root:

```
python3 python/ch91_bcjr_and_map_decoding.py
octave --no-window-system --norc --quiet octave/ch91_bcjr_and_map_decoding.m
python3 python/ch91_charts.py --out figures
python3 python/ch91_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program that decodes 9,800,000 noisy messages with both algorithms, which took about six minutes on 18 cores. It compares its counts with `data/ch91/` and exits with an error if they differ, and `--write` rewrites the records.

The chapter "Log-MAP, Max-Log-MAP and SOVA" carries out the two passes with logarithms, leaves out the correction, and compares the result with a Viterbi algorithm that also gives a reliability for each bit. From the repository root:

```
python3 python/ch92_log_map_max_log_map_and_sova.py
octave --no-window-system --norc --quiet octave/ch92_log_map_max_log_map_and_sova.m
python3 python/ch92_charts.py --out figures
python3 python/ch92_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program that decodes 780,000 noisy messages with eight decoders, which took about three minutes on 18 cores. It compares its counts with `data/ch92/` and exits with an error if they differ, and `--write` rewrites the records.

## Project: A Max-Log-MAP SISO Decoder

The chapter "Project: A Max-Log-MAP SISO Decoder" builds in SystemVerilog the unit that decodes one of the two encoders of the LTE turbo code, one trellis place in each clock, with windows of 32 places and metrics that may wrap, and runs a model of it inside a complete turbo decoder. From the repository root:

```
python3 python/ch99_project_max_log_map_siso.py
octave --no-window-system --norc --quiet octave/ch99_project_max_log_map_siso.m
python3 python/ch99_charts.py --out figures
python3 python/ch99_simulation.py
python3 tb/turbo/run_siso.py
python3 synth/synth_turbo.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program that sends 1,859,200 blocks through Gaussian noise and decodes each in three ways, in floating point, in integers on whole blocks and as the circuit does, which took about four minutes on 18 cores. The fifth needs Verilator, compares the circuit with a model of it on every clock and plants 27 faults, of which the bench catches 25 and the other two change nothing at the pins. The sixth needs Yosys and counts two-input gates, logic levels, flip-flops and memory bits. The last three compare their counts with `data/ch99/` and exit with an error if they differ, and `--write` rewrites the records.

## Lab: Turbo Convergence

The chapter "Lab: Turbo Convergence" varies the number of iterations, the length and the start of the windows, and the word lengths of the decoder of the chapter before, one at a time, and compares the measured losses with the transfer curves of an EXIT chart. From the repository root:

```
python3 python/ch100_lab_turbo_convergence.py
octave --no-window-system --norc --quiet octave/ch100_lab_turbo_convergence.m
python3 python/ch100_charts.py --out figures
python3 python/ch100_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program that sends 1,657,600 blocks through Gaussian noise, decodes each with between 3 and 29 decoders, and measures transfer curves and the information inside the loop, which took about 7.5 minutes with twelve programs at a time on 18 cores. It compares its counts with `data/ch100/` and two of them with `data/ch99/`, exits with an error if they differ, and `--write` rewrites the records of `data/ch100/`.

## LDPC Codes and Tanner Graphs

The chapter "LDPC Codes and Tanner Graphs" builds check matrices with few ones, counts the edges and the short cycles of their graphs, and compares a lower bound on the minimum distance with the distance found from all code words. From the repository root:

```
python3 python/ch101_ldpc_codes_and_tanner_graphs.py
octave --no-window-system --norc --quiet octave/ch101_ldpc_codes_and_tanner_graphs.m
python3 python/ch101_charts.py --out figures
python3 python/ch101_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth draws 40,000 random check matrices, counts their cycles of length four and their ranks, and repeats the two searches that remove short cycles, which takes well under a minute with ten processes. It compares its counts with `data/ch101/`, exits with an error if they differ, and `--write` rewrites the records.

## Erasure Decoding and Bit Flipping

The chapter "Erasure Decoding and Bit Flipping" fills in missing bits one check at a time, compares this with solving the equations, and corrects wrong bits with three flipping decoders and Gallager's algorithms A and B. From the repository root:

```
python3 python/ch102_erasure_decoding_and_bit_flipping.py
octave --no-window-system --norc --quiet octave/ch102_erasure_decoding_and_bit_flipping.m
python3 python/ch102_charts.py --out figures
python3 python/ch102_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program, sends 1,400,000 words with missing bits and 2,200,000 words with wrong bits, and gives every decoder the same words, which took under two minutes with ten threads. It compares its counts with `data/ch102/`, exits with an error if they differ, and `--write` rewrites the records.

## Belief Propagation

The chapter "Belief Propagation" sends log-likelihood ratios along the edges of the graph, compares the results with sums over all code words, and measures the decoder against the flipping decoders and against the most likely word. From the repository root:

```
python3 python/ch103_belief_propagation.py
octave --no-window-system --norc --quiet octave/ch103_belief_propagation.m
python3 python/ch103_charts.py --out figures
python3 python/ch103_simulation.py
```

The first and the second print the same lines, and the third draws the figures. The fourth compiles a C program and sends 835,000 words of the code of length 1008 to five decoders, 310,000 more to belief propagation with four clips, and 3,700,000 words of a code of length 20 to belief propagation and two exact decoders. This took about two and a half minutes with ten threads. It compares its counts with `data/ch103/`, exits with an error if they differ, and `--write` rewrites the records.

## Layout

The folders arrive as the chapters need them.

- `python/` holds one script of numbers and, where a chapter has charts, one script of charts per chapter, named after the chapter.
- `octave/` holds the GNU Octave twin of each script of numbers, under the same name. `octave/common/` holds the four helpers the twins share: `half_unit`, the tolerance every check allows, `py_g` and `py_str`, which print a value the way Python does, and `PyRandom`, Python's random-number generator rewritten in Octave so that the twins draw the same random numbers.
- `tools/` holds `compare-routes.sh`, which checks that each script and its twin print the same lines.
- `hdl/` holds the SystemVerilog, one folder per design. `hdl/parity/` is the parity generator and checker of "Lab: A First Hardware Checker", built from one parameterized XOR tree, with the bench that joins them through a simulated channel. `hdl/secded/` is the Hsiao (13,8) SEC-DED encoder and decoder of "Verifying ECC Hardware", the decoder with a parameter that plants one of four bugs, with its bench and the wrapper that states its guarantees for a formal tool. `hdl/secded72/` is the (72,64) SEC-DED encoder and decoder of "Project: A SEC-DED Encoder and Decoder", generic over the check matrix through one `CODE` parameter, with a generated package that carries every matrix, a syndrome stage shared by the decoder, a decoder with two forms of the uncorrectable flag, a bench that joins encoder and decoder through a simulated channel, and the wrapper that states the guarantee for a formal tool. `hdl/gf/` is the $\mathrm{GF}(2^m)$ library of "Project: GF Arithmetic Library": a package of two functions that multiply by $x$ and by a power of $x$ while the design is built, the matrix multiplier, a schoolbook multiplier with a parameter that plants one fault, the squarer, the constant multiplier and the Itoh–Tsujii inverter, all generic over `M` and `POLY`, with the wrapper that states five guarantees for a formal tool.
- `tb/` holds the cocotb testbenches that drive those designs under Verilator, one folder per design, each with a runner script that builds and runs it. `tb/parity/` also holds a Surfer command file that opens the waveform with the bench's signals in view. `tb/secded/` also holds the pure-Python model of the SEC-DED code that its tests and the formal runner share. `tb/secded72/` also holds the pure-Python model of the four codes the project builds, the script that writes the SystemVerilog package from that model, and the check that ties every matrix back to "SECDED and Hsiao Codes". `tb/miscorrection/` holds the campaign of "Lab: Measuring Miscorrection", a cocotb test that drives random triples and quadruples and windows of adjacent cells through the (72,64) bench of `hdl/secded72/` and checks each case against the model in `tb/secded72/`, with the runner that builds the bench once for each check matrix and records the counts. `tb/gf/` holds the SystemVerilog bench of "Project: GF Arithmetic Library", which runs the library of `hdl/gf/` on every pair and every element and counts the mismatches, the reference model, which computes every product and inverse two or three ways and writes the bench's hex files, and the runner that builds the bench for each field and each planted fault and checks its counts, with no cocotb. `gf_lab_bench.sv` and `run_gf_lab.py` beside them do the same for the two multipliers of "Lab: Area and Delay of GF Multipliers". `hdl/crc/` holds the generator of "Project: Parallel CRC Generator", the ten modules it writes and the bit-serial register they are compared with, and `tb/crc/` holds their bench and its runner. `hdl/soft/` holds the four circuits of "Soft and Product Decoder Architecture", the sorter for the least reliable positions, the Gray-order and the counting syndrome generators and the saturating combiner, and `tb/soft/` holds their SystemVerilog bench and the runner that also plants the faults. `hdl/chase/` holds the decoder of "Project: A Chase Decoder", which reuses the sorter and the Gray-order generator of `hdl/soft/`, and `tb/chase/` holds its reference model, its SystemVerilog bench and the runner that also plants the faults. `hdl/conv/` holds the feedforward and the recursive systematic encoder of "Convolutional Encoders and Trellises", generic over the memory and the two generators, and `tb/conv/` holds their SystemVerilog bench and the runner with the reference model, which also plants the faults. `hdl/viterbi/` holds the branch metric unit, the radix-2 and radix-4 add-compare-select units and the two path-metric arrays of "Viterbi Decoder Architecture", and `tb/viterbi/` holds their SystemVerilog bench and the runner with the reference models, which also plants the faults. The same two folders hold the register exchange, the decision memory and the traceback unit of "Survivor Memory and High-Speed Viterbi", with `survivor_bench.sv` and its runner `run_survivor.py`, and the complete decoder of "Project: A Viterbi Decoder", `viterbi_decoder.sv` with its path-metric array `path_metrics_block.sv`, with `decoder_bench.sv` and its runner `run_decoder.py`. For "Lab: Viterbi Design Space" they also hold the decoder with two trellis ticks in each clock, `viterbi_decoder4.sv` with its parts `path_metrics4_block.sv` and `survivor_traceback4.sv`, with `space_bench.sv` and its runner `run_space.py`. `hdl/turbo/` holds the unit of "Project: A Max-Log-MAP SISO Decoder", `siso_unit.sv` with its parts `metric_step.sv`, `extrinsic_value.sv` and `two_port_bank.sv`, and `tb/turbo/` holds its reference model `siso_model.py`, its bench `siso_bench.sv` and the runner `run_siso.py`, which also plants the faults.
- `synth/` holds the open-source synthesis scripts that report each design's gate count and depth. `synth/synth_parity.py` is the one for "Lab: A First Hardware Checker", and `synth/synth_secded72.py` the one for "Project: A SEC-DED Encoder and Decoder", counting two-input gates and logic levels in the netlist ABC maps for each code. `synth/synth_crc.py` is the one for "Project: Parallel CRC Generator". `synth/sweep_crc.py` synthesizes that generator's modules at every width for "Lab: CRC Throughput and Coverage", and `synth/coverage_crc.py` beside it counts the undetected errors of the same lab in software, with no synthesis. `synth/synth_soft.py` counts the gates, levels and flip-flops of the circuits in `hdl/soft/` for "Soft and Product Decoder Architecture", and `synth/synth_chase.py` does the same for the decoder in `hdl/chase/` and its parts. `synth/synth_viterbi.py` does it for the units and arrays in `hdl/viterbi/`, `synth/synth_survivor.py` for the survivor circuits in the same folder, `synth/synth_viterbi_decoder.py` for the complete decoder and its parts, `synth/synth_viterbi_space.py` for the 48 decoders of "Lab: Viterbi Design Space", and `synth/synth_turbo.py` for the unit in `hdl/turbo/` and its parts.
- `formal/` holds the properties that prove a design correct for every input rather than for the inputs a test happened to try, one folder per design. `formal/secded/` holds the SymbiYosys tasks for the SEC-DED decoder of "Verifying ECC Hardware" and a runner that checks each verdict. `formal/secded72/` holds the SymbiYosys tasks for the (72,64) decoders of "Project: A SEC-DED Encoder and Decoder" and a runner that checks each verdict. `formal/gf/` holds the SymbiYosys tasks for the library of "Project: GF Arithmetic Library", proofs, covers, a vacuous proof and a planted fault, and a runner that checks each verdict against a time limit. `formal/crc/` holds the proofs that compare the modules of "Project: Parallel CRC Generator" with a bit-serial register, and their runner.
- `data/` holds the measured data sets a chapter uses, each with a note on where it came from. `data/ch30/` holds the Yosys gate counts and depths of the project chapter's encoders and decoders. `data/ch31/` holds the outcome counts, running counts, adjacent-window outcomes and paired counts of the two Hsiao matrices from the miscorrection campaign of "Lab: Measuring Miscorrection", recorded by `tb/miscorrection/run_miscorrection.py` with seed 31. `data/ch45/` holds the bench counts and times and the formal verdicts and times of "Project: GF Arithmetic Library", recorded by `tb/gf/run_gf.py` and `formal/gf/run_formal_gf.py`. `data/ch46/` holds the Yosys gate counts and depths for "Lab: Area and Delay of GF Multipliers", recorded by `synth/synth_gf.py`. `data/ch57/` holds the bench counts, formal verdicts and gate counts of "Project: Parallel CRC Generator", recorded by its three runners. `data/ch58/` holds the gate counts and the counted frames of "Lab: CRC Throughput and Coverage", recorded by `synth/sweep_crc.py` and `synth/coverage_crc.py`. `data/ch71/` holds the simulated runs, the formal verdicts and the gate counts of "Lab: Decoder Design Space", recorded by `tb/rs/run_rs_space.py`, `formal/rs/run_formal_rs_space.py` and `synth/sweep_rs.py`. `data/ch75/` holds the counts of the two simulations of "Product and Concatenated Codes", recorded by `python/ch75_simulation.py`. `data/ch76/` holds the counts of the simulation of "Hybrid ARQ", recorded by `python/ch76_simulation.py`. `data/ch77/` holds the bench counts, the gate counts and the simulated counts of "Soft and Product Decoder Architecture", recorded by `tb/soft/run_soft.py`, `synth/synth_soft.py` and `python/ch77_simulation.py`. `data/ch78/` holds the burst lengths and failed words behind the inner decoder of the concatenated systems chapter, recorded by `python/ch78_simulation.py`. `data/ch79/` holds the bench counts, the gate counts and the simulated counts of "Project: A Chase Decoder", recorded by `tb/chase/run_chase.py`, `synth/synth_chase.py` and `python/ch79_simulation.py`. `data/ch80/` holds the wrong words, the paired counts and the operation counts of "Lab: Soft-Decision Gain", recorded by `python/ch80_simulation.py`. `data/ch81/` holds the bench counts of the encoders of "Convolutional Encoders and Trellises", recorded by `tb/conv/run_conv.py`. `data/ch83/` holds the simulated counts of "The Viterbi Algorithm", recorded by `python/ch83_simulation.py`. `data/ch84/` holds the simulated counts of "Puncturing and Tail-Biting", recorded by `python/ch84_simulation.py`, and the values the chapter states, which its script of numbers and the Octave twin both check. `data/ch85/` holds the simulated counts of "Sequential and Threshold Decoding", recorded by `python/ch85_simulation.py`, and the values the chapter states, which its script of numbers and the Octave twin both check. `data/ch86/` holds the simulated, bench and gate counts of "Viterbi Decoder Architecture", recorded by `python/ch86_simulation.py`, `tb/viterbi/run_viterbi.py` and `synth/synth_viterbi.py`, and the values the chapter states, which its script of numbers and the Octave twin both check. `data/ch87/` holds the simulated, bench and gate counts of "Survivor Memory and High-Speed Viterbi", recorded by `python/ch87_simulation.py`, `tb/viterbi/run_survivor.py` and `synth/synth_survivor.py`, and the values the chapter states, which its script of numbers and the Octave twin both check. `data/ch88/` holds the simulated counts of "Case Study: Viterbi in Standards and Read Channels", recorded by `python/ch88_simulation.py`, and the values the chapter states, which its script of numbers and the Octave twin both check. `data/ch89/` holds the simulated, bench and gate counts of "Project: A Viterbi Decoder", recorded by `python/ch89_simulation.py`, `tb/viterbi/run_decoder.py` and `synth/synth_viterbi_decoder.py`, and the values the chapter states, which its script of numbers and the Octave twin both check. `data/ch90/` holds the simulated, bench and gate counts of "Lab: Viterbi Design Space", recorded by `python/ch90_simulation.py`, `tb/viterbi/run_space.py` and `synth/synth_viterbi_space.py`, and the values the chapter states, which its script of numbers and the Octave twin both check. `data/ch91/` holds the simulated error counts and the calibration counts of "BCJR and MAP Decoding", recorded by `python/ch91_simulation.py`. `data/ch92/` holds the simulated error counts, the comparison of the soft outputs, the calibration counts and the average losses of "Log-MAP, Max-Log-MAP and SOVA", recorded by `python/ch92_simulation.py`. `data/ch93/` holds the simulated error counts for every iteration, the counts of the stopping rule and the comparison with exact decoding on short blocks of "Turbo Codes and Iterative Decoding", recorded by `python/ch93_simulation.py`. `data/ch94/` holds the permutations, the outcomes of the S-random searches, the pair counts, the numbers of light code words and the simulated error counts of "Interleavers and Error Floors", recorded by `python/ch94_simulation.py`. `data/ch95/` holds the transfer curves, the threshold search, the measured trajectories, the histogram and the end points of "EXIT Charts", recorded by `python/ch95_simulation.py`. `data/ch96/` holds the simulated error counts of the serial, parallel, repeat-accumulate and product codes and of the two-tap channel, the blocks that two of these runs leave wrong, and the transfer curves of "Serial and Product Turbo Codes", recorded by `python/ch96_simulation.py`. `data/ch97/` holds the simulated error counts for every iteration, the counts of the two stopping rules and the widest metric spreads of "Turbo Decoder Architecture", recorded by `python/ch97_simulation.py`. `data/ch98/` holds the simulated error counts and the light codewords of "Case Study: Turbo in 3G and 4G", recorded by `python/ch98_simulation.py`. `data/ch99/` holds the simulated, bench and gate counts of "Project: A Max-Log-MAP SISO Decoder", recorded by `python/ch99_simulation.py`, `tb/turbo/run_siso.py` and `synth/synth_turbo.py`, and the values the chapter states, which its script of numbers and the Octave twin both check. `data/ch100/` holds the simulated error counts, the transfer curves and the extrinsic values of "Lab: Turbo Convergence", recorded by `python/ch100_simulation.py`, and the values the chapter states. `data/ch101/` holds the cycle counts and ranks of the random matrices and the matrices found by the two searches of "LDPC Codes and Tanner Graphs", recorded by `python/ch101_simulation.py`. `data/ch102/` holds the $(5,10)$ check matrix, the counts of words and bits left wrong on both channels and the paired counts of "Erasure Decoding and Bit Flipping", recorded by `python/ch102_simulation.py`. `data/ch103/` holds the counts of wrong words, undetected errors and wrong bits, the rounds and the paired counts of "Belief Propagation" for both codes and for the four clips, recorded by `python/ch103_simulation.py`.

## License

MIT. See [LICENSE](LICENSE).
