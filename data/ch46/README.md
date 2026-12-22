# Synthesis record for "Lab: Area and Delay of GF Multipliers"

`gf_synth.json` holds the gate counts, logic depths and transistor prices that the chapter "Lab: Area and Delay of GF Multipliers" of *Error Correction Coding* quotes and charts. Every netlist in it was built by Yosys, with ABC for the mapping, from the SystemVerilog in `hdl/gf/`, and every one was simulated against a field model in Python before its numbers were kept. `synth/synth_gf.py` writes the file. The recorded run used the Yosys build stored under the key `yosys`:

```
Yosys 0.71+post (git sha1 5628c13240f670b97aaaca3d47940c4afb8ff572, Release, AppleClang clang++ 21.0.0.21000401)
```

## How it was measured

For each design, each field and each flow, the runner reads the nine design files of `hdl/gf/` (every file there but `gf_formal.sv`, which holds formal properties), sets the parameters `M` and `POLY` (and `G` or `D` where the design has them) with `chparam`, and runs `synth -flatten -noabc`, which leaves a netlist of one-bit gates in the shape the source describes. What follows depends on the flow, stored under `flow`:

- `written` adds nothing, so the gates and the depth are those the source spells out.
- `area` runs `abc -g AND,XOR` with no script, so ABC runs the default script that `yosys -h abc` prints for a gate list. That script restructures the logic and maps it with `&nf`, whose help gives its delay target as the best possible and its area recovery as four rounds, scored with ABC's own area figures (NOT 2, AND 4, XOR 5, each with a delay of 1). The result is not always smaller than the source: the GF(4) multiplier comes back with 61 area units against 31 as written.
- `delay` runs `abc -g AND,XOR -script +strash;balance,-x;map`. `strash` turns the logic into a graph of two-input ANDs and inverters, `balance -x` rebuilds that graph with fewer levels, the `-x` switching on the balancing of many-input XORs, and `map` maps the result onto the gates.
- `price` runs `abc -g AND,NAND,OR,NOR,XOR,XNOR,MUX`, used for the multipliers with registers and for the designs they are set against, since a register that loads or holds needs a multiplexer in front of it.

The registered design `gf_mul_digit` is also run through `dfflegalize`, so every flip-flop is a plain `$_DFF_P_` and its load and hold logic becomes gates.

Each netlist is then simulated, one gate at a time with every test case in a separate bit of one Python integer. A design with at most 20 input bits gets every input, and a wider one gets 2,048 inputs drawn from a generator seeded from the job's own description, so a rerun draws the same inputs. The digit-serial design is clocked through a whole product and checked after every clock. The runner refuses to write the file if any netlist disagrees with the model, and without `--write` it compares a fresh run with the file and exits 1 on any difference.

Depth is counted on every path from an input or a flip-flop output to an output or a flip-flop input, as a pair of AND levels and XOR levels, where NAND, OR, NOR and MUX count as AND levels, XNOR as an XOR level and NOT as no level. The pairs that no other pair matches or beats in both places are kept as `front`. A delay of $T_A + 6T_X$ is the pair `[1, 6]`. `levels` is the largest sum over the front, the depth when every gate has the same delay.

The transistor price of each cell comes from Yosys's own `stat -tech cmos`, measured one cell at a time and stored under `prices`, and `transistors` is the price of a whole netlist.

## The fields

- `flows` holds the four ABC commands, `prices` the transistors of each cell type, and `abc_area` the area of each gate in the library Yosys writes for ABC in the `area` and `delay` flows, read from that library file.
- `runs` holds one record per netlist with `design`, `field`, `m`, `poly`, `flow`, the constant `g` or the digit size `d` where the design has one, `cells` (each cell type with its count), `front`, `levels`, `transistors` and `checked`, which says how many inputs the simulation applied. A record of `gf_mul_digit` also has `front_c`, the depth into the result register alone.
- The fields named `gf16`, `gf32`, `aes`, `raid6`, `wide16` and `wide32` are those of "Project: GF Arithmetic Library". `rs528` is GF($2^{10}$) with $x^{10} + x^3 + 1$ (0x409), whose 14 constants are the generator coefficients of the RS(528,514) code of "Case Study: Finite Fields in Silicon". `sweepN` is GF($2^N$) with the trinomial $x^N + x^k + 1$ of smallest $k$ that is irreducible, or where none is, the pentanomial $x^N + x^{k_1} + x^{k_2} + x^{k_3} + 1$ with the smallest $k_1$, then $k_2$, then $k_3$.

## Reproducing it

From the repository root, with Yosys on the PATH:

```
python3 synth/synth_gf.py            # measure again and compare with the file
python3 synth/synth_gf.py --write    # measure again and rewrite the file
python3 python/ch46_lab_area_and_delay_of_gf_multipliers.py
```

The recorded run took 37 seconds on a recent laptop. The counts and depths depend on the Yosys and ABC build, since a different version can find a different netlist, so a run with another version may differ from the file. That is a property of synthesis, and the chapter discusses it.
