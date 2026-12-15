"""Reproduce every number in chapter 40 of Error Correction Coding, "Shift Registers and Polynomial Circuits".

Needs Python 3.10 or later and nothing beyond the standard library:

    python3 python/ch40_shift_registers_and_polynomial_circuits.py

Each check prints the value computed here beside the value the chapter states,
and the program stops with exit status 1 at the first pair that disagrees. All
the arithmetic is on whole numbers and bits, so every comparison is exact.

A binary polynomial is a whole number whose bit i is the coefficient of x^i.
A register state is printed as a string of bits. For a Fibonacci register the
string lists stage 1 first, so the bit on the right is the stage that drives
the output. For a Galois register and for a divider the string lists the
highest-degree coefficient first, the way a 4-bit element of GF(16) is printed
throughout the book. An element of GF(16) is a whole number below 16 reduced
modulo x^4 + x + 1, printed as a^k for alpha^k, or as 0.

The checks compute rather than look up. Every register is clocked one bit at
a time, the cycle structure of a register is found by following every state,
the primitive polynomials of degree 1 to 8 are counted by trying every
polynomial, run lengths and autocorrelations are counted over whole periods,
and the periods of the ITU-T O.150 patterns are proved by the order test on
x modulo each feedback polynomial, with 2^n - 1 factored by trial division.

The module also holds the data that ch40_charts.py draws, so the charts and
the chapter read from one place.
"""

import sys


def same(label: str, computed, stated) -> None:
    print(f"  {label:<62} {str(computed):<16} {stated}")
    if computed != stated:
        print(f"MISMATCH in '{label}': computed {computed!r}, the chapter states {stated!r}")
        sys.exit(1)


def require(label: str, condition: bool) -> None:
    print(f"  {label:<62} {'holds' if condition else 'FAILS'}")
    if not condition:
        print(f"MISMATCH: '{label}' does not hold")
        sys.exit(1)


def section(title: str) -> None:
    print(f"\n{title}")


def joined(values) -> str:
    return " ".join(str(v) for v in values)


def bits(values) -> str:
    return "".join(str(v) for v in values)


# ---------------------------------------------------------------------------
# Binary polynomials on whole numbers, by shift and XOR.

def deg2(a: int) -> int:
    return a.bit_length() - 1


def clmul(a: int, b: int) -> int:
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def divmod2(f: int, g: int) -> tuple[int, int]:
    q, dg = 0, deg2(g)
    while f and deg2(f) >= dg:
        shift = deg2(f) - dg
        q |= 1 << shift
        f ^= g << shift
    return q, f


def mulmod(a: int, b: int, p: int) -> int:
    return divmod2(clmul(a, b), p)[1]


def powmod(e: int, p: int) -> int:
    """x^e modulo p by square and multiply."""
    result, base = 1, divmod2(2, p)[1]
    while e:
        if e & 1:
            result = mulmod(result, base, p)
        base = mulmod(base, base, p)
        e >>= 1
    return result


def poly_text(p: int) -> str:
    terms = []
    for k in range(deg2(p), -1, -1):
        if p >> k & 1:
            terms.append("1" if k == 0 else "x" if k == 1 else f"x^{k}")
    return " + ".join(terms)


def word(v: int, width: int) -> str:
    return format(v, f"0{width}b")


def prime_factors(n: int) -> list[int]:
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def totient(n: int) -> int:
    result = n
    for q in prime_factors(n):
        result = result // q * (q - 1)
    return result


def order_of_x(p: int) -> int:
    """Order of x modulo p by stepping; p must have a nonzero constant term."""
    m, a, t = deg2(p), 1, 0
    while True:
        a <<= 1
        if a >> m & 1:
            a ^= p
        t += 1
        if a == 1:
            return t


def x_has_full_order(p: int) -> bool:
    """True when x has order 2^n - 1 modulo p, the order test with factored 2^n - 1."""
    n = deg2(p)
    big = (1 << n) - 1
    if powmod(big, p) != 1:
        return False
    return all(powmod(big // q, p) != 1 for q in prime_factors(big))


# ---------------------------------------------------------------------------
# Registers.

def fibonacci(taps: list[int], window: list[int], length: int) -> list[int]:
    """s_t = sum of s_(t-k) over the taps k, from the first len(window) bits."""
    s = list(window)
    while len(s) < length:
        t = len(s)
        s.append(sum(s[t - k] for k in taps) % 2)
    return s[:length]


def fibonacci_states(taps: list[int], m: int, window: list[int], clocks: int) -> list[str]:
    """Stage contents, stage 1 first, after 0, 1, ..., clocks - 1 clocks."""
    s = fibonacci(taps, window, clocks + m)
    return [bits(s[t + m - k] for k in range(1, m + 1)) for t in range(clocks)]


def galois_step(a: int, p: int) -> int:
    m = deg2(p)
    a <<= 1
    if a >> m & 1:
        a ^= p
    return a


def galois_run(p: int, a: int, clocks: int) -> tuple[list[int], list[int]]:
    """States and output bits (the top stage) of the register that multiplies by x mod p."""
    m, states, out = deg2(p), [], []
    for _ in range(clocks):
        states.append(a)
        out.append(a >> (m - 1) & 1)
        a = galois_step(a, p)
    return states, out


def cycle_lengths(p: int) -> list[int]:
    m, seen, lengths = deg2(p), set(), []
    for start in range(1, 1 << m):
        if start in seen:
            continue
        a, n = start, 0
        while True:
            seen.add(a)
            a = galois_step(a, p)
            n += 1
            if a == start:
                break
        lengths.append(n)
    return sorted(lengths)


def cyclic_runs(s: list[int]) -> list[tuple[int, int]]:
    """Runs of one period read around the circle, as (bit, length) pairs."""
    n = len(s)
    start = next(i for i in range(n) if s[i] != s[i - 1])
    runs, i = [], 0
    while i < n:
        bit, length = s[(start + i) % n], 0
        while i < n and s[(start + i) % n] == bit:
            length += 1
            i += 1
        runs.append((bit, length))
    return runs


def run_table(s: list[int], longest: int) -> tuple[list[int], list[int]]:
    runs = cyclic_runs(s)
    zeros = [sum(1 for b, k in runs if b == 0 and k == length) for length in range(1, longest + 1)]
    ones = [sum(1 for b, k in runs if b == 1 and k == length) for length in range(1, longest + 1)]
    return zeros, ones


def autocorrelation(s: list[int], tau: int) -> int:
    n = len(s)
    return sum(1 if s[t] == s[(t + tau) % n] else -1 for t in range(n))


def period_of(s: list[int]) -> int:
    n = len(s)
    return next(p for p in range(1, n + 1) if all(s[t] == s[t % p] for t in range(n)))


# ---------------------------------------------------------------------------
# GF(16) with alpha^4 = alpha + 1, by shift and XOR.

P16 = 0b10011


def gf_mul(a: int, b: int) -> int:
    return mulmod(a, b, P16)


def gf_pow(k: int) -> int:
    a = 1
    for _ in range(k % 15):
        a = galois_step(a, P16)
    return a


def gf_log(a: int) -> int:
    return next(k for k in range(15) if gf_pow(k) == a)


def gf_name(a: int) -> str:
    return "0" if a == 0 else f"a^{gf_log(a)}"


# ---------------------------------------------------------------------------
# The chapter's examples, shared with ch40_charts.py.

OPEN_TAPS = [3, 4]                 # C(x) = 1 + x^3 + x^4
OPEN_WINDOW = [1, 0, 0, 0]         # s_0 .. s_3, so stage 4 holds 1
DEG5_TAPS = [3, 5]                 # C(x) = 1 + x^3 + x^5
G = 0b1011                         # g(x) = x^3 + x + 1
PRBS9_TAPS = [5, 9]


def opening_sequence(length: int = 15) -> list[int]:
    return fibonacci(OPEN_TAPS, OPEN_WINDOW, length)


def deg5_sequence() -> list[int]:
    return fibonacci(DEG5_TAPS, [1, 1, 1, 1, 1], 31)


def prbs_sequence(taps: list[int], n: int) -> list[int]:
    """One period of an O.150 pattern, started from n ones, before any inversion."""
    return fibonacci(taps, [1] * n, (1 << n) - 1)


def multiplier_run(u_high_first: list[int], g: int) -> list[int]:
    """Feedforward multiplier: the input passes through deg g flip-flops, and the
    output is the XOR of the delays j whose coefficient g_(deg g - j) is 1."""
    r = deg2(g)
    stream = list(u_high_first) + [0] * r
    out = []
    for t in range(len(stream)):
        y = 0
        for j in range(r + 1):
            if g >> (r - j) & 1 and t - j >= 0:
                y ^= stream[t - j]
        out.append(y)
    return out


def divider_run(v_high_first: list[int], g: int) -> tuple[list[str], list[int]]:
    """Galois divider started at zero: register (r_(m-1) ... r_0), input into r_0,
    feedback from the top stage. Returns the state after each clock and the
    feedback bit at each clock."""
    m = deg2(g)
    reg, states, fed = 0, [], []
    for b in v_high_first:
        f = reg >> (m - 1) & 1
        reg = ((reg << 1) & ((1 << m) - 1)) | b
        if f:
            reg ^= g & ((1 << m) - 1)
        states.append(word(reg, m))
        fed.append(f)
    return states, fed


def encoder_run(u_high_first: list[int], g: int) -> list[str]:
    """Divider with the input added at the top, which computes x^m u(x) mod g."""
    m = deg2(g)
    reg, states = 0, []
    for b in u_high_first:
        f = (reg >> (m - 1) & 1) ^ b
        reg = (reg << 1) & ((1 << m) - 1)
        if f:
            reg ^= g & ((1 << m) - 1)
        states.append(word(reg, m))
    return states


def self_sync_scramble(data: list[int], taps: list[int], seed: list[int]) -> list[int]:
    """y_t = d_t + sum of y_(t-k); seed lists y_(-1), y_(-2), ... ."""
    past = list(reversed(seed))     # past[-k] is y_(t-k)
    out = []
    for d in data:
        y = d
        for k in taps:
            y ^= past[-k]
        out.append(y)
        past.append(y)
    return out


def self_sync_descramble(received: list[int], taps: list[int], seed: list[int]) -> list[int]:
    past = list(reversed(seed))
    out = []
    for y in received:
        d = y
        for k in taps:
            d ^= past[-k]
        out.append(d)
        past.append(y)
    return out


def chien_bank() -> tuple[list[int], list[int], list[int]]:
    """Registers for Lambda(x) = 1 + a^12 x + a^13 x^2: R1 starts at a^12 and is
    multiplied by a^14 each clock, R2 starts at a^13 and is multiplied by a^13."""
    r1, r2 = gf_pow(12), gf_pow(13)
    m1, m2 = gf_pow(14), gf_pow(13)
    first, second, sums = [], [], []
    for _ in range(15):
        first.append(r1)
        second.append(r2)
        sums.append(1 ^ r1 ^ r2)
        r1, r2 = gf_mul(r1, m1), gf_mul(r2, m2)
    return first, second, sums


def chart_fibonacci_states() -> list[str]:
    return fibonacci_states(OPEN_TAPS, 4, OPEN_WINDOW, 16)


def chart_cycles() -> dict[str, list[list[str]]]:
    out = {}
    for p in (0b10011, 0b11111, 0b10101):
        m, seen, cycles = deg2(p), set(), []
        for start in range(1, 1 << m):
            if start in seen:
                continue
            a, cycle = start, []
            while a not in seen:
                seen.add(a)
                cycle.append(word(a, m))
                a = galois_step(a, p)
            cycles.append(cycle)
        out[poly_text(p)] = cycles
    return out


def chart_autocorrelation() -> list[int]:
    s = deg5_sequence()
    return [autocorrelation(s, tau) for tau in range(32)]


def chart_prbs9_runs() -> tuple[list[int], list[int]]:
    return run_table(prbs_sequence(PRBS9_TAPS, 9), 9)


def chart_chien() -> list[int]:
    return chien_bank()[2]


# ---------------------------------------------------------------------------
# Checks, in the order the chapter states them.

def check_opening() -> None:
    section("The opening register, C(x) = 1 + x^3 + x^4, from s_0 .. s_3 = 1 0 0 0")
    s = opening_sequence(30)
    same("output s_0 .. s_14", bits(s[:15]), "100010011010111")
    same("output s_15 .. s_18", bits(s[15:19]), "1000")
    same("period", period_of(s), 15)
    one = s[:15]
    same("ones in one period", sum(one), 8)
    same("zeros in one period", 15 - sum(one), 7)
    states = chart_fibonacci_states()
    same("stage 1 .. 4 at t = 0 .. 3", joined(states[:4]), "0001 1000 0100 0010")
    same("stage 1 .. 4 at t = 4 .. 7", joined(states[4:8]), "1001 1100 0110 1011")
    same("stage 1 .. 4 at t = 8 .. 11", joined(states[8:12]), "0101 1010 1101 1110")
    same("stage 1 .. 4 at t = 12 .. 15", joined(states[12:16]), "1111 0111 0011 0001")
    same("distinct states in one period", len(set(states[:15])), 15)
    require("the all-zero state never appears", "0000" not in states)
    runs = cyclic_runs(one)
    same("runs around the circle", len(runs), 8)
    lengths = [k for _, k in runs]
    same("runs of length 1, 2, 3, 4", joined(lengths.count(k) for k in (1, 2, 3, 4)), "4 2 1 1")
    same("longest run of zeros", max(k for b, k in runs if b == 0), 3)
    same("longest run of ones", max(k for b, k in runs if b == 1), 4)
    windows = {bits(one[(t + i) % 15] for i in range(4)) for t in range(15)}
    same("distinct 4-bit windows of one period", len(windows), 15)


def check_galois() -> None:
    section("The Galois register for p(x) = x^4 + x + 1, started at 0001")
    states, out = galois_run(0b10011, 1, 30)
    same("states at t = 0 .. 4", joined(word(a, 4) for a in states[:5]), "0001 0010 0100 1000 0011")
    same("states at t = 5 .. 9", joined(word(a, 4) for a in states[5:10]), "0110 1100 1011 0101 1010")
    same("states at t = 10 .. 14", joined(word(a, 4) for a in states[10:15]), "0111 1110 1111 1101 1001")
    same("state at t = 15", word(states[15], 4), "0001")
    require("state t is alpha^t in GF(16) for t = 0 .. 14", all(states[t] == gf_pow(t) for t in range(15)))
    same("output u_0 .. u_14 (top stage)", bits(out[:15]), "000100110101111")
    require("u_t = u_(t-3) + u_(t-4) for t = 4 .. 29",
            all(out[t] == out[t - 3] ^ out[t - 4] for t in range(4, 30)))
    s = opening_sequence(31)
    shift = next(d for d in range(15) if all(out[t] == s[t + d] for t in range(15)))
    same("u_t equals s_(t+d) for d", shift, 1)
    reciprocal = sum(1 << (4 - k) for k in [0] + OPEN_TAPS)
    same("x^4 C(1/x) for C(x) = 1 + x^3 + x^4", poly_text(reciprocal), "x^4 + x + 1")
    for name, p, stated in (("x^4 + x^3 + 1", 0b11001, "15"), ("x^4 + x + 1", 0b10011, "15")):
        same(f"cycle lengths for {name}", joined(cycle_lengths(p)), stated)


def check_periods() -> None:
    section("Periods and the characteristic polynomial")
    same("cycle lengths for x^4 + x^3 + x^2 + x + 1", joined(cycle_lengths(0b11111)), "5 5 5")
    same("order of x modulo x^4 + x^3 + x^2 + x + 1", order_of_x(0b11111), 5)
    same("(x + 1)(x^4 + x^3 + x^2 + x + 1)", poly_text(clmul(0b11, 0b11111)), "x^5 + 1")
    same("cycle lengths for x^4 + x^2 + 1", joined(cycle_lengths(0b10101)), "3 6 6")
    same("(x^2 + x + 1)^2", poly_text(clmul(0b111, 0b111)), "x^4 + x^2 + 1")
    cycles = chart_cycles()["x^4 + x^2 + 1"]
    short = next(c for c in cycles if len(c) == 3)
    same("the cycle of length 3 under x^4 + x^2 + 1", joined(short), "0111 1110 1001")
    require("each state on it is a multiple of x^2 + x + 1",
            all(divmod2(int(w, 2), 0b111)[1] == 0 for w in short))
    same("(x^6 + 1) mod (x^4 + x^2 + 1)", divmod2((1 << 6) | 1, 0b10101)[1], 0)
    same("(x^3 + 1) mod (x^4 + x^2 + 1)", poly_text(divmod2((1 << 3) | 1, 0b10101)[1]), "x^3 + 1")
    counted, formula = [], []
    for m in range(1, 9):
        full = (1 << m) - 1
        count = sum(1 for low in range(1 << m) if low & 1 and order_of_x((1 << m) | low) == full)
        counted.append(count)
        formula.append(totient(full) // m)
    same("primitive polynomials of degree 1 .. 8, by trial", joined(counted), "1 1 2 2 6 6 18 16")
    same("phi(2^m - 1) / m for m = 1 .. 8", joined(formula), "1 1 2 2 6 6 18 16")


def check_multiply_divide() -> None:
    section("Multiplying and dividing by g(x) = x^3 + x + 1")
    u = [1, 1, 1, 1]
    out = multiplier_run(u, G)
    same("multiplier output for u = 1111, highest first", bits(out), "1101001")
    same("u(x) g(x)", poly_text(clmul(0b1111, G)), "x^6 + x^5 + x^3 + 1")
    v_bits = [1, 1, 0, 1, 1, 0, 0]
    v = int(bits(v_bits), 2)
    same("dividend v(x)", poly_text(v), "x^6 + x^5 + x^3 + x^2")
    states, fed = divider_run(v_bits, G)
    same("divider states after clocks 1 .. 7", joined(states), "001 011 110 110 110 111 101")
    same("feedback bits at clocks 1 .. 7", bits(fed), "0001111")
    q, r = divmod2(v, G)
    same("quotient, from the feedback at clocks 4 .. 7", bits(fed[3:]), word(q, 4))
    same("quotient q(x)", poly_text(q), "x^3 + x^2 + x + 1")
    same("remainder left in the register", states[-1], word(r, 3))
    same("remainder r(x)", poly_text(r), "x^2 + 1")
    require("v(x) = g(x) q(x) + r(x)", clmul(G, q) ^ r == v)
    enc = encoder_run([1, 0, 0, 1], G)
    same("encoder states for u = 1001 (u(x) = x^3 + 1)", joined(enc), "011 110 111 110")
    same("x^3 u(x) mod g(x)", poly_text(divmod2(((1 << 3) | 1) << 3, G)[1]), "x^2 + x")
    codeword = (((1 << 3) | 1) << 3) | 0b110
    same("codeword, highest first", word(codeword, 7), "1001110")
    same("codeword mod g(x)", divmod2(codeword, G)[1], 0)
    plain, _ = divider_run([1, 0, 0, 1, 0, 0, 0], G)
    same("plain divider on 1001000 ends with", plain[-1], "110")


def check_msequences() -> None:
    section("Maximal-length sequences, C(x) = 1 + x^3 + x^5 from five ones")
    s = deg5_sequence()
    same("s_0 .. s_15", bits(s[:16]), "1111100011011101")
    same("s_16 .. s_30", bits(s[16:]), "010000100101100")
    reciprocal = sum(1 << (5 - k) for k in [0] + DEG5_TAPS)
    same("characteristic polynomial", poly_text(reciprocal), "x^5 + x^2 + 1")
    require("x has order 31 modulo x^5 + x^2 + 1", order_of_x(reciprocal) == 31)
    same("period", period_of(s + s), 31)
    same("ones", sum(s), 16)
    same("zeros", 31 - sum(s), 15)
    windows = {bits(s[(t + i) % 31] for i in range(5)) for t in range(31)}
    same("distinct 5-bit windows", len(windows), 31)
    runs = cyclic_runs(s)
    same("runs", len(runs), 16)
    zeros, ones = run_table(s, 5)
    same("runs of zeros of length 1 .. 5", joined(zeros), "4 2 1 1 0")
    same("runs of ones of length 1 .. 5", joined(ones), "4 2 1 0 1")
    corr = chart_autocorrelation()
    same("A(0)", corr[0], 31)
    same("A(tau) for tau = 1 .. 30, distinct values", joined(sorted(set(corr[1:31]))), "-1")
    same("A(31)", corr[31], 31)
    shifts = []
    for tau in range(1, 31):
        added = [s[t] ^ s[(t + tau) % 31] for t in range(31)]
        d = [k for k in range(31) if all(added[t] == s[(t + k) % 31] for t in range(31))]
        shifts.append(len(d))
    require("s_t + s_(t+tau) is a shift of s for every tau = 1 .. 30", shifts == [1] * 30)
    o = opening_sequence(30)
    delta = next(k for k in range(15) if all(o[t] ^ o[t + 1] == o[(t + k) % 15] for t in range(15)))
    same("degree 4: s_t + s_(t+1) = s_(t+d) for d", delta, 4)
    same("1 + alpha in GF(16)", gf_name(1 ^ gf_pow(1)), "a^4")
    delta2 = next(k for k in range(15) if all(o[t] ^ o[t + 2] == o[(t + k) % 15] for t in range(15)))
    same("degree 4: s_t + s_(t+2) = s_(t+d) for d", delta2, 8)
    same("1 + alpha^2 in GF(16)", gf_name(1 ^ gf_pow(2)), "a^8")
    for name, taps, n in (("PRBS9", [5, 9], 9), ("PRBS11", [9, 11], 11)):
        z, w = run_table(prbs_sequence(taps, n), n)
        predicted_z = [1 << (n - k - 2) for k in range(1, n - 1)] + [1, 0]
        predicted_w = [1 << (n - k - 2) for k in range(1, n - 1)] + [0, 1]
        require(f"{name} run counts match 2^(n-k-2), then 1 and 1", z == predicted_z and w == predicted_w)
    same("PRBS9 runs of length 1 .. 9, zeros", joined(chart_prbs9_runs()[0]), "64 32 16 8 4 2 1 1 0")
    same("PRBS9 runs of length 1 .. 9, ones", joined(chart_prbs9_runs()[1]), "64 32 16 8 4 2 1 0 1")
    same("PRBS9 runs in all", sum(chart_prbs9_runs()[0]) + sum(chart_prbs9_runs()[1]), 256)


def check_gf16_registers() -> None:
    section("Registers over GF(16): Lambda(x) = 1 + a^12 x + a^13 x^2, errors at 3 and 10")
    lam1, lam2 = gf_pow(12), gf_pow(13)
    e = [0, gf_pow(12)]
    for j in range(2, 15):
        e.append(gf_mul(lam1, e[j - 1]) ^ gf_mul(lam2, e[j - 2]))
    same("E_0 .. E_4 from the register", joined(gf_name(x) for x in e[:5]), "0 a^12 a^9 a^7 a^3")
    same("E_5 .. E_9", joined(gf_name(x) for x in e[5:10]), "a^10 a^14 a^7 a^6 a^11")
    same("E_10 .. E_14", joined(gf_name(x) for x in e[10:15]), "a^5 a^11 a^13 a^13 a^14")
    direct = [gf_pow(3 * j) ^ gf_pow(10 * j) for j in range(15)]
    require("E_j = a^(3j) + a^(10j) for j = 0 .. 14", e == direct)
    first, second, sums = chien_bank()
    same("R1 at i = 0 .. 3", joined(word(x, 4) for x in first[:4]), "1111 1110 0111 1010")
    same("R2 at i = 0 .. 3", joined(word(x, 4) for x in second[:4]), "1101 1110 1010 1011")
    same("sums at i = 0 .. 4", joined(word(x, 4) for x in sums[:5]), "0011 0001 1100 0000 0010")
    same("sums at i = 5 .. 9", joined(word(x, 4) for x in sums[5:10]), "0010 1111 1110 1101 1110")
    same("sums at i = 10 .. 14", joined(word(x, 4) for x in sums[10:15]), "0000 1111 0011 1100 1101")
    same("positions where the sum is zero", joined(i for i in range(15) if sums[i] == 0), "3 10")
    same("a^12 times a^14", gf_name(gf_mul(gf_pow(12), gf_pow(14))), "a^11")
    same("a^3 + 1 as a power of a, the inverse of a", gf_name(gf_pow(3) ^ 1), "a^14")

    def wire(b: int, rows: tuple) -> int:
        """Each output bit, top first, is the XOR of the listed input bits."""
        out = 0
        for row in rows:
            out = out << 1 | (sum(b >> k & 1 for k in row) & 1)
        return out

    times_a14 = ((0,), (3,), (2,), (1, 0))
    times_a13 = ((1, 0), (0,), (3,), (2, 1, 0))
    require("times a^14 is the wiring b0, b3, b2, b1 + b0 on all 16 words",
            all(wire(b, times_a14) == gf_mul(b, gf_pow(14)) for b in range(16)))
    require("times a^13 is the wiring b1 + b0, b0, b3, b2 + b1 + b0 on all 16 words",
            all(wire(b, times_a13) == gf_mul(b, gf_pow(13)) for b in range(16)))


def check_scramblers() -> None:
    section("Scramblers")
    taps = [2, 3]
    data = [0] * 12
    sent = self_sync_scramble(data, taps, [1, 0, 1])
    same("S(x) = 1 + x^2 + x^3, seed 101, twelve zeros in", bits(sent), "110010111001")
    same("period of the scrambled zeros", period_of(sent), 7)
    got = self_sync_descramble(sent, taps, [0, 0, 0])
    same("descrambled from a wrong start 000", bits(got), "111000000000")
    same("first position from which every bit is right", next(t for t in range(12) if got[t:] == data[t:]), 3)
    hit = list(sent)
    hit[5] ^= 1
    got = self_sync_descramble(hit, taps, [1, 0, 1])
    same("one channel error at 5 damages positions", joined(t for t in range(12) if got[t] != data[t]), "5 7 8")
    long_data = fibonacci(OPEN_TAPS, OPEN_WINDOW, 200)
    seed = fibonacci(PRBS9_TAPS, [1] * 9, 43)
    sent = self_sync_scramble(long_data, [43], seed)
    got = self_sync_descramble(sent, [43], [0] * 43)
    require("x^43 + 1 from a wrong start: every bit from 43 on is right", got[43:] == long_data[43:])
    require("first 43 bits are wrong exactly where the seed holds a one",
            all((got[t] != long_data[t]) == (seed[42 - t] == 1) for t in range(43)))
    hit = list(sent)
    hit[100] ^= 1
    got = self_sync_descramble(hit, [43], seed)
    same("x^43 + 1, one channel error at 100 damages", joined(t for t in range(200) if got[t] != long_data[t]), "100 143")
    prbs = fibonacci(OPEN_TAPS, [1, 1, 1, 1], 8)
    same("additive: register 1 + x^3 + x^4 reset to 1111 gives", bits(prbs), "11110001")
    frame = [1] * 8
    sent = [a ^ b for a, b in zip(frame, prbs)]
    same("eight ones scrambled", bits(sent), "00001110")
    hit = list(sent)
    hit[2] ^= 1
    got = [a ^ b for a, b in zip(hit, prbs)]
    same("additive, one channel error at 2 damages", joined(t for t in range(8) if got[t] != frame[t]), "2")


def check_prbs() -> None:
    section("ITU-T O.150 patterns")
    patterns = (("PRBS9", 5, 9, "7 73"), ("PRBS11", 9, 11, "23 89"),
                ("PRBS15", 14, 15, "7 31 151"), ("PRBS20", 3, 20, "3 5 11 31 41"),
                ("PRBS23", 18, 23, "47 178481"), ("PRBS29", 27, 29, "233 1103 2089"),
                ("PRBS31", 28, 31, "2147483647"))
    periods = {"PRBS9": 511, "PRBS11": 2047, "PRBS15": 32767, "PRBS20": 1048575,
               "PRBS23": 8388607, "PRBS29": 536870911, "PRBS31": 2147483647}
    polys = {"PRBS9": "x^9 + x^4 + 1", "PRBS11": "x^11 + x^2 + 1", "PRBS15": "x^15 + x + 1",
             "PRBS20": "x^20 + x^17 + 1", "PRBS23": "x^23 + x^5 + 1", "PRBS29": "x^29 + x^2 + 1",
             "PRBS31": "x^31 + x^3 + 1"}
    for name, a, n, factors in patterns:
        p = (1 << n) | (1 << (n - a)) | 1
        same(f"{name} characteristic polynomial", poly_text(p), polys[name])
        same(f"{name} prime factors of 2^{n} - 1", joined(prime_factors((1 << n) - 1)), factors)
        require(f"{name}: x has order 2^{n} - 1, so the polynomial is primitive", x_has_full_order(p))
        same(f"{name} period", (1 << n) - 1, periods[name])
    for name, a, n in (("PRBS9", 5, 9), ("PRBS11", 9, 11), ("PRBS15", 14, 15)):
        s = prbs_sequence([a, n], n)
        runs = cyclic_runs(s)
        require(f"{name} simulated period is 2^{n} - 1", period_of(s + s[:n]) == (1 << n) - 1)
        same(f"{name} longest run of zeros, non-inverted", max(k for b, k in runs if b == 0), n - 1)
        same(f"{name} longest run of ones, non-inverted", max(k for b, k in runs if b == 1), n)
    s = prbs_sequence(PRBS9_TAPS, 9)
    same("PRBS9 from nine ones, s_0 .. s_19", bits(s[:20]), "11111111100000111101")
    received = list(s[:40])
    received[20] ^= 1
    check = [received[t] ^ received[t - 5] ^ received[t - 9] for t in range(9, 40)]
    same("checker r_t + r_(t-5) + r_(t-9), ones at t =", joined(t + 9 for t in range(31) if check[t]), "20 25 29")
    off = [s[t] ^ s[(t + 1) % 511] for t in range(511)]
    same("PRBS9 compared with itself one bit out of step, errors", sum(off), 256)
    p9 = (1 << 9) | (1 << 4) | 1
    reduce = lambda exps: " | ".join(poly_text(powmod(e, p9)) for e in exps)
    same("PRBS9: x^9 .. x^11 mod x^9 + x^4 + 1", reduce((9, 10, 11)), "x^4 + 1 | x^5 + x | x^6 + x^2")
    same("PRBS9: x^12 .. x^14", reduce((12, 13, 14)), "x^7 + x^3 | x^8 + x^4 | x^5 + x^4 + 1")
    same("PRBS9: x^16, x^32, x^64", reduce((16, 32, 64)), "x^7 + x^6 + x^2 | x^7 + x^5 + x^3 + 1 | x^6 + x^4 + x")
    same("PRBS9: x^128, x^256, x^512", reduce((128, 256, 512)), "x^8 + x^7 + x^3 + x^2 | x^7 + x^5 + x^2 + 1 | x")
    same("PRBS9: x^7 and x^73", reduce((7, 73)), "x^7 | x^8 + x^6 + x^4")
    same("PRBS9: x^511", reduce((511,)), "1")


def main() -> None:
    check_opening()
    check_galois()
    check_periods()
    check_multiply_divide()
    check_msequences()
    check_gf16_registers()
    check_scramblers()
    check_prbs()
    print("\nAll chapter 40 numbers reproduced.")


if __name__ == "__main__":
    main()
