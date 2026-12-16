"""Reference model for the GF(2^m) library of hdl/gf/, with its own cross-checks.

An element of GF(2^m) is an integer below 2^m whose bit i is the coefficient of
x^i, and a field polynomial p(x) is an integer whose bit k is the coefficient of
x^k, as in the SystemVerilog. The model computes every operation in at least
two unrelated ways and checks that they agree before anything is written:

  multiplication   shift-and-add over the bits of b, the carry-less product
                   reduced by long division, and, where p(x) is primitive or a
                   generator is found, logarithm and antilogarithm tables
  inversion        the extended Euclidean algorithm on polynomials, Fermat's
                   a^(2^m - 2), and the Itoh-Tsujii chain the hardware uses
  irreducibility   Rabin's test and trial division by every polynomial of
                   degree up to m/2

It then writes the hex files that tb/gf/gf_bench.sv reads with $readmemh.

From "Project: GF Arithmetic Library" in Error Correction Coding.
Usage: python3 tb/gf/gf_model.py [--write DIR]
Python 3.10 or later, standard library only.
"""

import argparse
import os
import sys

# The three fields the bench checks exhaustively: name -> (m, p(x), constant G).
FIELDS = {
    "gf16": (4, 0x13, 0x9),
    "gf32": (5, 0x25, 0x2),
    "aes": (8, 0x11B, 0x02),
    "raid6": (8, 0x11D, 0x02),
}

# The two wide fields the bench samples and the proof reaches: name -> (m, p(x)).
WIDE = {
    "wide16": (16, 0x1100B),
    "wide32": (32, 0x10000008D),
}


def degree(v: int) -> int:
    return v.bit_length() - 1


def xtime(v: int, m: int, p: int) -> int:
    """v times x modulo p(x): shift up, and add p(x) when degree m appears."""
    v <<= 1
    return v ^ p if v >> m & 1 else v


def mul(a: int, b: int, m: int, p: int) -> int:
    """Shift-and-add: the sum of x^j a mod p over the bits b_j that are 1."""
    c, col = 0, a
    for j in range(m):
        if b >> j & 1:
            c ^= col
        col = xtime(col, m, p)
    return c


def clmul(a: int, b: int) -> int:
    """The carry-less product of two polynomials over GF(2)."""
    d = 0
    while b:
        if b & 1:
            d ^= a
        a <<= 1
        b >>= 1
    return d


def polymod(d: int, p: int) -> int:
    """The remainder of d(x) divided by p(x), by long division."""
    dp = degree(p)
    while d and degree(d) >= dp:
        d ^= p << (degree(d) - dp)
    return d


def mul_school(a: int, b: int, p: int) -> int:
    return polymod(clmul(a, b), p)


def power(a: int, e: int, m: int, p: int) -> int:
    r = 1
    while e:
        if e & 1:
            r = mul(r, a, m, p)
        a = mul(a, a, m, p)
        e >>= 1
    return r


def inv_euclid(a: int, p: int) -> int:
    """Extended Euclid in GF(2)[x]: find u with u a = 1 mod p, and 0 for a = 0."""
    if a == 0:
        return 0
    r0, r1, u0, u1 = p, a, 0, 1
    while r1 != 1:
        shift = degree(r0) - degree(r1)
        if shift < 0:
            r0, r1, u0, u1 = r1, r0, u1, u0
            continue
        r0 ^= r1 << shift
        u0 ^= u1 << shift
        if degree(r0) < degree(r1):
            r0, r1, u0, u1 = r1, r0, u1, u0
    return polymod(u1, p)


def itoh_tsujii(a: int, m: int, p: int) -> tuple:
    """The inverter of hdl/gf/gf_inv.sv step by step.

    Returns (inverse, chain, multiplications, squarings), where chain lists the
    pairs (k, g_k) with g_k = a^(2^k - 1) in the order the hardware forms them.
    """
    n = m - 1
    nb = n.bit_length()
    g, k = a, 1
    chain, muls, sqrs = [(1, a)], 0, 0
    for i in range(nb - 2, -1, -1):
        t = g
        for _ in range(k):
            t = mul(t, t, m, p)
            sqrs += 1
        g = mul(t, g, m, p)
        muls += 1
        k *= 2
        chain.append((k, g))
        if n >> i & 1:
            g = mul(mul(g, g, m, p), a, m, p)
            sqrs += 1
            muls += 1
            k += 1
            chain.append((k, g))
    assert k == n
    return mul(g, g, m, p), chain, muls, sqrs + 1


def generator(m: int, p: int) -> int:
    """The smallest element whose powers reach every nonzero element."""
    q1 = (1 << m) - 1
    primes = [d for d in range(2, q1 + 1) if q1 % d == 0 and all(d % e for e in range(2, int(d ** 0.5) + 1))]
    for g in range(2, 1 << m):
        if all(power(g, q1 // r, m, p) != 1 for r in primes):
            return g
    raise ValueError("no generator: p(x) is not irreducible")


def log_tables(m: int, p: int) -> tuple:
    g = generator(m, p)
    q1 = (1 << m) - 1
    exp, log = [0] * (2 * q1), [0] * (1 << m)
    v = 1
    for i in range(q1):
        exp[i] = exp[i + q1] = v
        log[v] = i
        v = mul(v, g, m, p)
    return g, exp, log


def gcd_poly(u: int, v: int) -> int:
    while v:
        u, v = v, polymod(u, v)
    return u


def is_irreducible_rabin(p: int) -> bool:
    """Rabin: x^(2^m) = x mod p, and gcd(x^(2^(m/q)) - x, p) = 1 for each prime q dividing m."""
    m = degree(p)
    primes = [q for q in range(2, m + 1) if m % q == 0 and all(q % e for e in range(2, q))]

    def x_pow_2_pow(t: int) -> int:
        v = 0b10
        for _ in range(t):
            v = polymod(clmul(v, v), p)
        return v

    if x_pow_2_pow(m) != 0b10:
        return False
    return all(gcd_poly(p, x_pow_2_pow(m // q) ^ 0b10) == 1 for q in primes)


def is_irreducible_trial(p: int) -> bool:
    """Trial division by every polynomial of degree 1 to m/2."""
    m = degree(p)
    return all(polymod(p, d) != 0 for d in range(2, 1 << (m // 2 + 1)))


def check_field(name: str, m: int, p: int, g_const: int) -> dict:
    """Every pair and every element, two or three ways each. Returns the tables."""
    q = 1 << m
    if not (is_irreducible_rabin(p) and is_irreducible_trial(p)):
        raise SystemExit(f"{name}: {p:#x} is not irreducible")
    gen, exp, log = log_tables(m, p)
    prod = [0] * (q * q)
    for a in range(q):
        for b in range(q):
            c = mul(a, b, m, p)
            if c != mul_school(a, b, p):
                raise SystemExit(f"{name}: shift-and-add and schoolbook disagree at {a:#x}, {b:#x}")
            if a and b and c != exp[log[a] + log[b]]:
                raise SystemExit(f"{name}: log tables disagree at {a:#x}, {b:#x}")
            prod[a * q + b] = c
    inv = [0] * q
    for a in range(q):
        u = inv_euclid(a, p)
        f = power(a, q - 2, m, p)
        t = itoh_tsujii(a, m, p)[0]
        if not (u == f == t) or (a and prod[a * q + u] != 1):
            raise SystemExit(f"{name}: the three inverses of {a:#x} disagree")
        inv[a] = u
    sqr = [prod[a * q + a] for a in range(q)]
    cmul = [prod[g_const * q + b] for b in range(q)]
    return {"m": m, "p": p, "g": g_const, "gen": gen, "mul": prod, "sqr": sqr, "cmul": cmul, "inv": inv}


def check_known_values() -> None:
    """Values printed in the standards and in earlier chapters."""
    aes = (8, 0x11B)
    if mul(0x57, 0x83, *aes) != 0xC1:
        raise SystemExit("FIPS 197: {57} times {83} is {c1}")
    if mul(0x57, 0x13, *aes) != 0xFE:
        raise SystemExit("FIPS 197: {57} times {13} is {fe}")
    inv, chain, muls, sqrs = itoh_tsujii(0x53, *aes)
    if inv != 0xCA or [v for _, v in chain] != [0x53, 0xC3, 0x9E, 0x42, 0x8C] or (muls, sqrs) != (4, 7):
        raise SystemExit("the inverse of {53} is {ca} by the chain 53, c3, 9e, 42, 8c")
    if mul(0b1101, 0b1011, 4, 0x13) != 0b0110:
        raise SystemExit("in GF(16), 1101 times 1011 is 0110")


def write_hex(path: str, words: list, m: int) -> None:
    width = (m + 3) // 4
    with open(path, "w", encoding="ascii", newline="\n") as f:
        f.writelines(f"{w:0{width}x}\n" for w in words)


def write_vectors(out: str, name: str, t: dict) -> dict:
    os.makedirs(out, exist_ok=True)
    paths = {}
    for op in ("mul", "sqr", "cmul", "inv"):
        paths[op] = os.path.join(out, f"{name}_{op}.hex")
        write_hex(paths[op], t[op], t["m"])
    return paths


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--write", metavar="DIR", help="write the bench's hex files into DIR")
    args = parser.parse_args()
    check_known_values()
    print("known values: {57}{83} = {c1}, {57}{13} = {fe}, inv{53} = {ca}, 1101 x 1011 = 0110")
    for name, (m, p) in WIDE.items():
        ok = is_irreducible_rabin(p) and is_irreducible_trial(p)
        print(f"{name:<7} m={m:<2} p={p:#x}  irreducible by Rabin and by trial division: {ok}")
        if not ok:
            return 1
        for a in (1, 2, 0x1234, (1 << m) - 1):
            u = inv_euclid(a, p)
            if mul(a, u, m, p) != 1 or u != itoh_tsujii(a, m, p)[0] or u != power(a, (1 << m) - 2, m, p):
                print(f"{name}: inverses disagree at {a:#x}")
                return 1
    for name, (m, p, g) in FIELDS.items():
        t = check_field(name, m, p, g)
        print(f"{name:<7} m={m:<2} p={p:#x}  {len(t['mul'])} products and {len(t['inv'])} inverses agree "
              f"two or three ways; generator {t['gen']:#x}")
        if args.write:
            write_vectors(args.write, name, t)
    return 0


if __name__ == "__main__":
    sys.exit(main())
