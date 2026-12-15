"""Recompute every number in chapter 42 of Error Correction Coding, Bases, Composite Fields and
Inversion.

    python3 python/ch42_bases_composite_fields_and_inversion.py

The chapter writes one element of GF(16) in three bases, multiplies in the normal basis by the
Massey-Omura rule and in the dual basis by Berlekamp's rule, inverts by Fermat's theorem, by the
Itoh-Tsujii addition chain and by the binary extended Euclidean algorithm, builds GF(256) as a
quadratic extension of GF(16), and runs the AES S-box through that tower. Every number the chapter
states is recomputed here from the definitions and printed beside the value the chapter gives, and
the script stops with a non-zero exit status at the first disagreement. A field element is held as
an integer whose bit k is the coefficient of x^k: GF(16) is reduced by x^4 + x + 1 and the AES field
by x^8 + x^4 + x^3 + x + 1, as in FIPS 197. An element of the tower GF((2^4)^2) is a byte whose high
nibble is the coefficient of Y and whose low nibble is the constant term. Every exhaustive check
runs over all elements or all pairs of elements, so nothing here is sampled. Gate counts are of
two-input AND and XOR gates, and the GF(16) and GF(256) multiplier counts are the Mastrovito counts
of chapter 41.

Python 3.10 or later, standard library only.
"""

import sys

P4 = 0b10011          # x^4 + x + 1
P8_AES = 0x11B        # x^8 + x^4 + x^3 + x + 1
LAMBDA = 0b1001       # alpha^14, the constant in the tower polynomial Y^2 + Y + lambda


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


# Polynomials over GF(2) as integers: bit k is the coefficient of x^k ---------------------------------

def deg(p: int) -> int:
    return p.bit_length() - 1


def clmul(a: int, b: int) -> int:
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def polymod(a: int, p: int) -> int:
    d = deg(p)
    while a and deg(a) >= d:
        a ^= p << (deg(a) - d)
    return a


def polydivmod(a: int, b: int) -> tuple:
    q = 0
    while a and deg(a) >= deg(b):
        s = deg(a) - deg(b)
        q ^= 1 << s
        a ^= b << s
    return q, a


def mulmod(a: int, b: int, p: int) -> int:
    return polymod(clmul(a, b), p)


def weight(v: int) -> int:
    return bin(v).count("1")


def mastrovito(p: int) -> tuple:
    """AND and XOR gates of the Mastrovito multiplier for the field polynomial p, chapter 41: m^2 AND gates
    and (m - 1)(m + w - 2) XOR gates, where m is the degree of p and w its number of terms."""
    m, w = deg(p), weight(p)
    return m * m, (m - 1) * (m + w - 2)


MUL16 = mastrovito(P4)        # the GF(16) multiplier for x^4 + x + 1
MUL256 = mastrovito(P8_AES)   # the GF(256) multiplier for 0x11B


def word(v: int, m: int) -> str:
    return format(v, f"0{m}b")


def hx(v: int) -> str:
    return f"0x{v:02X}"


def vec(bits: list) -> str:
    return "(" + ", ".join(str(b) for b in bits) + ")"


def poly_text(v: int) -> str:
    if v == 0:
        return "0"
    terms = []
    for k in range(deg(v), -1, -1):
        if v >> k & 1:
            terms.append("1" if k == 0 else "x" if k == 1 else f"x^{k}")
    return " + ".join(terms)


def power(k: int, p: int) -> int:
    """alpha^k, where alpha is the class of x."""
    out = 1
    for _ in range(k):
        out = mulmod(out, 2, p)
    return out


def log_of(v: int, p: int) -> int:
    for k in range((1 << deg(p)) - 1):
        if power(k, p) == v:
            return k
    raise ValueError(v)


def name(v: int, p: int) -> str:
    return f"alpha^{log_of(v, p)}"


def inverse(a: int, p: int) -> int:
    """The inverse by search, with 0 sent to 0 as FIPS 197 does."""
    for b in range(1, 1 << deg(p)):
        if mulmod(a, b, p) == 1:
            return b
    return 0


# Linear maps over GF(2): row i is a mask over the input bits, giving output bit i ---------------------

def rows_from_cols(cols: list, m: int) -> list:
    return [sum((cols[j] >> i & 1) << j for j in range(m)) for i in range(m)]


def apply(rows: list, v: int) -> int:
    return sum((weight(r & v) & 1) << i for i, r in enumerate(rows))


def compose(first: list, second: list, m: int) -> list:
    """The rows of the map that applies second, then first."""
    return rows_from_cols([apply(first, apply(second, 1 << j)) for j in range(m)], m)


def invert_rows(rows: list, m: int) -> list:
    cols = []
    for k in range(m):
        cols.append(next(v for v in range(1 << m) if apply(rows, v) == 1 << k))
    return rows_from_cols(cols, m)


def ones(rows: list) -> int:
    return sum(weight(r) for r in rows)


def row_words(rows: list, m: int) -> str:
    return " ".join(word(r, m) for r in rows)


def square_rows(p: int) -> list:
    m = deg(p)
    return rows_from_cols([polymod(1 << (2 * j), p) for j in range(m)], m)


def constant_rows(beta: int, p: int) -> list:
    m = deg(p)
    return rows_from_cols([mulmod(beta, 1 << j, p) for j in range(m)], m)


def naive_cost(rows: list) -> int:
    return sum(max(weight(r) - 1, 0) for r in rows)


def minimum_cost(rows: list, m: int) -> int:
    """Fewest two-input XOR gates that produce every row, by breadth-first search over the sets of
    linear forms computed so far."""
    goal = 0
    for r in rows:
        if r:
            goal |= 1 << r
    state = sum(1 << (1 << k) for k in range(m))
    level, seen, steps = [state], {state}, 0
    while True:
        for s in level:
            if s & goal == goal:
                return steps
        nxt = []
        for s in level:
            have = [f for f in range(1, 1 << m) if s >> f & 1]
            for f in range(1, 1 << m):
                if s >> f & 1:
                    continue
                if any(s >> (f ^ g) & 1 for g in have):
                    t = s | 1 << f
                    if t not in seen:
                        seen.add(t)
                        nxt.append(t)
        level, steps = nxt, steps + 1


def greedy_cost(rows: list, m: int) -> int:
    """Repeatedly compute the pair of signals that appears together in the most rows, and replace
    the pair by its sum in those rows. Ties go to the pair whose first and then second signal was
    made earliest. The rows left at the end are summed without further sharing."""
    sets = [[k for k in range(m) if r >> k & 1] for r in rows]
    signals, made = m, 0
    while True:
        best, pair = 1, None
        for s in range(signals):
            for t in range(s + 1, signals):
                n = sum(1 for row in sets if s in row and t in row)
                if n > best:
                    best, pair = n, (s, t)
        if pair is None:
            break
        s, t = pair
        for row in sets:
            if s in row and t in row:
                row.remove(s)
                row.remove(t)
                row.append(signals)
        signals += 1
        made += 1
    return made + sum(max(len(row) - 1, 0) for row in sets)


# Bases ------------------------------------------------------------------------------------------------

def combo(bits: list, basis: list) -> int:
    out = 0
    for b, e in zip(bits, basis):
        if b:
            out ^= e
    return out


def coords(z: int, basis: list) -> list:
    m = len(basis)
    for v in range(1 << m):
        bits = [v >> i & 1 for i in range(m)]
        if combo(bits, basis) == z:
            return bits
    raise ValueError(z)


def bits_value(bits: list) -> int:
    return sum(b << i for i, b in enumerate(bits))


def is_basis(basis: list) -> bool:
    m = len(basis)
    return len({combo([v >> i & 1 for i in range(m)], basis) for v in range(1 << m)}) == 1 << m


def conjugates(beta: int, p: int) -> list:
    out = [beta]
    for _ in range(deg(p) - 1):
        out.append(mulmod(out[-1], out[-1], p))
    return out


def normal_matrix(basis: list, p: int) -> list:
    """Entry (i, j) is the coefficient of the first basis element in basis[i] * basis[j]."""
    m = len(basis)
    return [[coords(mulmod(basis[i], basis[j], p), basis)[0] for j in range(m)] for i in range(m)]


def matrix_ones(matrix: list) -> int:
    return sum(sum(row) for row in matrix)


def matrix_text(matrix: list) -> str:
    return " ".join("".join(str(x) for x in row) for row in matrix)


def f_form(a: list, b: list, matrix: list) -> int:
    s = 0
    for i in range(len(a)):
        for j in range(len(b)):
            s ^= a[i] & b[j] & matrix[i][j]
    return s


def rotate(a: list, k: int) -> list:
    m = len(a)
    return [a[(i + k) % m] for i in range(m)]


def massey_omura(a: list, b: list, matrix: list) -> list:
    return [f_form(rotate(a, k), rotate(b, k), matrix) for k in range(len(a))]


def shared_parallel_cost(matrix: list) -> tuple:
    """AND and XOR gates of m copies of the factored form, each inner sum of b's built once."""
    m = len(matrix)
    inner, ands, outer = set(), 0, 0
    for k in range(m):
        rows = 0
        for i in range(m):
            s = frozenset((j + k) % m for j in range(m) if matrix[i][j])
            if s:
                rows += 1
                if len(s) > 1:
                    inner.add(s)
        ands += rows
        outer += rows - 1
    return ands, outer + sum(len(s) - 1 for s in inner)


def trace(z: int, p: int) -> int:
    t, s = 0, z
    for _ in range(deg(p)):
        t ^= s
        s = mulmod(s, s, p)
    return t


def dual_basis(basis: list, p: int) -> list:
    m = len(basis)
    out = []
    for j in range(m):
        for z in range(1, 1 << m):
            if all(trace(mulmod(basis[i], z, p), p) == (1 if i == j else 0) for i in range(m)):
                out.append(z)
                break
    return out


def dual_coords(z: int, p: int) -> list:
    return [trace(mulmod(z, power(j, p), p), p) for j in range(deg(p))]


def berlekamp(a: int, b: int, p: int) -> tuple:
    """The trace sequence of a, extended by the recurrence that p gives, and the dual-basis
    coordinates of a * b computed from it and the polynomial-basis bits of b."""
    m = deg(p)
    seq = dual_coords(a, p)
    taps = [t for t in range(m) if p >> t & 1]
    while len(seq) < 2 * m - 1:
        k = len(seq) - m
        seq.append(sum(seq[k + t] for t in taps) % 2)
    bb = [b >> i & 1 for i in range(m)]
    return seq, [sum(bb[i] & seq[i + j] for i in range(m)) % 2 for j in range(m)]


# Inversion --------------------------------------------------------------------------------------------

def fermat(a: int, p: int) -> tuple:
    squares, s = [], a
    for _ in range(deg(p) - 1):
        s = mulmod(s, s, p)
        squares.append(s)
    prod = squares[0]
    for s in squares[1:]:
        prod = mulmod(prod, s, p)
    return squares, prod


def it_plan(m: int) -> tuple:
    """The indices k of gamma_k = a^(2^k - 1) in the order computed, reading the bits of m - 1 from
    the top, with the multiplications and squarings spent, the final squaring included."""
    bits = bin(m - 1)[2:]
    chain, k, mults, sqs = [1], 1, 0, 0
    for bit in bits[1:]:
        sqs += k
        mults += 1
        k *= 2
        chain.append(k)
        if bit == "1":
            sqs += 1
            mults += 1
            k += 1
            chain.append(k)
    return chain, mults, sqs + 1


def it_formula(m: int) -> int:
    n = m - 1
    return (n.bit_length() - 1) + weight(n) - 1


def it_exponent(m: int) -> int:
    """The exponent of a that the plan produces, followed as an integer."""
    bits = bin(m - 1)[2:]
    k, e = 1, 1
    for bit in bits[1:]:
        e = e * (1 << k) + e
        k *= 2
        if bit == "1":
            e = 2 * e + 1
            k += 1
    return 2 * e


def itoh_tsujii(a: int, p: int) -> tuple:
    bits = bin(deg(p) - 1)[2:]
    gamma, k, cur = {1: a}, 1, a
    for bit in bits[1:]:
        t = cur
        for _ in range(k):
            t = mulmod(t, t, p)
        cur = mulmod(t, cur, p)
        k *= 2
        gamma[k] = cur
        if bit == "1":
            cur = mulmod(mulmod(cur, cur, p), a, p)
            k += 1
            gamma[k] = cur
    return gamma, mulmod(cur, cur, p)


def euclid_inverse(a: int, p: int) -> tuple:
    r0, r1, t0, t1 = p, a, 0, 1
    steps = []
    while r1 != 1:
        q, r = polydivmod(r0, r1)
        t = t0 ^ clmul(q, t1)
        steps.append((q, r, t))
        r0, r1, t0, t1 = r1, r, t1, t
    return steps, polymod(t1, p)


def binary_euclid(a: int, p: int) -> tuple:
    """Each clock either halves u or v, or adds the lower-degree one into the other and halves the
    sum. g1 * a = u and g2 * a = v modulo p throughout. Returns the inverse, the clock count and the
    register contents after each clock."""
    def half(g: int) -> int:
        return (g ^ p) >> 1 if g & 1 else g >> 1
    u, v, g1, g2 = a, p, 1, 0
    rows = []
    while u != 1 and v != 1:
        if u & 1 == 0:
            u, g1, kind = u >> 1, half(g1), "halve u"
        elif v & 1 == 0:
            v, g2, kind = v >> 1, half(g2), "halve v"
        elif deg(u) > deg(v):
            u, g1, kind = (u ^ v) >> 1, half(g1 ^ g2), "u + v, halve"
        else:
            v, g2, kind = (v ^ u) >> 1, half(g2 ^ g1), "v + u, halve"
        rows.append((kind, u, v, g1, g2))
    return (g1 if u == 1 else g2), len(rows), rows


def euclid_histogram(p: int) -> dict:
    hist = {}
    for a in range(1, 1 << deg(p)):
        c = binary_euclid(a, p)[1]
        hist[c] = hist.get(c, 0) + 1
    return hist


# The tower GF((2^4)^2) and the AES S-box ------------------------------------------------------------

def tower_schoolbook(a: int, b: int) -> int:
    ah, al, bh, bl = a >> 4, a & 15, b >> 4, b & 15
    hh = mulmod(ah, bh, P4)
    high = hh ^ mulmod(ah, bl, P4) ^ mulmod(al, bh, P4)
    return (high << 4) | (mulmod(al, bl, P4) ^ mulmod(LAMBDA, hh, P4))


def tower_mul(a: int, b: int) -> int:
    ah, al, bh, bl = a >> 4, a & 15, b >> 4, b & 15
    hh, ll = mulmod(ah, bh, P4), mulmod(al, bl, P4)
    mid = mulmod(ah ^ al, bh ^ bl, P4)
    return ((mid ^ ll) << 4) | (ll ^ mulmod(LAMBDA, hh, P4))


def tower_power(a: int, k: int) -> int:
    out = 1
    for _ in range(k):
        out = tower_mul(out, a)
    return out


def tower_norm(a: int) -> int:
    ah, al = a >> 4, a & 15
    return mulmod(LAMBDA, mulmod(ah, ah, P4), P4) ^ mulmod(ah, al, P4) ^ mulmod(al, al, P4)


def tower_inverse(a: int) -> int:
    ah, al = a >> 4, a & 15
    di = itoh_tsujii(tower_norm(a), P4)[1]
    return (mulmod(ah, di, P4) << 4) | mulmod(ah ^ al, di, P4)


def aes_poly_at(r: int) -> int:
    s = 0
    for k in range(9):
        if P8_AES >> k & 1:
            s ^= tower_power(r, k)
    return s


AFFINE = [sum(1 << ((i + d) % 8) for d in (0, 4, 5, 6, 7)) for i in range(8)]


def sbox_direct(x: int) -> int:
    return apply(AFFINE, inverse(x, P8_AES)) ^ 0x63


def tower_tables() -> dict:
    roots = [r for r in range(256) if aes_poly_at(r) == 0]
    best = None
    for rho in roots:
        phi = rows_from_cols([tower_power(rho, i) for i in range(8)], 8)
        merged = compose(AFFINE, invert_rows(phi, 8), 8)
        total = ones(phi) + ones(merged)
        if best is None or total < best[0]:
            best = (total, rho, phi, merged)
    total, rho, phi, merged = best
    return {"roots": roots, "rho": rho, "phi": phi, "phi_inv": invert_rows(phi, 8), "merged": merged,
            "total": total}


def sbox_tower(x: int, t: dict) -> int:
    return apply(t["merged"], tower_inverse(apply(t["phi"], x))) ^ 0x63


# Numbers shared with ch42_charts.py --------------------------------------------------------------------

NORMAL_BETA = power(3, P4)
NORMAL_BASIS = conjugates(NORMAL_BETA, P4)
POLY_BASIS = [power(k, P4) for k in range(4)]


def chart_cost_rows() -> list:
    return [(m, m - 2, it_plan(m)[1]) for m in (4, 8, 16, 32, 64, 128)]


# Checks -------------------------------------------------------------------------------------------------

def check_opening() -> None:
    section("The opening example: alpha^13 in three bases")
    a = power(13, P4)
    same("alpha^13 in the polynomial basis (a3 a2 a1 a0)", word(a, 4), "1101")
    same("alpha^13 in the normal basis (a0, a1, a2, a3)", vec(coords(a, NORMAL_BASIS)), "(1, 0, 1, 1)")
    same("alpha^13 in the dual basis (z0, z1, z2, z3)", vec(dual_coords(a, P4)), "(1, 1, 0, 0)")
    s = mulmod(a, a, P4)
    same("(alpha^13)^2", name(s, P4), "alpha^11")
    same("alpha^11 in the polynomial basis", word(s, 4), "1110")
    same("alpha^11 in the normal basis", vec(coords(s, NORMAL_BASIS)), "(1, 1, 0, 1)")
    same("inverse of alpha^13", name(inverse(a, P4), P4), "alpha^2")


def check_normal_basis() -> None:
    section("Normal bases of GF(16)")
    normal = [k for k in range(15) if is_basis(conjugates(power(k, P4), P4))]
    same("exponents k with alpha^k normal", " ".join(str(k) for k in normal), "3 6 7 9 11 12 13 14")
    same("number of normal elements", len(normal), 8)
    same("conjugates of alpha^3", " ".join(name(c, P4) for c in NORMAL_BASIS), "alpha^3 alpha^6 alpha^12 alpha^9")
    same("their words", " ".join(word(c, 4) for c in NORMAL_BASIS), "1000 1100 1111 1010")
    same("conjugates of alpha^5", " ".join(name(c, P4) for c in conjugates(power(5, P4), P4)),
         "alpha^5 alpha^10 alpha^5 alpha^10")
    same("conjugates of 1", " ".join(word(c, 4) for c in conjugates(1, P4)), "0001 0001 0001 0001")
    s = 0
    for c in NORMAL_BASIS:
        s ^= c
    same("sum of the normal basis", word(s, 4), "0001")
    s1 = 0
    for c in conjugates(power(1, P4), P4):
        s1 ^= c
    same("sum of the conjugates of alpha", word(s1, 4), "0000")
    same("conjugates of alpha^7", " ".join(name(c, P4) for c in conjugates(power(7, P4), P4)),
         "alpha^7 alpha^14 alpha^13 alpha^11")
    same("trace of alpha^3", trace(NORMAL_BETA, P4), 1)
    same("(alpha^3)^5", word(power(15, P4), 4), "0001")
    require("squaring rotates normal coordinates for all 16 elements",
            all(coords(mulmod(z, z, P4), NORMAL_BASIS) == rotate(coords(z, NORMAL_BASIS), -1) for z in range(16)))
    table = [(name(power(k, P4), P4), vec(coords(power(k, P4), NORMAL_BASIS))) for k in range(15)]
    same("normal coordinates of alpha^0 .. alpha^14", " ".join(t[1].replace(", ", "") for t in table),
         "(1111) (1001) (1100) (1000) (0110) (0101) (0100) (1110) (0011) (0001) (1010) (1101) (0010) (1011) (0111)")
    same("words of alpha^0 .. alpha^14", " ".join(word(power(k, P4), 4) for k in range(15)),
         "0001 0010 0100 1000 0011 0110 1100 1011 0101 1010 0111 1110 1111 1101 1001")
    for k in (0, 1, 2, 3, 5, 7, 13, 14):
        same(f"normal coordinates of alpha^{k}", vec(coords(power(k, P4), NORMAL_BASIS)),
             {0: "(1, 1, 1, 1)", 1: "(1, 0, 0, 1)", 2: "(1, 1, 0, 0)", 3: "(1, 0, 0, 0)",
              5: "(0, 1, 0, 1)", 7: "(1, 1, 1, 0)", 13: "(1, 0, 1, 1)", 14: "(0, 1, 1, 1)"}[k])
    same("rotation of alpha^5 = (0, 1, 0, 1) gives", name(combo(rotate([0, 1, 0, 1], -1), NORMAL_BASIS), P4), "alpha^10")

    section("Changing basis between polynomial and normal coordinates")
    n2p = rows_from_cols(NORMAL_BASIS, 4)
    p2n = rows_from_cols([bits_value(coords(1 << j, NORMAL_BASIS)) for j in range(4)], 4)
    same("normal to polynomial rows p0 .. p3 (masks a3 a2 a1 a0)", row_words(n2p, 4), "0100 1100 0110 1111")
    same("normal to polynomial, XOR gates row by row", naive_cost(n2p), 5)
    same("normal to polynomial, fewest XOR gates", minimum_cost(n2p, 4), 4)
    same("polynomial to normal rows a0 .. a3 (masks p3 p2 p1 p0)", row_words(p2n, 4), "1111 0101 0001 0011")
    same("polynomial to normal, XOR gates row by row", naive_cost(p2n), 5)
    same("polynomial to normal, fewest XOR gates", minimum_cost(p2n, 4), 4)
    require("the two maps are inverses", compose(n2p, p2n, 4) == [1, 2, 4, 8])
    same("normal (1, 0, 1, 1) through the map", word(apply(n2p, bits_value([1, 0, 1, 1])), 4), "1101")


def check_massey_omura() -> None:
    section("The multiplication matrix and the Massey-Omura rule")
    m0 = normal_matrix(NORMAL_BASIS, P4)
    nb = NORMAL_BASIS
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    same("products beta^(2^i) beta^(2^j), (i, j) = 01 02 03 12 13 23",
         " ".join(name(mulmod(nb[i], nb[j], P4), P4) for i, j in pairs),
         "alpha^9 alpha^0 alpha^12 alpha^3 alpha^0 alpha^6")
    same("M0, rows i = 0 .. 3", matrix_text(m0), "0010 0011 1100 0101")
    t_rows = [coords(mulmod(nb[0], nb[i], P4), nb) for i in range(4)]
    same("rows of T, beta beta^(2^i) in normal coordinates", " ".join("".join(str(v) for v in r) for r in t_rows),
         "0100 0001 1111 0010")
    same("column sums of T", " ".join(str(sum(r[j] for r in t_rows) % 2) for j in range(4)), "1 0 0 0")
    same("ones in T", sum(map(sum, t_rows)), 7)
    same("ones in M0, the complexity C_N", matrix_ones(m0), 7)
    same("2m - 1 for m = 4", 2 * 4 - 1, 7)
    require("M0 is symmetric", all(m0[i][j] == m0[j][i] for i in range(4) for j in range(4)))
    same("alpha^3 is a fifth root of unity: (alpha^3)^5", power(15, P4), 1)
    same("exponents 2^i mod 5 for i = 0 .. 3", " ".join(str(pow(2, i, 5)) for i in range(4)), "1 2 4 3")
    same("beta + beta^2 + beta^3 + beta^4 for beta = alpha^3",
         word(power(3, P4) ^ power(6, P4) ^ power(9, P4) ^ power(12, P4), 4), "0001")
    other = normal_matrix(conjugates(power(7, P4), P4), P4)
    same("C_N of the normal basis from alpha^7", matrix_ones(other), 9)
    same("C_N for the bases from alpha^3, 6, 7, 9, 11, 12, 13, 14",
         " ".join(str(matrix_ones(normal_matrix(conjugates(power(k, P4), P4), P4)))
                  for k in (3, 6, 7, 9, 11, 12, 13, 14)), "7 7 9 7 9 7 9 9")

    a, b = coords(power(13, P4), NORMAL_BASIS), coords(power(7, P4), NORMAL_BASIS)
    stated = [("(1, 0, 1, 1)", "(1, 1, 1, 0)", 0), ("(0, 1, 1, 1)", "(1, 1, 0, 1)", 1),
              ("(1, 1, 1, 0)", "(1, 0, 1, 1)", 0), ("(1, 1, 0, 1)", "(0, 1, 1, 1)", 1)]
    for k, (ra, rb, c) in enumerate(stated):
        same(f"clock {k}: rotated a", vec(rotate(a, k)), ra)
        same(f"clock {k}: rotated b", vec(rotate(b, k)), rb)
        same(f"clock {k}: c{k}", f_form(rotate(a, k), rotate(b, k), m0), c)
    c = massey_omura(a, b, m0)
    same("alpha^13 * alpha^7 in normal coordinates", vec(c), "(0, 1, 0, 1)")
    same("which is", name(combo(c, NORMAL_BASIS), P4), "alpha^5")
    require("Massey-Omura agrees with field multiplication for all 256 pairs",
            all(combo(massey_omura(coords(x, NORMAL_BASIS), coords(y, NORMAL_BASIS), m0), NORMAL_BASIS)
                == mulmod(x, y, P4) for x in range(16) for y in range(16)))
    same("bit-serial f, direct: AND gates", matrix_ones(m0), 7)
    same("bit-serial f, direct: XOR gates", matrix_ones(m0) - 1, 6)
    rows_nonzero = sum(1 for row in m0 if any(row))
    inner = sum(max(sum(row) - 1, 0) for row in m0)
    same("bit-serial f, factored: AND gates", rows_nonzero, 4)
    same("bit-serial f, factored: XOR gates", inner + rows_nonzero - 1, 6)
    same("parallel, m direct copies: AND gates", 4 * matrix_ones(m0), 28)
    same("parallel, m direct copies: XOR gates", 4 * (matrix_ones(m0) - 1), 24)
    same("parallel, factored and shared: AND gates", shared_parallel_cost(m0)[0], 16)
    same("parallel, factored and shared: XOR gates", shared_parallel_cost(m0)[1], 18)
    same("GF(16) Mastrovito multiplier, chapter 41", f"{MUL16[0]} AND {MUL16[1]} XOR", "16 AND 15 XOR")

    section("Worked example: alpha^2 * alpha^14 by Massey-Omura")
    a, b = coords(power(2, P4), NORMAL_BASIS), coords(power(14, P4), NORMAL_BASIS)
    same("alpha^2 normal", vec(a), "(1, 1, 0, 0)")
    same("alpha^14 normal", vec(b), "(0, 1, 1, 1)")
    for k, cs in enumerate((1, 0, 0, 1)):
        same(f"c{k}", f_form(rotate(a, k), rotate(b, k), m0), cs)
    same("product", name(combo(massey_omura(a, b, m0), NORMAL_BASIS), P4), "alpha^1")


def check_dual() -> None:
    section("The trace and the dual of the polynomial basis")
    same("Tr(1), Tr(alpha), Tr(alpha^2), Tr(alpha^3)", vec([trace(z, P4) for z in POLY_BASIS]), "(0, 0, 0, 1)")
    require("Tr(z) equals bit 3 of z for all 16 elements", all(trace(z, P4) == z >> 3 & 1 for z in range(16)))
    same("Tr(alpha^7)", trace(power(7, P4), P4), 1)
    same("Tr(alpha^0) .. Tr(alpha^14)", " ".join(str(trace(power(k, P4), P4)) for k in range(15)),
         "0 0 0 1 0 0 1 1 0 1 0 1 1 1 1")
    same("dual coordinates of alpha^0 .. alpha^14",
         " ".join("(" + "".join(str(v) for v in dual_coords(power(k, P4), P4)) + ")" for k in range(15)),
         "(0001) (0010) (0100) (1001) (0011) (0110) (1101) (1010) (0101) (1011) (0111) (1111) (1110) (1100) (1000)")
    same("elements of trace 1", sum(trace(z, P4) for z in range(16)), 8)
    dual = dual_basis(POLY_BASIS, P4)
    same("dual basis of 1, alpha, alpha^2, alpha^3", " ".join(name(z, P4) for z in dual), "alpha^14 alpha^2 alpha^1 alpha^0")
    same("dual basis words", " ".join(word(z, 4) for z in dual), "1001 0100 0010 0001")
    for k, st in ((13, "(1, 1, 0, 0)"), (7, "(1, 0, 1, 0)"), (5, "(0, 1, 1, 0)"), (2, "(0, 1, 0, 0)"),
                  (14, "(1, 0, 0, 0)"), (1, "(0, 0, 1, 0)"), (9, "(1, 0, 1, 1)")):
        same(f"dual coordinates of alpha^{k}", vec(dual_coords(power(k, P4), P4)), st)
    require("dual coordinates rebuild every element through the dual basis",
            all(combo(dual_coords(z, P4), dual) == z for z in range(16)))
    d2p = rows_from_cols(dual, 4)
    p2d = invert_rows(d2p, 4)
    same("dual to polynomial rows p0 .. p3 (masks z3 z2 z1 z0)", row_words(d2p, 4), "1001 0100 0010 0001")
    same("dual to polynomial XOR gates", naive_cost(d2p), 1)
    same("polynomial to dual rows z0 .. z3 (masks p3 p2 p1 p0)", row_words(p2d, 4), "1000 0100 0010 1001")
    same("polynomial to dual XOR gates", naive_cost(p2d), 1)

    section("Berlekamp's dual-basis multiplier")
    seq, c = berlekamp(power(13, P4), power(7, P4), P4)
    same("trace sequence a0 .. a6 of alpha^13", vec(seq), "(1, 1, 0, 0, 0, 1, 0)")
    same("b0 .. b3 of alpha^7", vec([power(7, P4) >> i & 1 for i in range(4)]), "(1, 1, 0, 1)")
    same("c0 .. c3 in dual coordinates", vec(c), "(0, 1, 1, 0)")
    same("which is", name(combo(c, dual), P4), "alpha^5")
    require("Berlekamp agrees with field multiplication for all 256 pairs",
            all(combo(berlekamp(x, y, P4)[1], dual) == mulmod(x, y, P4) for x in range(16) for y in range(16)))
    same("feedback XOR gates, x^4 + x + 1", weight(P4) - 2, 1)
    same("bit-serial AND gates", deg(P4), 4)
    same("bit-serial XOR gates", (deg(P4) - 1) + (weight(P4) - 2), 4)
    seq, c = berlekamp(power(2, P4), power(14, P4), P4)
    same("worked example: trace sequence of alpha^2", vec(seq), "(0, 1, 0, 0, 1, 1, 0)")
    same("worked example: b0 .. b3 of alpha^14", vec([power(14, P4) >> i & 1 for i in range(4)]), "(1, 0, 0, 1)")
    same("worked example: c in dual coordinates", vec(c), "(0, 0, 1, 0)")
    same("worked example: product", name(combo(c, dual), P4), "alpha^1")


def check_fermat() -> None:
    section("Inversion by Fermat's theorem")
    squares, prod = fermat(power(13, P4), P4)
    same("squares of alpha^13", " ".join(name(s, P4) for s in squares), "alpha^11 alpha^7 alpha^14")
    same("their product", name(prod, P4), "alpha^2")
    squares7, prod7 = fermat(power(7, P4), P4)
    same("squares of alpha^7", " ".join(name(v, P4) for v in squares7), "alpha^14 alpha^13 alpha^11")
    same("product of the squares of alpha^7", name(prod7, P4), "alpha^8")
    same("2^4 - 2", 2 ** 4 - 2, 14)
    same("13 * 14 mod 15", 13 * 14 % 15, 2)
    for m, sq, mu in ((4, 3, 2), (8, 7, 6)):
        same(f"m = {m}: squarings", m - 1, sq)
        same(f"m = {m}: multiplications", m - 2, mu)
    require("Fermat inverts every nonzero element of the AES field",
            all(mulmod(fermat(x, P8_AES)[1], x, P8_AES) == 1 for x in range(1, 256)))


def check_itoh_tsujii() -> None:
    section("The Itoh-Tsujii addition chain")
    stated = {4: (2, 2), 8: (4, 6), 12: (5, 10), 16: (6, 14), 17: (4, 15), 32: (8, 30), 64: (10, 62),
              128: (12, 126)}
    for m, (it, fe) in stated.items():
        chain, mults, sqs = it_plan(m)
        same(f"m = {m}: Itoh-Tsujii multiplications", mults, it)
        same(f"m = {m}: formula floor(log2(m-1)) + wt(m-1) - 1", it_formula(m), it)
        same(f"m = {m}: squarings", sqs, m - 1)
        same(f"m = {m}: Fermat multiplications", m - 2, fe)
        require(f"m = {m}: the chain reaches the exponent 2^m - 2", it_exponent(m) == 2 ** m - 2)
    same("chain for m = 8", " ".join(str(k) for k in it_plan(8)[0]), "1 2 3 6 7")
    same("chain for m = 12", " ".join(str(k) for k in it_plan(12)[0]), "1 2 4 5 10 11")
    same("chain for m = 16", " ".join(str(k) for k in it_plan(16)[0]), "1 2 3 6 7 14 15")
    same("m - 1 = 7 in binary", bin(7)[2:], "111")
    same("m - 1 = 11 in binary", bin(11)[2:], "1011")
    gamma, inv = itoh_tsujii(power(13, P4), P4)
    same("GF(16): gamma_1, gamma_2, gamma_3 for alpha^13", " ".join(name(gamma[k], P4) for k in (1, 2, 3)),
         "alpha^13 alpha^9 alpha^1")
    same("GF(16): inverse", name(inv, P4), "alpha^2")
    gamma, inv = itoh_tsujii(0x53, P8_AES)
    same("AES field: gamma_1, gamma_2, gamma_3, gamma_6, gamma_7 for 0x53",
         " ".join(hx(gamma[k]) for k in (1, 2, 3, 6, 7)), "0x53 0xC3 0x9E 0x42 0x8C")
    same("AES field: inverse of 0x53", hx(inv), "0xCA")
    same("0x53 * 0xCA", hx(mulmod(0x53, 0xCA, P8_AES)), "0x01")
    require("Itoh-Tsujii inverts every nonzero element of GF(16)",
            all(mulmod(itoh_tsujii(x, P4)[1], x, P4) == 1 for x in range(1, 16)))
    require("Itoh-Tsujii inverts every nonzero element of the AES field",
            all(mulmod(itoh_tsujii(x, P8_AES)[1], x, P8_AES) == 1 for x in range(1, 256)))
    same("GF(256) inverter: AND gates", 4 * MUL256[0], 256)
    sq256 = greedy_cost(square_rows(P8_AES), 8)
    same("AES-field squarer XOR gates after sharing, chapter 41", sq256, 10)
    same("GF(256) inverter: XOR gates", 4 * MUL256[1] + 7 * sq256, 378)


def check_euclid() -> None:
    section("The extended Euclidean algorithm")
    steps, inv = euclid_inverse(power(13, P4), P4)
    same("number of division steps", len(steps), 2)
    same("q1", poly_text(steps[0][0]), "x + 1")
    same("r2", poly_text(steps[0][1]), "x^2")
    same("t2", poly_text(steps[0][2]), "x + 1")
    same("q2", poly_text(steps[1][0]), "x + 1")
    same("r3", poly_text(steps[1][1]), "1")
    same("t3", poly_text(steps[1][2]), "x^2")
    same("(x + 1)(x^3 + x^2 + 1)", poly_text(clmul(3, 0b1101)), "x^4 + x^2 + x + 1")
    same("(x + 1)^2", poly_text(clmul(3, 3)), "x^2 + 1")
    same("inverse", name(inv, P4), "alpha^2")

    section("The binary extended Euclidean algorithm")
    inv, clocks, rows = binary_euclid(power(13, P4), P4)
    same("alpha^13: clocks", clocks, 2)
    same("alpha^13: clock 1 (u, v, g1, g2)", " ".join(word(x, 5) for x in rows[0][1:]), "01101 01111 00001 01001")
    same("alpha^13: clock 2 (u, v, g1, g2)", " ".join(word(x, 5) for x in rows[1][1:]), "01101 00001 00001 00100")
    same("alpha^13: inverse", name(inv, P4), "alpha^2")
    worst16 = [k for k in range(15) if binary_euclid(power(k, P4), P4)[1] == 6]
    same("GF(16) elements needing 6 clocks", " ".join(f"alpha^{k}" for k in worst16), "alpha^6 alpha^7")
    inv, clocks, rows = binary_euclid(power(7, P4), P4)
    same("alpha^7: clocks", clocks, 6)
    stated = ["v + u, halve 01011 01100 00001 01001", "halve v 01011 00110 00001 01101",
              "halve v 01011 00011 00001 01111", "u + v, halve 00100 00011 00111 01111",
              "halve u 00010 00011 01010 01111", "halve u 00001 00011 00101 01111"]
    for k, row in enumerate(rows):
        same(f"alpha^7: clock {k + 1}", f"{row[0]} " + " ".join(word(x, 5) for x in row[1:]), stated[k])
    same("alpha^7: inverse", name(inv, P4), "alpha^8")
    require("binary Euclid inverts every nonzero element of GF(16)",
            all(mulmod(binary_euclid(x, P4)[0], x, P4) == 1 for x in range(1, 16)))
    require("binary Euclid inverts every nonzero element of the AES field",
            all(mulmod(binary_euclid(x, P8_AES)[0], x, P8_AES) == 1 for x in range(1, 256)))
    h16, h256 = euclid_histogram(P4), euclid_histogram(P8_AES)
    same("GF(16): clock counts 0 .. 6", " ".join(str(h16.get(c, 0)) for c in range(7)), "1 1 2 4 3 2 2")
    same("GF(16): most clocks", max(h16), 6)
    same("GF(16): bound 2m - 2", 2 * 4 - 2, 6)
    same("AES field: most clocks", max(h256), 14)
    same("AES field: bound 2m - 2", 2 * 8 - 2, 14)
    same("AES field: elements needing 14 clocks", h256[14], 11)
    same("AES field: clock counts 0 .. 14", " ".join(str(h256.get(c, 0)) for c in range(15)),
         "1 1 2 2 4 9 12 15 24 33 42 41 35 23 11")
    total = sum(c * n for c, n in h256.items())
    same("AES field: total clocks over all 255 elements", total, 2482)
    same("AES field: mean clocks, hundredths", (200 * total + 255) // (2 * 255), 973)


def check_tower() -> None:
    section("The tower GF((2^4)^2)")
    lams = [k for k in range(15) if trace(power(k, P4), P4) == 1]
    same("exponents k with Tr(alpha^k) = 1", " ".join(str(k) for k in lams), "3 6 7 9 11 12 13 14")
    same("Tr(alpha^14)", trace(LAMBDA, P4), 1)
    same("lambda", name(LAMBDA, P4), "alpha^14")
    require("Y^2 + Y + lambda has no root in GF(16)",
            all(mulmod(r, r, P4) ^ r ^ LAMBDA != 0 for r in range(16)))
    image = sorted({mulmod(r, r, P4) ^ r for r in range(16)})
    same("size of the image of r -> r^2 + r", len(image), 8)
    require("that image is exactly the elements of trace 0", image == [z for z in range(16) if trace(z, P4) == 0])
    lam_rows = constant_rows(LAMBDA, P4)
    same("multiply by lambda, rows c0 .. c3 (masks b3 b2 b1 b0)", row_words(lam_rows, 4), "0011 0100 1000 0001")
    same("multiply by lambda XOR gates", naive_cost(lam_rows), 1)
    a5 = power(5, P4)
    same("(alpha^5)^2 + alpha^5", word(mulmod(a5, a5, P4) ^ a5, 4), "0001")
    same("norm of 0x10", name(tower_norm(0x10), P4), "alpha^14")
    same("inverse of 0x10 in the tower", hx(tower_inverse(0x10)), "0x22")
    same("cheapest lambda of trace 1 by XOR gates",
         min(naive_cost(constant_rows(power(k, P4), P4)) for k in lams), 1)
    sq_rows = square_rows(P4)
    same("GF(16) squarer XOR gates", naive_cost(sq_rows), 2)
    lam_sq = compose(lam_rows, sq_rows, 4)
    same("lambda times square, rows", row_words(lam_sq, 4), "0001 1010 1000 0101")
    same("lambda times square, XOR gates", minimum_cost(lam_sq, 4), 2)
    require("Karatsuba form equals the schoolbook product for all 65536 pairs",
            all(tower_mul(x, y) == tower_schoolbook(x, y) for x in range(256) for y in range(256)))
    require("every nonzero tower element has an inverse by the norm formula",
            all(tower_mul(x, tower_inverse(x)) == 1 for x in range(1, 256)))
    require("the norm lies in GF(16) and is nonzero for every nonzero element",
            all(tower_norm(x) != 0 for x in range(1, 256)))
    mult = (3 * MUL16[0], 3 * MUL16[1] + 4 + 4 + 4 + 4 + naive_cost(lam_rows))
    same("tower multiplier AND gates", mult[0], 48)
    same("tower multiplier XOR gates", mult[1], 62)
    same("GF(256) Mastrovito multiplier, chapter 41", f"{MUL256[0]} AND {MUL256[1]} XOR", "64 AND 77 XOR")
    inv16 = (2 * MUL16[0], 2 * MUL16[1] + 3 * naive_cost(sq_rows))
    same("GF(16) Itoh-Tsujii inverter", f"{inv16[0]} AND {inv16[1]} XOR", "32 AND 36 XOR")
    require("lambda a_h^2 + a_h a_l + a_l^2 = lambda a_h^2 + (a_h + a_l) a_l for all 256 pairs",
            all(mulmod(LAMBDA, mulmod(h, h, P4), P4) ^ mulmod(h, l, P4) ^ mulmod(l, l, P4)
                == mulmod(LAMBDA, mulmod(h, h, P4), P4) ^ mulmod(h ^ l, l, P4) for h in range(16) for l in range(16)))
    as_written = 5 * MUL16[1] + minimum_cost(lam_sq, 4) + naive_cost(sq_rows) + 8 + 3 * naive_cost(sq_rows) + 4
    factored = 5 * MUL16[1] + minimum_cost(lam_sq, 4) + 4 + 4 + 3 * naive_cost(sq_rows)
    same("tower inverter AND gates", 5 * MUL16[0], 80)
    same("tower inverter XOR gates, norm as written", as_written, 97)
    same("tower inverter XOR gates, norm factored", factored, 91)


def check_sbox() -> None:
    section("The AES S-box through the tower")
    t = tower_tables()
    same("roots of x^8 + x^4 + x^3 + x + 1 in the tower", " ".join(hx(r) for r in t["roots"]),
         "0x2C 0x2E 0x35 0x36 0x49 0x4D 0x59 0x5C")
    same("root with fewest ones in its two matrices", hx(t["rho"]), "0x2E")
    same("ones in phi and A phi^-1 together, fewest over the roots", t["total"], 59)
    same("rho = (alpha) Y + (alpha^11)", f"{name(t['rho'] >> 4, P4)} {name(t['rho'] & 15, P4)}", "alpha^1 alpha^11")
    same("powers rho^0 .. rho^7", " ".join(hx(tower_power(t["rho"], i)) for i in range(8)),
         "0x01 0x2E 0x49 0x43 0x35 0xD0 0x3D 0xE9")
    same("ones in phi", ones(t["phi"]), 28)
    same("phi XOR gates row by row", naive_cost(t["phi"]), 20)
    same("phi XOR gates after sharing", greedy_cost(t["phi"], 8), 13)
    same("ones in the merged matrix A phi^-1", ones(t["merged"]), 31)
    same("merged XOR gates row by row", naive_cost(t["merged"]), 23)
    same("merged XOR gates after sharing", greedy_cost(t["merged"], 8), 15)
    same("affine matrix A XOR gates row by row", naive_cost(AFFINE), 32)
    same("affine matrix A XOR gates after sharing", greedy_cost(AFFINE, 8), 16)
    same("A row 0 (masks b7 .. b0)", word(AFFINE[0], 8), "11110001")
    x = apply(t["phi"], 0x53)
    same("phi(0x53)", hx(x), "0x27")
    same("a_h, a_l", f"{name(x >> 4, P4)} {name(x & 15, P4)}", "alpha^1 alpha^10")
    ah, al = x >> 4, x & 15
    same("lambda a_h^2", name(mulmod(LAMBDA, mulmod(ah, ah, P4), P4), P4), "alpha^1")
    same("a_h a_l", name(mulmod(ah, al, P4), P4), "alpha^11")
    same("a_l^2", name(mulmod(al, al, P4), P4), "alpha^5")
    d = tower_norm(x)
    same("norm Delta", name(d, P4), "alpha^9")
    same("norm Delta as a word", word(d, 4), "1010")
    di = itoh_tsujii(d, P4)[1]
    same("Delta^-1", name(di, P4), "alpha^6")
    same("a_h + a_l", name(ah ^ al, P4), "alpha^8")
    same("(a_h + a_l) a_l", name(mulmod(ah ^ al, al, P4), P4), "alpha^3")
    y = tower_inverse(x)
    same("a_h Delta^-1, (a_h + a_l) Delta^-1", f"{name(y >> 4, P4)} {name(y & 15, P4)}", "alpha^7 alpha^14")
    same("inverse in the tower", hx(y), "0xB9")
    same("0x27 * 0xB9 in the tower", hx(tower_mul(x, y)), "0x01")
    bh, bl = y >> 4, y & 15
    same("product check: b_h + b_l", name(bh ^ bl, P4), "alpha^1")
    same("product check: a_h b_h, a_l b_l, (a_h + a_l)(b_h + b_l)",
         " ".join(name(v, P4) for v in (mulmod(ah, bh, P4), mulmod(al, bl, P4), mulmod(ah ^ al, bh ^ bl, P4))),
         "alpha^8 alpha^9 alpha^9")
    same("product check: lambda a_h b_h", name(mulmod(LAMBDA, mulmod(ah, bh, P4), P4), P4), "alpha^7")
    same("phi^-1 of the tower inverse", hx(apply(t["phi_inv"], y)), "0xCA")
    same("A applied to 0xCA", hx(apply(AFFINE, 0xCA)), "0x8E")
    same("merged matrix applied to 0xB9", hx(apply(t["merged"], y)), "0x8E")
    same("S(0x53) through the tower", hx(sbox_tower(0x53, t)), "0xED")
    same("S(0x53) directly", hx(sbox_direct(0x53)), "0xED")
    same("S(0x00)", hx(sbox_tower(0x00, t)), "0x63")
    same("S(0x01)", hx(sbox_tower(0x01, t)), "0x7C")
    same("ones in 0x63, the NOT gates", bin(0x63).count("1"), 4)
    require("tower S-box equals the FIPS 197 definition for all 256 inputs",
            all(sbox_tower(v, t) == sbox_direct(v) for v in range(256)))
    require("phi is a field isomorphism on all 65536 pairs",
            all(apply(t["phi"], mulmod(a, b, P8_AES)) == tower_mul(apply(t["phi"], a), apply(t["phi"], b))
                for a in range(256) for b in range(256)))
    tower_and, tower_xor = 5 * MUL16[0], 91 + greedy_cost(t["phi"], 8) + greedy_cost(t["merged"], 8)
    same("tower S-box AND gates", tower_and, 80)
    same("tower S-box XOR gates", tower_xor, 119)
    same("direct S-box AND gates", 4 * MUL256[0], 256)
    same("direct S-box XOR gates", 378 + greedy_cost(AFFINE, 8), 394)


def main() -> None:
    check_opening()
    check_normal_basis()
    check_massey_omura()
    check_dual()
    check_fermat()
    check_itoh_tsujii()
    check_euclid()
    check_tower()
    check_sbox()
    print("\nAll chapter 42 numbers reproduced.")


if __name__ == "__main__":
    main()
