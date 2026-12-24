"""Reference model of the Chase-II decoder of "Project: A Chase Decoder".

The model is written from the definitions and shares no method with the circuit.
Its hard decoder is a table that is built by listing every pattern of at most two
errors with its syndrome, so it solves no equation. It sorts the 32 reliabilities
instead of inserting them one by one, and it adds the reliabilities of the places
where a candidate differs from the hard decision directly.

Position i of a word is the clock in which it arrives, 0 to 31. Its label is
a^(30 - i) for i up to 30 and 0 for the overall parity bit, in GF(32) with
a^5 = a^2 + 1.
"""

from itertools import combinations

N = 32
K = 21
LIMIT = 15               # largest magnitude of a received value


def power_table():
    powers, x = [], 1
    for _ in range(31):
        powers.append(x)
        x <<= 1
        if x & 32:
            x ^= 0b100101
    return powers


POWERS = power_table()
LABELS = [POWERS[30 - i] for i in range(31)] + [0]
CUBES = [POWERS[3 * (30 - i) % 31] for i in range(31)] + [0]
COLUMNS = [1 << 10 | x << 5 | c for x, c in zip(LABELS, CUBES)]


def error_table():
    """Syndrome -> positions, for every pattern of at most two errors."""
    table = {}
    for weight in range(3):
        for places in combinations(range(N), weight):
            s = 0
            for i in places:
                s ^= COLUMNS[i]
            if s in table:
                raise SystemExit("two patterns of at most two errors share a syndrome")
            table[s] = places
    return table


TABLE = error_table()


def generator_rows():
    """A systematic generator matrix: row k is a message bit at position k."""
    g = 0b11101101001        # M1 M3 = (x^5 + x^2 + 1)(x^5 + x^4 + x^3 + x^2 + 1)
    rows = []
    for k in range(K):
        word = 1 << (30 - k)
        rest = word
        for top in range(30, 9, -1):
            if rest >> top & 1:
                rest ^= g << (top - 10)
        word |= rest
        bits = [word >> (30 - i) & 1 for i in range(31)]
        rows.append(bits + [sum(bits) & 1])
    return rows


ROWS = [sum(b << i for i, b in enumerate(row)) for row in generator_rows()]


def encode(message):
    """Message of K bits as an integer -> the 32 bits of the codeword."""
    word = 0
    for k in range(K):
        if message >> k & 1:
            word ^= ROWS[k]
    return [word >> i & 1 for i in range(N)]


def syndrome(bits):
    s = 0
    for bit, column in zip(bits, COLUMNS):
        if bit:
            s ^= column
    return s


def least_reliable(r, p):
    """The p positions of smallest reliability, the earlier position first at a tie."""
    return sorted(range(N), key=r.__getitem__)[:p]


def candidates(z, r, p):
    """(Gray pattern, flipped positions or None, discrepancy) for each test pattern."""
    places = least_reliable(r, p)
    s = syndrome(z)
    out = []
    for k in range(1 << p):
        g = k ^ k >> 1
        tested = [places[j] for j in range(p) if g >> j & 1]
        t = s
        for i in tested:
            t ^= COLUMNS[i]
        fixed = TABLE.get(t)
        if fixed is None:
            out.append((g, None, None))
        else:
            flips = set(tested) ^ set(fixed)
            out.append((g, flips, sum(r[i] for i in flips)))
    return out


def decode(z, r, p):
    """The decided word and whether any pattern led to a codeword."""
    best = None
    for _, flips, weight in candidates(z, r, p):
        if flips is not None and (best is None or weight < best[0]):
            best = (weight, flips)
    if best is None:
        return list(z), False
    return [bit ^ (i in best[1]) for i, bit in enumerate(z)], True


def split(values):
    """Received integers -> hard decisions and reliabilities, -16 read as -15."""
    return [int(v < 0) for v in values], [min(abs(v), LIMIT) for v in values]


def hard_decode(z):
    fixed = TABLE.get(syndrome(z))
    if fixed is None:
        return list(z), False
    return [bit ^ (i in fixed) for i, bit in enumerate(z)], True
