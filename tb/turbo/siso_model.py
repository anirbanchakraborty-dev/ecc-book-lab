"""The reference model of the SISO unit of "Project: A Max-Log-MAP SISO Decoder".

decode() returns what the unit must return for one block. It works with Python integers, which have
no fixed width, so a circuit whose metrics are too narrow disagrees with it. Clocks adds the times:
it says for every clock whether the unit must be ready and what must stand at its outputs. bounds()
and needed_start() compute the numbers from which the width of the metrics and the start value
follow, and turbo() runs the two half iterations of a turbo decoder around decode().

Only the Python standard library is used.
"""

STATES = range(8)
TABLES = {40: (3, 10), 1024: (31, 64), 5056: (39, 158), 6144: (263, 480)}


def step(state, u):
    """The state after a step with message bit u, and the parity bit. The newest register bit is first."""
    s1, s2, s3 = state >> 2, state >> 1 & 1, state & 1
    w = u ^ s2 ^ s3
    return w << 2 | state >> 1, w ^ s1 ^ s3


BRANCHES = [(s, u, *step(s, u)) for s in STATES for u in (0, 1)]


def forward(metrics, v, q):
    new = [None] * 8
    for s, u, n, z in BRANCHES:
        path = metrics[s] + (0 if u else v) + (0 if z else q)
        if new[n] is None or path > new[n]:
            new[n] = path
    return new


def backward(metrics, v, q):
    new = [None] * 8
    for s, u, n, z in BRANCHES:
        path = metrics[n] + (0 if u else v) + (0 if z else q)
        if new[s] is None or path > new[s]:
            new[s] = path
    return new


def whole(alpha, beta, q):
    """The extrinsic value before scaling: the best path with message bit 0 minus the best with 1."""
    best = [None, None]
    for s, u, n, z in BRANCHES:
        path = alpha[s] + (0 if z else q) + beta[n]
        if best[u] is None or path > best[u]:
            best[u] = path
    return best[0] - best[1]


def scaled(x, top):
    """Three quarters of x, to the nearest integer with halves away from 0, limited to -top..top."""
    size = min((3 * abs(x) + 2) // 4, top)
    return size if x >= 0 else -size


def decode(places, fresh=True, kept=None, window=32, start=344, top=127):
    """The pairs (e, bit) of a block of pairs (v, q). kept maps window numbers to backward metrics."""
    known = [0] + [-start] * 7
    kept = {} if kept is None else kept
    alphas = [known]
    for v, q in places:
        alphas.append(forward(alphas[-1], v, q))
    out = [None] * len(places)
    count = (len(places) + window - 1) // window
    for j in range(count):
        beta = known if j == count - 1 else [0] * 8 if fresh else kept[j]
        for t in reversed(range(j * window, min((j + 1) * window, len(places)))):
            v, q = places[t]
            x = whole(alphas[t], beta, q)
            out[t] = scaled(x, top), int(x + v < 0)
            beta = backward(beta, v, q)
        if j:
            # the unit keeps wrapped metrics, and only their differences matter
            kept[j - 1] = [b - beta[0] for b in beta]
    return out


class Clocks:
    """The unit seen from its pins, for one run that follows a reset."""

    def __init__(self, window, start, top, delay=5):
        self.window, self.start, self.top, self.delay = window, start, top, delay

    def run(self, offers, length):
        """offers yields idle clocks as None and places as (v, q, tag, last, fresh, half).

        Returns the offer at the inputs, ready, and (last, e, bit, tag) or None, for length clocks."""
        inputs, ready, outputs = [], [], [None] * (length + self.window + 2 * self.delay)
        kept, block, size, reading = ({}, {}), [], 0, 0
        waits = 0                      # the first clock on which the unit can take a place again
        pending = []                   # (clock of reading, first place, size) of the windows of a block
        offers = iter(offers)
        offer = next(offers, None)
        for clock in range(length):
            inputs.append(offer)
            ready.append(int(clock >= waits))
            if offer is None:
                offer = next(offers, None)
                continue
            if clock < waits:
                continue
            block.append(offer)
            size += 1
            if offer[3] or size == self.window:
                begin = max(clock + 1, reading)
                reading, waits = begin + size, begin
                pending.append((begin, len(block) - size, size))
                size = 0
            if offer[3]:
                fresh, half = block[0][4], block[0][5]
                results = decode([p[:2] for p in block], fresh, kept[half], self.window, self.start, self.top)
                for begin, first, many in pending:
                    for i in range(many):
                        at = begin + self.delay + many - 1 - i
                        if at < length:
                            outputs[at] = int(first + many == len(block) and i == 0), *results[first + i], block[first + i][2]
                block, pending = [], []
            offer = next(offers, None)
        # the windows of an unfinished block that are complete are decoded too
        if pending:
            fresh, half = block[0][4], block[0][5]
            many = pending[-1][1] + pending[-1][2]
            places = [p[:2] for p in block[:many]] + [(0, 0)]
            results = decode(places, fresh, kept[half], self.window, self.start, self.top)
            for begin, first, count in pending:
                for i in range(count):
                    at = begin + self.delay + count - 1 - i
                    if at < length:
                        outputs[at] = 0, *results[first + i], block[first + i][2]
        return inputs, ready, outputs[:length]


# --- the numbers behind the width ----------------------------------------------------------------

def spread(f, highest_v, highest_q, back=False):
    """One step of the bound on the difference of the metrics of two states whose sum is the index."""
    new = [None] * 8
    for s, u, n, z in BRANCHES:
        here, there = (n, s) if back else (s, n)
        cost = f[here] + highest_v * u + highest_q * z
        if new[there] is None or cost < new[there]:
            new[there] = cost
    return new


def bounds(start, highest_v, highest_q, steps=64):
    """The largest differences that the unit forms: between metrics, in a step and between sums."""
    f, g, fs, gs = [0] + [start] * 7, [0] + [start] * 7, [], []
    for _ in range(steps):
        fs.append(f)
        gs.append(g)
        f, g = spread(f, highest_v, highest_q), spread(g, highest_v, highest_q, True)
    alike = max(a[s] + highest_q * z + b[n] for a in fs for b in gs for s, u, n, z in BRANCHES if u == 0)
    unlike = max(min(a[s] + highest_q * z + b[n] for s, u, n, z in BRANCHES if u) for a in fs for b in gs)
    return {"forward": max(map(max, fs)), "backward": max(map(max, gs)),
            "forward_step": max(a[1] for a in fs) + highest_v + highest_q,
            "backward_step": max(b[4] for b in gs) + highest_v + highest_q,
            "sums": alike, "extrinsic": unlike, "settled": (max(f), max(g))}


def needed_start(highest_v, highest_q, steps=40):
    """The smallest start value that no path from a wrong state can make up for, and the place of the worst case."""
    worst = (0,)
    for back in (False, True):
        for free in range(steps):
            # cost to come from each difference to 0 when the message bits of place free are alike
            cost = [0] + [None] * 7
            for t in reversed(range(steps)):
                new = [None] * 8
                for s, u, n, z in BRANCHES:
                    here, there = (n, s) if back else (s, n)
                    if (t == free and u) or cost[there] is None:
                        continue
                    price = cost[there] + highest_v * u + highest_q * z
                    if new[here] is None or price < new[here]:
                        new[here] = price
                cost = new
            # a block can be too short for a path back, and then no start value is large enough
            worst = max(worst, max((float("inf") if c is None else c, back, free, s) for s, c in enumerate(cost)))
    return worst


# --- the code and the loop -------------------------------------------------------------------------

def encode(message):
    """The parity bits of one encoder, then its three tail inputs and their parity bits."""
    state, parity, tail = 0, [], []
    for u in message:
        state, z = step(state, u)
        parity.append(z)
    for _ in range(3):
        u = (state >> 1 ^ state) & 1
        state, z = step(state, u)
        tail.append(u)
        parity.append(z)
    return parity[:-3], tail, parity[-3:]


def interleaver(k):
    f1, f2 = TABLES[k]
    return [(f1 * t + f2 * t * t) % k for t in range(k)]


def turbo(k, y, y1, y2, x1, z1, x2, z2, iterations, window=32, start=344, top=127):
    """Yield, for each half iteration, the places given to the unit, its results and the decisions.

    y holds the channel values of the message, y1 and y2 those of the parity bits, and x and z those
    of the tail inputs and their parity bits. All are integers."""
    def limit(x):
        return max(-top, min(top, x))
    order, prior, kept = interleaver(k), [0] * k, ({}, {})
    for i in range(2 * iterations):
        half = i % 2
        at = order if half else range(k)
        parity, tail, tail_parity = (y2, x2, z2) if half else (y1, x1, z1)
        places = [(limit(y[a] + prior[a]), p) for a, p in zip(at, parity)] + list(zip(tail, tail_parity))
        results = decode(places, i < 2, kept[half], window, start, top)
        decisions = [0] * k
        for a, (e, bit) in zip(at, results):
            prior[a], decisions[a] = e, bit
        yield places, results, decisions
