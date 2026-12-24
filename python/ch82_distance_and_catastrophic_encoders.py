"""Reproduce the numbers in chapter 82 of Error Correction Coding,
"Distance and Catastrophic Encoders".

    python3 python/ch82_distance_and_catastrophic_encoders.py

It needs Python 3.10 or later and the standard library. Each line prints a computed value beside the
value stated in the chapter, and the script stops with a non-zero exit status at the first disagreement.

A generator of an encoder with memory m is a mask of m + 1 bits, newest message bit first, as in the
script of chapter 81, and octal is that mask read as a number. In the part on two inputs a polynomial is
a number whose bit i is the coefficient of D to the power i. The checks of the theorems run over the
small cases that their lines name, and a passing line is no proof.
"""

import heapq
import itertools
import math

from ch81_convolutional_encoders_and_trellises import (
    feedforward,
    first_returns,
    head,
    listed,
    over,
    poly_gcd,
    reverse,
    show,
    spaced,
    tick,
    times,
)


def weight(value):
    return bin(value).count("1")


def poly_times(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def degree(a):
    return a.bit_length() - 1


def poly_over(a, b):
    """The quotient of a by b, which has to divide it."""
    out = 0
    while a:
        shift = degree(a) - degree(b)
        out |= 1 << shift
        a ^= b << shift
    return out


def zero_loop_states(g1, g2, m):
    """The states that lie on a loop whose branches all carry the pair 00, the zero state included."""
    follow = {
        state: {after for bit in (0, 1) for a, b, after in [tick(state, bit, g1, g2, m)] if a + b == 0}
        for state in range(1 << m)
    }
    found = set()
    for state in follow:
        seen, todo = set(), list(follow[state])
        while todo:
            other = todo.pop()
            if other not in seen:
                seen.add(other)
                todo.extend(follow[other])
        if state in seen:
            found.add(state)
    return found


def shortest(g1, g2, m, goals):
    """Dijkstra's search from the branch 1 out of the zero state to the first goal that it settles.

    Returns the weight of the goal and the settled states with their weights, in order.
    """
    a, b, start = tick(0, 1, g1, g2, m)
    queue, settled = [(a + b, start)], {}
    while queue:
        cost, state = heapq.heappop(queue)
        if state in settled:
            continue
        settled[state] = cost
        if state in goals:
            return cost, list(settled.items())
        for bit in (0, 1):
            a, b, after = tick(state, bit, g1, g2, m)
            if after not in settled:
                heapq.heappush(queue, (cost + a + b, after))
    return None, list(settled.items())


def detour_distance(g1, g2, m):
    return shortest(g1, g2, m, {0})[0]


def free_distance(g1, g2, m):
    return shortest(g1, g2, m, zero_loop_states(g1, g2, m))[0]


def column_distances(g1, g2, m, count):
    a, b, start = tick(0, 1, g1, g2, m)
    live, out = {start: a + b}, [a + b]
    while len(out) < count:
        following = {}
        for state, cost in live.items():
            for bit in (0, 1):
                a, b, after = tick(state, bit, g1, g2, m)
                following[after] = min(following.get(after, math.inf), cost + a + b)
        live = following
        out.append(min(live.values()))
    return out


def in_set(g1, g2, m):
    """At least one generator has the first tap and at least one has the last tap."""
    return bool((g1 | g2) & 1 and (g1 | g2) >> m)


def search(m):
    """Best free distances over the encoders of memory m, by the rules that the chapter states."""
    size, top = 1 << (m + 1), 1 << m
    probes = range(1, 256, 2)
    table = [[weight(poly_times(u, g)) for u in probes] for g in range(size)]
    total = bad = 0
    left = []
    for g1 in range(size):
        for g2 in range(g1, size):
            if not in_set(g1, g2, m):
                continue
            ways = 1 if g1 == g2 else 2
            total += ways
            if poly_gcd(g1, g2) != 1:
                bad += ways
            else:
                left.append((min(map(sum, zip(table[g1], table[g2]))), g1, g2))
    left.sort(key=lambda entry: (-entry[0], entry[1], entry[2]))
    best, ties = 0, []
    for bound, g1, g2 in left:
        if bound < best:
            break
        found = detour_distance(g1, g2, m)
        if found > best:
            best, ties = found, []
        if found == best:
            ties.append((g1, g2))
    ranked = []
    for g1, g2 in ties:
        paths, ones, _ = first_returns(g1, g2, m, best)
        ranked.append((ones[best], g1, g2, paths[best]))
    plain, partner = 0, 0
    for bound, g1, g2 in left:
        if bound < plain:
            break
        if top in (g1, g2):
            other = g1 + g2 - top
            found = detour_distance(g1, g2, m)
            if found > plain or found == plain and other < partner:
                plain, partner = found, other
    return total, bad, best, min(ranked), ranked, plain, partner


# Encoders with several inputs. A matrix is a list of rows, one for each input, of polynomials.


def row_degrees(rows):
    return [max(degree(entry) for entry in row) for row in rows]


def step(rows, state, bits_in):
    windows = [(past << 1) | bit for past, bit in zip(state, bits_in)]
    out = [
        sum(weight(window & row[j]) for window, row in zip(windows, rows)) % 2 for j in range(len(rows[0]))
    ]
    after = tuple(window & ((1 << size) - 1) for window, size in zip(windows, row_degrees(rows)))
    return out, after


def reach(rows, goals):
    """Dijkstra's search as above, from every branch out of the zero state with a nonzero input."""
    zero = tuple(0 for _ in rows)
    queue = []
    for bits_in in itertools.product((0, 1), repeat=len(rows)):
        if any(bits_in):
            out, after = step(rows, zero, bits_in)
            heapq.heappush(queue, (sum(out), after))
    settled = set()
    while queue:
        cost, state = heapq.heappop(queue)
        if state in goals:
            return cost
        if state in settled:
            continue
        settled.add(state)
        for bits_in in itertools.product((0, 1), repeat=len(rows)):
            out, after = step(rows, state, bits_in)
            heapq.heappush(queue, (cost + sum(out), after))
    return None


def loops(rows):
    """The states of the direct form that lie on a loop of branches with no ones."""
    states = list(itertools.product(*(range(1 << size) for size in row_degrees(rows))))
    follow = {}
    for state in states:
        follow[state] = set()
        for bits_in in itertools.product((0, 1), repeat=len(rows)):
            out, after = step(rows, state, bits_in)
            if not any(out):
                follow[state].add(after)
    found = set()
    for state in states:
        seen, todo = set(), list(follow[state])
        while todo:
            other = todo.pop()
            if other not in seen:
                seen.add(other)
                todo.extend(follow[other])
        if state in seen:
            found.add(state)
    return found


def minors(rows):
    one, two = rows
    return [poly_times(one[i], two[j]) ^ poly_times(one[j], two[i]) for i, j in ((0, 1), (0, 2), (1, 2))]


def product(left, right):
    out = []
    for row in left:
        line = []
        for j in range(len(right[0])):
            total = 0
            for entry, other in zip(row, right):
                total ^= poly_times(entry, other[j])
            line.append(total)
        out.append(line)
    return out


def named(value):
    """A polynomial in D as text, lowest power first."""
    if value == 0:
        return "0"
    return "+".join({0: "1", 1: "D"}.get(i, f"D^{i}") for i in range(degree(value) + 1) if value >> i & 1)


def matrix_text(rows):
    return " | ".join(", ".join(named(entry) for entry in row) for row in rows)


def q_function(x):
    return math.erfc(x / math.sqrt(2)) / 2


def main():
    head("two encoders and one message")
    ones = [1] * 8
    show("eight ones, generators 5 and 7", spaced(feedforward(ones, 5, 7, 2)[0]), "11 10 01 01 01 01 01 01")
    show("eight ones, generators 5 and 6", spaced(feedforward(ones, 5, 6, 2)[0]), "11 10 00 00 00 00 00 00")
    show("1 + D^2 over 1 + D", listed(over([1, 0, 1], [1, 1], 8)), "1, 1, 0, 0, 0, 0, 0, 0")
    show("1 + D over 1 + D", listed(over([1, 1], [1, 1], 8)), "1, 0, 0, 0, 0, 0, 0, 0")
    show("1 + D + D^2 over 1 + D", listed(over([1, 1, 1], [1, 1], 8)), "1, 0, 1, 1, 1, 1, 1, 1")
    received = [1, 1] + [0] * 14
    sent = [bit for pair in feedforward(ones, 5, 6, 2)[0] for bit in pair]
    show("received 11 00 00 ..., distance from the zero sequence", sum(received), 2)
    show("the same, distance from the sequence of all ones", sum(x != y for x, y in zip(received, sent)), 1)
    ended = {sum(map(sum, feedforward([1] * k + [0, 0], 5, 6, 2)[0])) for k in range(2, 41)}
    show("ended words of 2 to 40 ones, generators 5 and 6, weights", listed(sorted(ended)), "6")
    ended = [sum(map(sum, feedforward([1] * k + [0, 0], 5, 7, 2)[0])) for k in (2, 10, 40)]
    show("ended words of 2, 10 and 40 ones, generators 5 and 7, weights", listed(ended), "6, 14, 44")

    head("column distances")
    show("generators 5 and 7", listed(column_distances(5, 7, 2, 8)), "2, 3, 3, 4, 4, 5, 5, 5")
    show("generators 5 and 6", listed(column_distances(5, 6, 2, 8)), "2, 3, 3, 3, 3, 3, 3, 3")
    known = column_distances(0o171, 0o133, 6, 41)
    turned = column_distances(0o117, 0o155, 6, 41)
    show("generators 171 and 133, distance profile", listed(known[:7]), "2, 3, 3, 4, 4, 4, 4")
    show("generators 117 and 155, distance profile", listed(turned[:7]), "2, 3, 3, 3, 4, 4, 5")
    show("117 and 155 are 171 and 133 reversed", [oct(reverse(g, 6))[2:] for g in (0o171, 0o133)], ["117", "155"])
    for name, columns, stated in (
        ("5 and 7", column_distances(5, 7, 2, 8), "2, 6"),
        ("171 and 133", known, "2, 8, 16, 20"),
        ("117 and 155", turned, "2, 7, 14, 21"),
    ):
        waits = [columns.index(d) + 1 for d in range(3, columns[-1] + 1, 2)]
        show(f"pairs until the column distance is 3, 5, 7, 9, generators {name}", listed(waits), stated)
    show("pairs until the column distance is 10, both encoders", (known.index(10) + 1, turned.index(10) + 1), (26, 24))
    show("column distances 0 to 27, 171 and 133", listed(known[:28]), "2, 3, 3, 4, 4, 4, 4, 5, 5, 5, 6, 6, 6, 6, 6, 7, 7, 8, 8, 9, 9, 9, 9, 9, 9, 10, 10, 10")
    show("column distances 0 to 27, 117 and 155", listed(turned[:28]), "2, 3, 3, 3, 4, 4, 5, 5, 5, 6, 6, 6, 6, 7, 7, 7, 8, 8, 8, 8, 9, 9, 9, 10, 10, 10, 10, 10")

    head("the shortest path")
    cost, order = shortest(5, 7, 2, {0})
    show("generators 5 and 7, settled states", " ".join(f"{s:02b}:{c}" for s, c in order), "10:2 01:3 11:3 00:5")
    show("free distance, generators 5 and 7", cost, 5)
    cost, order = shortest(5, 6, 2, zero_loop_states(5, 6, 2))
    show("generators 5 and 6, settled states", " ".join(f"{s:02b}:{c}" for s, c in order), "10:2 01:3 11:3")
    show("free distance, generators 5 and 6", cost, 3)
    show("lightest detour, generators 5 and 6", detour_distance(5, 6, 2), 4)
    show("states on loops without ones, generators 5 and 6", listed(f"{s:02b}" for s in sorted(zero_loop_states(5, 6, 2))), "00, 11")
    cost, order = shortest(0o171, 0o133, 6, {0})
    show("generators 171 and 133, free distance and states settled", (cost, len(order)), (10, 64))
    show("free distance, generators 15 and 17", free_distance(0o15, 0o17, 3), 6)

    head("the tests on small encoders")
    checked = same = limit = replaced = inside = 0
    slowest = 0
    equal_bad = []
    for m in range(1, 5):
        for g1, g2 in itertools.product(range(1 << (m + 1)), repeat=2):
            if not (g1 | g2) & 1:
                continue
            # The memory is exactly m, and the first taps may both be 0, which makes D a common factor.
            checked += 1
            p, q = reverse(g1, m), reverse(g2, m)
            common = poly_gcd(p, q)
            power_of_d = common & (common - 1) == 0
            same += power_of_d == (zero_loop_states(g1, g2, m) == {0})
            if not in_set(g1, g2, m):
                continue
            inside += 1
            free = free_distance(g1, g2, m)
            columns = column_distances(g1, g2, m, 60)
            limit += columns[-1] == free and columns == sorted(columns)
            slowest = max(slowest, columns.index(free))
            size = max(degree(poly_over(p, common)), degree(poly_over(q, common)))
            if size:
                small = [reverse(poly_over(x, common), size) for x in (p, q)]
                replaced += free_distance(*small, size) == free == detour_distance(*small, size)
            else:
                replaced += free == weight(poly_over(p, common)) + weight(poly_over(q, common))
            if not power_of_d and detour_distance(g1, g2, m) == free:
                equal_bad.append((m, g1, g2))
    show("memory 1 to 4, pairs where the test and the loops agree", (same, checked), (1020, 1020))
    show("memory 1 to 4, pairs with a first tap where the limit is the free distance", (limit, inside), (765, 765))
    show("largest index at which the limit is reached", slowest, 13)
    show("the same pairs, free distance equal after dividing out the common factor", (replaced, inside), (765, 765))
    show("catastrophic encoders whose lightest detour has the free distance", len(equal_bad), 42)
    show("generators 6 and 11, free distance and lightest detour", (free_distance(0o6, 0o11, 3), detour_distance(0o6, 0o11, 3)), (4, 4))

    head("right inverses")
    first = [x ^ y for x, y in zip(times([1, 1], [1, 0, 1], 5), times([0, 1], [1, 1, 1], 5))]
    show("(1 + D)(1 + D^2) + D(1 + D + D^2)", listed(first), "1, 0, 0, 0, 0")
    show("(1 + D^2) + (1 + D + D^2)", listed(x ^ y for x, y in zip([1, 0, 1], [1, 1, 1])), "0, 1, 0")
    show("greatest common divisor of 171 and 133", poly_gcd(reverse(0o171, 6), reverse(0o133, 6)), 1)
    show("greatest common divisor of 17 and 11", named(poly_gcd(reverse(0o17, 3), reverse(0o11, 3))), "1+D")
    show("greatest common divisor of 16 and 11", named(poly_gcd(reverse(0o16, 3), reverse(0o11, 3))), "1+D+D^2")
    show("generators 16 and 11, free distance and lightest detour", (free_distance(0o16, 0o11, 3), detour_distance(0o16, 0o11, 3)), (3, 5))
    show("message 1/(1 + D + D^2)", listed(over([1], [1, 1, 1], 9)), "1, 1, 0, 1, 1, 0, 1, 1, 0")
    show("generators 17 and 11, free distance and lightest detour", (free_distance(0o17, 0o11, 3), detour_distance(0o17, 0o11, 3)), (5, 6))

    head("two inputs and three outputs")
    small = [[0b11, 0b10, 1], [0b10, 1, 1]]
    basic = [small[0], [y ^ poly_times(2, x) for x, y in zip(*small)]]
    reduced = [[x ^ y for x, y in zip(*small)], basic[1]]
    show("minimal matrix", matrix_text(small), "1+D, D, 1 | D, 1, 1")
    show("basic matrix", matrix_text(basic), "1+D, D, 1 | D^2, 1+D^2, 1+D")
    show("reduced matrix", matrix_text(reduced), "1, 1+D, 0 | D^2, 1+D^2, 1+D")
    stated = {
        "minimal": ("1+D+D^2, 1, 1+D", 1, 2, 2, 4),
        "basic": ("1+D+D^2, 1, 1+D", 1, 2, 3, 8),
        "reduced": ("1+D^3, 1+D, 1+D^2", 3, 3, 3, 8),
    }
    for name, rows in (("minimal", small), ("basic", basic), ("reduced", reduced)):
        found = minors(rows)
        common = poly_gcd(poly_gcd(found[0], found[1]), found[2])
        internal, external = max(map(degree, found)), sum(row_degrees(rows))
        show(
            f"{name}: minors, their divisor, internal and external degree, states",
            (listed(map(named, found)), common, internal, external, 2 ** external),
            stated[name],
        )
        show(f"{name}: free distance and lightest detour", (reach(rows, loops(rows)), reach(rows, {(0, 0)})), (3, 3))
        show(f"{name}: states on loops without ones", len(loops(rows)), {"minimal": 1, "basic": 1, "reduced": 2}[name])
    inverse = [[1, 1], [0, 0], [0b10, 0b11]]
    show("minimal matrix times its right inverse", matrix_text(product(small, inverse)), "1, 0 | 0, 1")
    change = [[1, 1], [0b10, 1]]
    show("the change of rows, determinant", named(poly_times(1, 1) ^ poly_times(1, 0b10)), "1+D")
    show("the change of rows gives the reduced matrix", product(change, small) == reduced, True)
    state, seen = (0, 0), []
    for t in range(7):
        out, state = step(reduced, state, (int(t > 0), 1))
        seen.append("".join(map(str, out)))
    show("messages 0111111 and 1111111 through the reduced matrix", " ".join(seen), "011 100 000 000 000 000 000")

    head("search over rate one half")
    # The error coefficients for 32 to 256 states in the table of Forney's notes.
    notes = {5: 5, 6: 46, 7: 6, 8: 10}
    published = {2: ("5", "7"), 3: ("15", "17"), 4: ("23", "35"), 5: ("53", "75"), 6: ("133", "171"), 7: ("247", "371"), 8: ("561", "753")}
    rows = {
        1: (9, 3, 3, "1, 3", 1, 1, 3, "3"),
        2: (36, 12, 5, "5, 7", 1, 1, 4, "7"),
        3: (144, 48, 6, "13, 17", 1, 2, 4, "7"),
        4: (576, 192, 7, "23, 33", 2, 4, 5, "27"),
        5: (2304, 768, 8, "53, 75", 1, 2, 6, "57"),
        6: (9216, 3072, 10, "117, 155", 11, 36, 6, "57"),
        7: (36864, 12288, 10, "223, 367", 1, 2, 7, "267"),
        8: (147456, 49152, 12, "435, 657", 11, 33, 8, "557"),
    }
    listing = {2: (5, 1, 1), 3: (6, 1, 2), 4: (7, 2, 4), 5: (8, 1, 2), 6: (10, 11, 36), 7: (10, 1, 2), 8: (12, 11, 33)}
    for m in range(1, 9):
        total, bad, best, (count, g1, g2, paths), ranked, plain, partner = search(m)
        show(
            f"K = {m + 1}: encoders, catastrophic, best distance, generators, detours, ones, systematic",
            (total, bad, best, f"{g1:o}, {g2:o}", paths, count, plain, f"{partner:o}"),
            rows[m],
        )
        if m in published:
            low, high = sorted(int(g, 8) for g in published[m])
            entry = next((e for e in ranked if e[1:3] == (low, high)), None)
            show(
                f"K = {m + 1}: published generators {published[m][0]}, {published[m][1]}, distance, detours, ones",
                (best, entry[3], entry[0]) if entry else None,
                listing[m],
            )
        if m in notes:
            show(
                f"K = {m + 1}: some pair with the best distance has {notes[m]} message ones, and the fewest",
                (any(e[0] == notes[m] for e in ranked), min(e[0] for e in ranked)),
                (m < 8, listing[m][2]),
            )
        if m == 8:
            entry = next(e for e in ranked if e[1:3] == (0o457, 0o755))
            show("K = 9: generators 457, 755, distance, detours, ones", (best, entry[3], entry[0]), (12, 10, 40))
        both = sum(
            poly_gcd(g1, g2) != 1 for g1, g2 in itertools.product(range((1 << m) + 1, 1 << (m + 1), 2), repeat=2)
        )
        show(f"K = {m + 1}: catastrophic with all four end taps, of {4 ** (m - 1)}", both, (4 ** (m - 1) + 2) // 3)

    head("high signal-to-noise ratio")
    _, ones, _ = first_returns(0o171, 0o133, 6, 14)
    show("message ones, 171 and 133, weights 10, 12, 14", listed(ones[10:15:2]), "36, 211, 1404")
    for ratio, stated, shares in (
        (2, "1.23e-03, 1.37e-03, 1.73e-03", "1.106, 1.405"),
        (6, "5.04e-09, 5.05e-10, 5.82e-11", "0.100, 0.012"),
    ):
        level = 10 ** (ratio / 10)
        terms = [ones[d] * q_function(math.sqrt(d * level)) for d in (10, 12, 14)]
        show(f"terms at {ratio} dB, weights 10, 12, 14", listed(f"{x:.2e}" for x in terms), stated)
        show(f"terms 12 and 14 over term 10 at {ratio} dB", listed(f"{x / terms[0]:.3f}" for x in terms[1:]), shares)
    show("10 log10 of d/2 for d = 5 and 10", listed(f"{10 * math.log10(d / 2):.2f}" for d in (5, 10)), "3.98, 6.99")
    print("All chapter 82 numbers reproduced.")


if __name__ == "__main__":
    main()
