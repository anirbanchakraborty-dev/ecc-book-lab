"""Reproduce every number in chapter 52 of Error Correction Coding,
"ARQ and Retransmission Protocols".

Run it from the repository root:

    python3 python/ch52_arq_and_retransmission_protocols.py

It needs only the Python 3.10 standard library. Each check prints the value
computed here beside the value the chapter states, and the program stops with
exit status 1 at the first pair that disagrees.

Time is counted in slots, one slot being the time to send one frame. A frame
that starts in slot t is judged at the start of slot t + 1 + a, because its last
bit leaves at t + 1 and the round trip takes a slots more. The simulations run
100,000 slots each, and the seeds are named where they are used.
"""

import math
import random
import sys
from collections import Counter

N, K = 1000, 968          # frame and data bits of the running link
A = 10                    # round trip in slots, one slot being 1 ms
P_BIT = 1e-4
SLOTS = 100_000

CRC16 = 0x11021
CRC32 = 0x104C11DB7


def same(label, computed, stated):
    computed, stated = str(computed), str(stated)
    print(f"  {label:<66} {computed:<16} {stated}")
    if computed != stated:
        print(f"MISMATCH in '{label}': computed {computed}, the chapter states {stated}")
        sys.exit(1)


def require(label, condition):
    print(f"  {label:<66} {'holds' if condition else 'FAILS'}")
    if not condition:
        print(f"MISMATCH: '{label}' does not hold")
        sys.exit(1)


def section(name):
    print(f"\n{name}")


def g(value, digits=5):
    return format(value, f".{digits}g")


def frame_error(p, n):
    return 1 - (1 - p) ** n


# Delivered frames per slot, before the factor k/n

def stop_and_wait(p_frame, a, tau, q=0.0):
    fail = 1 - (1 - p_frame) * (1 - q)
    return 1 / (1 + a + (1 + tau) * fail / (1 - fail))


def go_back_n(p_frame, tau):
    return (1 - p_frame) / (1 + tau * p_frame)


def two_state(p_frame, burst):
    """Exit and entry probabilities of a channel whose bad spells last
    `burst` slots on average and cover a share p_frame of all slots."""
    leave = 1 / burst
    return leave, p_frame * leave / (1 - p_frame)


def go_back_n_bursts(p_frame, burst, a):
    leave, enter = two_state(p_frame, burst)
    again = p_frame + (1 - p_frame) * (1 - leave - enter) ** (1 + a)
    return (1 - again) / (1 - again + (1 + a) * enter)


# Protocol simulations. bad[t] says that the frame sent in slot t is damaged,
# and lost[t] that the acknowledgment of the frame sent in slot t is lost.

def simulate_gbn(bad, window, a, tau, lost=None):
    slots = len(bad)
    sent = [-1] * slots                 # the frame sent in each slot
    start = [0] * (slots + window + 1)  # the slot each frame was last sent in
    base = nxt = wanted = 0
    for t in range(slots):
        t0 = t - 1 - a
        if t0 >= 0 and sent[t0] >= 0 and not bad[t0]:
            if sent[t0] == wanted:
                wanted += 1
            if wanted > base and not (lost and lost[t0]):
                base = wanted
        if base < nxt and start[base] + 1 + tau <= t:
            nxt = base
        if nxt < base:
            nxt = base
        if nxt < base + window:
            sent[t] = nxt
            start[nxt] = t
            nxt += 1
    return wanted / slots


def simulate_sr(bad, window, a):
    slots = len(bad)
    sent = [-1] * slots
    done = [False] * (slots + window + 1)
    queue, head = [], 0
    base = nxt = 0
    for t in range(slots):
        t0 = t - 1 - a
        if t0 >= 0 and sent[t0] >= 0:
            if bad[t0]:
                queue.append(sent[t0])
            else:
                done[sent[t0]] = True
                while done[base]:
                    base += 1
        if head < len(queue):
            sent[t] = queue[head]
            head += 1
        elif nxt < base + window:
            sent[t] = nxt
            nxt += 1
    return base / slots


def independent(p_frame, seed, slots=SLOTS):
    rng = random.Random(seed)
    return [rng.random() < p_frame for _ in range(slots)]


def bursty(p_frame, burst, seed, slots=SLOTS):
    leave, enter = two_state(p_frame, burst)
    rng = random.Random(seed)
    state = rng.random() < p_frame
    out = []
    for _ in range(slots):
        out.append(state)
        u = rng.random()
        state = (u >= leave) if state else (u < enter)
    return out


# Sequence numbers

def ambiguous(m, ws, wr):
    """True when some frame that may arrive shares its number, modulo m, with a
    different frame that the receiver, now expecting frame r, would accept."""
    r = 4 * m
    may_arrive = range(r - ws, r + ws)
    accepted = range(r, r + wr)
    return any((x - y) % m == 0 and x != y for x in may_arrive for y in accepted)


def one_bit_trace(fates):
    """Stop-and-wait with a one-bit number. Each fate is a pair, for the frame
    and for the reply: ok, lost, bad (damage seen, so the receiver answers with
    the number it wants) or flip (the number bit is changed unseen)."""
    frame, wanted, delivered = 0, 0, []
    for there, back in fates:
        if there == "lost":
            continue
        bit = frame % 2
        if there == "flip":
            bit ^= 1
        if there != "bad" and bit == wanted:
            delivered.append(frame)
            wanted ^= 1
        reply = wanted
        if back == "lost":
            continue
        if back == "flip":
            reply ^= 1
        if reply == (frame + 1) % 2:
            frame += 1
    return " ".join(str(f) for f in delivered)


# Cyclic redundancy checks

def syndromes(poly, n):
    r = poly.bit_length() - 1
    out, s = [], 1
    for _ in range(n):
        out.append(s)
        s <<= 1
        if s >> r:
            s ^= poly
    return out


def weight_four(poly, n):
    """Undetected patterns of weight 4 for a code with none of weight 3 or less."""
    s = syndromes(poly, n)
    pairs = Counter(s[i] ^ s[j] for i in range(n) for j in range(i + 1, n))
    return sum(c * (c - 1) // 2 for c in pairs.values()) // 3


def weight_five(poly, n):
    """Undetected patterns of weight 5 for a code with none of weight 4 or
    less. Those that start at position 0 are found and then shifted."""
    s = syndromes(poly, n)
    pairs = {}
    for i in range(1, n):
        for j in range(i + 1, n):
            pairs[s[i] ^ s[j]] = j
    total = 0
    for key, j in pairs.items():
        other = pairs.get(key ^ s[0])
        if other is not None:
            total += n - max(j, other)
    return total // 6


def dual_weights(poly, n):
    r = poly.bit_length() - 1
    s = syndromes(poly, n)
    rows = [sum(((s[i] >> b) & 1) << i for i in range(n)) for b in range(r)]
    count = [0] * (n + 1)
    count[0] = 1
    word = 0
    for u in range(1, 1 << r):
        word ^= rows[(u & -u).bit_length() - 1]
        count[word.bit_count()] += 1
    return count


def slip_from_dual(count, r, n, p):
    terms = [b * (1 - 2 * p) ** j for j, b in enumerate(count) if b]
    return math.fsum(terms) / 2 ** r - (1 - p) ** n


# The retransmission timer of RFC 6298, in ms, without its one-second floor

def timer_steps(samples):
    out = []
    srtt = var = None
    for r in samples:
        if srtt is None:
            srtt, var = r, r / 2
        else:
            var = 0.75 * var + 0.25 * abs(srtt - r)
            srtt = 0.875 * srtt + 0.125 * r
        out.append((srtt, var, srtt + 4 * var))
    return out


def best_length(per_slot, check, lengths):
    return max(lengths, key=lambda n: per_slot(n) * (1 - check / n))


def bits_for(count):
    m = 0
    while 2 ** m < count:
        m += 1
    return m


def main():
    print("Chapter 52: ARQ and Retransmission Protocols")
    P = frame_error(P_BIT, N)
    share = K / N

    section("The running link")
    same("frame error probability P", g(P), "0.095167")
    same("mean attempts per frame, 1/(1 - P)", g(1 / (1 - P)), "1.1052")
    for limit, stated in ((2, "0.00906"), (4, "8.2e-05"), (7, "7.07e-08")):
        same(f"share of frames given up after {limit} attempts", g(P ** limit, 3), stated)
    ack = frame_error(P_BIT, 64)
    same("loss probability of a 64-bit acknowledgment", g(ack, 3), "0.00638")

    section("Stop-and-wait with a timer and a lossy return path")
    same("slots per frame, no losses", g(1 / stop_and_wait(0, A, A)), "11")
    same("efficiency, timer 10 ms, no ACK loss", g(stop_and_wait(P, A, 10) * share), "0.079625")
    same("efficiency, timer 20 ms, no ACK loss", g(stop_and_wait(P, A, 20) * share), "0.073285")
    same("efficiency, timer 50 ms, no ACK loss", g(stop_and_wait(P, A, 50) * share), "0.059154")
    same("efficiency, timer 10 ms, 64-bit ACK", g(stop_and_wait(P, A, 10, ack) * share), "0.079117")
    same("failure F when the ACK rides in a full frame", g(1 - (1 - P) ** 2), "0.18128")
    same("efficiency, timer 10 ms, ACK in a full frame", g(stop_and_wait(P, A, 10, P) * share), "0.072048")
    same("copies of a good frame sent before its ACK, timer 4 ms", math.ceil((1 + A) / 5), "3")

    section("The timer of RFC 6298, samples 10, 12, 9, 20 and 10 ms")
    stated = (("10.000", "5.000", "30.000"), ("10.250", "4.250", "27.250"), ("10.094", "3.500", "24.094"), ("11.332", "5.102", "31.738"), ("11.166", "4.159", "27.802"))
    for i, (row, want) in enumerate(zip(timer_steps([10, 12, 9, 20, 10]), stated)):
        for name, value, s in zip(("SRTT", "RTTVAR", "RTO"), row, want):
            same(f"sample {i + 1}, {name}", format(value, ".3f"), s)

    section("Sequence numbers")
    right = all(ambiguous(m, ws, wr) == (ws + wr > m)
                for m in range(2, 17) for ws in range(1, 17) for wr in range(1, ws + 1))
    require("numbers clash exactly when Ws + Wr > M, for M and Ws to 16", right)
    same("one-bit protocol, frame lost, then ACK lost",
         one_bit_trace([("lost", "ok"), ("ok", "lost"), ("ok", "ok"), ("ok", "ok"), ("ok", "ok")]), "0 1 2")
    same("frames delivered when a frame number slips",
         one_bit_trace([("ok", "lost"), ("flip", "ok"), ("ok", "ok"), ("ok", "ok"), ("ok", "ok")]), "0 0 0 1 2")
    same("frames delivered when a reply number slips",
         one_bit_trace([("ok", "ok"), ("bad", "flip"), ("ok", "ok"), ("ok", "ok"), ("ok", "ok")]), "0 3 4")
    same("number bits for go-back-N with W = 11", bits_for(11 + 1), "4")
    same("number bits for selective repeat with W = 11", bits_for(22), "5")
    same("number bits for selective repeat with W = 22", bits_for(44), "6")
    same("5G NR, 12-bit numbers, half the space", 2 ** 11, "2048")
    same("5G NR, 18-bit numbers, half the space", 2 ** 17, "131072")
    same("TCP, seconds to use 2^32 bytes at 10 Gbit/s", g(2 ** 32 * 8 / 1e10, 4), "3.436")
    same("TCP, hours to use 2^32 bytes at 1 Mbit/s", g(2 ** 32 * 8 / 1e6 / 3600, 4), "9.544")

    section("Go-back-N with a timer")
    for tau, s1, s2 in ((10, "2.1569", "0.44878"), (15, "2.6828", "0.36081"), (20, "3.2087", "0.30168"), (50, "6.364", "0.15211")):
        same(f"timer {tau} ms, slots per delivered frame", g(1 / go_back_n(P, tau)), s1)
        same(f"timer {tau} ms, efficiency", g(go_back_n(P, tau) * share), s2)

    section("Finite windows, 100,000 slots, damage drawn with seed 52")
    bad = independent(P, 52)
    same("damaged slots", sum(bad), "9363")
    table = ((1, "0.0823", "0.0827", "0.0827"), (2, "0.1645", "0.1557", "0.1565"), (4, "0.3290", "0.2738", "0.2827"),
             (8, "0.6581", "0.4174", "0.4893"), (11, "0.9048", "0.4689", "0.6142"), (16, "0.9048", "0.4689", "0.7472"),
             (22, "0.9048", "0.4689", "0.8623"), (32, "0.9048", "0.4689", "0.9029"), (64, "0.9048", "0.4689", "0.9063"))
    for w, s1, s2, s3 in table:
        bound = min(1, w / (1 + A)) * (1 - P)
        same(f"window {w}, bound (1 - P) min(1, W/(1 + a))", format(bound, ".4f"), s1)
        same(f"window {w}, go-back-N simulated", format(simulate_gbn(bad, w, A, A), ".4f"), s2)
        same(f"window {w}, selective repeat simulated", format(simulate_sr(bad, w, A), ".4f"), s3)
    same("go-back-N, W = 11 or more, theorem", format(go_back_n(P, A), ".4f"), "0.4636")
    same("stop-and-wait, theorem", format(stop_and_wait(P, A, A), ".4f"), "0.0823")

    section("Lost acknowledgments in go-back-N, W = 16, ACK losses with seed 53")
    rng = random.Random(53)
    draws = [rng.random() for _ in range(SLOTS)]
    for q, row in ((0.01, ("0.4616", "0.4466", "0.4073")), (0.1, ("0.4291", "0.4428", "0.4075")), (0.3, ("0.4024", "0.4221", "0.4065"))):
        lost = [u < q for u in draws]
        for tau, s in zip((10, 11, 13), row):
            same(f"ACK loss {q}, timer {tau} slots, frames per slot",
                 format(simulate_gbn(bad, 16, A, tau, lost), ".4f"), s)
    for tau, s in ((10, "0.4636"), (11, "0.4421"), (13, "0.4045")):
        same(f"no ACK loss, timer {tau} slots, theorem", format(go_back_n(P, tau), ".4f"), s)

    section("Bursts, 100,000 slots each, seeds 520 + mean spell")
    for burst, s1, s2, s3 in ((2, "9361", "0.6100", "0.6142"), (5, "9659", "0.7854", "0.7839"),
                              (10, "8953", "0.8499", "0.8580"), (20, "9687", "0.8791", "0.8787"), (50, "10343", "0.8950", "0.8875")):
        trace = bursty(P, burst, 520 + burst)
        same(f"mean spell {burst}, damaged slots", sum(trace), s1)
        same(f"mean spell {burst}, go-back-N theorem", format(go_back_n_bursts(P, burst, A), ".4f"), s2)
        same(f"mean spell {burst}, go-back-N simulated", format(simulate_gbn(trace, 11, A, A), ".4f"), s3)
    same("theorem at the spell of independent damage, 1/(1 - P)",
         format(go_back_n_bursts(P, 1 / (1 - P), A), ".4f"), "0.4636")
    leave, enter = two_state(P, 5)
    same("mean spell 5, chance of leaving", g(leave), "0.2")
    same("mean spell 5, chance of entering", g(enter), "0.021035")
    again = P + (1 - P) * (1 - leave - enter) ** 11
    same("mean spell 5, chance the retry is damaged too", g(again), "0.15315")

    section("The best frame length, 32 check bits, round trip 10,000 bit times")
    lengths = range(33, 60_001)
    lam = -math.log(1 - P_BIT)
    root = (32 + math.sqrt(32 ** 2 + 4 * 32 / lam)) / 2
    same("selective repeat, root of the quadratic", g(root), "581.9")
    same("the short form sqrt(h/p) + h/2", g(math.sqrt(32 / P_BIT) + 16), "581.69")

    def sr(n):
        return (1 - P_BIT) ** n

    def gbn(n):
        return go_back_n(frame_error(P_BIT, n), 10_000 / n)

    def sw(n):
        return stop_and_wait(frame_error(P_BIT, n), 10_000 / n, 10_000 / n)

    for name, f, s1, s2, s3 in (("selective repeat", sr, "582", "0.89158", "0.87588"),
                                ("go-back-N", gbn, "666", "0.45267", "0.44878"),
                                ("stop-and-wait", sw, "6218", "0.20481", "0.079625")):
        best = best_length(f, 32, lengths)
        same(f"{name}, best n", best, s1)
        same(f"{name}, efficiency there", g(f(best) * (1 - 32 / best)), s2)
        same(f"{name}, efficiency at n = 1000", g(f(1000) * (1 - 32 / 1000)), s3)

    section("Accepting a corrupted frame, n = 1000")
    c = (1 - P_BIT) ** N
    year = 365.25 * 86400
    a4 = weight_four(CRC16, N)
    same("16-bit check, undetected patterns of weight 4", a4, "1275909")
    dual = dual_weights(CRC16, N)
    same("16-bit check, words of the dual code", sum(dual), "65536")
    slip16 = slip_from_dual(dual, 16, N, P_BIT)
    lead16 = a4 * P_BIT ** 4 * (1 - P_BIT) ** (N - 4)
    same("16-bit check, leading term of the slip probability", g(lead16, 4), "1.155e-10")
    same("16-bit check, slip probability s, exact", g(slip16, 4), "1.155e-10")
    same("16-bit check, residual error s/(c + s)", g(slip16 / (c + slip16), 4), "1.277e-10")
    same("the 2^-16 rule, P 2^-16", g(P / 2 ** 16, 4), "1.452e-06")
    same("the rule over the exact value, 16 bits", g(P / 2 ** 16 / slip16, 3), "1.26e+04")
    same("16-bit check, days between accepted bad frames", g(1 / (slip16 * 1000) / 86400, 4), "100.2")
    same("the 2^-16 rule, minutes between them", g(1 / (P / 2 ** 16 * 1000) / 60, 4), "11.48")
    s32 = syndromes(CRC32, N)
    seen = {s32[i] ^ s32[j] for i in range(N) for j in range(i + 1, N)}
    require("CRC-32, no undetected pattern of weight 4 or less",
            len(seen) == N * (N - 1) // 2 and not seen & set(s32) and 0 not in seen)
    a5 = weight_five(CRC32, N)
    same("CRC-32, undetected patterns of weight 5", a5, "3025")
    same("all patterns of weight 5 over 2^32", g(math.comb(N, 5) / 2 ** 32, 4), "1921")
    lead32 = a5 * P_BIT ** 5 * (1 - P_BIT) ** (N - 5)
    same("CRC-32, leading term of the slip probability", g(lead32, 4), "2.738e-17")
    tail = math.fsum(math.comb(N, w) * P_BIT ** w * (1 - P_BIT) ** (N - w) for w in range(6, 30))
    same("CRC-32, estimate of the rest, 2^-32 of the heavier patterns", g(tail / 2 ** 32, 3), "2.93e-19")
    same("CRC-32, residual error from the leading term", g(lead32 / (c + lead32), 4), "3.027e-17")
    same("the 2^-32 rule, P 2^-32", g(P / 2 ** 32, 4), "2.216e-11")
    same("the rule over the leading term, CRC-32", g(P / 2 ** 32 / lead32, 3), "8.09e+05")
    same("the 2^-32 rule, years between accepted bad frames", g(1 / (P / 2 ** 32 * 1000) / year, 3), "1.43")
    same("CRC-32, millions of years between them", g(1 / (lead32 * 1000) / year / 1e6, 3), "1.16")

    same("one garbled frame in a million, chance per frame of slipping past CRC-32", g(1e-6 / 2 ** 32, 4), "2.328e-16")
    same("that chance over the CRC-32 leading term", g(1e-6 / 2 ** 32 / lead32, 3), "8.5")

    section("Worked examples and exercises")
    same("two samples of 8 ms, SRTT, RTTVAR and RTO", " ".join(g(v) for v in timer_steps([8, 8])[1]), "8 3 20")
    sat = frame_error(1e-5, N)
    same("satellite hop, P", g(sat), "0.0099502")
    same("satellite hop, go-back-N bits for W = 481", bits_for(482), "9")
    same("satellite hop, selective repeat bits for W = 481", bits_for(962), "10")
    same("satellite hop, bound with 8-bit numbers, W = 128", g(128 / 481 * (1 - sat) * share), "0.25503")
    same("satellite hop, bound with W = 481", g((1 - sat) * share), "0.95837")
    lam5 = -math.log(1 - 1e-5)
    root5 = (48 + math.sqrt(48 ** 2 + 4 * 48 / lam5)) / 2
    same("best n for h = 48 and p = 1e-5", g(root5), "2215")
    best5 = round(root5)
    same("efficiency there", g((1 - 1e-5) ** best5 * (1 - 48 / best5)), "0.9569")
    same("efficiency at n = 12,000", g((1 - 1e-5) ** 12000 * (1 - 48 / 12000)), "0.88337")
    same("a = 40, go-back-N bits", bits_for(42), "6")
    same("a = 40, selective repeat bits", bits_for(82), "7")
    same("largest receive window for M = 8 and Ws = 6",
         max(v for v in range(1, 9) if 6 + v <= 8), "2")
    same("largest send window for M = 32 and Wr = 9",
         max(v for v in range(1, 33) if v + 9 <= 32), "23")
    same("damaged share of frames of 6218 bits", g(frame_error(1e-4, 6218), 3), "0.463")
    same("attempts for a loss below 1e-9 at P = 0.02",
         next(m for m in range(1, 50) if 0.02 ** m < 1e-9), "6")
    same("loss after that many attempts", g(0.02 ** 6, 3), "6.4e-11")
    same("loss after one fewer", g(0.02 ** 5, 3), "3.2e-09")
    same("go-back-N, P = 0.02, a = 40, timer 40", g(go_back_n(0.02, 40)), "0.54444")
    same("go-back-N, P = 0.02, a = 40, timer 80", g(go_back_n(0.02, 80)), "0.37692")
    slip3 = slip_from_dual(dual, 16, N, 1e-3)
    c3 = (1 - 1e-3) ** N
    same("16-bit check at p = 1e-3, leading term", g(a4 * 1e-3 ** 4 * (1 - 1e-3) ** 996, 4), "4.71e-07")
    same("16-bit check at p = 1e-3, exact", g(slip3, 4), "4.867e-07")
    same("clean probability at p = 1e-3", g(c3), "0.3677")
    same("residual error at p = 1e-3", g(slip3 / (c3 + slip3), 4), "1.324e-06")

    print("\nAll chapter 52 numbers reproduced.")


if __name__ == "__main__":
    main()
