/* The simulated link of "Puncturing and Tail-Biting". ch84_simulation.py compiles and runs it.
 *
 *     ch84_simulation G1 G2 M K FRAMES DECIBELS SEED
 *
 * It encodes FRAMES random messages of K bits with the feedforward encoder of memory M and octal
 * generators G1 and G2 in three ways. The truncated word starts in state 0 and stops after the
 * message, the ended word adds M zero bits, and the tail-biting word starts in the state made of
 * the last M message bits. The bits are sent as pulses of +1 for a 0 and -1 for a 1 in Gaussian
 * noise. DECIBELS is Eb/N0, so the noise of each word is set from its own rate, K/(2K) or
 * K/(2(K + M)). The three words of a message meet the same normal deviates, scaled to that noise.
 *
 * The truncated and the ended word go to the Viterbi decoder. The tail-biting word goes to the
 * exact decoder, which runs one Viterbi decoder for each start state, and to the wrap-around
 * decoder with at most LIMIT passes.
 *
 * It prints for each of the four decoders the wrong messages, the wrong message bits and the sum
 * over the messages of the squared number of wrong bits. Then it prints the messages on which
 * the wrap-around decoder stops after pass 1, 2, ..., LIMIT, the messages on which it does not
 * stop, the messages on which its answer differs from the exact one, and the stops after pass 1
 * among those, which the theorem of the chapter puts at zero.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_STATES 64
#define MAX_TICKS 256
#define LIMIT 4

static uint64_t word[4];

static uint64_t rotated(uint64_t x, int k) { return x << k | x >> (64 - k); }

/* xoshiro256++ of Blackman and Vigna, seeded with splitmix64. */
static uint64_t draw(void) {
    uint64_t out = rotated(word[0] + word[3], 23) + word[0], t = word[1] << 17;
    word[2] ^= word[0];
    word[3] ^= word[1];
    word[1] ^= word[2];
    word[0] ^= word[3];
    word[2] ^= t;
    word[3] = rotated(word[3], 45);
    return out;
}

static void seed_with(uint64_t x) {
    for (int i = 0; i < 4; i++) {
        uint64_t z = x += 0x9e3779b97f4a7c15u;
        z = (z ^ z >> 30) * 0xbf58476d1ce4e5b9u;
        z = (z ^ z >> 27) * 0x94d049bb133111ebu;
        word[i] = z ^ z >> 31;
    }
}

/* A standard normal deviate by the polar method. */
static double normal(void) {
    static int kept;
    static double spare;
    if (kept) {
        kept = 0;
        return spare;
    }
    double a, b, s;
    do {
        a = 2 * ((draw() >> 11) * 0x1p-53) - 1;
        b = 2 * ((draw() >> 11) * 0x1p-53) - 1;
        s = a * a + b * b;
    } while (s >= 1 || s == 0);
    double f = sqrt(-2 * log(s) / s);
    spare = b * f;
    kept = 1;
    return a * f;
}

static int m, states;
static int output[2 * MAX_STATES];
static uint8_t dropped[MAX_TICKS][MAX_STATES];

/* One pass of the Viterbi recursion over the ticks. A branch pays |y| for each value whose sign
 * it contradicts, and of two equal costs the branch that drops a 0 is kept. */
static void pass(const double *y, int ticks, double *now) {
    double next[MAX_STATES];
    for (int t = 0; t < ticks; t++) {
        double pay[4];
        for (int v = 0; v < 4; v++) {
            double a = v & 2 ? y[2 * t] : -y[2 * t], b = v & 1 ? y[2 * t + 1] : -y[2 * t + 1];
            pay[v] = (a > 0 ? a : 0) + (b > 0 ? b : 0);
        }
        for (int s = 0; s < states; s++) {
            int bit = s >> (m - 1), low = (s << 1) & (states - 1), high = low | 1;
            double p = now[low] + pay[output[bit << m | low]];
            double q = now[high] + pay[output[bit << m | high]];
            dropped[t][s] = q < p;
            next[s] = q < p ? q : p;
        }
        memcpy(now, next, sizeof(double) * states);
    }
}

/* The start state of the path kept at state s, whose bits go to `bits`. */
static int trace(int s, int ticks, uint8_t *bits) {
    for (int t = ticks - 1; t >= 0; t--) {
        bits[t] = s >> (m - 1);
        s = ((s << 1) & (states - 1)) | dropped[t][s];
    }
    return s;
}

static int cheapest(const double *now) {
    int best = 0;
    for (int s = 1; s < states; s++)
        if (now[s] < now[best]) best = s;
    return best;
}

static void from_state(double *now, int start) {
    for (int s = 0; s < states; s++) now[s] = s == start ? 0 : 1e9;
}

/* Bits are 0 or 1, and `state` is the register before the first tick. */
static void encode(const uint8_t *bits, int ticks, int state, uint8_t *sent) {
    for (int t = 0; t < ticks; t++) {
        int full = bits[t] << m | state;
        sent[2 * t] = output[full] >> 1;
        sent[2 * t + 1] = output[full] & 1;
        state = full >> 1;
    }
}

static int last_bits(const uint8_t *bits, int k) {
    int s = 0;
    for (int i = 0; i < m; i++) s = s << 1 | bits[k - 1 - i];
    return s;
}

static double cost(const double *y, const uint8_t *sent, int n) {
    double sum = 0;
    for (int i = 0; i < n; i++)
        if ((y[i] < 0) != sent[i]) sum += fabs(y[i]);
    return sum;
}

int main(int argc, char **argv) {
    if (argc != 8) return 2;
    int g1 = strtol(argv[1], 0, 8), g2 = strtol(argv[2], 0, 8);
    m = atoi(argv[3]);
    states = 1 << m;
    int k = atoi(argv[4]);
    long frames = atol(argv[5]);
    double ratio = pow(10, atof(argv[6]) / 10);
    seed_with(strtoull(argv[7], 0, 10));
    if (states > MAX_STATES || k + m > MAX_TICKS || k < m) return 2;
    for (int r = 0; r < 2 * states; r++)
        output[r] = __builtin_parity(r & g1) << 1 | __builtin_parity(r & g2);
    double open_noise = sqrt(1 / ratio), ended_noise = sqrt((k + m) / (k * ratio));

    long wrong[4] = {0}, bad_bits[4] = {0}, squares[4] = {0};
    long stops[LIMIT + 1] = {0}, differ = 0, differ_first = 0;
    for (long f = 0; f < frames; f++) {
        uint8_t message[MAX_TICKS] = {0}, answer[4][MAX_TICKS];
        uint8_t cut[2 * MAX_TICKS], bitten[2 * MAX_TICKS], sent[2 * MAX_TICKS];
        double z[2 * MAX_TICKS], y[2 * MAX_TICKS], now[MAX_STATES];
        for (int t = 0; t < k; t++) message[t] = draw() >> 63;
        for (int i = 0; i < 2 * (k + m); i++) z[i] = normal();
        encode(message, k + m, 0, cut);
        encode(message, k, last_bits(message, k), bitten);

        for (int i = 0; i < 2 * k; i++) y[i] = (cut[i] ? -1 : 1) + open_noise * z[i];
        from_state(now, 0);
        pass(y, k, now);
        trace(cheapest(now), k, answer[0]);

        for (int i = 0; i < 2 * (k + m); i++) y[i] = (cut[i] ? -1 : 1) + ended_noise * z[i];
        from_state(now, 0);
        pass(y, k + m, now);
        trace(0, k + m, answer[1]);

        for (int i = 0; i < 2 * k; i++) y[i] = (bitten[i] ? -1 : 1) + open_noise * z[i];
        double least = 1e9;
        for (int s = 0; s < states; s++) {
            from_state(now, s);
            pass(y, k, now);
            if (now[s] < least) {
                least = now[s];
                trace(s, k, answer[2]);
            }
        }

        double held = 1e9;
        int stop = 0;
        for (int s = 0; s < states; s++) now[s] = 0;
        for (int p = 1; p <= LIMIT && !stop; p++) {
            uint8_t path[MAX_TICKS], other[MAX_TICKS];
            pass(y, k, now);
            int end = cheapest(now);
            if (trace(end, k, path) == end) {
                memcpy(answer[3], path, k);
                stop = p;
                break;
            }
            for (int s = 0; s < states; s++) {
                if (trace(s, k, other) != s) continue;
                encode(other, k, s, sent);
                double c = cost(y, sent, 2 * k);
                if (c < held) {
                    held = c;
                    memcpy(answer[3], other, k);
                }
            }
            if (p == LIMIT && held == 1e9) memcpy(answer[3], path, k);
        }
        stops[stop ? stop - 1 : LIMIT]++;
        if (memcmp(answer[2], answer[3], k)) {
            differ++;
            differ_first += stop == 1;
        }

        for (int d = 0; d < 4; d++) {
            long errors = 0;
            for (int t = 0; t < k; t++) errors += answer[d][t] != message[t];
            wrong[d] += errors > 0;
            bad_bits[d] += errors;
            squares[d] += errors * errors;
        }
    }
    for (int d = 0; d < 4; d++) printf("%ld %ld %ld ", wrong[d], bad_bits[d], squares[d]);
    for (int p = 0; p <= LIMIT; p++) printf("%ld ", stops[p]);
    printf("%ld %ld\n", differ, differ_first);
    return 0;
}
