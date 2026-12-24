/* The simulated link of "Viterbi Decoder Architecture". ch86_simulation.py compiles and runs it.
 *
 *     ch86_simulation G1 G2 M K FRAMES DECIBELS SEED TOP STEP [TOP STEP ...]
 *
 * It sends FRAMES random messages of K bits through the feedforward encoder with memory M and
 * octal generators G1 and G2, each followed by M zero bits, as pulses of +1 for a 0 and -1 for
 * a 1, and adds Gaussian noise. DECIBELS is Eb/N0, with the energy of the tail charged to the K
 * message bits. The link, the noise and the decoder are those of ch83_simulation.c.
 *
 * Decoder 0 takes the received values as they are. Every pair TOP STEP adds a decoder that meets
 * the same noise through a uniform quantizer. A positive TOP gives the levels -TOP to TOP, and y
 * goes to the nearest multiple of STEP. A negative TOP gives the 2|TOP| odd levels -(2|TOP|-1) to
 * 2|TOP|-1, and |y| goes to 2 floor(|y| / STEP) + 1. Values beyond the last level take that level.
 *
 * For each decoder it prints the wrong messages, the wrong message bits, the sum over the messages
 * of the squared number of wrong bits, and the sum of the products of that number with the number
 * of bits that decoder 0 got wrong in the same message.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define MAX_STATES 64
#define MAX_TICKS 2048
#define MAX_DECODERS 16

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

static int m, states, ticks;
static int output[2 * MAX_STATES];
static uint8_t dropped[MAX_TICKS][MAX_STATES];

/* The cheapest path from state 0 to state 0. A branch pays |y| for each value whose sign it
 * contradicts. The m newest bits are the state, newest on the left, and of two equal costs
 * the branch that drops a 0 is kept. Rounded values are small whole numbers, so their sums are
 * exact here. */
static void decode(const double *y, uint8_t *answer) {
    double now[MAX_STATES], next[MAX_STATES];
    int mask = states - 1;
    for (int s = 0; s < states; s++) now[s] = s ? 1e12 : 0;
    for (int t = 0; t < ticks; t++) {
        double zero0 = y[2 * t] < 0 ? -y[2 * t] : 0, one0 = y[2 * t] > 0 ? y[2 * t] : 0;
        double zero1 = y[2 * t + 1] < 0 ? -y[2 * t + 1] : 0, one1 = y[2 * t + 1] > 0 ? y[2 * t + 1] : 0;
        double cost[4] = {zero0 + zero1, zero0 + one1, one0 + zero1, one0 + one1};
        for (int s = 0; s < states; s++) {
            double a = now[2 * s & mask] + cost[output[2 * s]];
            double b = now[(2 * s | 1) & mask] + cost[output[2 * s | 1]];
            dropped[t][s] = b < a;
            next[s] = b < a ? b : a;
        }
        for (int s = 0; s < states; s++) now[s] = next[s];
    }
    int s = 0;
    for (int t = ticks - 1; t >= 0; t--) {
        answer[t] = s >> (m - 1) & 1;
        s = (2 * s | dropped[t][s]) & mask;
    }
}

static double quantized(double y, int top, double step) {
    double size = fabs(y), level;
    if (top > 0) {
        level = floor(size / step + 0.5);
        if (level > top) level = top;
    } else {
        level = floor(size / step);
        if (level > -top - 1) level = -top - 1;
        level = 2 * level + 1;
    }
    return y < 0 ? -level : level;
}

int main(int argc, char **argv) {
    int decoders = (argc - 8) / 2 + 1;
    if (argc < 8 || argc % 2 || decoders > MAX_DECODERS) return 2;
    int g1 = strtol(argv[1], 0, 8), g2 = strtol(argv[2], 0, 8);
    m = atoi(argv[3]);
    int k = atoi(argv[4]);
    long frames = atol(argv[5]);
    seed_with(strtoull(argv[7], 0, 10));
    int top[MAX_DECODERS] = {0};
    double step[MAX_DECODERS] = {0};
    for (int d = 1; d < decoders; d++) {
        top[d] = atoi(argv[6 + 2 * d]);
        step[d] = atof(argv[7 + 2 * d]);
    }
    states = 1 << m;
    ticks = k + m;
    if (states > MAX_STATES || ticks > MAX_TICKS) return 2;
    for (int w = 0; w < 2 * states; w++)
        output[w] = 2 * __builtin_parity(w & g1) | __builtin_parity(w & g2);
    double rate = k / (2.0 * ticks), sigma = 1 / sqrt(2 * rate * pow(10, atof(argv[6]) / 10));
    long wrong[MAX_DECODERS] = {0}, bits[MAX_DECODERS] = {0}, squares[MAX_DECODERS] = {0};
    long products[MAX_DECODERS] = {0};
    static uint8_t message[MAX_TICKS], answer[MAX_TICKS];
    static double y[2 * MAX_TICKS], rounded[2 * MAX_TICKS];
    for (long f = 0; f < frames; f++) {
        uint64_t pool = 0;
        for (int t = 0, s = 0; t < ticks; t++) {
            if (t % 64 == 0) pool = draw();
            message[t] = t < k ? pool >> (t % 64) & 1 : 0;
            int w = message[t] << m | s, pair = output[w];
            s = w >> 1;
            for (int i = 0; i < 2; i++)
                y[2 * t + i] = (pair >> (1 - i) & 1 ? -1 : 1) + sigma * normal();
        }
        long first = 0;
        for (int d = 0; d < decoders; d++) {
            if (d)
                for (int i = 0; i < 2 * ticks; i++) rounded[i] = quantized(y[i], top[d], step[d]);
            decode(d ? rounded : y, answer);
            long count = 0;
            for (int t = 0; t < ticks; t++) count += answer[t] ^ message[t];
            if (d == 0) first = count;
            wrong[d] += count > 0;
            bits[d] += count;
            squares[d] += count * count;
            products[d] += count * first;
        }
    }
    for (int d = 0; d < decoders; d++)
        printf("%s%ld %ld %ld %ld", d ? " " : "", wrong[d], bits[d], squares[d], products[d]);
    printf("\n");
    return 0;
}
