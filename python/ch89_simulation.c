/* The simulated link of "Project: A Viterbi Decoder". ch89_simulation.py compiles and runs it.
 *
 *     ch89_simulation FRAMES DECIBELS SEED [dump]
 *
 * It sends FRAMES random messages of 1,000 bits through the encoder with generators 171 and 133,
 * each followed by six zero bits, one after the other without a gap, as pulses of +1 for a 0 and
 * -1 for a 1, and adds Gaussian noise. DECIBELS is Eb/N0, with the energy of the tail charged to
 * the message bits. The link and its generator are those of ch86_simulation.c.
 *
 * Three decoders meet the same noise, and all of them know that a block starts and ends in state 0.
 *
 * decoder 0   unrounded values, trace from the end of the block
 * decoder 1   values rounded to the fifteen levels -7 to 7 with step 0.24, trace from the end
 * decoder 2   the circuit: the same rounded values, path metrics modulo 256, and traces that start
 *             in state 0 at the last tick of every group of 64 ticks, counted over the whole stream
 *
 * The first line holds for each decoder the wrong messages, the wrong message bits, the error events
 * and the sum over the messages of the squared number of wrong bits. An event is a run of wrong bits
 * in which fewer than six right bits separate two wrong ones. Then come the sums of the squared
 * differences of the wrong bits of a message, for decoders 0 and 1, 1 and 2, and 0 and 2.
 * The second and the third line hold the wrong bits of decoders 1 and 2 by the place of the tick in
 * its group of 64, over all ticks that have a whole trace of 64 or more ticks inside their block.
 * The fourth line holds the wrong bits of decoder 2 by the place of the bit in its message.
 *
 * With dump it prints instead one line for each tick, with the two rounded values, the message bit
 * and the bit of decoder 2.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define STATES 64
#define BITS 1000
#define TICKS 1006
#define DEPTH 64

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

static int output[2 * STATES];
static uint8_t dropped[TICKS][STATES];

/* Decoders 0 and 1: the cheapest path from state 0 to state 0, whose metrics have no limit. */
static void whole(const double *y, uint8_t *answer) {
    double now[STATES], next[STATES];
    for (int s = 0; s < STATES; s++) now[s] = s ? 1e12 : 0;
    for (int t = 0; t < TICKS; t++) {
        double a0 = y[2 * t], a1 = y[2 * t + 1];
        double cost[4] = {fmax(0, -a0) + fmax(0, -a1), fmax(0, -a0) + fmax(0, a1),
                          fmax(0, a0) + fmax(0, -a1), fmax(0, a0) + fmax(0, a1)};
        for (int s = 0; s < STATES; s++) {
            double a = now[2 * s % STATES] + cost[output[2 * s]];
            double b = now[2 * s % STATES + 1] + cost[output[2 * s + 1]];
            dropped[t][s] = b < a;
            next[s] = b < a ? b : a;
        }
        for (int s = 0; s < STATES; s++) now[s] = next[s];
    }
    for (int t = TICKS - 1, s = 0; t >= 0; t--) {
        answer[t] = s >> 5;
        s = (2 * s | dropped[t][s]) % STATES;
    }
}

/* Decoder 2. The first tick of the block is tick from of the stream, and the metrics go on from the
 * block before. The first six ticks keep the branch that drops a 0. */
static void circuit(const int8_t *y, long from, uint8_t *metrics, uint8_t *answer) {
    uint8_t next[STATES];
    for (int t = 0; t < TICKS; t++) {
        int a0 = y[2 * t], a1 = y[2 * t + 1];
        int zero0 = a0 < 0 ? -a0 : 0, one0 = a0 > 0 ? a0 : 0, zero1 = a1 < 0 ? -a1 : 0, one1 = a1 > 0 ? a1 : 0;
        uint8_t cost[4] = {zero0 + zero1, zero0 + one1, one0 + zero1, one0 + one1};
        for (int s = 0; s < STATES; s++) {
            uint8_t a = metrics[2 * s % STATES] + cost[output[2 * s]];
            uint8_t b = metrics[2 * s % STATES + 1] + cost[output[2 * s + 1]];
            uint8_t gap = b - a;
            dropped[t][s] = t >= 6 && gap >> 7;
            next[s] = dropped[t][s] ? b : a;
        }
        for (int s = 0; s < STATES; s++) metrics[s] = next[s];
    }
    for (int t = 0; t < TICKS;) {
        int group = (int)(DEPTH - (from + t) % DEPTH);   /* ticks of the group from t on */
        int stop = t + group < TICKS ? t + group : TICKS;
        int start = t + group + DEPTH - 1;               /* the last tick of the next group */
        if (start > TICKS - 1) start = TICKS - 1;
        for (int u = start, s = 0; u >= t; u--) {
            if (u < stop) answer[u] = s >> 5;
            s = (2 * s | dropped[u][s]) % STATES;
        }
        t = stop;
    }
}

static long errors(const uint8_t *answer, const uint8_t *message, long *events) {
    long count = 0;
    int before = -7;
    for (int t = 0; t < TICKS; t++)
        if (answer[t] != message[t]) {
            *events += t - before > 6;
            before = t;
            count++;
        }
    return count;
}

int main(int argc, char **argv) {
    if (argc < 4) return 2;
    long frames = atol(argv[1]);
    int dump = argc > 4;
    seed_with(strtoull(argv[3], 0, 10));
    for (int w = 0; w < 2 * STATES; w++)
        output[w] = 2 * __builtin_parity(w & 0171) | __builtin_parity(w & 0133);
    double sigma = 1 / sqrt(2 * (BITS / (2.0 * TICKS)) * pow(10, atof(argv[2]) / 10));
    long wrong[3] = {0}, bits[3] = {0}, events[3] = {0}, squares[3] = {0}, pairs[3] = {0};
    long place1[DEPTH] = {0}, place2[DEPTH] = {0};
    static long along[BITS];
    static uint8_t message[TICKS], answer[3][TICKS], metrics[STATES];
    static double y[2 * TICKS], rounded[2 * TICKS];
    static int8_t level[2 * TICKS];
    for (long f = 0; f < frames; f++) {
        uint64_t pool = 0;
        long from = f * TICKS;
        for (int t = 0, s = 0; t < TICKS; t++) {
            if (t % 64 == 0) pool = draw();
            message[t] = t < BITS ? pool >> (t % 64) & 1 : 0;
            int w = message[t] << 6 | s;
            s = w >> 1;
            for (int i = 0; i < 2; i++) {
                double x = (output[w] >> (1 - i) & 1 ? -1 : 1) + sigma * normal();
                double size = floor(fabs(x) / 0.24 + 0.5);
                if (size > 7) size = 7;
                y[2 * t + i] = x;
                rounded[2 * t + i] = x < 0 ? -size : size;
                level[2 * t + i] = (int8_t)rounded[2 * t + i];
            }
        }
        circuit(level, from, metrics, answer[2]);
        if (dump) {
            for (int t = 0; t < TICKS; t++)
                printf("%d %d %d %d\n", level[2 * t], level[2 * t + 1], message[t], answer[2][t]);
            continue;
        }
        whole(y, answer[0]);
        whole(rounded, answer[1]);
        long count[3];
        for (int d = 0; d < 3; d++) {
            count[d] = errors(answer[d], message, &events[d]);
            wrong[d] += count[d] > 0;
            bits[d] += count[d];
            squares[d] += count[d] * count[d];
        }
        pairs[0] += (count[0] - count[1]) * (count[0] - count[1]);
        pairs[1] += (count[1] - count[2]) * (count[1] - count[2]);
        pairs[2] += (count[0] - count[2]) * (count[0] - count[2]);
        for (int t = 0; t < BITS; t++) {
            int place = (int)((from + t) % DEPTH);
            along[t] += answer[2][t] != message[t];
            if (t + 2 * DEPTH - 1 - place < TICKS - 1) {
                place1[place] += answer[1][t] != message[t];
                place2[place] += answer[2][t] != message[t];
            }
        }
    }
    if (dump) return 0;
    for (int d = 0; d < 3; d++) printf("%ld %ld %ld %ld ", wrong[d], bits[d], events[d], squares[d]);
    printf("%ld %ld %ld\n", pairs[0], pairs[1], pairs[2]);
    for (int i = 0; i < DEPTH; i++) printf("%ld%c", place1[i], i < DEPTH - 1 ? ' ' : '\n');
    for (int i = 0; i < DEPTH; i++) printf("%ld%c", place2[i], i < DEPTH - 1 ? ' ' : '\n');
    for (int i = 0; i < BITS; i++) printf("%ld%c", along[i], i < BITS - 1 ? ' ' : '\n');
    return 0;
}
