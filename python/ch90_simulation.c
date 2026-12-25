/* The simulated link of "Lab: Viterbi Design Space". ch90_simulation.py compiles and runs it.
 *
 *     ch90_simulation steps FRAMES DECIBELS SEED
 *     ch90_simulation space FRAMES DECIBELS SEED S2 S3 S4 S5
 *     ch90_simulation dump  FRAMES DECIBELS SEED S2 S3 S4 S5
 *
 * The link, its generator and its messages of 1,000 bits with six zero bits after them are those of
 * ch89_simulation.c: the generators 171 and 133, pulses of size 1, messages without a gap, Gaussian
 * noise, and DECIBELS as Eb/N0 with the energy of the tail charged to the message bits.
 *
 * A received value of q bits has the levels -A to A with A = 2^(q-1) - 1. The size of a sample is
 * divided by the step, rounded to the nearest whole number and limited to A. S2 to S5 are the steps of
 * 2, 3, 4 and 5 bits, in hundredths. Metrics are whole numbers without a limit, and the first six ticks
 * of a block keep the branch that drops a 0, so that every path starts in state 0.
 *
 * steps  counts the wrong message bits for eight steps of each width, with one trace for each block that
 *        starts in state 0 at its end. A line holds the width, the step in hundredths, the wrong bits
 *        and the sum over the messages of their squares. All steps meet the same noise, and the sums
 *        of the products of the wrong bits of a message with those of the other steps follow.
 * space  decodes with 21 decoders: 0 has unrounded values and the whole trace. For each width follow
 *        the whole trace and then the depths 32, 48, 64 and 96. A trace of depth D starts in state 0 at
 *        the last tick of a group of D ticks, counted over the whole stream, gives the bits of the group
 *        before, and is thus D to 2 D - 1 ticks long. At the end of a block it starts there. A line for each
 *        decoder holds the wrong messages, bits and events, and 21 sums of products of the wrong bits
 *        of a message with those of every decoder. An event is a run of wrong bits in which fewer than
 *        six right bits separate two wrong ones.
 * dump   prints a line for each tick: for each width the two levels and the bits of the four depths.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define STATES 64
#define BITS 1000
#define TICKS 1006
#define WIDTHS 4
#define DEPTHS 4
#define TRIED 8
#define DECODERS (1 + WIDTHS * (1 + DEPTHS))

static const int depth[DEPTHS] = {32, 48, 64, 96};
static const int tried[WIDTHS][TRIED] = {{70, 75, 80, 85, 90, 95, 100, 105},
                                         {30, 35, 40, 45, 50, 55, 60, 65},
                                         {15, 18, 21, 24, 27, 30, 33, 36},
                                         {7, 8, 10, 12, 14, 16, 18, 20}};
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
static uint8_t dropped[TICKS][STATES], message[TICKS];
static double y[2 * TICKS];
static int level[2 * TICKS];

static void forward_unrounded(void) {
    double now[STATES] = {0}, next[STATES];
    for (int t = 0; t < TICKS; t++) {
        double a0 = y[2 * t], a1 = y[2 * t + 1];
        double cost[4] = {fmax(0, -a0) + fmax(0, -a1), fmax(0, -a0) + fmax(0, a1),
                          fmax(0, a0) + fmax(0, -a1), fmax(0, a0) + fmax(0, a1)};
        for (int s = 0; s < STATES; s++) {
            double a = now[2 * s % STATES] + cost[output[2 * s]];
            double b = now[2 * s % STATES + 1] + cost[output[2 * s + 1]];
            int d = t >= 6 && b < a;
            dropped[t][s] = d;
            next[s] = d ? b : a;
        }
        memcpy(now, next, sizeof now);
    }
}

static void forward_levels(void) {
    int now[STATES] = {0}, next[STATES];
    for (int t = 0; t < TICKS; t++) {
        int a0 = level[2 * t], a1 = level[2 * t + 1];
        int zero0 = a0 < 0 ? -a0 : 0, one0 = a0 > 0 ? a0 : 0, zero1 = a1 < 0 ? -a1 : 0, one1 = a1 > 0 ? a1 : 0;
        int cost[4] = {zero0 + zero1, zero0 + one1, one0 + zero1, one0 + one1};
        for (int s = 0; s < STATES; s++) {
            int a = now[2 * s % STATES] + cost[output[2 * s]];
            int b = now[2 * s % STATES + 1] + cost[output[2 * s + 1]];
            int d = t >= 6 && b < a;
            dropped[t][s] = d;
            next[s] = d ? b : a;
        }
        memcpy(now, next, sizeof now);
    }
}

static void whole(uint8_t *answer) {
    for (int t = TICKS - 1, s = 0; t >= 0; t--) {
        answer[t] = s >> 5;
        s = (2 * s | dropped[t][s]) % STATES;
    }
}

/* The first tick of the block is tick from of the stream. */
static void in_groups(int size, long from, uint8_t *answer) {
    for (int t = 0; t < TICKS;) {
        int group = (int)(size - (from + t) % size);   /* ticks of the group from t on */
        int stop = t + group < TICKS ? t + group : TICKS;
        int start = t + group + size - 1;              /* the last tick of the next group */
        if (start > TICKS - 1) start = TICKS - 1;
        for (int u = start, s = 0; u >= t; u--) {
            if (u < stop) answer[u] = s >> 5;
            s = (2 * s | dropped[u][s]) % STATES;
        }
        t = stop;
    }
}

static long errors(const uint8_t *answer, long *events) {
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

static void round_all(int width, double step) {
    double top = (1 << (width - 1)) - 1;
    for (int i = 0; i < 2 * TICKS; i++) {
        double size = floor(fabs(y[i]) / step + 0.5);
        if (size > top) size = top;
        level[i] = (int)(y[i] < 0 ? -size : size);
    }
}

static void send(double sigma) {
    uint64_t pool = 0;
    for (int t = 0, s = 0; t < TICKS; t++) {
        if (t % 64 == 0) pool = draw();
        message[t] = t < BITS ? pool >> (t % 64) & 1 : 0;
        int w = message[t] << 6 | s;
        s = w >> 1;
        for (int i = 0; i < 2; i++) y[2 * t + i] = (output[w] >> (1 - i) & 1 ? -1 : 1) + sigma * normal();
    }
}

int main(int argc, char **argv) {
    if (argc < 5) return 2;
    int steps = !strcmp(argv[1], "steps"), dump = !strcmp(argv[1], "dump");
    if (!steps && argc < 9) return 2;
    long frames = atol(argv[2]);
    seed_with(strtoull(argv[4], 0, 10));
    for (int w = 0; w < 2 * STATES; w++)
        output[w] = 2 * __builtin_parity(w & 0171) | __builtin_parity(w & 0133);
    double sigma = 1 / sqrt(2 * (BITS / (2.0 * TICKS)) * pow(10, atof(argv[3]) / 10));

    if (steps) {
        static long products[WIDTHS][TRIED][TRIED], bits[WIDTHS][TRIED];
        for (long f = 0; f < frames; f++) {
            send(sigma);
            for (int q = 0; q < WIDTHS; q++) {
                long count[TRIED], events = 0;
                for (int i = 0; i < TRIED; i++) {
                    uint8_t answer[TICKS];
                    round_all(q + 2, tried[q][i] / 100.0);
                    forward_levels();
                    whole(answer);
                    count[i] = errors(answer, &events);
                    bits[q][i] += count[i];
                }
                for (int i = 0; i < TRIED; i++)
                    for (int j = 0; j < TRIED; j++) products[q][i][j] += count[i] * count[j];
            }
        }
        for (int q = 0; q < WIDTHS; q++)
            for (int i = 0; i < TRIED; i++) {
                printf("%d %d %ld", q + 2, tried[q][i], bits[q][i]);
                for (int j = 0; j < TRIED; j++) printf(" %ld", products[q][i][j]);
                printf("\n");
            }
        return 0;
    }

    static long wrong[DECODERS], bits[DECODERS], events[DECODERS], products[DECODERS][DECODERS];
    static uint8_t answer[DECODERS][TICKS];
    static int8_t kept[WIDTHS][2 * TICKS];
    for (long f = 0; f < frames; f++) {
        long from = f * TICKS, count[DECODERS];
        send(sigma);
        if (!dump) {
            forward_unrounded();
            whole(answer[0]);
        }
        for (int q = 0; q < WIDTHS; q++) {
            int d = 1 + q * (1 + DEPTHS);
            round_all(q + 2, atoi(argv[5 + q]) / 100.0);
            for (int i = 0; i < 2 * TICKS; i++) kept[q][i] = (int8_t)level[i];
            forward_levels();
            whole(answer[d]);
            for (int k = 0; k < DEPTHS; k++) in_groups(depth[k], from, answer[d + 1 + k]);
        }
        if (dump) {
            for (int t = 0; t < TICKS; t++) {
                for (int q = 0; q < WIDTHS; q++) {
                    printf("%d %d ", kept[q][2 * t], kept[q][2 * t + 1]);
                    for (int k = 0; k < DEPTHS; k++) printf("%d ", answer[2 + q * (1 + DEPTHS) + k][t]);
                }
                printf("%d\n", message[t]);
            }
            continue;
        }
        for (int d = 0; d < DECODERS; d++) {
            count[d] = errors(answer[d], &events[d]);
            wrong[d] += count[d] > 0;
            bits[d] += count[d];
        }
        for (int d = 0; d < DECODERS; d++)
            for (int e = 0; e < DECODERS; e++) products[d][e] += count[d] * count[e];
    }
    if (dump) return 0;
    for (int d = 0; d < DECODERS; d++) {
        printf("%ld %ld %ld", wrong[d], bits[d], events[d]);
        for (int e = 0; e < DECODERS; e++) printf(" %ld", products[d][e]);
        printf("\n");
    }
    return 0;
}
