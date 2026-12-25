/* The simulation behind chapter 91 of Error Correction Coding, "BCJR and MAP Decoding".
 *
 * Random messages are encoded by a rate-1/2 convolutional encoder and ended by a tail of zeros,
 * so the noise level is set from the energy of the message bits and the tail together. Each word
 * is sent as +1 and -1 through Gaussian noise. The Viterbi decoder and the BCJR decoder read the
 * same received values, as doubles without quantization, or with HARD = 1 only their signs, which
 * is a binary symmetric channel. With LATE = 1 a second BCJR decoder reads the same values but is
 * told half of the true noise variance.
 *
 * Usage: ch91_simulation G1 G2 M K MESSAGES DECIBELS SEED HARD LATE, with octal generators.
 * The first line printed holds, for the Viterbi decoder and then the BCJR decoder, the wrong
 * messages, the wrong bits and the sum of the squared counts of wrong bits, then the messages
 * that only the first decoder and only the second gets wrong, and the sum of the squared
 * differences of the two counts of wrong bits. Two more lines, for the BCJR decoder with the
 * true and with the halved variance, hold ten groups of message bits by the computed probability
 * of a 1, each as bits, ones among them and the sum of the computed probabilities.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define MAX_STATES 64
#define MAX_TICKS 2048
#define GROUPS 10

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

static int m, k, states, ticks;
static int output[2 * MAX_STATES];
static uint8_t dropped[MAX_TICKS][MAX_STATES];
static double before[MAX_TICKS + 1][MAX_STATES];

/* The Viterbi algorithm as in chapter 83: the cheapest path from state 0 to state 0, where a
 * branch pays |y| for each value whose sign it contradicts, and of two equal costs the branch
 * that drops a 0 is kept. */
static void viterbi(const double *y, uint8_t *answer) {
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

/* The weights of the four output pairs at tick t. Only their ratios matter, so each value y
 * weighs exp(half y) for a 0 and exp(-half y) for a 1. */
static void weigh(const double *y, int t, double half, double *weight) {
    double u = exp(half * y[2 * t]), v = exp(half * y[2 * t + 1]);
    weight[0] = u * v;
    weight[1] = u / v;
    weight[2] = v / u;
    weight[3] = 1 / (u * v);
}

/* The probability of a 1 for each message bit. The branch with register w = bit, state leaves
 * the state w mod 2^m for the state w div 2. In the tail only the branches with bit 0 exist.
 * The numbers of each tick are divided by their sum. */
static void bcjr(const double *y, double half, double *ones) {
    double after[MAX_STATES], next[MAX_STATES], weight[4], sum;
    for (int s = 0; s < states; s++) before[0][s] = s == 0;
    for (int t = 0; t < ticks; t++) {
        weigh(y, t, half, weight);
        for (int s = 0; s < states; s++) next[s] = 0;
        for (int w = 0; w < (t < k ? 2 * states : states); w++)
            next[w >> 1] += before[t][w & (states - 1)] * weight[output[w]];
        sum = 0;
        for (int s = 0; s < states; s++) sum += next[s];
        for (int s = 0; s < states; s++) before[t + 1][s] = next[s] / sum;
    }
    for (int s = 0; s < states; s++) after[s] = s == 0;
    for (int t = ticks - 1; t >= 0; t--) {
        double part[2] = {0, 0};
        weigh(y, t, half, weight);
        for (int s = 0; s < states; s++) next[s] = 0;
        for (int w = 0; w < (t < k ? 2 * states : states); w++) {
            double v = weight[output[w]] * after[w >> 1];
            next[w & (states - 1)] += v;
            part[w >> m] += before[t][w & (states - 1)] * v;
        }
        if (t < k) ones[t] = part[1] / (part[0] + part[1]);
        sum = 0;
        for (int s = 0; s < states; s++) sum += next[s];
        for (int s = 0; s < states; s++) after[s] = next[s] / sum;
    }
}

int main(int argc, char **argv) {
    if (argc != 10) return 2;
    int g1 = strtol(argv[1], 0, 8), g2 = strtol(argv[2], 0, 8);
    m = atoi(argv[3]);
    k = atoi(argv[4]);
    long messages = atol(argv[5]);
    double decibels = atof(argv[6]);
    seed_with(strtoull(argv[7], 0, 10));
    int hard = atoi(argv[8]), late = atoi(argv[9]);
    states = 1 << m;
    ticks = k + m;
    if (states > MAX_STATES || ticks > MAX_TICKS) return 2;
    for (int w = 0; w < 2 * states; w++)
        output[w] = __builtin_parity(w & g1) << 1 | __builtin_parity(w & g2);
    double rate = (double)k / (2 * ticks), sigma = 1 / sqrt(2 * rate * pow(10, decibels / 10));
    double flip = erfc(1 / (sigma * sqrt(2))) / 2;
    double half = hard ? log((1 - flip) / flip) / 2 : 1 / (sigma * sigma);
    static uint8_t message[MAX_TICKS], answer[MAX_TICKS];
    static double y[2 * MAX_TICKS], ones[2][MAX_TICKS];
    long wrong[2] = {0}, bits[2] = {0}, squares[2] = {0}, only[2] = {0}, apart = 0;
    long held[2][GROUPS] = {{0}}, set[2][GROUPS] = {{0}};
    double said[2][GROUPS] = {{0}};
    for (long f = 0; f < messages; f++) {
        uint64_t pool = 0;
        for (int t = 0, s = 0; t < ticks; t++) {
            if (t % 64 == 0) pool = draw();
            message[t] = t < k ? pool >> (t % 64) & 1 : 0;
            int w = message[t] << m | s, pair = output[w];
            s = w >> 1;
            for (int i = 0; i < 2; i++) {
                double v = (pair >> (1 - i) & 1 ? -1 : 1) + sigma * normal();
                y[2 * t + i] = hard ? (v < 0 ? -1 : 1) : v;
            }
        }
        long count[2] = {0, 0};
        viterbi(y, answer);
        bcjr(y, half, ones[0]);
        if (late) bcjr(y, 2 * half, ones[1]);
        for (int t = 0; t < k; t++) {
            count[0] += answer[t] ^ message[t];
            count[1] += (ones[0][t] > 0.5 * (1 + 1e-9)) ^ message[t];
            for (int d = 0; d <= late; d++) {
                int g = ones[d][t] * GROUPS;
                if (g == GROUPS) g--;
                held[d][g]++;
                set[d][g] += message[t];
                said[d][g] += ones[d][t];
            }
        }
        for (int d = 0; d < 2; d++) {
            wrong[d] += count[d] > 0;
            bits[d] += count[d];
            squares[d] += count[d] * count[d];
            only[d] += count[d] > 0 && count[1 - d] == 0;
        }
        apart += (count[0] - count[1]) * (count[0] - count[1]);
    }
    for (int d = 0; d < 2; d++) printf("%ld %ld %ld ", wrong[d], bits[d], squares[d]);
    printf("%ld %ld %ld\n", only[0], only[1], apart);
    for (int d = 0; d < 2; d++) {
        for (int g = 0; g < GROUPS; g++)
            printf("%s%ld %ld %.3f", g ? " " : "", held[d][g], set[d][g], said[d][g]);
        printf("\n");
    }
    return 0;
}
