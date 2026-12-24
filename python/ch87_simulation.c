/* The simulated streams of "Survivor Memory and High-Speed Viterbi". ch87_simulation.py compiles and
 * runs it.
 *
 *     ch87_simulation depth  G1 G2 M ROW1 ROW2 BITS DECIBELS SEED DEEPEST STEP
 *     ch87_simulation window G1 G2 M ROW1 ROW2 BITS DECIBELS SEED BLOCK FRONT BACK [FRONT BACK ...]
 *
 * It sends one stream of random message bits through the feedforward encoder with memory M and octal
 * generators G1 and G2, as pulses of +1 for a 0 and -1 for a 1, and adds Gaussian noise. ROW1 and ROW2
 * are the rows of a puncturing pattern, 1 and 1 for none. A deleted bit is received as 0, which adds
 * nothing to any path metric. DECIBELS is Eb/N0, with the energy per message bit taken from the rate
 * of the pattern. LEAD ticks come before the BITS counted ticks and LEAD ticks after them, and none of
 * these is counted. The received values are not rounded. A tie keeps the branch that drops a 0, and
 * among equal path metrics the state with the smallest number is taken.
 *
 * Both modes decode the whole stream once, from the known first state and with the traceback from the
 * best state at the end. This is the whole decoder below.
 *
 * depth: at every tick t the survivors of the best state and of state 0 are followed back, and the bit
 * of tick t - h is compared with the message for h = STEP, 2 STEP, ..., DEEPEST. It also counts, for each
 * of these h, the ticks t at which the survivors of all states do not pass through one state h ticks back.
 *
 * window: the counted ticks are cut into blocks of BLOCK ticks. For each pair FRONT BACK a block is
 * decoded alone, from equal metrics FRONT ticks before it to the best state BACK ticks after it.
 *
 * The output holds one line for the whole decoder and one for each of the others, with the wrong bits,
 * the sum over groups of 1,000 bits of the squared number of wrong bits, and the sum of the squared
 * difference to the whole decoder in the same group. A line of the mode depth holds h, the three numbers
 * of the best state, the three of state 0, and the count of ticks with survivors not yet merged.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_STATES 64
#define LEAD 256
#define GROUP 1000
#define MAX_DECODERS 160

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

/* One tick: the new path metrics from the old ones, and the bit that each survivor drops. */
static void step(const double *y, double *now, uint8_t *dropped) {
    double next[MAX_STATES];
    double zero0 = y[0] < 0 ? -y[0] : 0, one0 = y[0] > 0 ? y[0] : 0;
    double zero1 = y[1] < 0 ? -y[1] : 0, one1 = y[1] > 0 ? y[1] : 0;
    double cost[4] = {zero0 + zero1, zero0 + one1, one0 + zero1, one0 + one1};
    int mask = states - 1;
    for (int s = 0; s < states; s++) {
        double a = now[2 * s & mask] + cost[output[2 * s]];
        double b = now[(2 * s | 1) & mask] + cost[output[2 * s | 1]];
        dropped[s] = b < a;
        next[s] = b < a ? b : a;
    }
    memcpy(now, next, states * sizeof(double));
}

static int best(const double *now) {
    int s = 0;
    for (int r = 1; r < states; r++)
        if (now[r] < now[s]) s = r;
    return s;
}

static long wrong[MAX_DECODERS], squares[MAX_DECODERS], apart[MAX_DECODERS], group[MAX_DECODERS];
static long open_ticks[MAX_DECODERS];

/* Close a group of 1,000 counted bits for the first n decoders. Decoder 0 is the whole decoder. */
static void close_group(int n) {
    for (int d = 0; d < n; d++) {
        wrong[d] += group[d];
        squares[d] += group[d] * group[d];
        apart[d] += (group[d] - group[0]) * (group[d] - group[0]);
    }
    memset(group, 0, sizeof group);
}

int main(int argc, char **argv) {
    if (argc < 12) return 2;
    int windows = !strcmp(argv[1], "window");
    int g1 = strtol(argv[2], 0, 8), g2 = strtol(argv[3], 0, 8);
    m = atoi(argv[4]);
    states = 1 << m;
    const char *row1 = argv[5], *row2 = argv[6];
    int period = strlen(row1), kept = 0;
    for (int i = 0; i < period; i++) kept += (row1[i] == '1') + (row2[i] == '1');
    long bits = atol(argv[7]);
    if (bits % GROUP) return 2;
    double sigma = sqrt(kept / (2.0 * period * pow(10, atof(argv[8]) / 10)));
    seed_with(strtoull(argv[9], 0, 10));
    for (int w = 0; w < 2 * states; w++)
        output[w] = 2 * __builtin_parity(w & g1) | __builtin_parity(w & g2);

    long ticks = bits + 2 * LEAD;
    uint8_t *message = malloc(ticks), *whole = malloc(ticks), *dropped = malloc(ticks * states);
    double *y = malloc(2 * ticks * sizeof(double));
    if (!message || !whole || !dropped || !y) return 2;
    int state = 0;
    for (long t = 0; t < ticks; t++) {
        message[t] = draw() >> 63;
        int w = message[t] << m | state, v = output[w];
        state = w >> 1;
        y[2 * t] = row1[t % period] == '1' ? 1 - 2 * (v >> 1) + sigma * normal() : 0;
        y[2 * t + 1] = row2[t % period] == '1' ? 1 - 2 * (v & 1) + sigma * normal() : 0;
    }

    int mask = states - 1, decoders = 1;
    int deepest = windows ? 0 : atoi(argv[10]), stride = windows ? 0 : atoi(argv[11]);
    int depths = windows ? 0 : deepest / stride;
    if (deepest > LEAD || 1 + 2 * depths > MAX_DECODERS) return 2;
    if (!windows) decoders += 2 * depths;
    double now[MAX_STATES];
    for (int s = 0; s < states; s++) now[s] = s ? 1e12 : 0;
    uint8_t *seen = windows ? 0 : malloc(ticks * 2 * depths);
    for (long t = 0; t < ticks; t++) {
        step(y + 2 * t, now, dropped + t * states);
        if (windows || t < LEAD) continue;
        for (int start = 0; start < 2; start++) {
            int s = start ? 0 : best(now);
            for (int h = 1; h <= deepest; h++) {
                s = (2 * s | dropped[(t - h + 1) * states + s]) & mask;
                if (h % stride == 0 && t - h >= LEAD)
                    seen[(t - h) * 2 * depths + 2 * (h / stride - 1) + start] = s >> (m - 1) & 1;
            }
        }
        if (t >= LEAD + bits) continue;
        uint64_t together = states == 64 ? ~0ull : (1ull << states) - 1;
        for (int h = 1; h <= deepest && (together & (together - 1)); h++) {
            uint64_t before = 0, left = together;
            while (left) {
                int s = __builtin_ctzll(left);
                left &= left - 1;
                before |= 1ull << ((2 * s | dropped[(t - h + 1) * states + s]) & mask);
            }
            together = before;
            if (h % stride == 0 && (together & (together - 1))) open_ticks[h / stride - 1]++;
        }
    }
    int s = best(now);
    for (long t = ticks - 1; t >= 0; t--) {
        whole[t] = s >> (m - 1) & 1;
        s = (2 * s | dropped[t * states + s]) & mask;
    }

    if (!windows) {
        for (long t = LEAD; t < LEAD + bits; t++) {
            group[0] += whole[t] != message[t];
            for (int d = 0; d < 2 * depths; d++) group[d + 1] += seen[t * 2 * depths + d] != message[t];
            if ((t - LEAD + 1) % GROUP == 0) close_group(decoders);
        }
        printf("%ld %ld\n", wrong[0], squares[0]);
        for (int i = 0; i < depths; i++) {
            printf("%d", (i + 1) * stride);
            for (int d = 2 * i + 1; d < 2 * i + 3; d++) printf(" %ld %ld %ld", wrong[d], squares[d], apart[d]);
            printf(" %ld\n", open_ticks[i]);
        }
        return 0;
    }

    long block = atol(argv[10]);
    int pairs = (argc - 11) / 2;
    if (bits % block || block > LEAD || 1 + pairs > MAX_DECODERS) return 2;
    decoders += pairs;
    uint8_t *answer = malloc(bits * pairs), *local = malloc((block + 2 * LEAD) * states);
    for (int p = 0; p < pairs; p++) {
        int front = atoi(argv[11 + 2 * p]), back = atoi(argv[12 + 2 * p]);
        if (front > LEAD || back > LEAD) return 2;
        for (long b = 0; b < bits; b += block) {
            long first = LEAD + b - front, span = front + block + back;
            for (int r = 0; r < states; r++) now[r] = 0;
            for (long t = 0; t < span; t++) step(y + 2 * (first + t), now, local + t * states);
            s = best(now);
            for (long t = span - 1; t >= front; t--) {
                if (t < front + block) answer[p * bits + b + t - front] = s >> (m - 1) & 1;
                s = (2 * s | local[t * states + s]) & mask;
            }
        }
    }
    for (long t = 0; t < bits; t++) {
        group[0] += whole[LEAD + t] != message[LEAD + t];
        for (int p = 0; p < pairs; p++) group[p + 1] += answer[p * bits + t] != message[LEAD + t];
        if ((t + 1) % GROUP == 0) close_group(decoders);
    }
    printf("%ld %ld\n", wrong[0], squares[0]);
    for (int p = 0; p < pairs; p++)
        printf("%s %s %ld %ld %ld\n", argv[11 + 2 * p], argv[12 + 2 * p], wrong[p + 1], squares[p + 1], apart[p + 1]);
    return 0;
}
