/* The simulations of chapter 88 of Error Correction Coding, "Case Study: Viterbi in Standards and
 * Read Channels".
 *
 * The noise is white and Gaussian, and every decoder works on the received values as doubles, so
 * nothing is quantized. The message bits are independent and fair.
 *
 *   ch88_simulation code SEED DECIBELS BLOCKS MEMORY OUTPUTS GENERATOR... PERIOD ROW...
 *     sends blocks of 4000 bits and a tail of zeros through a convolutional encoder. The generators
 *     are octal with the newest bit first, and each ROW is the string of 0s and 1s that says which
 *     bits of that generator are sent, PERIOD steps long. DECIBELS is the energy per message bit
 *     over the noise density, with the tail left out of the energy. It prints the message bits,
 *     the wrong bits and the sum over the blocks of the square of the number of wrong bits.
 *
 *   ch88_simulation speech SEED DECIBELS FRAMES PLAN
 *     sends speech frames of 260 bits as 456 bits. PLAN 0 is the GSM full-rate arrangement. PLAN 1
 *     codes all 260 bits and four zeros with the same encoder and leaves out three coded bits of
 *     every 22. DECIBELS is the energy per sent bit over the noise density. It prints the frames,
 *     then for ranks 0 to 49, 50 to 181, 182 to 259 and 0 to 259 the wrong bits and the sum over
 *     the frames of their squares, then the frames with a wrong bit among ranks 0 to 49, the
 *     frames whose parity check fails and the frames with such a wrong bit that the check passes
 *     (both 0 in plan 1), and then the wrong bits of each of the 260 ranks.
 *
 *   ch88_simulation response SEED DECIBELS BLOCKS MEMORY TAP...
 *     writes blocks of 4000 bits through a precoder and a partial-response target with the given
 *     taps. The written levels are +1 and -1. The level before a block is -1 and so are the MEMORY
 *     levels after it, which the detector knows. DECIBELS is the energy of the response to one
 *     level over the noise density. It prints the data bits, then the wrong data bits and the sum
 *     of their squares over the blocks for a decision on each sample alone, which takes the
 *     nearest noiseless value, and for the Viterbi algorithm, and then the data places at which
 *     two two-state detectors on the even and odd samples choose another written bit than the
 *     four-state detector, which is counted for the target 1 - D^2 and is -1 for any other.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define LENGTH 4000
#define STATES 256

static uint64_t word[4];

static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

static uint64_t draw(void)
{
    uint64_t out = rotl(word[0] + word[3], 23) + word[0], t = word[1] << 17;
    word[2] ^= word[0];
    word[3] ^= word[1];
    word[1] ^= word[2];
    word[0] ^= word[3];
    word[2] ^= t;
    word[3] = rotl(word[3], 45);
    return out;
}

static void seed_with(uint64_t seed)
{
    for (int i = 0; i < 4; i++) {
        uint64_t z = (seed += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        word[i] = z ^ (z >> 31);
    }
}

static double normal(void)
{
    static int kept = 0;
    static double other;
    if (kept) {
        kept = 0;
        return other;
    }
    double a, b, s;
    do {
        a = 2.0 * ((double)(draw() >> 11) * 0x1p-53) - 1.0;
        b = 2.0 * ((double)(draw() >> 11) * 0x1p-53) - 1.0;
        s = a * a + b * b;
    } while (s >= 1.0 || s == 0.0);
    double f = sqrt(-2.0 * log(s) / s);
    kept = 1;
    other = b * f;
    return a * f;
}

/* ---- a convolutional encoder of rate 1/n and its Viterbi decoder ---- */

static int memory, outputs;
static unsigned generator[4];
static uint8_t choice[LENGTH + 16][STATES];

static int coded(unsigned reg, int j) { return __builtin_parity(reg & generator[j]); }

/* values[t][j] is the received value of output j at step t, or 0 where the bit was not sent. The
 * path starts and ends in the zero state. */
static void decode(int steps, double values[][4], uint8_t *bits)
{
    int states = 1 << memory;
    double metric[STATES], next[STATES], sign[2 * STATES][4];
    for (int r = 0; r < 2 * states; r++)
        for (int j = 0; j < outputs; j++) sign[r][j] = coded((unsigned)r, j) ? -1.0 : 1.0;
    for (int s = 0; s < states; s++) metric[s] = s ? -1e30 : 0.0;
    for (int t = 0; t < steps; t++) {
        for (int s = 0; s < states; s++) {
            int bit = s >> (memory - 1);
            double best = -1e300;
            for (int old = 0; old < 2; old++) {
                int before = ((s << 1) & (states - 1)) | old, reg = (bit << memory) | before;
                double sum = metric[before];
                for (int j = 0; j < outputs; j++) sum += values[t][j] * sign[reg][j];
                if (sum > best) {
                    best = sum;
                    choice[t][s] = (uint8_t)old;
                }
            }
            next[s] = best;
        }
        memcpy(metric, next, sizeof(double) * (size_t)states);
    }
    int s = 0;
    for (int t = steps - 1; t >= 0; t--) {
        bits[t] = (uint8_t)(s >> (memory - 1));
        s = ((s << 1) & (states - 1)) | choice[t][s];
    }
}

static void run_code(int argc, char **argv)
{
    static uint8_t sent[LENGTH + 16], found[LENGTH + 16];
    static double values[LENGTH + 16][4];
    double decibels = atof(argv[3]);
    long blocks = atol(argv[4]);
    memory = atoi(argv[5]);
    outputs = atoi(argv[6]);
    for (int j = 0; j < outputs; j++) generator[j] = (unsigned)strtoul(argv[7 + j], NULL, 8);
    int period = atoi(argv[7 + outputs]), kept = 0;
    char **row = argv + 8 + outputs;
    if (argc != 8 + 2 * outputs) exit(2);
    for (int j = 0; j < outputs; j++)
        for (int t = 0; t < period; t++) kept += row[j][t] == '1';
    double rate = (double)period / kept, sigma = 1.0 / sqrt(2.0 * rate * pow(10.0, decibels / 10.0));
    long long wrong = 0, squares = 0;
    int steps = LENGTH + memory;
    for (long b = 0; b < blocks; b++) {
        unsigned state = 0;
        for (int t = 0; t < steps; t++) {
            sent[t] = t < LENGTH ? (uint8_t)(draw() >> 63) : 0;
            unsigned reg = ((unsigned)sent[t] << memory) | state;
            for (int j = 0; j < outputs; j++)
                values[t][j] = row[j][t % period] == '1'
                                   ? (coded(reg, j) ? -1.0 : 1.0) + sigma * normal() : 0.0;
            state = reg >> 1;
        }
        decode(steps, values, found);
        long long here = 0;
        for (int t = 0; t < LENGTH; t++) here += found[t] != sent[t];
        wrong += here;
        squares += here * here;
    }
    printf("%lld %lld %lld\n", (long long)blocks * LENGTH, wrong, squares);
}

/* ---- the speech frame ---- */

/* The three parity bits p(0), p(1), p(2): the polynomial d(0)D^52 + ... + d(49)D^3 + p(0)D^2 +
 * p(1)D + p(2) leaves the remainder D^2 + D + 1 when it is divided by D^3 + D + 1. */
static void parity(const uint8_t *d, uint8_t *p)
{
    unsigned rest = 0;
    for (int i = 0; i < 53; i++) {
        rest = (rest << 1) | (i < 50 ? d[i] : 0u);
        if (rest & 8) rest ^= 11;
    }
    rest ^= 7;
    p[0] = (rest >> 2) & 1;
    p[1] = (rest >> 1) & 1;
    p[2] = rest & 1;
}

static void run_speech(char **argv)
{
    static double values[LENGTH + 16][4];
    uint8_t d[260], u[264], found[264], back[260], p[3];
    double decibels = atof(argv[3]), sigma = 1.0 / sqrt(2.0 * pow(10.0, decibels / 10.0));
    long frames = atol(argv[4]);
    int plan = atoi(argv[5]);
    long long wrong[4] = {0}, squares[4] = {0}, rank[260] = {0}, first = 0, flagged = 0, missed = 0;
    static const char *row[2][2] = {{"1", "1"}, {"11111111111", "01010111111"}};
    int period = plan ? 11 : 1, steps = plan ? 264 : 189;
    memory = 4;
    outputs = 2;
    generator[0] = 023;
    generator[1] = 033;
    for (long f = 0; f < frames; f++) {
        for (int k = 0; k < 260; k++) d[k] = (uint8_t)(draw() >> 63);
        memset(u, 0, sizeof u);
        if (plan) {
            memcpy(u, d, 260);
        } else {
            parity(d, p);
            for (int k = 0; k < 91; k++) {
                u[k] = d[2 * k];
                u[184 - k] = d[2 * k + 1];
            }
            for (int k = 0; k < 3; k++) u[91 + k] = p[k];
        }
        unsigned state = 0;
        for (int t = 0; t < steps; t++) {
            unsigned reg = ((unsigned)u[t] << 4) | state;
            for (int j = 0; j < 2; j++)
                values[t][j] = row[plan][j][t % period] == '1'
                                   ? (coded(reg, j) ? -1.0 : 1.0) + sigma * normal() : 0.0;
            state = reg >> 1;
        }
        decode(steps, values, found);
        if (plan) {
            memcpy(back, found, 260);
        } else {
            for (int k = 0; k < 91; k++) {
                back[2 * k] = found[k];
                back[2 * k + 1] = found[184 - k];
            }
            for (int k = 182; k < 260; k++)
                back[k] = (d[k] ? -1.0 : 1.0) + sigma * normal() < 0.0;
        }
        long long here[4] = {0};
        for (int k = 0; k < 260; k++) {
            int bad = back[k] != d[k];
            rank[k] += bad;
            here[k < 50 ? 0 : k < 182 ? 1 : 2] += bad;
            here[3] += bad;
        }
        for (int c = 0; c < 4; c++) {
            wrong[c] += here[c];
            squares[c] += here[c] * here[c];
        }
        first += here[0] > 0;
        if (!plan) {
            parity(back, p);
            int fails = p[0] != found[91] || p[1] != found[92] || p[2] != found[93];
            flagged += fails;
            missed += here[0] > 0 && !fails;
        }
    }
    printf("%ld", frames);
    for (int c = 0; c < 4; c++) printf(" %lld %lld", wrong[c], squares[c]);
    printf(" %lld %lld %lld", first, flagged, missed);
    for (int k = 0; k < 260; k++) printf(" %lld", rank[k]);
    printf("\n");
}

/* ---- the partial-response target ---- */

/* The most likely written bits for samples y[0], y[stride], ... of a target with the given taps. A
 * state holds the last m written bits, newest first. The states before the first sample and after
 * the last one are zero, since the level -1 is written before a block and m times after it. */
static void sequence(int steps, const double *y, int stride, int m, const int *tap, uint8_t *bits)
{
    int states = 1 << m;
    double metric[16], next[16], level[32];
    static uint8_t old_bit[LENGTH + 8][16];
    for (int r = 0; r < 2 * states; r++) {
        level[r] = 0.0;
        for (int j = 0; j <= m; j++) level[r] += tap[j] * (((r >> (m - j)) & 1) ? 1.0 : -1.0);
    }
    for (int s = 0; s < states; s++) metric[s] = s ? 1e30 : 0.0;
    for (int t = 0; t < steps; t++) {
        double value = y[t * stride];
        for (int s = 0; s < states; s++) {
            int bit = s >> (m - 1);
            double best = 1e300;
            for (int old = 0; old < 2; old++) {
                int before = ((s << 1) & (states - 1)) | old, reg = (bit << m) | before;
                double gap = value - level[reg], sum = metric[before] + gap * gap;
                if (sum < best) {
                    best = sum;
                    old_bit[t][s] = (uint8_t)old;
                }
            }
            next[s] = best;
        }
        memcpy(metric, next, sizeof(double) * (size_t)states);
    }
    int s = 0;
    for (int t = steps - 1; t >= 0; t--) {
        bits[t * stride] = (uint8_t)(s >> (m - 1));
        s = ((s << 1) & (states - 1)) | old_bit[t][s];
    }
}

static void run_response(char **argv)
{
    static uint8_t data[LENGTH + 8], written[LENGTH + 8], found[LENGTH + 8], split[LENGTH + 8];
    static double y[LENGTH + 8];
    static const int dicode[2] = {1, -1};
    double decibels = atof(argv[3]);
    long blocks = atol(argv[4]);
    int m = atoi(argv[5]), tap[8], energy = 0;
    long top = 0;
    for (int j = 0; j <= m; j++) {
        tap[j] = atoi(argv[6 + j]);
        top += abs(tap[j]);
        energy += tap[j] * tap[j];
    }
    top /= 2; /* the noiseless samples are the even numbers from -2 top to 2 top */
    int class_four = m == 2 && tap[0] == 1 && tap[1] == 0 && tap[2] == -1;
    double sigma = sqrt(energy / (2.0 * pow(10.0, decibels / 10.0)));
    long long alone = 0, alone_squares = 0, joint = 0, joint_squares = 0, differ = 0;
    for (long b = 0; b < blocks; b++) {
        for (int t = 0; t < LENGTH + m; t++) {
            int bit = 0; /* the m levels after the block are -1 */
            if (t < LENGTH) {
                data[t] = (uint8_t)(draw() >> 63);
                bit = data[t];
                for (int j = 1; j <= m; j++)
                    if ((tap[j] & 1) && t >= j) bit ^= written[t - j];
            }
            written[t] = (uint8_t)bit;
            double value = 0.0;
            for (int j = 0; j <= m; j++) value += tap[j] * (t >= j && written[t - j] ? 1.0 : -1.0);
            y[t] = value + sigma * normal();
        }
        sequence(LENGTH + m, y, 1, m, tap, found);
        long long one = 0, two = 0;
        for (int t = 0; t < LENGTH; t++) {
            long near = lround(y[t] / 2.0);
            near = near > top ? top : near < -top ? -top : near;
            one += (near & 1) != data[t];
            int bit = found[t];
            for (int j = 1; j <= m; j++)
                if ((tap[j] & 1) && t >= j) bit ^= found[t - j];
            two += bit != data[t];
        }
        alone += one;
        alone_squares += one * one;
        joint += two;
        joint_squares += two * two;
        if (class_four) {
            sequence(LENGTH / 2 + 1, y, 2, 1, dicode, split);
            sequence(LENGTH / 2 + 1, y + 1, 2, 1, dicode, split + 1);
            for (int t = 0; t < LENGTH; t++) differ += split[t] != found[t];
        }
    }
    printf("%lld %lld %lld %lld %lld %lld\n", (long long)blocks * LENGTH, alone, alone_squares,
           joint, joint_squares, class_four ? differ : -1);
}

int main(int argc, char **argv)
{
    if (argc < 6) return 2;
    seed_with(strtoull(argv[2], NULL, 10));
    if (!strcmp(argv[1], "code")) run_code(argc, argv);
    else if (!strcmp(argv[1], "speech")) run_speech(argv);
    else if (!strcmp(argv[1], "response")) run_response(argv);
    else return 2;
    return 0;
}
