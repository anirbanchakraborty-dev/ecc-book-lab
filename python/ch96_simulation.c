/* Simulations behind "Serial and Product Turbo Codes".
 *
 * Every command draws a new message, a new random permutation and new noise
 * for each block, uses one fixed seed, and prints plain numbers that
 * ch96_simulation.py adds up over independent parts.
 *
 *   serial   k iterations dB blocks seed
 *   parallel k iterations dB blocks seed
 *   repeat   q loop k iterations dB blocks seed      loop 1: accumulator, 0: 1 + D
 *   channel  kind k iterations dB blocks seed        kind 0: two taps, 1: with precoder, 2: no memory
 *   product  kind dB blocks seed                     kind 0: hard, 1: scaled, 2: all factors 1
 *   curve    kind k dB sigma blocks seed             see measure()
 *   endings  q loop k iterations dB blocks seed      the codes of repeat
 *
 * The first five print one line per iteration with the number of wrong
 * message bits, the number of wrong blocks and the sum over the blocks of the
 * squared number of wrong bits. The curve command prints the sum of the scores.
 * The endings command prints one line for each block that is wrong after the
 * last iteration, with its wrong message bits and a 1 if the decided word is
 * likelier than the sent one.
 *
 * Bit 0 is sent as +1 and bit 1 as -1. A positive soft value favors 0.
 * Build: cc -O3 -o ch96 ch96_simulation.c -lm
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MOST 6200
#define ROUNDS 64
#define CLIP 50.0

/* ------------------------------------------------------------- numbers */

static uint64_t pool[4];

static uint64_t turn(uint64_t x, int by) { return (x << by) | (x >> (64 - by)); }

static uint64_t draw(void) {
    uint64_t out = turn(pool[0] + pool[3], 23) + pool[0], t = pool[1] << 17;
    pool[2] ^= pool[0];
    pool[3] ^= pool[1];
    pool[1] ^= pool[2];
    pool[0] ^= pool[3];
    pool[2] ^= t;
    pool[3] = turn(pool[3], 45);
    return out;
}

static void seed_with(uint64_t seed) {
    for (int i = 0; i < 4; i++) {
        uint64_t z = (seed += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        pool[i] = z ^ (z >> 31);
    }
}

static double uniform(void) { return (double)(draw() >> 11) * 0x1.0p-53; }

static int below(int n) { return (int)(((unsigned __int128)draw() * (unsigned)n) >> 64); }

static double normal(void) {
    static int held = 0;
    static double other;
    if (held) {
        held = 0;
        return other;
    }
    double a, b, r;
    do {
        a = 2 * uniform() - 1;
        b = 2 * uniform() - 1;
        r = a * a + b * b;
    } while (r >= 1 || r == 0);
    double f = sqrt(-2 * log(r) / r);
    other = b * f;
    held = 1;
    return a * f;
}

static void shuffled(int n, int *order) {
    for (int i = 0; i < n; i++) order[i] = i;
    for (int i = n - 1; i > 0; i--) {
        int j = below(i + 1), t = order[i];
        order[i] = order[j];
        order[j] = t;
    }
}

static void message(int k, int *bits) {
    for (int i = 0; i < k; i++) bits[i] = (int)(draw() >> 63);
}

static double clip(double v) { return v > CLIP ? CLIP : v < -CLIP ? -CLIP : v; }

/* The channel value of a sent bit. */
static double seen(int bit, double variance) {
    return 2 / variance * ((bit ? -1.0 : 1.0) + sqrt(variance) * normal());
}

static double variance_of(double sent, double k, double dB) {
    return sent / (2 * k * pow(10, dB / 10));
}

/* ------------------------------------------- forward and backward pass */

/* One step of the trellis carries a weight for every state and input bit.
 * The pass returns for each label the logarithm of the ratio of the weights
 * of the paths with label 0 and with label 1. */
static double weight_of[MOST][4][2];
static double ahead[MOST + 1][4], back[MOST + 1][4];

typedef int table[4][2];

static void both_ways(int steps, int states, table next, int closed, int labels,
                      const table *label, double *out[]) {
    for (int s = 0; s < states; s++) ahead[0][s] = s == 0;
    for (int t = 0; t < steps; t++) {
        double sum = 0;
        for (int s = 0; s < states; s++) ahead[t + 1][s] = 0;
        for (int s = 0; s < states; s++)
            for (int u = 0; u < 2; u++) ahead[t + 1][next[s][u]] += ahead[t][s] * weight_of[t][s][u];
        for (int s = 0; s < states; s++) sum += ahead[t + 1][s];
        for (int s = 0; s < states; s++) ahead[t + 1][s] /= sum;
    }
    for (int s = 0; s < states; s++) back[steps][s] = closed ? s == 0 : 1;
    for (int t = steps - 1; t >= 0; t--) {
        double sum = 0, at[2][2];
        memset(at, 0, sizeof at);
        for (int s = 0; s < states; s++) {
            back[t][s] = 0;
            for (int u = 0; u < 2; u++) {
                double part = weight_of[t][s][u] * back[t + 1][next[s][u]];
                back[t][s] += part;
                part *= ahead[t][s];
                for (int j = 0; j < labels; j++) at[j][label[j][s][u]] += part;
            }
            sum += back[t][s];
        }
        for (int s = 0; s < states; s++) back[t][s] /= sum;
        for (int j = 0; j < labels; j++)
            out[j][t] = log((at[j][0] + 1e-300) / (at[j][1] + 1e-300));
    }
}

/* The two probabilities that belong to a soft value. */
static void split(double v, double p[2]) {
    v = clip(v);
    p[0] = 1 / (1 + exp(-v));
    p[1] = 1 / (1 + exp(v));
}

/* ------------------------------------------------------------ trellises */

/* Four states, s = 2 * newer + older. */
static table loop_next, loop_input, loop_parity, plain_next, plain_first, plain_second;
/* Two states. */
static table sum_next, sum_out, pair_next, pair_out, two_input;

static void build(void) {
    for (int s = 0; s < 4; s++)
        for (int u = 0; u < 2; u++) {
            int newer = s >> 1, older = s & 1, w = u ^ newer ^ older;
            loop_next[s][u] = 2 * w + newer;
            loop_input[s][u] = u;
            loop_parity[s][u] = w ^ older;
            plain_next[s][u] = 2 * u + newer;
            plain_first[s][u] = u ^ newer ^ older;
            plain_second[s][u] = u ^ older;
        }
    for (int s = 0; s < 2; s++)
        for (int u = 0; u < 2; u++) {
            two_input[s][u] = u;
            sum_next[s][u] = sum_out[s][u] = s ^ u;
            pair_next[s][u] = u;
            pair_out[s][u] = s ^ u;
        }
}

/* The recursive encoder over n bits and two tail steps. */
static void loop_encode(int n, const int *in, int *tail, int *parity) {
    int s = 0;
    for (int t = 0; t < n + 2; t++) {
        int u = t < n ? in[t] : (s >> 1) ^ (s & 1);
        if (t >= n) tail[t - n] = u;
        parity[t] = loop_parity[s][u];
        s = loop_next[s][u];
    }
}

/* Its decoder: input values, parity values, posterior of the input bits. */
static void loop_decode(int steps, const double *input, const double *parity, double *post) {
    for (int t = 0; t < steps; t++) {
        double a[2], b[2];
        split(input[t], a);
        split(parity[t], b);
        for (int s = 0; s < 4; s++)
            for (int u = 0; u < 2; u++) weight_of[t][s][u] = a[u] * b[loop_parity[s][u]];
    }
    double *out[1] = {post};
    both_ways(steps, 4, loop_next, 1, 1, &loop_input, out);
}

/* The outer encoder, 1 + D + D^2 and 1 + D^2, with two zeros as its tail. */
static void outer_encode(int k, const int *in, int *code) {
    int s = 0;
    for (int t = 0; t < k + 2; t++) {
        int u = t < k ? in[t] : 0;
        code[2 * t] = plain_first[s][u];
        code[2 * t + 1] = plain_second[s][u];
        s = plain_next[s][u];
    }
}

/* Its decoder: prior values of the code bits in, extrinsic values of the
 * code bits and the posterior values of the message bits out. The channel
 * has no part in it. */
static void outer_decode(int k, const double *prior, double *extrinsic, double *post) {
    static double first[MOST], second[MOST];
    static table label[2];
    for (int t = 0; t < k + 2; t++) {
        double a[2], b[2];
        split(prior[2 * t], a);
        split(prior[2 * t + 1], b);
        for (int s = 0; s < 4; s++)
            for (int u = 0; u < 2; u++)
                weight_of[t][s][u] = t >= k && u ? 0 : a[plain_first[s][u]] * b[plain_second[s][u]];
    }
    memcpy(label[0], plain_first, sizeof(table));
    memcpy(label[1], plain_second, sizeof(table));
    double *out[2] = {first, second};
    both_ways(k + 2, 4, plain_next, 1, 2, label, out);
    for (int t = 0; t < k + 2; t++) {
        extrinsic[2 * t] = clip(first[t] - clip(prior[2 * t]));
        extrinsic[2 * t + 1] = clip(second[t] - clip(prior[2 * t + 1]));
    }
    if (post) {
        /* The message bit is the first code bit plus both register bits, so
         * it needs its own label. */
        for (int t = 0; t < k; t++) {
            double at[2] = {0, 0};
            for (int s = 0; s < 4; s++)
                for (int u = 0; u < 2; u++)
                    at[u] += ahead[t][s] * weight_of[t][s][u] * back[t + 1][plain_next[s][u]];
            post[t] = log((at[0] + 1e-300) / (at[1] + 1e-300));
        }
    }
}

/* ------------------------------------------------------------- counting */

static double wrong_bits[ROUNDS], wrong_blocks[ROUNDS], squares[ROUNDS];

static void count(int round, int k, const int *bits, const double *post) {
    int wrong = 0;
    for (int i = 0; i < k; i++) wrong += (post[i] < 0) != bits[i];
    wrong_bits[round] += wrong;
    wrong_blocks[round] += wrong > 0;
    squares[round] += (double)wrong * wrong;
}

static void report(int rounds) {
    for (int i = 0; i < rounds; i++)
        printf("%d %.0f %.0f %.0f\n", i + 1, wrong_bits[i], wrong_blocks[i], squares[i]);
}

static int bits[MOST], coded[MOST], mixed[MOST], order[MOST], sent[MOST];
static double prior[MOST], given[MOST], heard[MOST], post[MOST], input[MOST], extra[MOST];

/* --------------------------------------------------------- serial codes */

/* The inner decoder of the serial code. A parity bit is sent for every
 * second step and for the two tail steps. */
static void serial_channel(int n, double variance) {
    int tail[2];
    loop_encode(n, mixed, tail, sent);
    for (int t = 0; t < n + 2; t++) {
        input[t] = seen(t < n ? mixed[t] : tail[t - n], variance);
        heard[t] = t < n && t % 2 ? 0 : seen(sent[t], variance);
    }
}

static void serial_inner(int n, const double *in, double *out) {
    static double sum[MOST];
    for (int t = 0; t < n + 2; t++) sum[t] = clip(input[t] + (t < n ? in[t] : 0));
    loop_decode(n + 2, sum, heard, out);
    /* The clipped sum holds the prior value in part only, so what is taken
     * off again is the clipped sum less the channel value. */
    for (int t = 0; t < n; t++) out[t] = clip(out[t] - (sum[t] - input[t]));
}

static void serial(int k, int rounds, double dB, long blocks) {
    int n = 2 * (k + 2);
    double variance = variance_of(n + n / 2 + 4, k, dB);
    for (long b = 0; b < blocks; b++) {
        message(k, bits);
        shuffled(n, order);
        outer_encode(k, bits, coded);
        for (int t = 0; t < n; t++) mixed[t] = coded[order[t]];
        serial_channel(n, variance);
        for (int t = 0; t < n; t++) prior[t] = 0;
        for (int i = 0; i < rounds; i++) {
            serial_inner(n, prior, extra);
            for (int t = 0; t < n; t++) given[order[t]] = extra[t];
            outer_decode(k, given, extra, post);
            for (int t = 0; t < n; t++) prior[t] = extra[order[t]];
            count(i, k, bits, post);
        }
    }
    report(rounds);
}

static void parallel(int k, int rounds, double dB, long blocks) {
    static int second[MOST];
    static double own[MOST], theirs[MOST], from[MOST], sum[MOST], back_in[MOST];
    int tail[2], late[2];
    double variance = variance_of(3 * k + 8, k, dB);
    for (long b = 0; b < blocks; b++) {
        message(k, bits);
        shuffled(k, order);
        for (int t = 0; t < k; t++) mixed[t] = bits[order[t]];
        loop_encode(k, bits, tail, sent);
        loop_encode(k, mixed, late, second);
        for (int t = 0; t < k; t++) input[t] = seen(bits[t], variance);
        for (int t = 0; t < 2; t++) input[k + t] = seen(tail[t], variance);
        for (int t = 0; t < 2; t++) back_in[k + t] = seen(late[t], variance);
        for (int t = 0; t < k; t++) back_in[t] = input[order[t]];
        for (int t = 0; t < k + 2; t++) own[t] = seen(sent[t], variance);
        for (int t = 0; t < k + 2; t++) theirs[t] = seen(second[t], variance);
        for (int t = 0; t < k + 2; t++) prior[t] = 0;
        for (int i = 0; i < rounds; i++) {
            for (int t = 0; t < k + 2; t++) sum[t] = input[t] + (t < k ? prior[t] : 0);
            loop_decode(k + 2, sum, own, extra);
            for (int t = 0; t < k; t++) from[t] = clip(extra[t] - sum[t]);
            for (int t = 0; t < k + 2; t++) sum[t] = back_in[t] + (t < k ? from[order[t]] : 0);
            loop_decode(k + 2, sum, theirs, extra);
            for (int t = 0; t < k; t++) {
                prior[order[t]] = clip(extra[t] - sum[t]);
                post[order[t]] = extra[t];
            }
            count(i, k, bits, post);
        }
    }
    report(rounds);
}

/* -------------------------------------------------- repeat, accumulate */

static void pair_encode(int loop, int n, const int *in, int *out) {
    int s = 0;
    for (int t = 0; t < n; t++) {
        out[t] = s ^ in[t];
        s = loop ? out[t] : in[t];
    }
}

static void pair_decode(int loop, int n, const double *channel, const double *in, double *out) {
    for (int t = 0; t < n; t++) {
        double a[2], b[2];
        split(in[t], a);
        split(channel[t], b);
        for (int s = 0; s < 2; s++)
            for (int u = 0; u < 2; u++) weight_of[t][s][u] = a[u] * b[s ^ u];
    }
    double *list[1] = {out};
    both_ways(n, 2, loop ? sum_next : pair_next, 0, 1, &two_input, list);
    for (int t = 0; t < n; t++) out[t] = clip(out[t] - clip(in[t]));
}

/* With each set, every block that is wrong at the end is printed instead of
 * the counts: its number of wrong bits, and 1 if the word of the decided
 * message is likelier than the sent word, else 0. */
static void repeat(int q, int loop, int k, int rounds, double dB, long blocks, int each) {
    int n = q * k;
    double variance = variance_of(n, k, dB);
    for (long b = 0; b < blocks; b++) {
        message(k, bits);
        shuffled(n, order);
        for (int t = 0; t < n; t++) mixed[t] = bits[order[t] / q];
        pair_encode(loop, n, mixed, sent);
        for (int t = 0; t < n; t++) heard[t] = seen(sent[t], variance);
        for (int t = 0; t < n; t++) prior[t] = 0;
        for (int i = 0; i < rounds; i++) {
            pair_decode(loop, n, heard, prior, extra);
            for (int j = 0; j < k; j++) post[j] = 0;
            for (int t = 0; t < n; t++) post[order[t] / q] += extra[t];
            for (int t = 0; t < n; t++) prior[t] = post[order[t] / q] - extra[t];
            count(i, k, bits, post);
        }
        if (each) {
            int wrong = 0;
            double lead = 0;
            for (int j = 0; j < k; j++) wrong += (post[j] < 0) != bits[j];
            for (int t = 0; t < n; t++) {
                mixed[t] = post[order[t] / q] < 0;
                lead -= sent[t] ? -heard[t] : heard[t];
            }
            pair_encode(loop, n, mixed, coded);
            for (int t = 0; t < n; t++) lead += coded[t] ? -heard[t] : heard[t];
            if (wrong) printf("%d %d\n", wrong, lead > 0);
        }
    }
    if (!each) report(rounds);
}

/* ----------------------------------------------- a channel with memory */

static const double HALF = 0.70710678118654752440;

/* Kind 0 sends the bits as they come, kind 1 accumulates them first. */
static void taps_send(int kind, int n, const int *in, double variance, double *out) {
    int before = 0;
    for (int t = 0; t < n; t++) {
        int now = kind ? before ^ in[t] : in[t];
        out[t] = HALF * ((now ? -1 : 1) + (before ? -1 : 1)) + sqrt(variance) * normal();
        before = now;
    }
}

static void taps_decode(int kind, int n, const double *samples, double variance, const double *in,
                        double *out) {
    for (int t = 0; t < n; t++) {
        double a[2], near[3];
        split(in[t], a);
        for (int j = 0; j < 3; j++) {
            double d = samples[t] - HALF * (2 - 2 * j);
            near[j] = exp(-d * d / (2 * variance));
        }
        for (int s = 0; s < 2; s++)
            for (int u = 0; u < 2; u++) weight_of[t][s][u] = a[u] * near[s + (kind ? s ^ u : u)];
    }
    double *list[1] = {out};
    both_ways(n, 2, kind ? sum_next : pair_next, 0, 1, &two_input, list);
    for (int t = 0; t < n; t++) out[t] = clip(out[t] - clip(in[t]));
}

static void channel(int kind, int k, int rounds, double dB, long blocks) {
    int n = 2 * (k + 2);
    double variance = variance_of(n, k, dB);
    for (long b = 0; b < blocks; b++) {
        message(k, bits);
        shuffled(n, order);
        outer_encode(k, bits, coded);
        for (int t = 0; t < n; t++) mixed[t] = coded[order[t]];
        if (kind == 2)
            for (int t = 0; t < n; t++) heard[t] = seen(mixed[t], variance);
        else
            taps_send(kind, n, mixed, variance, heard);
        for (int t = 0; t < n; t++) prior[t] = 0;
        for (int i = 0; i < rounds; i++) {
            if (kind == 2)
                memcpy(extra, heard, sizeof(double) * n);
            else
                taps_decode(kind, n, heard, variance, prior, extra);
            for (int t = 0; t < n; t++) given[order[t]] = extra[t];
            outer_decode(k, given, extra, post);
            for (int t = 0; t < n; t++) prior[t] = extra[order[t]];
            count(i, k, bits, post);
        }
    }
    report(rounds);
}

/* -------------------------------------------------------- product codes */

/* The extended Hamming code of length 16. Position 0 holds the parity of the
 * other fifteen, and position p holds the bit whose column is the number p. */
#define SIDE 16
#define TESTED 4

static int is_check(int p) { return (p & (p - 1)) == 0; }

static void close_word(int *word, int step) {
    int sum = 0, all = 0;
    for (int p = 1; p < SIDE; p++)
        if (!is_check(p) && word[p * step]) sum ^= p;
    for (int j = 1; j < SIDE; j *= 2) word[j * step] = (sum & j) != 0;
    for (int p = 1; p < SIDE; p++) all ^= word[p * step];
    word[0] = all;
}

/* Corrects one error, returns 0 when it finds two. */
static int fix(int *word) {
    int sum = 0, all = 0;
    for (int p = 0; p < SIDE; p++)
        if (word[p]) {
            sum ^= p;
            all ^= 1;
        }
    if (all) {
        word[sum] ^= 1;
        return 1;
    }
    return sum == 0;
}

/* One Chase decoding. The soft output is half the difference of the two
 * correlations without the position itself, where a competitor exists. */
static void chase(const double *in, double *out, int *found, int *best) {
    int hard[SIDE], place[TESTED], list[1 << TESTED][SIDE], size = 0, top = 0;
    double score[1 << TESTED];
    char used[SIDE] = {0};
    for (int p = 0; p < SIDE; p++) hard[p] = in[p] < 0;
    for (int j = 0; j < TESTED; j++) {
        int low = -1;
        for (int p = 0; p < SIDE; p++)
            if (!used[p] && (low < 0 || fabs(in[p]) < fabs(in[low]))) low = p;
        used[low] = 1;
        place[j] = low;
    }
    for (int test = 0; test < 1 << TESTED; test++) {
        int word[SIDE];
        memcpy(word, hard, sizeof word);
        for (int j = 0; j < TESTED; j++) word[place[j]] ^= test >> j & 1;
        if (!fix(word)) continue;
        double sum = 0;
        for (int p = 0; p < SIDE; p++) sum += word[p] ? -in[p] : in[p];
        memcpy(list[size], word, sizeof word);
        score[size] = sum;
        if (sum > score[top]) top = size;
        size++;
    }
    for (int p = 0; p < SIDE; p++) {
        int rival = -1;
        for (int c = 0; c < size; c++)
            if (list[c][p] != list[top][p] && (rival < 0 || score[c] > score[rival])) rival = c;
        double sign = list[top][p] ? -1 : 1;
        best[p] = list[top][p];
        found[p] = rival >= 0;
        out[p] = rival >= 0 ? sign * (score[top] - score[rival]) / 2 - in[p] : sign;
    }
}

static const double ALPHA[8] = {0.1, 0.3, 0.5, 0.7, 0.9, 1, 1, 1};
static const double BETA[8] = {0.2, 0.4, 0.6, 0.8, 1, 1, 1, 1};

static void product(int kind, double dB, long blocks) {
    static int word[SIDE][SIDE], now[SIDE][SIDE];
    static double direct[SIDE][SIDE], in[SIDE][SIDE], out[SIDE][SIDE];
    static int found[SIDE][SIDE];
    int k = 121, plain[121];
    double decided[121], variance = variance_of(256, k, dB);
    for (long b = 0; b < blocks; b++) {
        message(k, plain);
        int i = 0;
        for (int r = 0; r < SIDE; r++)
            for (int c = 0; c < SIDE; c++)
                word[r][c] = r && c && !is_check(r) && !is_check(c) ? plain[i++] : 0;
        for (int r = 0; r < SIDE; r++)
            if (r && !is_check(r)) close_word(word[r], 1);
        for (int c = 0; c < SIDE; c++) close_word(&word[0][c], SIDE);
        double size = 0;
        for (int r = 0; r < SIDE; r++)
            for (int c = 0; c < SIDE; c++) {
                direct[r][c] = seen(word[r][c], variance);
                size += fabs(direct[r][c]) / 256;
            }
        for (int r = 0; r < SIDE; r++)
            for (int c = 0; c < SIDE; c++) {
                in[r][c] = direct[r][c] /= size;
                now[r][c] = direct[r][c] < 0;
            }
        for (int half = 0; half < 8; half++) {
            int turned = half % 2;
            double level = 0;
            int with = 0;
            for (int line = 0; line < SIDE; line++) {
                double one[SIDE], soft[SIDE];
                int has[SIDE], best[SIDE];
                for (int p = 0; p < SIDE; p++) {
                    one[p] = turned ? in[p][line] : in[line][p];
                    best[p] = turned ? now[p][line] : now[line][p];
                }
                if (kind == 0)
                    fix(best);
                else
                    chase(one, soft, has, best);
                for (int p = 0; p < SIDE; p++) {
                    int r = turned ? p : line, c = turned ? line : p;
                    now[r][c] = best[p];
                    if (kind == 0) continue;
                    out[r][c] = soft[p];
                    found[r][c] = has[p];
                    if (has[p]) {
                        level += fabs(soft[p]);
                        with++;
                    }
                }
            }
            if (kind) {
                double alpha = kind == 1 ? ALPHA[half] : 1, beta = kind == 1 ? BETA[half] : 1;
                if (with) level /= with;
                for (int r = 0; r < SIDE; r++)
                    for (int c = 0; c < SIDE; c++)
                        in[r][c] = direct[r][c] +
                                   alpha * (found[r][c] ? out[r][c] / level : beta * out[r][c]);
            }
            if (turned) {
                i = 0;
                for (int r = 0; r < SIDE; r++)
                    for (int c = 0; c < SIDE; c++)
                        if (r && c && !is_check(r) && !is_check(c)) decided[i++] = now[r][c] ? -1 : 1;
                count(half / 2, k, plain, decided);
            }
        }
    }
    report(4);
}

/* ------------------------------------------------------ transfer curves */

/* Average score of the extrinsic values that one decoder forms on the bits of
 * the outer code word, when its prior values are consistent Gaussian values
 * with standard deviation sigma.
 * kind 0: accumulator, 1: 1 + D, 2: inner code of the serial code,
 *      3: its outer code, 4: two taps, 5: two taps with precoder.
 * For kinds 0 and 1 the bits stand for a code of rate 1/3 without tails. */
static void measure(int kind, int k, double dB, double sigma, long blocks) {
    int n = kind < 2 ? 3 * k : 2 * (k + 2);
    double variance = variance_of(kind == 2 ? n + n / 2 + 4 : n, k, dB), total = 0;
    for (long b = 0; b < blocks; b++) {
        message(kind == 3 ? k : n, bits);
        if (kind == 3)
            outer_encode(k, bits, mixed);
        else
            memcpy(mixed, bits, sizeof(int) * n);
        for (int t = 0; t < n; t++)
            prior[t] = (mixed[t] ? -1 : 1) * sigma * sigma / 2 + sigma * normal();
        if (kind < 2) {
            pair_encode(kind == 0, n, mixed, sent);
            for (int t = 0; t < n; t++) heard[t] = seen(sent[t], variance);
            pair_decode(kind == 0, n, heard, prior, extra);
        } else if (kind == 2) {
            serial_channel(n, variance);
            serial_inner(n, prior, extra);
        } else if (kind == 3) {
            outer_decode(k, prior, extra, NULL);
        } else {
            taps_send(kind - 4, n, mixed, variance, heard);
            taps_decode(kind - 4, n, heard, variance, prior, extra);
        }
        double part = 0;
        for (int t = 0; t < n; t++) part += log1p(exp(mixed[t] ? extra[t] : -extra[t]));
        total += part / n;
    }
    printf("%.12g\n", blocks - total / M_LN2);
}

int main(int count_of, char **words) {
    double v[8] = {0};
    for (int i = 2; i < count_of && i < 10; i++) v[i - 2] = atof(words[i]);
    build();
    if (count_of > 1) {
        const char *what = words[1];
        seed_with((uint64_t)atoll(words[count_of - 1]));
        if (!strcmp(what, "serial") && count_of == 7) {
            serial((int)v[0], (int)v[1], v[2], (long)v[3]);
            return 0;
        }
        if (!strcmp(what, "parallel") && count_of == 7) {
            parallel((int)v[0], (int)v[1], v[2], (long)v[3]);
            return 0;
        }
        if (!strcmp(what, "repeat") && count_of == 9) {
            repeat((int)v[0], (int)v[1], (int)v[2], (int)v[3], v[4], (long)v[5], 0);
            return 0;
        }
        if (!strcmp(what, "endings") && count_of == 9) {
            repeat((int)v[0], (int)v[1], (int)v[2], (int)v[3], v[4], (long)v[5], 1);
            return 0;
        }
        if (!strcmp(what, "channel") && count_of == 8) {
            channel((int)v[0], (int)v[1], (int)v[2], v[3], (long)v[4]);
            return 0;
        }
        if (!strcmp(what, "product") && count_of == 6) {
            product((int)v[0], v[1], (long)v[2]);
            return 0;
        }
        if (!strcmp(what, "curve") && count_of == 8) {
            measure((int)v[0], (int)v[1], v[2], v[3], (long)v[4]);
            return 0;
        }
    }
    fprintf(stderr, "usage: see the comment at the top of ch96_simulation.c\n");
    return 2;
}
