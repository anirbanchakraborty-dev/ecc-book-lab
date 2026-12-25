/* Bit and block errors of the turbo code of chapter 93,
 * "Turbo Codes and Iterative Decoding".
 *
 * Two recursive systematic encoders with feedback 1 + D + D^2 and parity
 * 1 + D^2 read the same message, the second one through a permutation. Each
 * encoder starts in state 00 and is driven back to it by two tail inputs of
 * its own, which are sent together with their parity bits. A block of k
 * message bits therefore has 3k + 8 values. Every message gets a new
 * permutation, drawn with equal probability from all of them, new bits and
 * new noise. All decoders see the same received values.
 *
 *   ch93_simulation block k iterations decoders dB messages seed
 *       decoders is a string of digits:
 *         0  log-MAP
 *         1  max-log-MAP
 *         2  max-log-MAP with every extrinsic value multiplied by 0.75
 *         3  log-MAP, but the full output is passed on
 *       One line for each decoder and iteration:
 *         decoder iteration wrong_bits wrong_blocks sum_of_squares two nearer
 *       where sum_of_squares adds the square of the wrong bits of a message,
 *       two counts the blocks with exactly two wrong bits, and nearer counts
 *       the wrong blocks whose decided word fits the received values better
 *       than the sent word. After the lines of decoder 0 one more line,
 *         stop sum_of_iterations wrong_blocks agreed
 *       for the rule that ends a block after the first iteration in which
 *       both constituent decoders decide every bit alike.
 *
 *   ch93_simulation small k iterations dB messages seed
 *       log-MAP loop against the sum over all 2^k messages:
 *         settled bits_unlike blocks_unlike settled_unlike loop_blocks
 *         map_blocks word_blocks
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MOST 65538
#define NEVER -1e100

static uint64_t word[4];

static uint64_t rotate(uint64_t x, int n) { return (x << n) | (x >> (64 - n)); }

/* xoshiro256++ */
static uint64_t draw(void) {
  uint64_t out = rotate(word[0] + word[3], 23) + word[0];
  uint64_t t = word[1] << 17;
  word[2] ^= word[0];
  word[3] ^= word[1];
  word[1] ^= word[2];
  word[0] ^= word[3];
  word[2] ^= t;
  word[3] = rotate(word[3], 45);
  return out;
}

static void seed_with(uint64_t seed) {
  for (int i = 0; i < 4; i++) {
    uint64_t z = (seed += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    word[i] = z ^ (z >> 31);
  }
}

static double uniform(void) { return (double)(draw() >> 11) * 0x1.0p-53; }

/* The polar method. Both values of a pair are used. */
static double normal(void) {
  static int held = 0;
  static double kept;
  if (held) {
    held = 0;
    return kept;
  }
  double a, b, s;
  do {
    a = 2 * uniform() - 1;
    b = 2 * uniform() - 1;
    s = a * a + b * b;
  } while (s >= 1 || s == 0);
  double f = sqrt(-2 * log(s) / s);
  kept = b * f;
  held = 1;
  return a * f;
}

/* A state is 2 * newer + older. to, parity, and the two branches into a state. */
static int to[4][2], parity[4][2], from[4][2], bit_in[4][2];

static void build(void) {
  int seen[4] = {0, 0, 0, 0};
  for (int s = 0; s < 4; s++)
    for (int u = 0; u < 2; u++) {
      int newer = s >> 1, older = s & 1, w = u ^ newer ^ older, t = 2 * w + newer;
      to[s][u] = t;
      parity[s][u] = w ^ older;
      from[t][seen[t]] = s;
      bit_in[t][seen[t]++] = u;
    }
}

/* Reads k bits, fills k + 2 parities and the two tail inputs. */
static void encode(int k, const uint8_t *u, uint8_t *p, uint8_t *tail) {
  int s = 0;
  for (int t = 0; t < k + 2; t++) {
    int in = t < k ? u[t] : ((s >> 1) ^ (s & 1));
    if (t >= k) tail[t - k] = (uint8_t)in;
    p[t] = (uint8_t)parity[s][in];
    s = to[s][in];
  }
}

static double join(double a, double b, int exact) {
  double high = a > b ? a : b;
  if (!exact) return high;
  double gap = fabs(a - b);
  return gap > 40 ? high : high + log1p(exp(-gap));
}

/* One pass over a constituent trellis. known holds prior plus channel value of
 * the k message bits and the channel values of the two tail inputs, chan the
 * channel values of the parities, all as logarithms of ratios with bit 0 on
 * top. out gets the output of the k message bits. */
static double ahead[MOST + 1][4];

static void passes(int k, const double *known, const double *chan, int exact, double *out) {
  int n = k + 2;
  ahead[0][0] = 0;
  for (int s = 1; s < 4; s++) ahead[0][s] = NEVER;
  for (int t = 0; t < n; t++) {
    for (int s = 0; s < 4; s++) {
      double m[2];
      for (int i = 0; i < 2; i++) {
        int f = from[s][i], u = bit_in[s][i];
        m[i] = ahead[t][f] + 0.5 * ((u ? -known[t] : known[t]) + (parity[f][u] ? -chan[t] : chan[t]));
        if (t >= k && to[f][u] >= 2) m[i] = NEVER;
      }
      ahead[t + 1][s] = join(m[0], m[1], exact);
    }
  }
  double back[4] = {0, NEVER, NEVER, NEVER}, next[4];
  for (int t = n - 1; t >= 0; t--) {
    double side[2] = {NEVER, NEVER};
    for (int s = 0; s < 4; s++) {
      double m[2];
      for (int u = 0; u < 2; u++) {
        double g = 0.5 * ((u ? -known[t] : known[t]) + (parity[s][u] ? -chan[t] : chan[t]));
        m[u] = (t >= k && to[s][u] >= 2) ? NEVER : g + back[to[s][u]];
        if (t < k) side[u] = join(side[u], ahead[t][s] + m[u], exact);
      }
      next[s] = join(m[0], m[1], exact);
    }
    memcpy(back, next, sizeof back);
    if (t < k) out[t] = side[0] - side[1];
  }
}

static uint8_t u[MOST], v[MOST], p1[MOST], p2[MOST], tail1[2], tail2[2];
static double sys[MOST], sys2[MOST], par1[MOST], par2[MOST];
static int order[MOST];

/* Bits, permutation, code word and channel values of one message. */
static void message(int k, double sigma) {
  double scale = 2 / (sigma * sigma);
  for (int t = 0; t < k; t++) u[t] = (uint8_t)(draw() >> 63);
  for (int t = 0; t < k; t++) order[t] = t;
  for (int t = k - 1; t > 0; t--) {
    int j = (int)(((unsigned __int128)draw() * (unsigned)(t + 1)) >> 64);
    int hold = order[t];
    order[t] = order[j];
    order[j] = hold;
  }
  for (int t = 0; t < k; t++) v[t] = u[order[t]];
  encode(k, u, p1, tail1);
  encode(k, v, p2, tail2);
  for (int t = 0; t < k; t++) sys[t] = scale * ((u[t] ? -1 : 1) + sigma * normal());
  for (int t = 0; t < 2; t++) sys[k + t] = scale * ((tail1[t] ? -1 : 1) + sigma * normal());
  for (int t = 0; t < k + 2; t++) par1[t] = scale * ((p1[t] ? -1 : 1) + sigma * normal());
  for (int t = 0; t < 2; t++) sys2[k + t] = scale * ((tail2[t] ? -1 : 1) + sigma * normal());
  for (int t = 0; t < k + 2; t++) par2[t] = scale * ((p2[t] ? -1 : 1) + sigma * normal());
  for (int t = 0; t < k; t++) sys2[t] = sys[order[t]];
}

/* The inner product of a word with the channel values. */
static double fit(int k, const uint8_t *x) {
  static uint8_t y[MOST], a[MOST], b[MOST];
  uint8_t ta[2], tb[2];
  double sum = 0;
  for (int t = 0; t < k; t++) y[t] = x[order[t]];
  encode(k, x, a, ta);
  encode(k, y, b, tb);
  for (int t = 0; t < k; t++) sum += x[t] ? -sys[t] : sys[t];
  for (int t = 0; t < 2; t++) sum += (ta[t] ? -sys[k + t] : sys[k + t]) + (tb[t] ? -sys2[k + t] : sys2[k + t]);
  for (int t = 0; t < k + 2; t++) sum += (a[t] ? -par1[t] : par1[t]) + (b[t] ? -par2[t] : par2[t]);
  return sum;
}

static double prior1[MOST], prior2[MOST], known[MOST], out1[MOST], out2[MOST];

static void clear(int k) { for (int t = 0; t < k; t++) prior1[t] = 0; }

/* One iteration. Leaves the output of each decoder in out1, in the order of
 * the message, and out2, in the order of the second encoder. Returns 1 when
 * both decide every bit alike. */
static int iterate(int k, int how) {
  int exact = how == 0 || how == 3, alike = 1;
  double factor = how == 2 ? 0.75 : 1;
  for (int t = 0; t < k; t++) known[t] = sys[t] + prior1[t];
  known[k] = sys[k];
  known[k + 1] = sys[k + 1];
  passes(k, known, par1, exact, out1);
  for (int t = 0; t < k; t++) {
    int j = order[t];
    prior2[t] = how == 3 ? out1[j] : factor * (out1[j] - prior1[j] - sys[j]);
    known[t] = sys2[t] + prior2[t];
  }
  known[k] = sys2[k];
  known[k + 1] = sys2[k + 1];
  passes(k, known, par2, exact, out2);
  for (int t = 0; t < k; t++) {
    int j = order[t];
    prior1[j] = how == 3 ? out2[t] : factor * (out2[t] - prior2[t] - sys2[t]);
    if ((out1[j] < 0) != (out2[t] < 0)) alike = 0;
  }
  return alike;
}

static int block(int argc, char **argv) {
  if (argc != 8) return 2;
  int k = atoi(argv[2]), rounds = atoi(argv[3]);
  const char *hows = argv[4];
  double dB = atof(argv[5]);
  long messages = atol(argv[6]);
  if (k < 2 || k + 2 > MOST || rounds < 1 || rounds > 40) return 2;
  seed_with(strtoull(argv[7], NULL, 10));
  double rate = (double)k / (3 * k + 8), sigma = 1 / sqrt(2 * rate * pow(10, dB / 10));
  static long wrong[4][41], blocks[4][41], squares[4][41], two[4][41], nearer[4][41];
  long stop_sum = 0, stop_wrong = 0, stop_alike = 0;
  static uint8_t x[MOST];
  for (long n = 0; n < messages; n++) {
    message(k, sigma);
    double sent = fit(k, u);
    for (const char *c = hows; *c; c++) {
      int how = *c - '0', stopped = 0;
      clear(k);
      for (int r = 1; r <= rounds; r++) {
        int alike = iterate(k, how);
        long bad = 0;
        for (int t = 0; t < k; t++) {
          x[order[t]] = out2[t] < 0;
          bad += x[order[t]] != u[order[t]];
        }
        wrong[how][r] += bad;
        squares[how][r] += bad * bad;
        blocks[how][r] += bad > 0;
        two[how][r] += bad == 2;
        if (bad && fit(k, x) > sent) nearer[how][r]++;
        if (how == 0 && !stopped && (alike || r == rounds)) {
          stopped = 1;
          stop_sum += r;
          stop_wrong += bad > 0;
          stop_alike += alike;
        }
      }
    }
  }
  for (const char *c = hows; *c; c++) {
    int how = *c - '0';
    for (int r = 1; r <= rounds; r++)
      printf("%d %d %ld %ld %ld %ld %ld\n", how, r, wrong[how][r], blocks[how][r], squares[how][r], two[how][r], nearer[how][r]);
    if (how == 0) printf("stop %ld %ld %ld\n", stop_sum, stop_wrong, stop_alike);
  }
  return 0;
}

static int small(int argc, char **argv) {
  if (argc != 7) return 2;
  int k = atoi(argv[2]), rounds = atoi(argv[3]);
  double dB = atof(argv[4]);
  long messages = atol(argv[5]);
  if (k < 2 || k > 16 || rounds < 2) return 2;
  seed_with(strtoull(argv[6], NULL, 10));
  double rate = (double)k / (3 * k + 8), sigma = 1 / sqrt(2 * rate * pow(10, dB / 10));
  long settled = 0, bits_unlike = 0, blocks_unlike = 0, settled_unlike = 0;
  long loop_blocks = 0, map_blocks = 0, word_blocks = 0;
  for (long n = 0; n < messages; n++) {
    message(k, sigma);
    double before[16], change = 0, top[16][2], best = NEVER;
    int chosen = 0;
    clear(k);
    for (int r = 1; r <= rounds; r++) {
      if (r == rounds) for (int t = 0; t < k; t++) before[t] = out2[t];
      iterate(k, 0);
    }
    for (int t = 0; t < k; t++) change = fmax(change, fabs(out2[t] - before[t]));
    for (int t = 0; t < k; t++) top[t][0] = top[t][1] = NEVER;
    for (int m = 0; m < 1 << k; m++) {
      uint8_t x[16];
      for (int t = 0; t < k; t++) x[t] = (m >> t) & 1;
      double weight = 0.5 * fit(k, x);
      if (weight > best) best = weight, chosen = m;
      for (int t = 0; t < k; t++) top[t][x[t]] = join(top[t][x[t]], weight, 1);
    }
    long unlike = 0, loop_bad = 0, map_bad = 0, word_bad = 0;
    for (int t = 0; t < k; t++) {
      int j = order[t], loop = out2[t] < 0, map = top[j][0] < top[j][1];
      unlike += loop != map;
      loop_bad += loop != u[j];
      map_bad += map != u[j];
      word_bad += ((chosen >> j) & 1) != u[j];
    }
    int calm = change < 1e-6;
    settled += calm;
    bits_unlike += unlike;
    blocks_unlike += unlike > 0;
    settled_unlike += calm && unlike > 0;
    loop_blocks += loop_bad > 0;
    map_blocks += map_bad > 0;
    word_blocks += word_bad > 0;
  }
  printf("%ld %ld %ld %ld %ld %ld %ld\n", settled, bits_unlike, blocks_unlike, settled_unlike, loop_blocks, map_blocks, word_blocks);
  return 0;
}

int main(int argc, char **argv) {
  build();
  int code = 2;
  if (argc > 1 && !strcmp(argv[1], "block")) code = block(argc, argv);
  if (argc > 1 && !strcmp(argv[1], "small")) code = small(argc, argv);
  if (code == 2) fprintf(stderr, "usage: see the head of ch93_simulation.c\n");
  return code;
}
