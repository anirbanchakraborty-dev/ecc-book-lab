/* Bit and block errors of windowed turbo decoders for chapter 97,
 * "Turbo Decoder Architecture".
 *
 * The code is the parallel turbo code of chapters 93 to 96 with 1024 message
 * places and the interleaver f(x) = (31 x + 64 x^2) mod 1024. The last 24
 * message bits are the CRC of the first 1000. Every encoder is driven back to
 * state 00 by two tail inputs of its own, so a block has 3080 values.
 *
 * All decoders see the same received values and make eight iterations.
 * Decoder 0 is log-MAP in floating point with full recursions. The others
 * work in integers with a step of 1/4: channel values are rounded and clipped
 * to -31..31, extrinsic values and the sum of prior and channel value to
 * -127..127, and the correction of the maximum is 3 2 2 2 1 1 1 1 1 for the
 * distances 0 to 8 and 0 above. The branch metric of a tick is the sum of the
 * two values whose bit is 0.
 *
 *   ch97_simulation dB blocks seed
 *       One line for each decoder and iteration:
 *         errors decoder iteration wrong_bits wrong_blocks sum_of_squares
 *       One line for each stopping rule, run on decoder 14:
 *         stop rule never wrong_blocks n1 ... n8
 *       rule 0 stops when both constituent decoders decide every bit alike,
 *       rule 1 when the CRC of the decided bits is correct. n1 to n8 count
 *       the blocks by the number of iterations made, and never counts the
 *       blocks that reach the eighth iteration without meeting the rule.
 *         range largest_state_difference largest_output_difference
 *       for decoder 14.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define K 1024
#define ROUNDS 8
#define STARTS (K / 8 + 1)
#define FAR 160

enum { FULL, EQUAL, TRAINED, KEPT };

/* Rule for the starting values, window length and subblock length. */
static const struct { int rule, window, block; } plan[] = {
  {FULL, K, K},     {FULL, K, K},
  {EQUAL, 8, K},    {EQUAL, 16, K},    {EQUAL, 32, K},    {EQUAL, 64, K},
  {TRAINED, 8, K},  {TRAINED, 16, K},  {TRAINED, 32, K},  {TRAINED, 64, K},
  {KEPT, 8, K},     {KEPT, 16, K},     {KEPT, 32, K},     {KEPT, 64, K},
  {KEPT, 32, 128},  {KEPT, 32, 32},
};
#define DECODERS ((int)(sizeof plan / sizeof plan[0]))
#define DESIGN 14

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

/* A state is 2 * newer + older. */
static int to[4][2], parity[4][2], from[4][2], bit_in[4][2];
static int order[K];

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
  for (int64_t x = 0; x < K; x++) order[x] = (int)((31 * x + 64 * x * x) % K);
}

static void encode(const uint8_t *u, uint8_t *p, uint8_t *tail) {
  int s = 0;
  for (int t = 0; t < K + 2; t++) {
    int in = t < K ? u[t] : ((s >> 1) ^ (s & 1));
    if (t >= K) tail[t - K] = (uint8_t)in;
    p[t] = (uint8_t)parity[s][in];
    s = to[s][in];
  }
}

/* Remainder after division by D^24 + 0x864CFB, highest power first. */
static uint32_t crc(const uint8_t *u, int n) {
  uint32_t r = 0;
  for (int i = 0; i < n; i++) {
    uint32_t top = ((r >> 23) & 1) ^ u[i];
    r = (r << 1) & 0xffffff;
    if (top) r ^= 0x864cfb;
  }
  return r;
}

static int clip(int v, int most) { return v > most ? most : v < -most ? -most : v; }

static const int extra[9] = {3, 2, 2, 2, 1, 1, 1, 1, 1};

static inline int join(int a, int b) {
  int gap = a - b;
  if (gap < 0) {
    gap = -gap;
    a = b;
  }
  return gap < 9 ? a + extra[gap] : a;
}

static int spread(const int *v) {
  int high = v[0], low = v[0];
  for (int s = 1; s < 4; s++) {
    if (v[s] > high) high = v[s];
    if (v[s] < low) low = v[s];
  }
  return high - low;
}

static void step(const int *in, int *out, int x, int p) {
  const int g[2][2] = {{x + p, x}, {p, 0}};
  for (int t = 0; t < 4; t++) {
    int s0 = from[t][0], u0 = bit_in[t][0], s1 = from[t][1], u1 = bit_in[t][1];
    out[t] = join(in[s0] + g[u0][parity[s0][u0]], in[s1] + g[u1][parity[s1][u1]]);
  }
}

static void back(const int *in, int *out, int x, int p) {
  const int g[2][2] = {{x + p, x}, {p, 0}};
  for (int s = 0; s < 4; s++)
    out[s] = join(in[to[s][0]] + g[0][parity[s][0]], in[to[s][1]] + g[1][parity[s][1]]);
}

/* Starting values that outlive a pass: backward metrics at the window
 * boundaries and forward metrics at the first tick of a subblock. */
static int behind[2][STARTS][4], ahead[2][STARTS][4];
static int widest, widest_out;

static void store(int *place, const int *v) {
  int high = v[0];
  for (int s = 1; s < 4; s++) if (v[s] > high) high = v[s];
  for (int s = 0; s < 4; s++) place[s] = v[s] - high;
}

/* One pass over a constituent trellis. x holds prior plus channel value of the
 * message places, p the parity values and last the metrics after place K. */
static void pass(int decoder, int half, const int *x, const int *p, const int *last, int *out) {
  static int a[K + 1][4];
  int rule = plan[decoder].rule, w = plan[decoder].window, block = plan[decoder].block;
  int old[STARTS][4], measured = decoder == DESIGN;

  for (int first = 0; first < K; first += block) {
    int now[4] = {0, -FAR, -FAR, -FAR};
    if (first) memcpy(now, ahead[half][first / block], sizeof now);
    for (int t = first; t < first + block; t++) {
      memcpy(a[t], now, sizeof now);
      if (measured && spread(now) > widest) widest = spread(now);
      step(a[t], now, x[t], p[t]);
    }
    if (first + block < K) memcpy(old[first / block + 1], now, sizeof now);
  }
  for (int u = 1; u < K / block; u++) store(ahead[half][u], old[u]);

  /* The windows are taken from the last to the first. A window that ends at
   * the end of a subblock of two or more windows meets the values that the
   * next subblock has stored in this pass, every other window the values of
   * the pass before. */
  if (rule == KEPT) memcpy(old, behind[half], sizeof old);
  for (int end = K; end > 0; end -= w) {
    int b[4] = {0, 0, 0, 0}, next[4];
    if (end == K) {
      memcpy(b, last, sizeof b);
    } else if (rule == KEPT) {
      int fresh = end % block == 0 && block > w;
      memcpy(b, fresh ? behind[half][end / w] : old[end / w], sizeof b);
    } else if (rule == TRAINED) {
      int far = end + w;
      if (far == K) memcpy(b, last, sizeof b);
      for (int t = far - 1; t >= end; t--) {
        back(b, next, x[t], p[t]);
        memcpy(b, next, sizeof b);
      }
    }
    for (int t = end - 1; t >= end - w; t--) {
      int way[2][4];
      for (int s = 0; s < 4; s++)
        for (int u = 0; u < 2; u++)
          way[u][s] = a[t][s] + (parity[s][u] ? 0 : p[t]) + b[to[s][u]];
      int zero = join(join(way[0][0], way[0][1]), join(way[0][2], way[0][3]));
      int one = join(join(way[1][0], way[1][1]), join(way[1][2], way[1][3]));
      out[t] = zero - one;
      if (measured) {
        if (spread(b) > widest) widest = spread(b);
        int gap = abs(out[t]);
        for (int u = 0; u < 2; u++) if (spread(way[u]) > gap) gap = spread(way[u]);
        if (gap > widest_out) widest_out = gap;
      }
      back(b, next, x[t], p[t]);
      memcpy(b, next, sizeof b);
    }
    if (rule == KEPT && end - w > 0) store(behind[half][(end - w) / w], b);
  }
}

static double join_exact(double a, double b) {
  double high = a > b ? a : b, gap = fabs(a - b);
  return gap > 40 ? high : high + log1p(exp(-gap));
}

static void pass_exact(const double *x, const double *p, const double *last, double *out) {
  static double a[K + 1][4];
  for (int s = 0; s < 4; s++) a[0][s] = s ? -1e100 : 0;
  for (int t = 0; t < K; t++)
    for (int e = 0; e < 4; e++) {
      double v[2];
      for (int i = 0; i < 2; i++) {
        int s = from[e][i], u = bit_in[e][i];
        v[i] = a[t][s] + (u ? 0 : x[t]) + (parity[s][u] ? 0 : p[t]);
      }
      a[t + 1][e] = join_exact(v[0], v[1]);
    }
  double b[4];
  memcpy(b, last, sizeof b);
  for (int t = K - 1; t >= 0; t--) {
    double side[2], next[4];
    for (int u = 0; u < 2; u++) {
      double way[4];
      for (int s = 0; s < 4; s++) way[s] = a[t][s] + (parity[s][u] ? 0 : p[t]) + b[to[s][u]];
      side[u] = join_exact(join_exact(way[0], way[1]), join_exact(way[2], way[3]));
    }
    out[t] = side[0] - side[1];
    for (int s = 0; s < 4; s++)
      next[s] = join_exact(b[to[s][0]] + x[t] + (parity[s][0] ? 0 : p[t]),
                           b[to[s][1]] + (parity[s][1] ? 0 : p[t]));
    memcpy(b, next, sizeof b);
  }
}

static uint8_t u[K], decided[ROUNDS][K], early[K];
static double soft[K], soft_p[2][K + 2], soft_tail[2][2];
static int hard[K], hard_p[2][K + 2], hard_tail[2][2];
static int alike[ROUNDS];

/* The metrics after place K follow from the two tail inputs. */
static void ends(double *exact, int *whole, int half) {
  for (int s = 0; s < 4; s++) {
    int now = s;
    exact[s] = whole[s] = 0;
    for (int i = 0; i < 2; i++) {
      int in = (now >> 1) ^ (now & 1), out = parity[now][in];
      exact[s] += (in ? 0 : soft_tail[half][i]) + (out ? 0 : soft_p[half][K + i]);
      whole[s] += (in ? 0 : hard_tail[half][i]) + (out ? 0 : hard_p[half][K + i]);
      now = to[now][in];
    }
  }
}

static void decode_exact(void) {
  static double prior[K], x[K], out[K];
  double last[2][4];
  int unused[4];
  for (int h = 0; h < 2; h++) ends(last[h], unused, h);
  memset(prior, 0, sizeof prior);
  for (int i = 0; i < ROUNDS; i++)
    for (int h = 0; h < 2; h++) {
      for (int t = 0; t < K; t++) {
        int at = h ? order[t] : t;
        x[t] = prior[at] + soft[at];
      }
      pass_exact(x, soft_p[h], last[h], out);
      for (int t = 0; t < K; t++) {
        int at = h ? order[t] : t;
        prior[at] = out[t];
        if (h) decided[i][at] = x[t] + out[t] < 0;
      }
    }
}

static void decode(int decoder) {
  static int prior[K], x[K], out[K];
  double unused[4];
  int last[2][4];
  for (int h = 0; h < 2; h++) ends(unused, last[h], h);
  memset(prior, 0, sizeof prior);
  memset(behind, 0, sizeof behind);
  memset(ahead, 0, sizeof ahead);
  for (int i = 0; i < ROUNDS; i++) {
    alike[i] = 1;
    for (int h = 0; h < 2; h++) {
      for (int t = 0; t < K; t++) {
        int at = h ? order[t] : t;
        x[t] = clip(prior[at] + hard[at], 127);
      }
      pass(decoder, h, x, hard_p[h], last[h], out);
      for (int t = 0; t < K; t++) {
        int at = h ? order[t] : t;
        uint8_t bit = x[t] + out[t] < 0;
        prior[at] = clip(out[t], 127);
        if (!h) early[at] = bit;
        else {
          decided[i][at] = bit;
          if (bit != early[at]) alike[i] = 0;
        }
      }
    }
  }
}

static double received(int bit, double sigma) {
  return 2 * (1 - 2 * bit + sigma * normal()) / (sigma * sigma);
}

static int quantized(double v) { return clip((int)lround(4 * v), 31); }

int main(int argc, char **argv) {
  if (argc != 4) return 2;
  double sigma = sqrt(3080.0 / 1024 / 2 / pow(10, atof(argv[1]) / 10));
  int blocks = atoi(argv[2]);
  seed_with(strtoull(argv[3], NULL, 10));
  build();

  static int64_t bits[DECODERS][ROUNDS], wrong[DECODERS][ROUNDS], squares[DECODERS][ROUNDS];
  int64_t made[2][ROUNDS] = {{0}}, never[2] = {0, 0}, left[2] = {0, 0};
  static uint8_t mixed[K], p[2][K + 2], tail[2][2];
  for (int n = 0; n < blocks; n++) {
    for (int i = 0; i < K - 24; i++) u[i] = (uint8_t)(draw() >> 63);
    uint32_t check = crc(u, K - 24);
    for (int i = 0; i < 24; i++) u[K - 24 + i] = (check >> (23 - i)) & 1;
    for (int t = 0; t < K; t++) mixed[t] = u[order[t]];
    encode(u, p[0], tail[0]);
    encode(mixed, p[1], tail[1]);
    for (int t = 0; t < K; t++) hard[t] = quantized(soft[t] = received(u[t], sigma));
    for (int h = 0; h < 2; h++) {
      for (int t = 0; t < K + 2; t++) hard_p[h][t] = quantized(soft_p[h][t] = received(p[h][t], sigma));
      for (int i = 0; i < 2; i++) hard_tail[h][i] = quantized(soft_tail[h][i] = received(tail[h][i], sigma));
    }
    for (int d = 0; d < DECODERS; d++) {
      if (d) decode(d);
      else decode_exact();
      int count[ROUNDS];
      for (int i = 0; i < ROUNDS; i++) {
        count[i] = 0;
        for (int t = 0; t < K; t++) count[i] += decided[i][t] != u[t];
        bits[d][i] += count[i];
        wrong[d][i] += count[i] > 0;
        squares[d][i] += (int64_t)count[i] * count[i];
      }
      if (d == DESIGN)
        for (int rule = 0; rule < 2; rule++) {
          int i = 0;
          while (i < ROUNDS && !(rule ? crc(decided[i], K) == 0 : alike[i])) i++;
          if (i == ROUNDS) {
            never[rule]++;
            i--;
          }
          made[rule][i]++;
          left[rule] += count[i] > 0;
        }
    }
  }
  for (int d = 0; d < DECODERS; d++)
    for (int i = 0; i < ROUNDS; i++)
      printf("errors %d %d %lld %lld %lld\n", d, i + 1, (long long)bits[d][i],
             (long long)wrong[d][i], (long long)squares[d][i]);
  for (int rule = 0; rule < 2; rule++) {
    printf("stop %d %lld %lld", rule, (long long)never[rule], (long long)left[rule]);
    for (int i = 0; i < ROUNDS; i++) printf(" %lld", (long long)made[rule][i]);
    printf("\n");
  }
  printf("range %d %d\n", widest, widest_out);
  return 0;
}
