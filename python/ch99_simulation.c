/* Block errors of two max-log-MAP turbo decoders for chapter 99,
 * "Project: A Max-Log-MAP SISO Decoder".
 *
 * The code is the turbo code of LTE without its rate matching: two encoders
 * with feedback 1 + D^2 + D^3 and parity 1 + D + D^3, the interleaver
 * (f1 t + f2 t^2) mod k and three tail steps for each encoder, all sent, so a
 * block of k message bits has 3k + 12 values. The channel adds Gaussian noise
 * to levels +1 for a bit 0 and -1 for a bit 1, and Eb/N0 counts the tails.
 *
 * Both decoders see the same received values, multiply every extrinsic value
 * by three quarters and make eight iterations.
 *   floating  works on whole blocks in floating point.
 *   unit      does what the circuit hdl/turbo/siso_unit.sv does. Received
 *             values are multiplied by GAIN, rounded and limited to -31..31,
 *             extrinsic values and their sums with received values to
 *             -127..127, and the backward metrics start anew in every window
 *             of 32 places at the metrics of the iteration before. The state
 *             metrics are integers of 16 bits that wrap.
 *
 *   ch99_simulation errors k dB batches seed
 *       wrong bits and wrong blocks of the floating decoder, the same of the
 *       unit, the blocks that both get wrong, and the blocks, eight a batch.
 *   ch99_simulation dump k dB seed
 *       eight blocks, one after the other. For each block a line of its
 *       message, lines with the levels of the message, of the parity bits of
 *       both encoders, and of the tail inputs and tail parity bits of the
 *       first and of the second encoder, and for each half iteration a line of
 *       extrinsic values and a line of decisions of the unit, tail included.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define LANES 8
#define ROUNDS 8
#define LONGEST 6144
#define TICKS (LONGEST + 3)
#ifndef WINDOW
#define WINDOW 32
#endif
#ifndef GAIN
#define GAIN 8.0f
#endif
#define START 344
#define TOP 127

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
  s = sqrt(-2 * log(s) / s);
  kept = b * s;
  held = 1;
  return a * s;
}

/* The state after a step from state s with message bit u, and its parity bit. */
static inline int next_of(int s, int u) { return ((u ^ (s >> 1) ^ s) & 1) << 2 | s >> 1; }
static inline int parity_of(int s, int u) { return (u ^ (s >> 1) ^ (s >> 2)) & 1; }

typedef float Real[LANES];
typedef int16_t Whole[LANES];

#define EACH for (int l = 0; l < LANES; l++)

/* The floating decoder of one encoder: extrinsic values without scaling. */
static void floating(int n, const Real *v, const Real *q, Real *e) {
  static Real a[TICKS + 1][8];
  Real b[8], next[8], g[4], best[2], path;
  for (int s = 0; s < 8; s++) EACH a[0][s][l] = b[s][l] = s ? -1e6f : 0;
  for (int t = 0; t < n; t++) {
    EACH { g[0][l] = v[t][l] + q[t][l]; g[1][l] = v[t][l]; g[2][l] = q[t][l]; g[3][l] = 0; }
    for (int s = 0; s < 8; s++) EACH a[t + 1][s][l] = -1e9f;
    for (int s = 0; s < 8; s++)
      for (int u = 0; u < 2; u++) {
        float *to = a[t + 1][next_of(s, u)], *from = a[t][s], *add = g[2 * u + parity_of(s, u)];
        EACH { float x = from[l] + add[l]; to[l] = x > to[l] ? x : to[l]; }
      }
    Real top;
    EACH top[l] = a[t + 1][0][l];
    for (int s = 0; s < 8; s++) EACH a[t + 1][s][l] -= top[l];
  }
  for (int t = n - 1; t >= 0; t--) {
    EACH { g[0][l] = v[t][l] + q[t][l]; g[1][l] = v[t][l]; g[2][l] = q[t][l]; g[3][l] = 0; }
    EACH best[0][l] = best[1][l] = -1e9f;
    for (int s = 0; s < 8; s++) EACH next[s][l] = -1e9f;
    for (int s = 0; s < 8; s++)
      for (int u = 0; u < 2; u++) {
        int z = parity_of(s, u);
        float *from = b[next_of(s, u)];
        EACH {
          path[l] = a[t][s][l] + from[l] + g[2 + z][l];
          best[u][l] = path[l] > best[u][l] ? path[l] : best[u][l];
          path[l] = from[l] + g[2 * u + z][l];
          next[s][l] = path[l] > next[s][l] ? path[l] : next[s][l];
        }
      }
    EACH e[t][l] = best[0][l] - best[1][l];
    for (int s = 0; s < 8; s++) EACH b[s][l] = next[s][l] - next[0][l];
  }
}

static inline int16_t larger(int16_t a, int16_t b) { return (int16_t)(a - b) >= 0 ? a : b; }
static inline int16_t limit(int x, int top) { return x > top ? top : x < -top ? -top : x; }

/* The unit. kept[j] holds the backward metrics behind window j. */
static void unit(int n, int fresh, const Whole *v, const Whole *q, Whole kept[][8], Whole *e, Whole *bit) {
  static Whole a[TICKS + 1][8];
  Whole b[8], next[8], g[4], best[2];
  for (int s = 0; s < 8; s++) EACH a[0][s][l] = s ? -START : 0;
  for (int t = 0; t < n; t++) {
    EACH { g[0][l] = v[t][l] + q[t][l]; g[1][l] = v[t][l]; g[2][l] = q[t][l]; g[3][l] = 0; }
    for (int s = 0; s < 8; s++) {
      /* the two states in front of s = w s1 s2 differ in s3 */
      int p = 2 * s & 7, w = s >> 2, u = (w ^ p >> 1) & 1, z = (w ^ p >> 2) & 1;
      int16_t *zero = g[2 * u + z], *one = g[2 * !u + !z];
      EACH a[t + 1][s][l] = larger(a[t][p][l] + zero[l], a[t][p + 1][l] + one[l]);
    }
  }
  for (int j = 0; j * WINDOW < n; j++) {
    int end = (j + 1) * WINDOW < n ? (j + 1) * WINDOW : n;
    for (int s = 0; s < 8; s++)
      EACH b[s][l] = end == n ? (s ? -START : 0) : fresh ? 0 : kept[j][s][l];
    for (int t = end - 1; t >= j * WINDOW; t--) {
      EACH { g[0][l] = v[t][l] + q[t][l]; g[1][l] = v[t][l]; g[2][l] = q[t][l]; g[3][l] = 0; }
      for (int u = 0; u < 2; u++)
        for (int s = 0; s < 8; s++) {
          int16_t *add = g[2 + parity_of(s, u)], *from = b[next_of(s, u)];
          EACH {
            int16_t path = a[t][s][l] + from[l] + add[l];
            best[u][l] = s ? larger(best[u][l], path) : path;
          }
        }
      EACH {
        int x = (int16_t)(best[0][l] - best[1][l]);
        e[t][l] = limit((3 * x + (x < 0 ? 1 : 2)) >> 2, TOP);
        bit[t][l] = x + v[t][l] < 0;
      }
      for (int s = 0; s < 8; s++) {
        int16_t *zero = b[next_of(s, 0)], *one = b[next_of(s, 1)], *g0 = g[parity_of(s, 0)], *g1 = g[2 + parity_of(s, 1)];
        EACH next[s][l] = larger(zero[l] + g0[l], one[l] + g1[l]);
      }
      memcpy(b, next, sizeof b);
    }
    /* window j - 1 has read its old start already */
    if (j) memcpy(kept[j - 1], b, sizeof b);
  }
}

static int k, order[LONGEST];
static uint8_t message[LONGEST][LANES];
/* y[0] message, y[1] and y[2] parity bits with the tails of the encoders behind them, y[3] tail inputs */
static Real y[4][TICKS + 3];
static Whole level[4][TICKS + 3];

static void encode(int which, int l, float sigma) {
  int s = 0;
  for (int t = 0; t < k + 3; t++) {
    int u = t < k ? message[which ? order[t] : t][l] : (s >> 1 ^ s) & 1;
    if (t >= k) y[3][3 * which + t - k][l] = (u ? -1 : 1) + sigma * (float)normal();
    y[1 + which][t][l] = (parity_of(s, u) ? -1 : 1) + sigma * (float)normal();
    s = next_of(s, u);
  }
  if (s) exit(3);
}

static void make_blocks(float sigma) {
  for (int l = 0; l < LANES; l++) {
    for (int t = 0; t < k; t++) {
      message[t][l] = draw() >> 63;
      y[0][t][l] = (message[t][l] ? -1 : 1) + sigma * (float)normal();
    }
    encode(0, l, sigma);
    encode(1, l, sigma);
  }
  for (int i = 0; i < 4; i++)
    for (int t = 0; t < k + 3; t++) EACH level[i][t][l] = limit((int)lrintf(GAIN * y[i][t][l]), 31);
}

static void decode_floating(uint8_t out[][LANES]) {
  static Real prior[LONGEST], v[TICKS], e[TICKS];
  memset(prior, 0, sizeof prior);
  for (int i = 0; i < 2 * ROUNDS; i++) {
    int half = i & 1;
    for (int t = 0; t < k; t++) {
      int at = half ? order[t] : t;
      EACH v[t][l] = y[0][at][l] + prior[at][l];
    }
    for (int t = 0; t < 3; t++) EACH v[k + t][l] = y[3][3 * half + t][l];
    floating(k + 3, v, y[1 + half], e);
    for (int t = 0; t < k; t++) {
      int at = half ? order[t] : t;
      EACH { prior[at][l] = 0.75f * e[t][l]; out[at][l] = v[t][l] + e[t][l] < 0; }
    }
  }
}

static void print_line(const Whole *x, int n, int l) {
  for (int t = 0; t < n; t++) printf("%d%c", x[t][l], t == n - 1 ? '\n' : ' ');
}

static void decode_unit(uint8_t out[][LANES], Whole *e_all, Whole *bit_all) {
  static Whole prior[LONGEST], v[TICKS], kept[2][TICKS / WINDOW + 1][8], e[TICKS], bit[TICKS];
  memset(prior, 0, sizeof prior);
  for (int i = 0; i < 2 * ROUNDS; i++) {
    int half = i & 1;
    for (int t = 0; t < k; t++) {
      int at = half ? order[t] : t;
      EACH v[t][l] = limit(level[0][at][l] + prior[at][l], TOP);
    }
    for (int t = 0; t < 3; t++) EACH v[k + t][l] = level[3][3 * half + t][l];
    unit(k + 3, i < 2, v, level[1 + half], kept[half], e, bit);
    if (e_all) {
      memcpy(e_all + i * (k + 3), e, sizeof(Whole) * (k + 3));
      memcpy(bit_all + i * (k + 3), bit, sizeof(Whole) * (k + 3));
    }
    for (int t = 0; t < k; t++) {
      int at = half ? order[t] : t;
      EACH { prior[at][l] = e[t][l]; out[at][l] = bit[t][l]; }
    }
  }
}

int main(int argc, char **argv) {
  static const int table[][3] = {{40, 3, 10}, {1024, 31, 64}, {5056, 39, 158}, {6144, 263, 480}};
  static uint8_t out[2][LONGEST][LANES];
  if (argc < 5) return 2;
  int dump = !strcmp(argv[1], "dump");
  k = atoi(argv[2]);
  float sigma = (float)sqrt((3.0 * k + 12) / k / 2 / pow(10, atof(argv[3]) / 10));
  int found = 0;
  for (int i = 0; i < 4; i++)
    if (table[i][0] == k) {
      found = 1;
      for (int64_t t = 0; t < k; t++) order[t] = (int)((table[i][1] * t + table[i][2] * t * t) % k);
    }
  if (!found) return 2;
  seed_with(strtoull(argv[dump ? 4 : 5], NULL, 10));

  if (dump) {
    Whole *e = malloc(sizeof(Whole) * (k + 3) * 2 * ROUNDS), *bit = malloc(sizeof(Whole) * (k + 3) * 2 * ROUNDS);
    static Whole sent[LONGEST];
    make_blocks(sigma);
    decode_unit(out[1], e, bit);
    for (int t = 0; t < k; t++) EACH sent[t][l] = message[t][l];
    for (int l = 0; l < LANES; l++) {
      print_line(sent, k, l);
      print_line(level[0], k, l);
      print_line(level[1], k, l);
      print_line(level[2], k, l);
      for (int half = 0; half < 2; half++) {
        print_line(level[3] + 3 * half, 3, l);
        print_line(level[1 + half] + k, 3, l);
      }
      for (int i = 0; i < 2 * ROUNDS; i++) {
        print_line(e + i * (k + 3), k + 3, l);
        print_line(bit + i * (k + 3), k + 3, l);
      }
    }
    free(e);
    free(bit);
    return 0;
  }

  long long bits[2] = {0}, blocks[2] = {0}, both = 0, batches = atoll(argv[4]);
  for (long long b = 0; b < batches; b++) {
    make_blocks(sigma);
    decode_floating(out[0]);
    decode_unit(out[1], NULL, NULL);
    for (int l = 0; l < LANES; l++) {
      int wrong[2] = {0};
      for (int d = 0; d < 2; d++) {
        for (int t = 0; t < k; t++) wrong[d] += out[d][t][l] != message[t][l];
        bits[d] += wrong[d];
        blocks[d] += wrong[d] > 0;
      }
      both += wrong[0] && wrong[1];
    }
  }
  printf("%lld %lld %lld %lld %lld %lld\n", bits[0], blocks[0], bits[1], blocks[1], both, batches * LANES);
  return 0;
}
