/* Turbo decoders with different iterations, windows and word lengths for
 * chapter 100, "Lab: Turbo Convergence".
 *
 * The code, the interleavers, the tail bits, the random numbers and the
 * channel are those of ch99_simulation.c: the turbo code of LTE without rate
 * matching, 3k + 12 values for k message bits, levels +1 for a bit 0 and -1 for
 * a bit 1, and Eb/N0 with the tails counted. Every decoder of one run sees the
 * same received values.
 *
 * A decoder is named on the command line.
 *   L   log-MAP on whole blocks in floating point, extrinsic values unscaled
 *   F   max-log-MAP on whole blocks in floating point, extrinsic values times 3/4
 *   I:start:W:gain:q:v:far:bits
 *       max-log-MAP in integers, extrinsic values times 3/4 and rounded.
 *       start  w whole blocks, e windows that start from equal metrics, t
 *              windows that start W places farther back from equal metrics, k
 *              windows that start from the metrics of the iteration before
 *       W      places in a window
 *       gain   steps in the distance from 0 to a sent level
 *       q, v   largest received value, largest extrinsic value and sum
 *       far    metric of a state that is known to be wrong, with its sign turned
 *       bits   bits of a state metric, which wraps
 *
 *   ch100_simulation errors rounds k dB batches seed decoder...
 *       for every decoder a line of wrong blocks after each iteration, a line
 *       of the blocks wrong after each iteration and right after the last, a
 *       line of the blocks right after each iteration and wrong after the last,
 *       and a line with the wrong bits after the last iteration, the half
 *       iterations and the wrong blocks when decoding stops as soon as two half
 *       iterations in a row decide alike, and the half iterations when it stops
 *       at the first half iteration without a wrong bit. Then for every pair of
 *       decoders the blocks that both leave wrong.
 *   ch100_simulation curve k dB batches seed spreads decoder...
 *       spreads is a list with commas of standard deviations of the a priori
 *       LLRs. For every spread and decoder a line with the information of the
 *       extrinsic values from their histogram and their average score.
 *   ch100_simulation path rounds k dB batches seed decoder...
 *       for every decoder and half iteration of the loop a line with the sum of
 *       the scores and the histogram of the extrinsic values, each value times
 *       the sign that was sent.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define LANES 8
#define LONGEST 6144
#define TICKS (LONGEST + 3)
#define SHORTEST 8
#define ROUNDS 16
#define MANY 40
#define EDGE 1023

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

typedef struct {
  char kind, start;
  int window, q, v, far, bits;
  float gain;
} Decoder;

#define EACH for (int l = 0; l < LANES; l++)

/* Max-log-MAP on a whole block, extrinsic values without scaling. */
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

/* The exact extrinsic LLRs, from sums of products. v and q are LLRs here and are limited to -30..30. */
static void exact(int n, const Real *v, const Real *q, Real *e) {
  static Real a[TICKS + 1][8], g[TICKS][4];
  Real b[8], next[8], sum[2], total;
  for (int s = 0; s < 8; s++) EACH a[0][s][l] = b[s][l] = s == 0;
  for (int t = 0; t < n; t++) {
    EACH {
      float x = v[t][l] > 30 ? 30 : v[t][l] < -30 ? -30 : v[t][l];
      float y = q[t][l] > 30 ? 30 : q[t][l] < -30 ? -30 : q[t][l];
      g[t][1][l] = expf(x);
      g[t][2][l] = expf(y);
      g[t][0][l] = g[t][1][l] * g[t][2][l];
      g[t][3][l] = 1;
      total[l] = 0;
    }
    for (int s = 0; s < 8; s++) EACH a[t + 1][s][l] = 0;
    for (int s = 0; s < 8; s++)
      for (int u = 0; u < 2; u++) {
        float *to = a[t + 1][next_of(s, u)], *from = a[t][s], *by = g[t][2 * u + parity_of(s, u)];
        EACH to[l] += from[l] * by[l];
      }
    for (int s = 0; s < 8; s++) EACH total[l] += a[t + 1][s][l];
    for (int s = 0; s < 8; s++) EACH a[t + 1][s][l] /= total[l];
  }
  for (int t = n - 1; t >= 0; t--) {
    EACH sum[0][l] = sum[1][l] = total[l] = 0;
    for (int s = 0; s < 8; s++) EACH next[s][l] = 0;
    for (int s = 0; s < 8; s++)
      for (int u = 0; u < 2; u++) {
        int z = parity_of(s, u);
        float *from = b[next_of(s, u)];
        EACH {
          sum[u][l] += a[t][s][l] * from[l] * g[t][2 + z][l];
          next[s][l] += from[l] * g[t][2 * u + z][l];
        }
      }
    EACH e[t][l] = logf(sum[0][l] + 1e-30f) - logf(sum[1][l] + 1e-30f);
    for (int s = 0; s < 8; s++) EACH total[l] += next[s][l];
    for (int s = 0; s < 8; s++) EACH b[s][l] = next[s][l] / total[l];
  }
}

static inline int16_t limit(int x, int top) { return x > top ? top : x < -top ? -top : x; }

/* The larger of two metrics of 16 - spare bits, which wrap. */
static inline int16_t larger(int16_t a, int16_t b, int spare) {
  return (int16_t)((uint16_t)(a - b) << spare) >= 0 ? a : b;
}

static void before(const Whole *v, const Whole *q, int t, int spare, Whole b[8]) {
  Whole g[4], next[8];
  EACH { g[0][l] = v[t][l] + q[t][l]; g[1][l] = v[t][l]; g[2][l] = q[t][l]; g[3][l] = 0; }
  for (int s = 0; s < 8; s++) {
    int16_t *zero = b[next_of(s, 0)], *one = b[next_of(s, 1)], *g0 = g[parity_of(s, 0)], *g1 = g[2 + parity_of(s, 1)];
    EACH next[s][l] = larger(zero[l] + g0[l], one[l] + g1[l], spare);
  }
  memcpy(b, next, sizeof next);
}

/* Max-log-MAP in integers. kept[j] holds the backward metrics behind window j.
 * With start k and W = 32 it is the function unit of ch99_simulation.c. */
static void whole(const Decoder *d, int n, int fresh, const Whole *v, const Whole *q, Whole kept[][8], Whole *e,
                  Whole *bit) {
  static Whole a[TICKS + 1][8];
  int spare = 16 - d->bits, window = d->start == 'w' ? n : d->window;
  Whole b[8], g[4], best[2];
  for (int s = 0; s < 8; s++) EACH a[0][s][l] = s ? -d->far : 0;
  for (int t = 0; t < n; t++) {
    EACH { g[0][l] = v[t][l] + q[t][l]; g[1][l] = v[t][l]; g[2][l] = q[t][l]; g[3][l] = 0; }
    for (int s = 0; s < 8; s++) {
      /* the two states in front of s = w s1 s2 differ in s3 */
      int p = 2 * s & 7, w = s >> 2, u = (w ^ p >> 1) & 1, z = (w ^ p >> 2) & 1;
      int16_t *zero = g[2 * u + z], *one = g[2 * !u + !z];
      EACH a[t + 1][s][l] = larger(a[t][p][l] + zero[l], a[t][p + 1][l] + one[l], spare);
    }
  }
  for (int j = 0; j * window < n; j++) {
    int end = (j + 1) * window < n ? (j + 1) * window : n;
    int from_end = d->start != 't' ? end : end + window < n ? end + window : n;
    for (int s = 0; s < 8; s++)
      EACH b[s][l] = from_end == n ? (s ? -d->far : 0) : d->start != 'k' || fresh ? 0 : kept[j][s][l];
    for (int t = from_end - 1; t >= end; t--) before(v, q, t, spare, b);
    for (int t = end - 1; t >= j * window; t--) {
      EACH { g[2][l] = q[t][l]; g[3][l] = 0; }
      for (int u = 0; u < 2; u++)
        for (int s = 0; s < 8; s++) {
          int16_t *add = g[2 + parity_of(s, u)], *from = b[next_of(s, u)];
          EACH {
            int16_t path = a[t][s][l] + from[l] + add[l];
            best[u][l] = s ? larger(best[u][l], path, spare) : path;
          }
        }
      EACH {
        int x = (int16_t)((uint16_t)(best[0][l] - best[1][l]) << spare) >> spare;
        e[t][l] = limit((3 * x + (x < 0 ? 1 : 2)) >> 2, d->v);
        bit[t][l] = x + v[t][l] < 0;
      }
      before(v, q, t, spare, b);
    }
    /* window j - 1 has read its old start already */
    if (j) memcpy(kept[j - 1], b, sizeof b);
  }
}

static int k, order[LONGEST];
static float scale; /* the LLR of a received value of 1 */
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
}

static void round_all(const Decoder *d) {
  for (int i = 0; i < 4; i++)
    for (int t = 0; t < k + 3; t++) EACH level[i][t][l] = limit((int)lrintf(d->gain * y[i][t][l]), d->q);
}

typedef struct {
  double score;
  long long times[2 * EDGE + 1];
} Table;

/* Enter the extrinsic value x, in units of 1/gain of a received value, whose bit is u. */
static void enter(Table *table, float x, float gain, int u) {
  float llr = x * scale / gain;
  if (u) { x = -x; llr = -llr; }
  table->score += 1 - (llr > 0 ? log1pf(expf(-llr)) : log1pf(expf(llr)) - llr) * (float)M_LOG2E;
  long at = lrintf(x);
  table->times[EDGE + (at > EDGE ? EDGE : at < -EDGE ? -EDGE : at)]++;
}

/* Decode the blocks. out holds the decisions after every half iteration. */
static void decode(const Decoder *d, int rounds, uint8_t out[][LONGEST][LANES], Table *tables) {
  static Real real[LONGEST], v[TICKS], q[TICKS], e[TICKS];
  static Whole prior[LONGEST], vi[TICKS], ei[TICKS], bit[TICKS], kept[2][TICKS / SHORTEST + 1][8];
  memset(real, 0, sizeof real);
  memset(prior, 0, sizeof prior);
  if (d->kind == 'I') round_all(d);
  for (int i = 0; i < 2 * rounds; i++) {
    int half = i & 1;
    if (d->kind == 'I') {
      for (int t = 0; t < k; t++) {
        int at = half ? order[t] : t;
        EACH vi[t][l] = limit(level[0][at][l] + prior[at][l], d->v);
      }
      for (int t = 0; t < 3; t++) EACH vi[k + t][l] = level[3][3 * half + t][l];
      whole(d, k + 3, i < 2, vi, level[1 + half], kept[half], ei, bit);
      for (int t = 0; t < k; t++) {
        int at = half ? order[t] : t;
        EACH { prior[at][l] = ei[t][l]; out[i][at][l] = bit[t][l]; }
      }
      if (tables)
        for (int t = 0; t < k; t++) EACH enter(&tables[i], prior[t][l], d->gain, message[t][l]);
      continue;
    }
    float by = d->kind == 'L' ? scale : 1, factor = d->kind == 'L' ? 1 : 0.75f;
    for (int t = 0; t < k; t++) {
      int at = half ? order[t] : t;
      EACH v[t][l] = by * y[0][at][l] + real[at][l];
    }
    for (int t = 0; t < 3; t++) EACH v[k + t][l] = by * y[3][3 * half + t][l];
    if (d->kind == 'L') {
      for (int t = 0; t < k + 3; t++) EACH q[t][l] = by * y[1 + half][t][l];
      exact(k + 3, v, q, e);
    } else {
      floating(k + 3, v, y[1 + half], e);
    }
    for (int t = 0; t < k; t++) {
      int at = half ? order[t] : t;
      EACH { real[at][l] = factor * e[t][l]; out[i][at][l] = v[t][l] + e[t][l] < 0; }
    }
    if (tables)
      for (int t = 0; t < k; t++) EACH enter(&tables[i], real[t][l] * 8 / by, 8, message[t][l]);
  }
}

/* The information in the values of a table about their bits. */
static double information(const Table *table) {
  double sum = 0, all = 0;
  for (int i = 0; i <= 2 * EDGE; i++) {
    double a = table->times[i], b = table->times[2 * EDGE - i];
    all += a;
    if (a > 0) sum += a * log2(2 * a / (a + b));
  }
  return sum / all;
}

static Decoder read_decoder(const char *name) {
  Decoder d = {.kind = name[0], .gain = 8};
  if (d.kind == 'I' && sscanf(name, "I:%c:%d:%f:%d:%d:%d:%d", &d.start, &d.window, &d.gain, &d.q, &d.v, &d.far, &d.bits) != 7)
    exit(2);
  if (d.kind == 'I' && (d.window < SHORTEST || !strchr("wetk", d.start) || d.bits > 16 || d.v > EDGE)) exit(2);
  if (!strchr("LFI", d.kind)) exit(2);
  return d;
}

int main(int argc, char **argv) {
  static const int known[][3] = {{40, 3, 10}, {1024, 31, 64}, {6144, 263, 480}};
  static uint8_t out[2 * ROUNDS][LONGEST][LANES];
  static Decoder decoders[MANY];
  if (argc < 7) return 2;
  int curve = !strcmp(argv[1], "curve"), path = !strcmp(argv[1], "path");
  char **next = argv + 2;
  int rounds = curve ? 1 : atoi(*next++);
  k = atoi(*next++);
  double ratio = pow(10, atof(*next++) / 10);
  long long batches = atoll(*next++);
  seed_with(strtoull(*next++, NULL, 10));
  char *spreads = curve ? *next++ : NULL;
  int count = (int)(argv + argc - next);
  if (count < 1 || count > MANY || rounds > ROUNDS) return 2;
  for (int i = 0; i < count; i++) decoders[i] = read_decoder(next[i]);
  float sigma = (float)sqrt((3.0 * k + 12) / k / 2 / ratio);
  scale = 2 / (sigma * sigma);
  int found = 0;
  for (int i = 0; i < 3; i++)
    if (known[i][0] == k) {
      found = 1;
      for (int64_t t = 0; t < k; t++) order[t] = (int)((known[i][1] * t + known[i][2] * t * t) % k);
    }
  if (!found) return 2;

  if (curve) {
    static Real v[TICKS], q[TICKS], e[TICKS], llr[LONGEST];
    static Whole vi[TICKS], ei[TICKS], bit[TICKS], none[TICKS / SHORTEST + 1][8];
    double spread[64];
    int points = 0;
    for (char *s = strtok(spreads, ","); s && points < 64; s = strtok(NULL, ",")) spread[points++] = atof(s);
    Table *tables = calloc((size_t)points * count, sizeof(Table));
    for (long long b = 0; b < batches; b++) {
      make_blocks(sigma);
      for (int p = 0; p < points; p++) {
        for (int t = 0; t < k; t++)
          EACH llr[t][l] = (message[t][l] ? -1 : 1) * spread[p] * spread[p] / 2 + spread[p] * normal();
        for (int c = 0; c < count; c++) {
          const Decoder *d = &decoders[c];
          Table *table = &tables[p * count + c];
          if (d->kind == 'I') {
            round_all(d);
            for (int t = 0; t < k; t++)
              EACH vi[t][l] = limit(level[0][t][l] + limit((int)lrintf(d->gain * llr[t][l] / scale), d->v), d->v);
            for (int t = 0; t < 3; t++) EACH vi[k + t][l] = level[3][t][l];
            whole(d, k + 3, 1, vi, level[1], none, ei, bit);
            for (int t = 0; t < k; t++) EACH enter(table, ei[t][l], d->gain, message[t][l]);
            continue;
          }
          float by = d->kind == 'L' ? scale : 1, factor = d->kind == 'L' ? 1 : 0.75f;
          for (int t = 0; t < k; t++) EACH v[t][l] = by * y[0][t][l] + llr[t][l] * by / scale;
          for (int t = 0; t < 3; t++) EACH v[k + t][l] = by * y[3][t][l];
          for (int t = 0; t < k + 3; t++) EACH q[t][l] = by * y[1][t][l];
          if (d->kind == 'L') exact(k + 3, v, q, e);
          else floating(k + 3, v, q, e);
          for (int t = 0; t < k; t++) EACH enter(table, factor * e[t][l] * 8 / by, 8, message[t][l]);
        }
      }
    }
    for (int p = 0; p < points; p++)
      for (int c = 0; c < count; c++)
        printf("%.5f %.5f\n", information(&tables[p * count + c]), tables[p * count + c].score / (batches * LANES * (double)k));
    free(tables);
    return 0;
  }

  if (path) {
    Table *tables = calloc((size_t)count * 2 * rounds, sizeof(Table));
    for (long long b = 0; b < batches; b++) {
      make_blocks(sigma);
      for (int c = 0; c < count; c++) decode(&decoders[c], rounds, out, &tables[c * 2 * rounds]);
    }
    for (int c = 0; c < count * 2 * rounds; c++) {
      printf("%.3f", tables[c].score);
      for (int i = 0; i <= 2 * EDGE; i++) printf(" %lld", tables[c].times[i]);
      printf("\n");
    }
    free(tables);
    return 0;
  }

  static long long wrong[MANY][ROUNDS], mended[MANY][ROUNDS], spoiled[MANY][ROUNDS], bits[MANY], both[MANY][MANY];
  static long long agree[MANY], after_agree[MANY], ideal[MANY];
  for (long long b = 0; b < batches; b++) {
    uint8_t last[MANY][LANES];
    make_blocks(sigma);
    for (int c = 0; c < count; c++) {
      decode(&decoders[c], rounds, out, NULL);
      for (int l = 0; l < LANES; l++) {
        int errors[2 * ROUNDS], stop = 2 * rounds - 1, right = 2 * rounds - 1;
        for (int i = 2 * rounds - 1; i >= 0; i--) {
          int differ = 0;
          errors[i] = 0;
          for (int t = 0; t < k; t++) {
            errors[i] += out[i][t][l] != message[t][l];
            if (i) differ += out[i][t][l] != out[i - 1][t][l];
          }
          if (i && !differ) stop = i;
          if (!errors[i]) right = i;
        }
        int end = errors[2 * rounds - 1] > 0;
        for (int r = 0; r < rounds; r++) {
          int now = errors[2 * r + 1] > 0;
          wrong[c][r] += now;
          mended[c][r] += now && !end;
          spoiled[c][r] += !now && end;
        }
        bits[c] += errors[2 * rounds - 1];
        agree[c] += stop + 1;
        after_agree[c] += errors[stop] > 0;
        ideal[c] += right + 1;
        last[c][l] = end;
      }
      for (int o = 0; o <= c; o++) EACH both[o][c] += last[o][l] & last[c][l];
    }
  }
  for (int c = 0; c < count; c++) {
    for (int r = 0; r < rounds; r++) printf("%lld%c", wrong[c][r], r == rounds - 1 ? '\n' : ' ');
    for (int r = 0; r < rounds; r++) printf("%lld%c", mended[c][r], r == rounds - 1 ? '\n' : ' ');
    for (int r = 0; r < rounds; r++) printf("%lld%c", spoiled[c][r], r == rounds - 1 ? '\n' : ' ');
    printf("%lld %lld %lld %lld\n", bits[c], agree[c], after_agree[c], ideal[c]);
  }
  for (int o = 0; o < count; o++)
    for (int c = o; c < count; c++) printf("%lld%c", both[o][c], c == count - 1 ? '\n' : ' ');
  return 0;
}
