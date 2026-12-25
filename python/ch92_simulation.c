/* Simulation for the chapter "Log-MAP, Max-Log-MAP and SOVA".
 *
 * One message is 1,000 random bits followed by two tail ticks, sent through the
 * recursive systematic encoder of the chapter (four states, feedback 1 + D^2,
 * parity 1 + D + D^2) from state 00 to state 00. Bit 0 is sent as +1 and bit 1
 * as -1, white Gaussian noise is added, and every decoder below reads the same
 * received values as unquantized doubles. The energy of the tail is charged to
 * the message: the rate is 1000 / 2004.
 *
 *   log       log-MAP, the correction computed exactly
 *   table     log-MAP, the correction read from eight entries
 *   constant  log-MAP, the correction 0.5 up to a difference of 1.5, else 0
 *   max       max-log-MAP
 *   double    log-MAP told a channel factor twice the true one
 *   half      log-MAP told a channel factor half the true one
 *   sova1     Viterbi algorithm, reliabilities lowered where the bits differ
 *   sova2     the same, and also lowered where the bits agree
 *
 * Usage: ch92_simulation <seed> <dB> <messages>
 * Output: one line of counts per decoder, per reliability bin and per factor.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define K 1000
#define TICKS (K + 2)
#define NEVER -1e100
#define LARGE 1e100
#define SCALES 15 /* 0.40, 0.45, ..., 1.10 */
#define BINS 12   /* 0 to 1, 1 to 2, ..., 11 and above */

static uint64_t word[4];

static uint64_t rotate(uint64_t x, int by) { return (x << by) | (x >> (64 - by)); }

static uint64_t draw(void) { /* xoshiro256++ */
  uint64_t out = rotate(word[0] + word[3], 23) + word[0], t = word[1] << 17;
  word[2] ^= word[0];
  word[3] ^= word[1];
  word[1] ^= word[2];
  word[0] ^= word[3];
  word[2] ^= t;
  word[3] = rotate(word[3], 45);
  return out;
}

static void seed_with(uint64_t seed) { /* splitmix64 */
  for (int i = 0; i < 4; i++) {
    uint64_t z = (seed += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    word[i] = z ^ (z >> 31);
  }
}

static double uniform(void) { return (double)(draw() >> 11) * 0x1.0p-53; }

static double normal(void) { /* polar method, both values used */
  static int held = 0;
  static double kept;
  if (held) {
    held = 0;
    return kept;
  }
  double a, b, r;
  do {
    a = 2 * uniform() - 1;
    b = 2 * uniform() - 1;
    r = a * a + b * b;
  } while (r >= 1 || r == 0);
  r = sqrt(-2 * log(r) / r);
  kept = b * r;
  held = 1;
  return a * r;
}

/* The trellis. State = 2 * newest + oldest. */
static int to[4][2], parity[4][2], from[4][2], bit_in[4][2];

static void build(void) {
  int filled[4] = {0, 0, 0, 0};
  for (int s = 0; s < 4; s++)
    for (int u = 0; u < 2; u++) {
      int a = s >> 1, b = s & 1, fresh = u ^ b;
      to[s][u] = 2 * fresh + a;
      parity[s][u] = fresh ^ a ^ b;
      from[to[s][u]][filled[to[s][u]]] = s;
      bit_in[to[s][u]][filled[to[s][u]]++] = u;
    }
}

enum { EXACT, TABLE, CONSTANT, MAX };

static const double entry[8] = {0.5625, 0.375, 0.25, 0.1875, 0.125, 0.0625, 0.0625, 0.0};

static inline double join(double a, double b, int how) {
  double top = a > b ? a : b, gap = fabs(a - b);
  if (how == EXACT) return gap > 40 ? top : top + log1p(exp(-gap));
  if (how == TABLE) return gap < 4 ? top + entry[(int)(2 * gap)] : top;
  if (how == CONSTANT) return gap <= 1.5 ? top + 0.5 : top;
  return top;
}

static double y[TICKS][2];
static int message[K];

/* Forward and backward passes in logarithms. factor is 1 / sigma^2. */
static inline __attribute__((always_inline)) void passes(double factor, int how, double *out) {
  static double fwd[TICKS + 1][4], branch[TICKS][4][2];
  double back[4], next[4];
  for (int t = 0; t < TICKS; t++)
    for (int s = 0; s < 4; s++)
      for (int u = 0; u < 2; u++)
        branch[t][s][u] =
            t >= K && to[s][u] >= 2
                ? NEVER
                : factor * ((u ? -1 : 1) * y[t][0] + (parity[s][u] ? -1 : 1) * y[t][1]);
  for (int s = 0; s < 4; s++) fwd[0][s] = s ? NEVER : 0;
  for (int t = 0; t < TICKS; t++)
    for (int s = 0; s < 4; s++) {
      int p = from[s][0], q = from[s][1];
      fwd[t + 1][s] = join(fwd[t][p] + branch[t][p][bit_in[s][0]],
                           fwd[t][q] + branch[t][q][bit_in[s][1]], how);
    }
  for (int s = 0; s < 4; s++) back[s] = s ? NEVER : 0;
  for (int t = TICKS - 1; t >= 0; t--) {
    double sum[4][2];
    for (int s = 0; s < 4; s++) {
      for (int u = 0; u < 2; u++) sum[s][u] = branch[t][s][u] + back[to[s][u]];
      next[s] = join(sum[s][0], sum[s][1], how);
    }
    if (t < K) {
      double side[2];
      for (int u = 0; u < 2; u++) {
        side[u] = fwd[t][0] + sum[0][u];
        for (int s = 1; s < 4; s++) side[u] = join(side[u], fwd[t][s] + sum[s][u], how);
      }
      out[t] = side[0] - side[1];
    }
    memcpy(back, next, sizeof back);
  }
}

/* The Viterbi algorithm, larger metric better, with both reliability rules. */
static void sova(double factor, double *first, double *second) {
  static double sign[2][4][K], one[2][4][K], two[2][4][K];
  double metric[4] = {0, NEVER, NEVER, NEVER}, fresh[4];
  int now = 0;
  for (int t = 0; t < TICKS; t++) {
    int old = now, count = t < K ? t : K;
    now = 1 - now;
    for (int s = 0; s < 4; s++) {
      double sum[2];
      if (t >= K && s >= 2) {
        fresh[s] = NEVER;
        continue;
      }
      for (int i = 0; i < 2; i++) {
        int p = from[s][i], u = bit_in[s][i];
        sum[i] = metric[p] +
                 factor * ((u ? -1 : 1) * y[t][0] + (parity[p][u] ? -1 : 1) * y[t][1]);
      }
      int win = sum[1] > sum[0], w = from[s][win], l = from[s][!win];
      double gap = sum[win] - sum[!win];
      const double *sw = sign[old][w], *sl = sign[old][l], *aw = one[old][w];
      const double *bw = two[old][w], *bl = two[old][l];
      double *sn = sign[now][s], *an = one[now][s], *bn = two[now][s];
      fresh[s] = sum[win];
      for (int j = 0; j < count; j++) {
        int differ = sw[j] * sl[j] < 0;
        double c1 = differ ? gap : LARGE, c2 = differ ? gap : gap + bl[j];
        sn[j] = sw[j];
        an[j] = aw[j] < c1 ? aw[j] : c1;
        bn[j] = bw[j] < c2 ? bw[j] : c2;
      }
      if (t < K) { /* the two branches into a state carry different inputs */
        sn[t] = bit_in[s][win] ? -1 : 1;
        an[t] = bn[t] = gap;
      }
    }
    memcpy(metric, fresh, sizeof metric);
  }
  for (int j = 0; j < K; j++) {
    first[j] = sign[now][0][j] * one[now][0][j];
    second[j] = sign[now][0][j] * two[now][0][j];
  }
}

enum { LOG, TAB, CON, MXL, DBL, HLF, SV1, SV2, DECODERS };
static const char *name[DECODERS] = {"log",    "table", "constant", "max",
                                     "double", "half",  "sova1",    "sova2"};

int main(int argc, char **argv) {
  if (argc != 4) return 2;
  seed_with(strtoull(argv[1], 0, 10));
  double sigma = 1 / sqrt(2.0 * K / (2.0 * TICKS) * pow(10, atof(argv[2]) / 10));
  double factor = 1 / (sigma * sigma);
  long messages = atol(argv[3]);
  static double out[DECODERS][K];
  long wrong[DECODERS] = {0}, held[DECODERS] = {0}, squares[DECODERS] = {0};
  long paired[DECODERS] = {0};
  static const int graded[3] = {LOG, MXL, SV1};
  static long size[3][BINS], miss[3][BINS];
  static double told[3][BINS], loss[3][SCALES];
  long above = 0, apart = 0;
  double excess = 0, reliability = 0, worst = 0, below = 0;
  build();
  for (long n = 0; n < messages; n++) {
    uint64_t pool = 0;
    for (int t = 0, s = 0; t < TICKS; t++) {
      if (t < K && t % 64 == 0) pool = draw();
      int u = t < K ? (int)(pool >> (t % 64)) & 1 : s & 1;
      if (t < K) message[t] = u;
      y[t][0] = (u ? -1 : 1) + sigma * normal();
      y[t][1] = (parity[s][u] ? -1 : 1) + sigma * normal();
      s = to[s][u];
    }
    passes(factor, EXACT, out[LOG]);
    passes(factor, TABLE, out[TAB]);
    passes(factor, CONSTANT, out[CON]);
    passes(factor, MAX, out[MXL]);
    passes(2 * factor, EXACT, out[DBL]);
    passes(factor / 2, EXACT, out[HLF]);
    sova(factor, out[SV1], out[SV2]);
    long base = 0;
    for (int d = 0; d < DECODERS; d++) { /* log-MAP comes first */
      long errors = 0;
      for (int t = 0; t < K; t++) errors += (out[d][t] < 0) != message[t];
      if (d == LOG) base = errors;
      wrong[d] += errors;
      held[d] += errors > 0;
      squares[d] += errors * errors;
      paired[d] += (errors - base) * (errors - base);
    }
    for (int t = 0; t < K; t++) {
      double top = fabs(out[MXL][t]), one = fabs(out[SV1][t]);
      double gap = fabs(out[SV2][t] - out[MXL][t]);
      apart += (out[SV1][t] < 0) != (out[MXL][t] < 0);
      above += one > top + 1e-6;
      if (top - one > below) below = top - one;
      excess += one - top;
      reliability += top;
      if (gap > worst) worst = gap;
    }
    for (int g = 0; g < 3; g++)
      for (int t = 0; t < K; t++) {
        double part = out[graded[g]][t] - 2 * factor * y[t][0];
        double right = message[t] ? -part : part, size_of = fabs(part);
        int bin = size_of < BINS - 1 ? (int)size_of : BINS - 1;
        size[g][bin]++;
        miss[g][bin] += right < 0;
        told[g][bin] += 1 / (1 + exp(size_of));
        for (int i = 0; i < SCALES; i++) loss[g][i] += log1p(exp(-(0.40 + 0.05 * i) * right));
      }
  }
  for (int d = 0; d < DECODERS; d++)
    printf("errors %s %ld %ld %ld %ld\n", name[d], wrong[d], held[d], squares[d], paired[d]);
  printf("sova %ld %ld %.6e %.6e %.1e %.1e\n", apart, above, excess, reliability, worst, below);
  for (int g = 0; g < 3; g++) {
    for (int i = 0; i < BINS; i++)
      printf("bin %s %d %ld %ld %.6e\n", name[graded[g]], i, size[g][i], miss[g][i], told[g][i]);
    printf("loss %s", name[graded[g]]);
    for (int i = 0; i < SCALES; i++) printf(" %.9e", loss[g][i]);
    printf("\n");
  }
  return 0;
}
