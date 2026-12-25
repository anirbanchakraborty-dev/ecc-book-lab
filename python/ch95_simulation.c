/* Information per message bit in the turbo decoder of chapter 95, "EXIT Charts".
 *
 * The encoder, the tails, the noise and the log-MAP pass are those of
 * ch94_simulation.c: feedback 1 + D + D^2, parity 1 + D^2, two tail inputs for
 * each encoder, sent with their parity bits, 3k + 8 values for k message bits,
 * noise variance (3k + 8)/(2 k Eb/N0), double precision, no quantization.
 * Kind 1 is a feedforward encoder with parity 1 + D + D^2 and two zero tail
 * inputs, used for the end point only.
 *
 * The information of a block is the average of 1 - log2(1 + exp(-s E)) over
 * its message bits, with s = +1 for a sent 0 and s = -1 for a sent 1. E is the
 * extrinsic value: the output less the prior and less the channel value of the
 * systematic bit. Every message and every permutation is new.
 *
 *   ch95_simulation transfer kind maxlog k blocks seed dB,dB,... sigma,sigma,...
 *       one constituent decoder. The prior of a sent bit is Gaussian with mean
 *       s sigma^2/2 and variance sigma^2, and sigma = -1 stands for a perfect
 *       prior. The same messages and noise samples serve every pair. For every
 *       pair: the sum of the block informations and the sum of their squares.
 *   ch95_simulation histogram maxlog k blocks seed dB sigma
 *       the sum of the block informations, then the counts of s E in 240 bins
 *       of width 0.25 from -30 to 30, the end bins open.
 *   ch95_simulation loop k iterations dB messages seed
 *       the turbo decoder. For every half iteration: the sum of the block
 *       informations, the sum of their squares, the sums of s E and of its
 *       square divided by k, the wrong message bits and the wrong blocks.
 *   ch95_simulation pool k halves dB blocks seed
 *       one constituent decoder in fresh blocks. The priors of half iteration
 *       h are drawn independently from all values s E of half iteration h - 1.
 *       For every half iteration: the sums of the first two columns of loop.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MOST 65540
#define BINS 240
#define LIST 64
#define NEVER -1e100

/* ---- Random numbers: xoshiro256++ filled by splitmix64 ---- */

static uint64_t state[4];
static int held = 0;
static double kept;

static uint64_t turn(uint64_t x, int n) { return (x << n) | (x >> (64 - n)); }

static uint64_t draw(void) {
  uint64_t result = turn(state[0] + state[3], 23) + state[0], t = state[1] << 17;
  state[2] ^= state[0];
  state[3] ^= state[1];
  state[1] ^= state[2];
  state[0] ^= state[3];
  state[2] ^= t;
  state[3] = turn(state[3], 45);
  return result;
}

static void seed_with(uint64_t x) {
  for (int i = 0; i < 4; i++) {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    state[i] = z ^ (z >> 31);
  }
  held = 0;
}

static double uniform(void) { return (double)(draw() >> 11) * 0x1.0p-53; }

/* A whole number from 0 to n - 1, each with equal probability. */
static uint32_t below(uint32_t n) {
  uint64_t bound = UINT64_MAX - UINT64_MAX % n, x;
  do x = draw();
  while (x >= bound);
  return (uint32_t)(x % n);
}

static double normal(void) {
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

static void shuffled(int k, int *order) {
  for (int t = 0; t < k; t++) order[t] = t;
  for (int t = k - 1; t > 0; t--) {
    int j = (int)below((uint32_t)t + 1), hold = order[t];
    order[t] = order[j];
    order[j] = hold;
  }
}

/* ---- The encoder. A state is 2 * newer + older. ---- */

static int to[4][2], parity[4][2], from[4][2], bit_in[4][2], maxlog = 0;

static void build(int kind) {
  int filled[4] = {0};
  for (int f = 0; f < 4; f++)
    for (int u = 0; u < 2; u++) {
      int newer = f >> 1, older = f & 1, w = kind ? u : u ^ newer ^ older;
      parity[f][u] = kind ? u ^ newer ^ older : w ^ older;
      to[f][u] = 2 * w + newer;
      int s = to[f][u];
      from[s][filled[s]] = f;
      bit_in[s][filled[s]++] = u;
    }
}

static void encode(int kind, int k, const uint8_t *u, uint8_t *p, uint8_t *tail) {
  int s = 0;
  for (int t = 0; t < k + 2; t++) {
    int x = t < k ? u[t] : kind ? 0 : (s >> 1) ^ (s & 1);
    if (t >= k) tail[t - k] = (uint8_t)x;
    p[t] = (uint8_t)parity[s][x];
    s = to[s][x];
  }
}

/* ---- One pass over a constituent trellis ---- */

static double join(double a, double b) {
  double high = a > b ? a : b, gap = fabs(a - b);
  return maxlog || gap > 40 ? high : high + log1p(exp(-gap));
}

static double ahead[MOST + 1][4];

/* known holds prior plus channel value of the k message bits and the channel
 * values of the two tail inputs, chan the channel values of the parities, all
 * as logarithms of ratios with bit 0 on top. out gets the k outputs. */
static void passes(int k, const double *known, const double *chan, double *out) {
  int n = k + 2;
  ahead[0][0] = 0;
  for (int s = 1; s < 4; s++) ahead[0][s] = NEVER;
  for (int t = 0; t < n; t++) {
    double top = NEVER;
    for (int s = 0; s < 4; s++) {
      double m[2];
      for (int i = 0; i < 2; i++) {
        int f = from[s][i], u = bit_in[s][i];
        m[i] = ahead[t][f] + 0.5 * ((u ? -known[t] : known[t]) + (parity[f][u] ? -chan[t] : chan[t]));
        if (t >= k && s >= 2) m[i] = NEVER;
      }
      ahead[t + 1][s] = join(m[0], m[1]);
      if (ahead[t + 1][s] > top) top = ahead[t + 1][s];
    }
    for (int s = 0; s < 4; s++) ahead[t + 1][s] -= top;
  }
  double back[4] = {0, NEVER, NEVER, NEVER};
  for (int t = n - 1; t >= 0; t--) {
    double next[4], sum[2] = {0, 0}, top = NEVER;
    for (int f = 0; f < 4; f++) {
      double m[2];
      for (int u = 0; u < 2; u++) {
        int s = to[f][u];
        m[u] = back[s] + 0.5 * ((u ? -known[t] : known[t]) + (parity[f][u] ? -chan[t] : chan[t]));
        if (t >= k && s >= 2) m[u] = NEVER;
        double whole = ahead[t][f] + m[u];
        sum[u] = f == 0 ? whole : join(sum[u], whole);
      }
      next[f] = join(m[0], m[1]);
      if (next[f] > top) top = next[f];
    }
    for (int f = 0; f < 4; f++) back[f] = next[f] - top;
    if (t < k) out[t] = sum[0] - sum[1];
  }
}

/* ---- Information ---- */

/* log2(1 + exp(-x)) */
static double lost(double x) {
  return (x > 0 ? log1p(exp(-x)) : log1p(exp(x)) - x) / log(2.0);
}

static double variance_of(int k, double dB) { return (3.0 * k + 8) / (2.0 * k * pow(10, dB / 10)); }

static int listed(const char *words, double *list) {
  int n = 0;
  char *copy = strdup(words);
  for (char *w = strtok(copy, ","); w && n < LIST; w = strtok(NULL, ",")) list[n++] = atof(w);
  free(copy);
  return n;
}

static uint8_t u[MOST], v[MOST], p1[MOST], p2[MOST], tail1[2], tail2[2];
static double z1[MOST], z2[MOST], z3[MOST], known[MOST], chan[MOST], out[MOST], given[MOST];

static double seen(int bit, double noise, double variance) {
  return 2 / variance * ((bit ? -1 : 1) + sqrt(variance) * noise);
}

/* A new message with the noise samples of one constituent word. */
static void fresh(int kind, int k) {
  for (int t = 0; t < k; t++) u[t] = (uint8_t)(draw() >> 63);
  encode(kind, k, u, p1, tail1);
  for (int t = 0; t < k + 2; t++) z1[t] = normal(), z2[t] = normal();
}

/* The extrinsic values of the fresh message, from the priors in given. */
static void extrinsic(int k, double variance, double *e) {
  for (int t = 0; t < k + 2; t++) {
    known[t] = seen(t < k ? u[t] : tail1[t - k], z1[t], variance) + (t < k ? given[t] : 0);
    chan[t] = seen(p1[t], z2[t], variance);
  }
  passes(k, known, chan, out);
  for (int t = 0; t < k; t++) e[t] = out[t] - known[t];
}

static int transfer(int argc, char **argv) {
  if (argc != 9) return 2;
  double dB[LIST], sigma[LIST];
  static double sum[LIST][LIST], squares[LIST][LIST], e[MOST];
  int kind = atoi(argv[2]), k = atoi(argv[4]), many = listed(argv[7], dB), wide = listed(argv[8], sigma);
  long blocks = atol(argv[5]);
  maxlog = atoi(argv[3]);
  build(kind);
  seed_with(strtoull(argv[6], NULL, 10));
  for (long n = 0; n < blocks; n++) {
    fresh(kind, k);
    for (int t = 0; t < k; t++) z3[t] = normal();
    for (int a = 0; a < many; a++)
      for (int b = 0; b < wide; b++) {
        for (int t = 0; t < k; t++) {
          double s = u[t] ? -1 : 1;
          given[t] = sigma[b] < 0 ? 1000 * s : s * sigma[b] * sigma[b] / 2 + sigma[b] * z3[t];
        }
        extrinsic(k, variance_of(k, dB[a]), e);
        double total = 0;
        for (int t = 0; t < k; t++) total += 1 - lost(u[t] ? -e[t] : e[t]);
        sum[a][b] += total / k;
        squares[a][b] += total / k * (total / k);
      }
  }
  for (int a = 0; a < many; a++)
    for (int b = 0; b < wide; b++) printf("%.12f %.12f\n", sum[a][b], squares[a][b]);
  return 0;
}

static int histogram(int argc, char **argv) {
  if (argc != 8) return 2;
  static double e[MOST];
  static long count[BINS];
  int k = atoi(argv[3]);
  long blocks = atol(argv[4]);
  double variance = variance_of(k, atof(argv[6])), sigma = atof(argv[7]), sum = 0;
  maxlog = atoi(argv[2]);
  build(0);
  seed_with(strtoull(argv[5], NULL, 10));
  for (long n = 0; n < blocks; n++) {
    fresh(0, k);
    for (int t = 0; t < k; t++) given[t] = (u[t] ? -1 : 1) * sigma * sigma / 2 + sigma * normal();
    extrinsic(k, variance, e);
    double total = 0;
    for (int t = 0; t < k; t++) {
      double x = u[t] ? -e[t] : e[t];
      int bin = (int)floor(4 * x) + BINS / 2;
      total += 1 - lost(x);
      count[bin < 0 ? 0 : bin >= BINS ? BINS - 1 : bin]++;
    }
    sum += total / k;
  }
  printf("%.12f\n", sum);
  for (int b = 0; b < BINS; b++) printf("%ld\n", count[b]);
  return 0;
}

/* ---- The turbo decoder ---- */

static int loop(int argc, char **argv) {
  if (argc != 7) return 2;
  static double sys[MOST], sys2[MOST], par1[MOST], par2[MOST], prior1[MOST], prior2[MOST], note[2 * LIST][6];
  static int order[MOST];
  int k = atoi(argv[2]), rounds = atoi(argv[3]);
  long messages = atol(argv[5]);
  double variance = variance_of(k, atof(argv[4]));
  if (rounds > LIST) return 2;
  build(0);
  seed_with(strtoull(argv[6], NULL, 10));
  for (long n = 0; n < messages; n++) {
    fresh(0, k);
    shuffled(k, order);
    for (int t = 0; t < k; t++) v[t] = u[order[t]];
    encode(0, k, v, p2, tail2);
    for (int t = 0; t < k + 2; t++) {
      sys[t] = seen(t < k ? u[t] : tail1[t - k], z1[t], variance);
      par1[t] = seen(p1[t], z2[t], variance);
      par2[t] = seen(p2[t], normal(), variance);
    }
    for (int t = 0; t < k; t++) sys2[t] = sys[order[t]], prior1[t] = 0;
    for (int t = 0; t < 2; t++) sys2[k + t] = seen(tail2[t], normal(), variance);
    for (int h = 0; h < 2 * rounds; h++) {
      const uint8_t *bits = h % 2 ? v : u;
      const double *prior = h % 2 ? prior2 : prior1, *system = h % 2 ? sys2 : sys;
      double total = 0, first = 0, second = 0;
      long wrong = 0;
      for (int t = 0; t < k + 2; t++) known[t] = system[t] + (t < k ? prior[t] : 0);
      passes(k, known, h % 2 ? par2 : par1, out);
      for (int t = 0; t < k; t++) {
        double e = out[t] - known[t], x = bits[t] ? -e : e;
        if (h % 2) prior1[order[t]] = e;
        else given[t] = e;
        total += 1 - lost(x);
        first += x;
        second += x * x;
        wrong += (out[t] < 0) != bits[t];
      }
      if (h % 2 == 0)
        for (int t = 0; t < k; t++) prior2[t] = given[order[t]];
      note[h][0] += total / k;
      note[h][1] += total / k * (total / k);
      note[h][2] += first / k;
      note[h][3] += second / k;
      note[h][4] += (double)wrong;
      note[h][5] += wrong > 0;
    }
  }
  for (int h = 0; h < 2 * rounds; h++)
    printf("%.12f %.12f %.12f %.12f %.0f %.0f\n", note[h][0], note[h][1], note[h][2], note[h][3], note[h][4], note[h][5]);
  return 0;
}

static int pool(int argc, char **argv) {
  if (argc != 7) return 2;
  static double e[MOST];
  int k = atoi(argv[2]), halves = atoi(argv[3]);
  long blocks = atol(argv[5]);
  uint32_t size = (uint32_t)(k * blocks);
  double variance = variance_of(k, atof(argv[4]));
  float *past = calloc(size, sizeof *past), *now = calloc(size, sizeof *now);
  if (!past || !now) return 1;
  build(0);
  seed_with(strtoull(argv[6], NULL, 10));
  for (int h = 0; h < halves; h++) {
    double sum = 0, squares = 0;
    for (long n = 0; n < blocks; n++) {
      fresh(0, k);
      for (int t = 0; t < k; t++) given[t] = h == 0 ? 0 : (u[t] ? -1 : 1) * (double)past[below(size)];
      extrinsic(k, variance, e);
      double total = 0;
      for (int t = 0; t < k; t++) {
        double x = u[t] ? -e[t] : e[t];
        total += 1 - lost(x);
        now[n * k + t] = (float)x;
      }
      sum += total / k;
      squares += total / k * (total / k);
    }
    float *hold = past;
    past = now;
    now = hold;
    printf("%.12f %.12f\n", sum, squares);
  }
  free(past);
  free(now);
  return 0;
}

int main(int argc, char **argv) {
  int code = 2;
  if (argc > 1 && !strcmp(argv[1], "transfer")) code = transfer(argc, argv);
  if (argc > 1 && !strcmp(argv[1], "histogram")) code = histogram(argc, argv);
  if (argc > 1 && !strcmp(argv[1], "loop")) code = loop(argc, argv);
  if (argc > 1 && !strcmp(argv[1], "pool")) code = pool(argc, argv);
  if (code == 2) fprintf(stderr, "usage: see the comment at the top of ch95_simulation.c\n");
  return code;
}
