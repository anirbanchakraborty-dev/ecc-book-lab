/* Belief propagation on the Gaussian channel for chapter 103, "Belief Propagation".
 *
 *   ch103_simulation matrix large dB k words seed limit hard clip...
 *       sends the all-zero word as +1, adds Gaussian noise for the given Eb/N0
 *       and k message bits in a word, and runs several decoders on the same
 *       received values. With hard = 1 the first four are the decoders of chapter
 *       102 on the signs alone: parallel flipping F of every bit with more odd
 *       checks than even ones, parallel flipping M of only those with the most odd
 *       checks, serial flipping S, and Gallager's algorithm A. Then follows belief
 *       propagation once for every clip, the limit on the size of the messages from
 *       bits to checks. For each decoder one line: words that end wrong, those
 *       among them that satisfy every check, the sum and the sum of squares of the
 *       wrong bits in a word, the rounds, and the words in which a message was
 *       clipped (0 for the first four). Then the number of words in which exactly
 *       a given set of decoders ends wrong, decoder d counting 2^d in the set.
 *
 *   ch103_simulation matrix small dB k words seed limit clip
 *       the same for a short code, with belief propagation, the most likely code
 *       word, and the sign of the exact posterior ratio of every bit.
 *
 * The matrix file holds n, m, the column weight, the row weight and the columns of
 * every row. Bits are decided as 0 when the ratio is zero or more. The word sent
 * does not matter, as the chapter proves.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXN 1024
#define MAXM 1024
#define MAXW 16
#define MAXD 8

static int n, m, wc, wr;
static int in_row[MAXM][MAXW];              /* bit of edge t of check i */
static int in_col[MAXN][MAXW];              /* check of edge s of bit j */
static int place[MAXN][MAXW];               /* the t of that edge in its check */
static uint64_t word[4];

static inline uint64_t rotate(uint64_t x, int k) { return x << k | x >> (64 - k); }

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
    a = 2 * ((double)(draw() >> 11) * 0x1p-53) - 1;
    b = 2 * ((double)(draw() >> 11) * 0x1p-53) - 1;
    s = a * a + b * b;
  } while (s >= 1 || s == 0);
  double f = sqrt(-2 * log(s) / s);
  spare = b * f;
  kept = 1;
  return a * f;
}

static void read_matrix(const char *name) {
  FILE *f = fopen(name, "r");
  int used[MAXN] = {0};
  if (!f || fscanf(f, "%d %d %d %d", &n, &m, &wc, &wr) != 4 || n > MAXN || m > MAXM || wc > MAXW || wr > MAXW) exit(2);
  for (int i = 0; i < m; i++)
    for (int t = 0; t < wr; t++) {
      int j;
      if (fscanf(f, "%d", &j) != 1 || j < 0 || j >= n || used[j] == wc) exit(2);
      in_row[i][t] = j;
      in_col[j][used[j]] = i;
      place[j][used[j]++] = t;
    }
  fclose(f);
}

/* The parity of every check. Returns how many are odd. */
static int parities(const uint8_t *x, uint8_t *odd) {
  int bad = 0;
  for (int i = 0; i < m; i++) {
    int s = 0;
    for (int t = 0; t < wr; t++) s ^= x[in_row[i][t]];
    bad += odd[i] = (uint8_t)s;
  }
  return bad;
}

/* The four decoders of chapter 102, as in ch102_simulation.c. */
static int flip_parallel(uint8_t *x, int limit, int most) {
  static uint8_t odd[MAXM];
  static int u[MAXN];
  for (int round = 0; round < limit; round++) {
    int top = 0;
    if (!parities(x, odd)) return round;
    for (int j = 0; j < n; j++) {
      u[j] = 0;
      for (int s = 0; s < wc; s++) u[j] += odd[in_col[j][s]];
      if (u[j] > top) top = u[j];
    }
    if (2 * top <= wc) return round;
    int need = most ? top : wc / 2 + 1;
    for (int j = 0; j < n; j++) x[j] ^= u[j] >= need;
  }
  return limit;
}

static int flip_serial(uint8_t *x) {
  static uint8_t odd[MAXM];
  static int u[MAXN];
  int flips = 0;
  parities(x, odd);
  for (int j = 0; j < n; j++) {
    u[j] = 0;
    for (int s = 0; s < wc; s++) u[j] += odd[in_col[j][s]];
  }
  for (;;) {
    int best = 0;
    for (int j = 1; j < n; j++)
      if (u[j] > u[best]) best = j;
    if (2 * u[best] <= wc) return flips;
    x[best] ^= 1;
    flips++;
    for (int s = 0; s < wc; s++) {
      int i = in_col[best][s], step = odd[i] ? -1 : 1;
      odd[i] ^= 1;
      for (int t = 0; t < wr; t++) u[in_row[i][t]] += step;
    }
  }
}

static int algorithm_a(const uint8_t *y, uint8_t *x, int limit) {
  static uint8_t to_check[MAXM][MAXW], odd[MAXM], check[MAXM];
  memcpy(x, y, (size_t)n);
  if (!parities(x, check)) return 0;
  for (int j = 0; j < n; j++)
    for (int s = 0; s < wc; s++) to_check[in_col[j][s]][place[j][s]] = y[j];
  for (int round = 0; round < limit; round++) {
    for (int i = 0; i < m; i++) {
      int s = 0;
      for (int t = 0; t < wr; t++) s ^= to_check[i][t];
      odd[i] = (uint8_t)s;
    }
    for (int j = 0; j < n; j++) {
      int ones = 0, back[MAXW];
      for (int s = 0; s < wc; s++) ones += back[s] = odd[in_col[j][s]] ^ to_check[in_col[j][s]][place[j][s]];
      x[j] = 2 * ones > wc;
      for (int s = 0; s < wc; s++) {
        int others = ones - back[s];
        int against = y[j] ? wc - 1 - others : others;
        to_check[in_col[j][s]][place[j][s]] = (uint8_t)(y[j] ^ (against >= wc - 1));
      }
    }
    if (!parities(x, check)) return round + 1;
  }
  return limit;
}

/* phi(x) = -ln tanh(x / 2), which is its own inverse. */
static inline double phi(double x) { return log1p(2 / expm1(x)); }

/* Belief propagation from the ratios of the channel, positive for a zero. */
static int beliefs(const double *ratio, uint8_t *x, int limit, double clip, int *hit) {
  static double to_check[MAXM][MAXW], to_bit[MAXM][MAXW];
  static uint8_t check[MAXM];
  *hit = 0;
  for (int j = 0; j < n; j++) x[j] = ratio[j] < 0;
  if (!parities(x, check)) return 0;
  memset(to_bit, 0, sizeof to_bit);
  for (int round = 0; round < limit; round++) {
    for (int j = 0; j < n; j++) {
      double total = ratio[j];
      for (int s = 0; s < wc; s++) total += to_bit[in_col[j][s]][place[j][s]];
      for (int s = 0; s < wc; s++) {
        double v = total - to_bit[in_col[j][s]][place[j][s]];
        if (fabs(v) > clip) {
          v = copysign(clip, v);
          *hit = 1;
        }
        to_check[in_col[j][s]][place[j][s]] = v;
      }
    }
    for (int i = 0; i < m; i++) {
      double size[MAXW], sum = 0;
      int odd = 0;
      for (int t = 0; t < wr; t++) {
        double v = fabs(to_check[i][t]);
        sum += size[t] = phi(v < 1e-12 ? 1e-12 : v);
        odd ^= to_check[i][t] < 0;
      }
      for (int t = 0; t < wr; t++) {
        /* The rest is added up again when the subtraction would lose digits. */
        double rest = sum - size[t];
        if (size[t] > 0.999 * sum) {
          rest = 0;
          for (int q = 0; q < wr; q++)
            if (q != t) rest += size[q];
        }
        double u = phi(rest);
        to_bit[i][t] = odd ^ (to_check[i][t] < 0) ? -u : u;
      }
    }
    for (int j = 0; j < n; j++) {
      double total = ratio[j];
      for (int s = 0; s < wc; s++) total += to_bit[in_col[j][s]][place[j][s]];
      x[j] = total < 0;
    }
    if (!parities(x, check)) return round + 1;
  }
  return limit;
}

static long fail[MAXD], silent[MAXD], sum[MAXD], square[MAXD], rounds[MAXD], hits[MAXD], joint[1 << MAXD];

static void count(int decoders, uint8_t x[][MAXN]) {
  static uint8_t odd[MAXM];
  int pattern = 0;
  for (int d = 0; d < decoders; d++) {
    long wrong = 0;
    for (int j = 0; j < n; j++) wrong += x[d][j];
    if (!wrong) continue;
    pattern |= 1 << d;
    fail[d]++;
    silent[d] += parities(x[d], odd) == 0;
    sum[d] += wrong;
    square[d] += wrong * wrong;
  }
  joint[pattern]++;
}

static void report(int decoders) {
  for (int d = 0; d < decoders; d++)
    printf("%ld %ld %ld %ld %ld %ld\n", fail[d], silent[d], sum[d], square[d], rounds[d], hits[d]);
  for (int i = 0; i < 1 << decoders; i++) printf("%ld%c", joint[i], i + 1 == 1 << decoders ? '\n' : ' ');
}

static uint8_t x[MAXD][MAXN], y[MAXN];
static double ratio[MAXN];

static void receive(double sigma) {
  for (int j = 0; j < n; j++) {
    ratio[j] = 2 * (1 + sigma * normal()) / (sigma * sigma);
    y[j] = ratio[j] < 0;
  }
}

static void large(double sigma, long words, int limit, int hard, const double *clips, int given) {
  int first = hard ? 4 : 0;
  for (long w = 0; w < words; w++) {
    receive(sigma);
    if (hard) {
      for (int d = 0; d < 3; d++) memcpy(x[d], y, (size_t)n);
      rounds[0] += flip_parallel(x[0], limit, 0);
      rounds[1] += flip_parallel(x[1], limit, 1);
      rounds[2] += flip_serial(x[2]);
      rounds[3] += algorithm_a(y, x[3], limit);
    }
    for (int c = 0; c < given; c++) {
      int hit;
      rounds[first + c] += beliefs(ratio, x[first + c], limit, clips[c], &hit);
      hits[first + c] += hit;
    }
    count(first + given, x);
  }
  report(first + given);
}

static void small(double sigma, long words, int limit, double clip) {
  static uint32_t code[4096], checks[MAXM];
  int size = 0;
  for (int i = 0; i < m; i++)
    for (int t = 0; t < wr; t++) checks[i] |= 1u << in_row[i][t];
  for (uint32_t v = 0; v < 1u << n; v++) {
    int i = 0;
    while (i < m && !(__builtin_popcount(v & checks[i]) & 1)) i++;
    if (i == m) code[size++] = v;
  }
  for (long w = 0; w < words; w++) {
    double best = -INFINITY, one[MAXN] = {0}, all = 0, score[4096];
    int hit, winner = 0;
    receive(sigma);
    rounds[0] += beliefs(ratio, x[0], limit, clip, &hit);
    hits[0] += hit;
    for (int c = 0; c < size; c++) {
      double s = 0;
      for (int j = 0; j < n; j++) s += code[c] >> j & 1 ? 0 : ratio[j];
      score[c] = s;
      if (s > best) {
        best = s;
        winner = c;
      }
    }
    for (int c = 0; c < size; c++) {
      double p = exp(score[c] - best);
      all += p;
      for (int j = 0; j < n; j++)
        if (code[c] >> j & 1) one[j] += p;
    }
    for (int j = 0; j < n; j++) {
      x[1][j] = code[winner] >> j & 1;
      x[2][j] = 2 * one[j] > all;
    }
    count(3, x);
  }
  report(3);
}

int main(int argc, char **argv) {
  if (argc < 9) return 2;
  read_matrix(argv[1]);
  double rate = atof(argv[4]) / n;
  double sigma = sqrt(1 / (2 * rate * pow(10, atof(argv[3]) / 10)));
  long words = atol(argv[5]);
  int limit = atoi(argv[7]);
  seed_with(strtoull(argv[6], NULL, 10));
  if (!strcmp(argv[2], "small")) {
    if (n > 24) return 2;
    small(sigma, words, limit, atof(argv[8]));
    return 0;
  }
  int hard = atoi(argv[8]), given = argc - 9;
  double clips[MAXD];
  if (given < 1 || given + 4 * hard > MAXD) return 2;
  for (int c = 0; c < given; c++) clips[c] = atof(argv[9 + c]);
  large(sigma, words, limit, hard, clips, given);
  return 0;
}
