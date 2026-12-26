/* Hard-decision decoders of LDPC codes for chapter 102, "Erasure Decoding and
 * Bit Flipping".
 *
 *   ch102_simulation matrix erasure e words seed
 *       erases every bit with probability e, runs the peeling decoder, and
 *       solves the linear equations of the checks for the bits it leaves. One
 *       line: words, words peeling leaves unfinished, words the equations leave
 *       unfinished, then for each decoder the sum and the sum of squares of the
 *       missing bits in a word.
 *
 *   ch102_simulation matrix noise p words seed limit b...
 *       inverts every bit with probability p and runs five decoders on the same
 *       pattern: parallel flipping F of every bit with more odd checks than even
 *       ones, parallel flipping M of only those among them with the most odd
 *       checks, serial flipping S, algorithm A, and algorithm B with threshold b
 *       in each round, the last b being kept. For each decoder one line: words
 *       that end wrong, those among them that satisfy every check, the sum and
 *       the sum of squares of the wrong bits in a word, the rounds (flips for
 *       S), and the wrong words in which no bit was left to invert (0 for A and
 *       B). Then 32 counts, entry F + 2M + 4S + 8A + 16B holding the words in
 *       which exactly those decoders end wrong.
 *
 * The matrix file holds n, m, the column weight, the row weight and the columns
 * of every row. The word sent is the all-zero word, so a one is an error. None
 * of the decoders gains by it, because all of them see the word sent only
 * through the checks, which every code word satisfies.
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXN 1024
#define MAXM 1024
#define MAXW 16
#define LONG ((MAXN + 63) / 64)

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

static double uniform(void) { return (double)(draw() >> 11) * 0x1.0p-53; }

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

/* Fill in bits while some check misses one. Returns the number still missing. */
static int peel(uint8_t *missing, int left) {
  static int gaps[MAXM], stack[MAXM * MAXW];
  int top = 0;
  for (int i = 0; i < m; i++) {
    gaps[i] = 0;
    for (int t = 0; t < wr; t++) gaps[i] += missing[in_row[i][t]];
    if (gaps[i] == 1) stack[top++] = i;
  }
  while (top) {
    int i = stack[--top];
    if (gaps[i] != 1) continue;
    int j = -1;
    for (int t = 0; t < wr; t++)
      if (missing[in_row[i][t]]) j = in_row[i][t];
    missing[j] = 0;
    left--;
    for (int s = 0; s < wc; s++)
      if (--gaps[in_col[j][s]] == 1) stack[top++] = in_col[j][s];
  }
  return left;
}

/* The number of missing bits that the equations of the checks do not fix. */
static int unsolved(const uint8_t *missing) {
  static uint64_t row[MAXM][LONG];
  static int column_of[MAXN];
  int cols = 0, rows = 0, r = 0, bad;
  for (int j = 0; j < n; j++)
    if (missing[j]) column_of[j] = cols++;
  int wide = (cols + 63) / 64;
  for (int i = 0; i < m; i++) {
    int any = 0;
    memset(row[rows], 0, sizeof row[rows]);
    for (int t = 0; t < wr; t++) {
      int j = in_row[i][t];
      if (missing[j]) {
        row[rows][column_of[j] >> 6] |= 1ULL << (column_of[j] & 63);
        any = 1;
      }
    }
    rows += any;
  }
  for (int c = 0; c < cols && r < rows; c++) {
    int p = r;
    while (p < rows && !(row[p][c >> 6] >> (c & 63) & 1)) p++;
    if (p == rows) continue;
    for (int k = 0; k < wide; k++) {
      uint64_t t = row[p][k];
      row[p][k] = row[r][k];
      row[r][k] = t;
    }
    for (int i = 0; i < rows; i++)
      if (i != r && row[i][c >> 6] >> (c & 63) & 1)
        for (int k = 0; k < wide; k++) row[i][k] ^= row[r][k];
    r++;
  }
  bad = cols - r;                           /* the free columns */
  for (int i = 0; i < r; i++) {             /* a pivot is fixed when its row holds nothing else */
    int ones = 0;
    for (int k = 0; k < wide; k++) ones += __builtin_popcountll(row[i][k]);
    bad += ones > 1;
  }
  return bad;
}

static void erasures(double e, long words) {
  long fail[2] = {0}, sum[2] = {0}, square[2] = {0};
  static uint8_t missing[MAXN];
  for (long w = 0; w < words; w++) {
    int left = 0;
    for (int j = 0; j < n; j++) left += missing[j] = uniform() < e;
    left = peel(missing, left);
    int hard = left ? unsolved(missing) : 0;
    int miss[2] = {left, hard};
    for (int d = 0; d < 2; d++) {
      fail[d] += miss[d] > 0;
      sum[d] += miss[d];
      square[d] += (long)miss[d] * miss[d];
    }
  }
  printf("%ld %ld %ld %ld %ld %ld %ld\n", words, fail[0], fail[1], sum[0], square[0], sum[1], square[1]);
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

/* Invert all bits with more odd checks than even ones, at once, and repeat. With
 * most set, only those with the largest number of odd checks are inverted.
 * stopped becomes 1 when no bit was left to invert. */
static int flip_parallel(uint8_t *x, int limit, int most, int *stopped) {
  static uint8_t odd[MAXM];
  static int u[MAXN];
  *stopped = 0;
  for (int round = 0; round < limit; round++) {
    int top = 0;
    if (!parities(x, odd)) return round;
    for (int j = 0; j < n; j++) {
      u[j] = 0;
      for (int s = 0; s < wc; s++) u[j] += odd[in_col[j][s]];
      if (u[j] > top) top = u[j];
    }
    if (2 * top <= wc) {
      *stopped = 1;
      return round;
    }
    int need = most ? top : wc / 2 + 1;
    for (int j = 0; j < n; j++) x[j] ^= u[j] >= need;
  }
  return limit;
}

/* Invert one bit at a time, the first of those with the most odd checks. */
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

/* Gallager's decoders. b[r] is the threshold after round r + 1. */
static int messages(const uint8_t *y, uint8_t *x, int limit, const int *b, int given) {
  static uint8_t to_check[MAXM][MAXW], odd[MAXM];
  memcpy(x, y, (size_t)n);
  if (!parities(x, odd)) return 0;
  for (int j = 0; j < n; j++)
    for (int s = 0; s < wc; s++) to_check[in_col[j][s]][place[j][s]] = y[j];
  for (int round = 0; round < limit; round++) {
    int need = b[round < given ? round : given - 1];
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
        to_check[in_col[j][s]][place[j][s]] = (uint8_t)(y[j] ^ (against >= need));
      }
    }
    static uint8_t check[MAXM];
    if (!parities(x, check)) return round + 1;
  }
  return limit;
}

static void noise(double p, long words, int limit, const int *b, int given) {
  long fail[5] = {0}, silent[5] = {0}, sum[5] = {0}, square[5] = {0}, rounds[5] = {0}, stuck[5] = {0}, joint[32] = {0};
  static uint8_t y[MAXN], x[5][MAXN], odd[MAXM];
  int all[1] = {wc - 1};
  for (long w = 0; w < words; w++) {
    int stopped[5] = {0, 0, 1, 0, 0}, pattern = 0;
    for (int j = 0; j < n; j++) y[j] = uniform() < p;
    for (int d = 0; d < 3; d++) memcpy(x[d], y, (size_t)n);
    rounds[0] += flip_parallel(x[0], limit, 0, &stopped[0]);
    rounds[1] += flip_parallel(x[1], limit, 1, &stopped[1]);
    rounds[2] += flip_serial(x[2]);
    rounds[3] += messages(y, x[3], limit, all, 1);
    rounds[4] += messages(y, x[4], limit, b, given);
    for (int d = 0; d < 5; d++) {
      long wrong = 0;
      for (int j = 0; j < n; j++) wrong += x[d][j];
      if (!wrong) continue;
      int bad = parities(x[d], odd);
      pattern |= 1 << d;
      fail[d]++;
      silent[d] += bad == 0;
      sum[d] += wrong;
      square[d] += wrong * wrong;
      stuck[d] += bad && stopped[d];
    }
    joint[pattern]++;
  }
  for (int d = 0; d < 5; d++)
    printf("%ld %ld %ld %ld %ld %ld\n", fail[d], silent[d], sum[d], square[d], rounds[d], stuck[d]);
  for (int i = 0; i < 32; i++) printf("%ld%c", joint[i], i == 31 ? '\n' : ' ');
}

int main(int argc, char **argv) {
  if (argc < 6) return 2;
  read_matrix(argv[1]);
  seed_with(strtoull(argv[5], NULL, 10));
  if (!strcmp(argv[2], "erasure")) {
    erasures(atof(argv[3]), atol(argv[4]));
    return 0;
  }
  if (argc < 8 || argc > 71) return 2;
  int b[64];
  for (int i = 7; i < argc; i++) b[i - 7] = atoi(argv[i]);
  noise(atof(argv[3]), atol(argv[4]), atoi(argv[6]), b, argc - 7);
  return 0;
}
