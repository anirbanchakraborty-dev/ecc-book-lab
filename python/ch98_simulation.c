/* Block errors of the turbo codes of UMTS, LTE and CCSDS for chapter 98,
 * "Case Study: Turbo Codes in 3G and 4G", and a search for light codewords.
 *
 * Every decoder is max-log-MAP in single precision with recursions over the
 * whole block, extrinsic values scaled by 0.75 and eight iterations without
 * early stopping. The message bits are random and carry no check bits. The
 * noise follows from Eb/N0 with the rate k / n of the whole block, tail
 * included. Eight blocks are decoded side by side.
 *
 *   ch98_simulation errors code k dB batches seed
 *       code 0  eight-state encoders of UMTS and LTE, UMTS interleaver
 *       code 1  the same encoders, LTE interleaver
 *       code 2  CCSDS, 16 states, rate 1/3
 *       code 3  CCSDS, 16 states, rate 1/6
 *       Prints wrong_bits wrong_blocks light_blocks blocks, where a light
 *       block is a wrong block with at most ten wrong bits. Codes 0 and 1
 *       see the same messages and the same noise for the same seed.
 *
 *   ch98_simulation ones code k count
 *       Tries every message with that number of ones and prints the smallest
 *       codeword weight, how many messages reach it and the first of them.
 *
 *   ch98_simulation pairs code k reach
 *       Tries the messages of four ones that form two pairs in both orders,
 *       each pair 7, 14, ... 7 reach places apart, and prints the same.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define LANES 8
#define ROUNDS 8
#define LONGEST 8920
#define TICKS (LONGEST + 4)
#define SCALE 0.75f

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

/* Interleavers --------------------------------------------------------------- */

static int order[LONGEST], place[LONGEST];

static int gcd(int a, int b) { return b ? gcd(b, a % b) : a; }

static int is_prime(int n) {
  for (int d = 2; d * d <= n; d++)
    if (n % d == 0) return 0;
  return n > 1;
}

/* Smallest primitive root, which is the entry of table 2 of TS 25.212. */
static int root(int p) {
  for (int v = 2;; v++) {
    int x = v, n = 1;
    while (x != 1) {
      x = x * v % p;
      n++;
    }
    if (n == p - 1) return v;
  }
}

static void umts(int k) {
  static const int five[] = {4, 3, 2, 1, 0}, ten[] = {9, 8, 7, 6, 5, 4, 3, 2, 1, 0};
  static const int first[] = {19, 9, 14, 4, 0, 2, 5, 7, 12, 18, 16, 13, 17, 15, 3, 1, 6, 11, 8, 10};
  static const int other[] = {19, 9, 14, 4, 0, 2, 5, 7, 12, 18, 10, 8, 13, 17, 3, 1, 16, 6, 15, 11};
  int middle = k >= 481 && k <= 530, R = k <= 159 ? 5 : k <= 200 || middle ? 10 : 20, p = 53, C = 53;
  if (!middle) {
    for (p = 7; !is_prime(p) || k > R * (p + 1); p++) {
    }
    C = k <= R * (p - 1) ? p - 1 : k <= R * p ? p : p + 1;
  }
  const int *T = R == 5 ? five : R == 10 ? ten : (k >= 2281 && k <= 2480) || (k >= 3161 && k <= 3210) ? first : other;
  int s[300], q[20], r[20], v = root(p);
  static int U[20][300];
  s[0] = 1;
  for (int j = 1; j < p - 1; j++) s[j] = v * s[j - 1] % p;
  q[0] = 1;
  for (int i = 1; i < R; i++) {
    int n = i == 1 ? 7 : q[i - 1] + 1;
    while (!is_prime(n) || gcd(n, p - 1) != 1) n++;
    q[i] = n;
  }
  for (int i = 0; i < R; i++) r[T[i]] = q[i];
  for (int i = 0; i < R; i++) {
    for (int j = 0; j < p - 1; j++) U[i][j] = s[j * r[i] % (p - 1)] - (C == p - 1);
    if (C >= p) U[i][p - 1] = 0;
    if (C == p + 1) U[i][p] = p;
  }
  if (C == p + 1 && k == R * C) {
    int t = U[R - 1][p];
    U[R - 1][p] = U[R - 1][0];
    U[R - 1][0] = t;
  }
  int n = 0;
  for (int j = 0; j < C; j++)
    for (int i = 0; i < R; i++) {
      int x = T[i] * C + U[T[i]][j];
      if (x < k) order[n++] = x;
    }
}

static void lte(int k) {
  static const int entry[][3] = {{40, 3, 10}, {1024, 31, 64}, {1792, 29, 112}, {5056, 39, 158}, {6144, 263, 480}};
  for (int e = 0; e < 5; e++)
    if (entry[e][0] == k) {
      for (int64_t x = 0; x < k; x++) order[x] = (int)((entry[e][1] * x + entry[e][2] * x * x) % k);
      return;
    }
  fprintf(stderr, "no LTE entry for this length\n");
  exit(2);
}

static void ccsds(int k) {
  static const int p[] = {31, 37, 43, 47, 53, 59, 61, 67};
  int k2 = k / 8;
  for (int s = 1; s <= k; s++) {
    int m = (s - 1) % 2, i = (s - 1) / (2 * k2), j = (s - 1) / 2 - i * k2;
    int t = (19 * i + 1) % 4, q = t % 8, c = (p[q] * j + 21 * m) % k2;
    order[s - 1] = 2 * (t + c * 4 + 1) - m - 1;
  }
}

static void interleave(int code, int k) {
  if (code == 0) umts(k);
  if (code == 1) lte(k);
  if (code >= 2) ccsds(k);
  memset(place, -1, sizeof place);
  for (int t = 0; t < k; t++) place[order[t]] = t;
  for (int t = 0; t < k; t++)
    if (place[t] < 0) {
      fprintf(stderr, "not a permutation\n");
      exit(2);
    }
}

/* Encoders. The newest register is the highest bit of a state. ---------------- */

typedef struct {
  int memory, states, parities;
  int back, taps[3]; /* bit m stands for D^0, bit 0 for D^m */
  int to[16][2], out[16][2], from[16][2], bit[16][2];
} Encoder;

static Encoder make(int memory, int back, int parities, int a, int b, int c) {
  Encoder e = {.memory = memory, .states = 1 << memory, .parities = parities, .back = back, .taps = {a, b, c}};
  int seen[16] = {0};
  for (int s = 0; s < e.states; s++)
    for (int u = 0; u < 2; u++) {
      int w = u ^ (__builtin_popcount(s & back) & 1), all = w << memory | s, t = all >> 1;
      e.to[s][u] = t;
      for (int n = 0; n < parities; n++) e.out[s][u] |= (__builtin_popcount(all & e.taps[n]) & 1) << n;
      e.from[t][seen[t]] = s;
      e.bit[t][seen[t]++] = u;
    }
  return e;
}

typedef float Lane[LANES];

/* One soft-input soft-output pass over all ticks, tail included. */
static inline __attribute__((always_inline)) void pass(const Encoder *e, int S, int P, int N, const Lane *v, Lane q[][TICKS],
                                                       Lane *out) {
  static Lane a[TICKS + 1][16];
  Lane b[16], next[16], g[2][8];
  for (int s = 0; s < S; s++)
    for (int l = 0; l < LANES; l++) a[0][s][l] = b[s][l] = s ? -1e6f : 0;
  for (int way = 0; way < 2; way++)
    for (int i = 0; i < N; i++) {
      int t = way ? N - 1 - i : i;
      for (int c = 0; c < 1 << P; c++) {
        for (int l = 0; l < LANES; l++) g[1][c][l] = 0;
        for (int n = 0; n < P; n++)
          if (!(c >> n & 1))
            for (int l = 0; l < LANES; l++) g[1][c][l] += q[n][t][l];
        for (int l = 0; l < LANES; l++) g[0][c][l] = g[1][c][l] + v[t][l];
      }
      if (!way) {
        for (int x = 0; x < S; x++) {
          int s0 = e->from[x][0], s1 = e->from[x][1], u0 = e->bit[x][0], u1 = e->bit[x][1];
          const float *m0 = a[t][s0], *m1 = a[t][s1], *g0 = g[u0][e->out[s0][u0]], *g1 = g[u1][e->out[s1][u1]];
          float *y = a[t + 1][x];
          for (int l = 0; l < LANES; l++) {
            float f = m0[l] + g0[l], h = m1[l] + g1[l];
            y[l] = f > h ? f : h;
          }
        }
        Lane low;
        memcpy(low, a[t + 1][0], sizeof low);
        for (int x = 0; x < S; x++)
          for (int l = 0; l < LANES; l++) a[t + 1][x][l] -= low[l];
      } else {
        Lane best[2];
        for (int u = 0; u < 2; u++)
          for (int l = 0; l < LANES; l++) best[u][l] = -1e30f;
        for (int s = 0; s < S; s++) {
          const float *b0 = b[e->to[s][0]], *b1 = b[e->to[s][1]];
          const float *g0 = g[0][e->out[s][0]], *g1 = g[1][e->out[s][1]], *z = g[1][e->out[s][0]], *f = a[t][s];
          float *y = next[s];
          for (int l = 0; l < LANES; l++) {
            float c0 = b0[l] + g0[l], c1 = b1[l] + g1[l], r0 = f[l] + b0[l] + z[l], r1 = f[l] + c1;
            y[l] = c0 > c1 ? c0 : c1;
            best[0][l] = r0 > best[0][l] ? r0 : best[0][l];
            best[1][l] = r1 > best[1][l] ? r1 : best[1][l];
          }
        }
        for (int l = 0; l < LANES; l++) out[t][l] = best[0][l] - best[1][l];
        for (int s = 0; s < S; s++)
          for (int l = 0; l < LANES; l++) b[s][l] = next[s][l] - next[0][l];
      }
    }
}

static void siso(const Encoder *e, int N, const Lane *v, Lane q[][TICKS], Lane *out) {
  if (e->states == 8)
    pass(e, 8, 1, N, v, q, out);
  else if (e->parities == 1)
    pass(e, 16, 1, N, v, q, out);
  else if (e->parities == 2)
    pass(e, 16, 2, N, v, q, out);
  else
    pass(e, 16, 3, N, v, q, out);
}

/* Bits of one encoder for one block, the tail inputs behind the message. */
static void encode(const Encoder *e, const uint8_t *u, int k, int interleaved, uint8_t *in, uint8_t p[][TICKS]) {
  int s = 0;
  for (int t = 0; t < k + e->memory; t++) {
    int x = t < k ? u[interleaved ? order[t] : t] : __builtin_popcount(s & e->back) & 1;
    in[t] = (uint8_t)x;
    for (int n = 0; n < e->parities; n++) p[n][t] = (uint8_t)(e->out[s][x] >> n & 1);
    s = e->to[s][x];
  }
  if (s) exit(3);
}

static void choose(int code, Encoder *one, Encoder *two) {
  if (code < 2) {
    *one = *two = make(3, 3, 1, 13, 0, 0); /* 1 + D^2 + D^3 and 1 + D + D^3 */
  } else if (code == 2) {
    *one = *two = make(4, 3, 1, 27, 0, 0); /* 1 + D^3 + D^4 and 1 + D + D^3 + D^4 */
  } else {
    *one = make(4, 3, 3, 27, 21, 31);
    *two = make(4, 3, 2, 27, 31, 0);
  }
}

static void errors(int code, int k, double dB, int batches) {
  Encoder one, two;
  choose(code, &one, &two);
  int m = one.memory, N = k + m, n = code < 2 ? 3 * k + 12 : N * (code == 2 ? 3 : 6);
  double sigma = sqrt(n / (2.0 * k * pow(10, dB / 10)));
  float gain = (float)(2 / (sigma * sigma));
  static uint8_t u[LANES][LONGEST], in[TICKS], p[3][TICKS];
  static Lane v1[TICKS], v2[TICKS], q1[3][TICKS], q2[3][TICKS], w[TICKS], e1[TICKS], e2[TICKS];
  long bits = 0, blocks = 0, light = 0;
#define SEND(bit) (gain * (float)((bit ? -1 : 1) + sigma * normal()))
  for (int batch = 0; batch < batches; batch++) {
    for (int l = 0; l < LANES; l++) {
      for (int t = 0; t < k; t++) u[l][t] = draw() >> 63;
      encode(&one, u[l], k, 0, in, p);
      for (int t = 0; t < N; t++) {
        v1[t][l] = SEND(in[t]);
        for (int i = 0; i < one.parities; i++) q1[i][t][l] = SEND(p[i][t]);
      }
      encode(&two, u[l], k, 1, in, p);
      for (int t = 0; t < N; t++) {
        v2[t][l] = t < k ? v1[order[t]][l] : code < 2 ? SEND(in[t]) : 0;
        for (int i = 0; i < two.parities; i++) q2[i][t][l] = SEND(p[i][t]);
      }
    }
    memset(e2, 0, sizeof e2);
    for (int round = 0; round < ROUNDS; round++) {
      for (int t = 0; t < N; t++)
        for (int l = 0; l < LANES; l++) w[t][l] = v1[t][l] + (t < k ? SCALE * e2[place[t]][l] : 0);
      siso(&one, N, w, q1, e1);
      for (int t = 0; t < N; t++)
        for (int l = 0; l < LANES; l++) w[t][l] = v2[t][l] + (t < k ? SCALE * e1[order[t]][l] : 0);
      siso(&two, N, w, q2, e2);
    }
    for (int l = 0; l < LANES; l++) {
      int wrong = 0;
      for (int t = 0; t < k; t++) wrong += (w[t][l] + SCALE * e2[t][l] < 0) != u[l][order[t]];
      bits += wrong;
      blocks += wrong > 0;
      light += wrong > 0 && wrong <= 10;
    }
  }
  printf("%ld %ld %ld %d\n", bits, blocks, light, batches * LANES);
}

/* Search. cost[s][n] is the parity weight of n zero inputs from state s, with
 * the tail bits and tail parities of the state that is reached. -------------- */

static int run[8][LONGEST + 1], ended[8][LONGEST + 1], stop[8];
static Encoder mobile;
static int length, least, many, best[4];

static int weigh(const int *at, int count) {
  int s = 0, t = 0, total = 0;
  for (int i = 0; i < count; i++) {
    if (s) {
      total += run[s][at[i] - t];
      s = ended[s][at[i] - t];
    }
    total += mobile.out[s][1];
    s = mobile.to[s][1];
    t = at[i] + 1;
  }
  return total + run[s][length - t] + stop[ended[s][length - t]];
}

static void prepare(int k) {
  Encoder other;
  choose(0, &mobile, &other);
  length = k;
  least = 1 << 30;
  for (int s = 0; s < 8; s++) {
    ended[s][0] = s;
    for (int n = 0; n < k; n++) {
      int x = ended[s][n];
      run[s][n + 1] = run[s][n] + mobile.out[x][0];
      ended[s][n + 1] = mobile.to[x][0];
    }
    for (int i = 0, x = s; i < 3; i++) {
      int u = __builtin_popcount(x & mobile.back) & 1;
      stop[s] += u + mobile.out[x][u];
      x = mobile.to[x][u];
    }
  }
}

static void sort(int *a, int n) {
  for (int i = 1; i < n; i++)
    for (int j = i; j > 0 && a[j - 1] > a[j]; j--) {
      int t = a[j];
      a[j] = a[j - 1];
      a[j - 1] = t;
    }
}

static void try(const int *at, int count) {
  int one[4], two[4];
  for (int i = 0; i < count; i++) {
    one[i] = at[i];
    two[i] = place[at[i]];
  }
  sort(one, count);
  int weight = count + weigh(one, count);
  if (weight > least) return;
  sort(two, count);
  weight += weigh(two, count);
  if (weight > least) return;
  if (weight < least) {
    least = weight;
    many = 0;
  }
  if (!many++) memcpy(best, one, sizeof one);
}

static void choose_ones(int *at, int have, int count) {
  if (have == count) {
    try(at, count);
    return;
  }
  for (int x = have ? at[have - 1] + 1 : 0; x < length; x++) {
    at[have] = x;
    choose_ones(at, have + 1, count);
  }
}

static void report(int count, int copies) {
  printf("%d %d", least, many / copies);
  for (int i = 0; i < count; i++) printf(" %d", best[i]);
  printf("\n");
}

/* The ones x and x + 7a form a pair of the first encoder, y and y2 the other
 * pair, and x with y and x + 7a with y2 are the pairs of the second encoder. */
static void pairs(int k, int reach) {
  for (int x = 0; x < k; x++)
    for (int a = 1; a <= reach && x + 7 * a < k; a++)
      for (int c = -reach; c <= reach; c++)
        for (int d = -reach; d <= reach; d++) {
          int t = place[x] + 7 * c, t2 = place[x + 7 * a] + 7 * d;
          if (!c || !d || t < 0 || t >= k || t2 < 0 || t2 >= k) continue;
          int y = order[t], y2 = order[t2], gap = abs(y - y2);
          if (gap % 7 || !gap || gap > 7 * reach || y == x + 7 * a || y2 == x) continue;
          int at[4] = {x, x + 7 * a, y, y2};
          try(at, 4);
        }
}

int main(int argc, char **argv) {
  if (argc < 5) return 2;
  int code = atoi(argv[2]), k = atoi(argv[3]);
  interleave(code, k);
  if (!strcmp(argv[1], "errors") && argc == 7) {
    seed_with(strtoull(argv[6], NULL, 10));
    errors(code, k, atof(argv[4]), atoi(argv[5]));
  } else {
    int at[4], count = atoi(argv[4]);
    prepare(k);
    if (!strcmp(argv[1], "ones")) {
      choose_ones(at, 0, count);
      report(count, 1);
    } else {
      /* Every message is met twice, once from each pair of the first encoder. */
      pairs(k, count);
      report(4, 2);
    }
  }
  return 0;
}
