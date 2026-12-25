/* Permutations, low-weight code words and error counts of the turbo code of
 * chapter 94, "Interleavers and Error Floors".
 *
 * The encoder, the decoder and the noise are those of ch93_simulation.c: two
 * recursive systematic encoders with feedback 1 + D + D^2 and parity 1 + D^2,
 * two tail inputs for each encoder, sent with their parity bits, 3k + 8 values
 * for k message bits, and log-MAP decoding in double precision.
 *
 * A permutation is named by one word:
 *   qpp:f1:f2         order[t] = (f1 t + f2 t^2) mod k
 *   random:seed       one permutation drawn with equal probability from all
 *   spread:S:seed     the search for an S-random permutation. The places are
 *                     filled from the first to the last. For each place the
 *                     unused numbers are tried in random order, and a number
 *                     is refused if it lies within S of one of the S numbers
 *                     placed last. When every unused number is refused, the
 *                     whole search starts again with an empty list.
 *   new               a new random permutation for every message (block only)
 * order[t] is the message bit that the second encoder reads at place t.
 *
 *   ch94_simulation order k name
 *       the number of searches started, then the permutation
 *   ch94_simulation search k S starts seed
 *       how many of that many started searches reach the last place
 *   ch94_simulation pairs k draws seed
 *       for that many random permutations, the number of pairs of bits at
 *       distance 3a in the message and 3b after it, for a + b = 2 ... 7:
 *         sum | blocks with none, one line for each a + b
 *   ch94_simulation spectrum k most name [ones]
 *       every code word of weight up to most, one line for each pair
 *         message_weight code_weight number
 *       With a last argument, only messages with at most that many ones.
 *   ch94_simulation block k iterations dB messages seed most name ...
 *       one line for each permutation:
 *         wrong_bits wrong_blocks sum_of_squares two nearer low
 *       two counts the blocks with two wrong bits, nearer the wrong blocks
 *       whose decided word fits the received values better than the sent word,
 *       and low those of the nearer blocks whose decided word differs from the
 *       sent word in at most most places. All permutations of a message meet
 *       the same bits and the same noise.
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MOST 4098
#define NAMES 8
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

static int below(int n) { return (int)(((unsigned __int128)draw() * (unsigned)n) >> 64); }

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

/* ---- Permutations ---- */

static void shuffled(int k, int *order) {
  for (int t = 0; t < k; t++) order[t] = t;
  for (int t = k - 1; t > 0; t--) {
    int j = below(t + 1), hold = order[t];
    order[t] = order[j];
    order[j] = hold;
  }
}

/* One search. Returns the number of places filled, k when it succeeds. */
static int spread(int k, int s, int *order) {
  static int unused[MOST];
  for (int t = 0; t < k; t++) unused[t] = t;
  for (int t = 0; t < k; t++) {
    int left = k - t, tried = 0, found = -1;
    while (found < 0 && tried < left) {
      int j = below(left - tried), c = unused[j], good = 1;
      for (int b = t - 1; b >= 0 && b >= t - s && good; b--) good = abs(c - order[b]) > s;
      if (good) {
        found = c;
        unused[j] = unused[left - 1];
        unused[left - 1] = c;
      } else {
        unused[j] = unused[left - tried - 1];
        unused[left - tried - 1] = c;
        tried++;
      }
    }
    if (found < 0) return t;
    order[t] = found;
  }
  return k;
}

/* Returns the number of searches started, or 0 for a name it cannot read. */
static long named(const char *name, int k, int *order) {
  long f1, f2, seed, s, starts = 1;
  if (sscanf(name, "qpp:%ld:%ld", &f1, &f2) == 2) {
    for (long t = 0; t < k; t++) order[t] = (int)((f1 * t + f2 * t % k * t) % k);
  } else if (sscanf(name, "random:%ld", &seed) == 1) {
    seed_with((uint64_t)seed);
    shuffled(k, order);
  } else if (sscanf(name, "spread:%ld:%ld", &s, &seed) == 2) {
    seed_with((uint64_t)seed);
    while (spread(k, (int)s, order) < k) starts++;
  } else {
    return 0;
  }
  static uint8_t seen[MOST];
  memset(seen, 0, sizeof seen);
  for (int t = 0; t < k; t++) {
    if (seen[order[t]]) return 0;
    seen[order[t]] = 1;
  }
  return starts;
}

/* ---- The trellis: a state is 2 * newer + older ---- */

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

/* ---- Every code word up to a given weight ---- */

/* Ones among the two tail inputs and their parities, from each state. */
static int closing[4];
/* The least 2 * parity + message ones on any way back to state 00. */
static int back_cost[4];
static int size, limit, ones, near_first, chosen[64], *across;
static long table[65][65];

static int extra(int s) {
  int sum = 0;
  for (int i = 0; i < 2; i++) {
    int in = (s >> 1) ^ (s & 1);
    sum += in + parity[s][in];
    s = to[s][in];
  }
  return sum;
}

/* Parity and tail ones of the other encoder for the ones at places p. */
static int other(const int *p, int n) {
  int s = 0, sum = 0;
  for (int i = 0; i <= n; i++) {
    int gap = (i < n ? p[i] : size) - (i ? p[i - 1] + 1 : 0);
    if (s) {
      sum += gap / 3 * 2;
      for (int g = gap % 3; g > 0; g--) {
        sum += parity[s][0];
        s = to[s][0];
      }
    }
    if (sum > limit) return sum;
    if (i < n) {
      sum += parity[s][1];
      s = to[s][1];
    }
  }
  return sum + closing[s];
}

static void enter(int n, int mine) {
  int p[64];
  for (int i = 0; i < n; i++) {
    int v = across[chosen[i]], j = i;
    for (; j > 0 && p[j - 1] > v; j--) p[j] = p[j - 1];
    p[j] = v;
  }
  int its = other(p, n);
  if (near_first ? its < mine : its <= mine) return;
  if (n + mine + its <= limit) table[n][n + mine + its]++;
}

/* n message ones chosen, sum parity ones so far, state s before place t. */
static void walk(int t, int s, int n, int sum) {
  if (s == 0) {
    if (n) enter(n, sum);
    if (n == ones || 2 * (sum + parity[0][1]) + n + 1 + back_cost[to[0][1]] > limit) return;
    for (int i = t; i < size; i++) {
      chosen[n] = i;
      walk(i + 1, to[0][1], n + 1, sum + parity[0][1]);
    }
    return;
  }
  if (t == size) {
    if (2 * (sum + closing[s]) + n <= limit) enter(n, sum + closing[s]);
    return;
  }
  if (2 * sum + n + back_cost[s] > limit) return;
  walk(t + 1, to[s][0], n, sum + parity[s][0]);
  if (n == ones) return;
  chosen[n] = t;
  walk(t + 1, to[s][1], n + 1, sum + parity[s][1]);
}

static int spectrum(int argc, char **argv) {
  if (argc != 5 && argc != 6) return 2;
  static int order[MOST], place[MOST];
  size = atoi(argv[2]);
  limit = atoi(argv[3]);
  ones = argc == 6 ? atoi(argv[5]) : 64;
  if (size < 2 || size + 2 > MOST || limit > 60 || !named(argv[4], size, order)) return 2;
  for (int s = 0; s < 4; s++) closing[s] = extra(s), back_cost[s] = 2 * closing[s];
  back_cost[0] = 0;
  for (int round = 0; round < 8; round++)
    for (int s = 1; s < 4; s++)
      for (int u = 0; u < 2; u++) {
        int c = 2 * parity[s][u] + u + back_cost[to[s][u]];
        if (c < back_cost[s]) back_cost[s] = c;
      }
  for (int t = 0; t < size; t++) place[order[t]] = t;
  near_first = 1;
  across = place;
  walk(0, 0, 0, 0);
  near_first = 0;
  across = order;
  walk(0, 0, 0, 0);
  for (int d = 0; d <= limit; d++)
    for (int n = 0; n < 65; n++)
      if (table[n][d]) printf("%d %d %ld\n", n, d, table[n][d]);
  return 0;
}

/* ---- Counting over random permutations ---- */

static int pairs(int argc, char **argv) {
  if (argc != 5) return 2;
  static int order[MOST], place[MOST];
  int k = atoi(argv[2]);
  long draws = atol(argv[3]), sums[8] = {0}, none[8] = {0};
  if (k < 2 || k + 2 > MOST) return 2;
  seed_with(strtoull(argv[4], NULL, 10));
  for (long n = 0; n < draws; n++) {
    long found[8] = {0};
    shuffled(k, order);
    for (int t = 0; t < k; t++) place[order[t]] = t;
    for (int a = 1; a <= 6; a++)
      for (int i = 0; i + 3 * a < k; i++) {
        int gap = abs(place[i + 3 * a] - place[i]);
        if (gap % 3 == 0 && a + gap / 3 <= 7) found[a + gap / 3]++;
      }
    for (int c = 2; c < 8; c++) sums[c] += found[c], none[c] += found[c] == 0;
  }
  for (int c = 2; c < 8; c++) printf("%ld %ld\n", sums[c], none[c]);
  return 0;
}

static int search(int argc, char **argv) {
  if (argc != 6) return 2;
  static int order[MOST];
  int k = atoi(argv[2]), s = atoi(argv[3]);
  long starts = atol(argv[4]), done = 0;
  if (k < 2 || k + 2 > MOST) return 2;
  seed_with(strtoull(argv[5], NULL, 10));
  for (long n = 0; n < starts; n++) done += spread(k, s, order) == k;
  printf("%ld\n", done);
  return 0;
}

/* ---- The decoder ---- */

static double join(double a, double b) {
  double high = a > b ? a : b, gap = fabs(a - b);
  return gap > 40 ? high : high + log1p(exp(-gap));
}

/* One log-MAP pass over a constituent trellis. known holds prior plus channel
 * value of the k message bits and the channel values of the two tail inputs,
 * chan the channel values of the parities, all as logarithms of ratios with
 * bit 0 on top. out gets the output of the k message bits. */
static double ahead[MOST + 1][4];

static void passes(int k, const double *known, const double *chan, double *out) {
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
      ahead[t + 1][s] = join(m[0], m[1]);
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
        if (t < k) side[u] = join(side[u], ahead[t][s] + m[u]);
      }
      next[s] = join(m[0], m[1]);
    }
    memcpy(back, next, sizeof back);
    if (t < k) out[t] = side[0] - side[1];
  }
}

static uint8_t u[MOST], v[MOST], p1[MOST], p2[MOST], tail1[2], tail2[2];
static double sys[MOST], sys2[MOST], par1[MOST], par2[MOST], noise[3 * MOST];

/* The channel values of the word that the permutation gives, from the noise
 * already drawn for the message. */
static void receive(int k, const int *order, double sigma) {
  double scale = 2 / (sigma * sigma);
  const double *z = noise;
  for (int t = 0; t < k; t++) v[t] = u[order[t]];
  encode(k, v, p2, tail2);
  for (int t = 0; t < k; t++) sys[t] = scale * ((u[t] ? -1 : 1) + sigma * *z++);
  for (int t = 0; t < 2; t++) sys[k + t] = scale * ((tail1[t] ? -1 : 1) + sigma * *z++);
  for (int t = 0; t < k + 2; t++) par1[t] = scale * ((p1[t] ? -1 : 1) + sigma * *z++);
  for (int t = 0; t < 2; t++) sys2[k + t] = scale * ((tail2[t] ? -1 : 1) + sigma * *z++);
  for (int t = 0; t < k + 2; t++) par2[t] = scale * ((p2[t] ? -1 : 1) + sigma * *z++);
  for (int t = 0; t < k; t++) sys2[t] = sys[order[t]];
}

/* The inner product of a word with the channel values, and the number of
 * places in which it differs from the sent word. */
static double fit(int k, const int *order, const uint8_t *x, int *apart) {
  static uint8_t y[MOST], a[MOST], b[MOST];
  uint8_t ta[2], tb[2];
  double sum = 0;
  int d = 0;
  for (int t = 0; t < k; t++) y[t] = x[order[t]];
  encode(k, x, a, ta);
  encode(k, y, b, tb);
  for (int t = 0; t < k; t++) sum += x[t] ? -sys[t] : sys[t], d += x[t] != u[t];
  for (int t = 0; t < 2; t++) {
    sum += (ta[t] ? -sys[k + t] : sys[k + t]) + (tb[t] ? -sys2[k + t] : sys2[k + t]);
    d += (ta[t] != tail1[t]) + (tb[t] != tail2[t]);
  }
  for (int t = 0; t < k + 2; t++) {
    sum += (a[t] ? -par1[t] : par1[t]) + (b[t] ? -par2[t] : par2[t]);
    d += (a[t] != p1[t]) + (b[t] != p2[t]);
  }
  *apart = d;
  return sum;
}

static void decode(int k, const int *order, int rounds, uint8_t *x) {
  static double prior1[MOST], prior2[MOST], known[MOST], out1[MOST], out2[MOST];
  for (int t = 0; t < k; t++) prior1[t] = 0;
  for (int r = 0; r < rounds; r++) {
    for (int t = 0; t < k; t++) known[t] = sys[t] + prior1[t];
    known[k] = sys[k];
    known[k + 1] = sys[k + 1];
    passes(k, known, par1, out1);
    for (int t = 0; t < k; t++) {
      int j = order[t];
      prior2[t] = out1[j] - prior1[j] - sys[j];
      known[t] = sys2[t] + prior2[t];
    }
    known[k] = sys2[k];
    known[k + 1] = sys2[k + 1];
    passes(k, known, par2, out2);
    for (int t = 0; t < k; t++) prior1[order[t]] = out2[t] - prior2[t] - sys2[t];
  }
  for (int t = 0; t < k; t++) x[order[t]] = out2[t] < 0;
}

static int block(int argc, char **argv) {
  if (argc < 9 || argc > 8 + NAMES) return 2;
  static int orders[NAMES][MOST];
  static uint8_t x[MOST];
  int k = atoi(argv[2]), rounds = atoi(argv[3]), most = atoi(argv[7]), names = argc - 8;
  double dB = atof(argv[4]);
  long messages = atol(argv[5]), count[NAMES][6] = {{0}};
  if (k < 2 || k + 2 > MOST || rounds < 1) return 2;
  for (int i = 0; i < names; i++)
    if (strcmp(argv[8 + i], "new") && !named(argv[8 + i], k, orders[i])) return 2;
  seed_with(strtoull(argv[6], NULL, 10));
  double rate = (double)k / (3 * k + 8), sigma = 1 / sqrt(2 * rate * pow(10, dB / 10));
  for (long n = 0; n < messages; n++) {
    for (int t = 0; t < k; t++) u[t] = (uint8_t)(draw() >> 63);
    for (int t = 0; t < 3 * k + 8; t++) noise[t] = normal();
    encode(k, u, p1, tail1);
    for (int i = 0; i < names; i++) {
      if (!strcmp(argv[8 + i], "new")) shuffled(k, orders[i]);
      receive(k, orders[i], sigma);
      decode(k, orders[i], rounds, x);
      long bad = 0;
      for (int t = 0; t < k; t++) bad += x[t] != u[t];
      if (!bad) continue;
      int apart, none, nearer = fit(k, orders[i], x, &apart) > fit(k, orders[i], u, &none);
      count[i][0] += bad;
      count[i][1]++;
      count[i][2] += bad * bad;
      count[i][3] += bad == 2;
      count[i][4] += nearer;
      count[i][5] += nearer && apart <= most;
    }
  }
  for (int i = 0; i < names; i++)
    printf("%ld %ld %ld %ld %ld %ld\n", count[i][0], count[i][1], count[i][2], count[i][3], count[i][4], count[i][5]);
  return 0;
}

static int print_order(int argc, char **argv) {
  if (argc != 4) return 2;
  static int order[MOST];
  int k = atoi(argv[2]);
  if (k < 2 || k + 2 > MOST) return 2;
  long starts = named(argv[3], k, order);
  if (!starts) return 2;
  printf("%ld\n", starts);
  for (int t = 0; t < k; t++) printf("%d%c", order[t], t + 1 < k ? ' ' : '\n');
  return 0;
}

int main(int argc, char **argv) {
  build();
  int code = 2;
  if (argc > 1 && !strcmp(argv[1], "order")) code = print_order(argc, argv);
  if (argc > 1 && !strcmp(argv[1], "search")) code = search(argc, argv);
  if (argc > 1 && !strcmp(argv[1], "pairs")) code = pairs(argc, argv);
  if (argc > 1 && !strcmp(argv[1], "spectrum")) code = spectrum(argc, argv);
  if (argc > 1 && !strcmp(argv[1], "block")) code = block(argc, argv);
  if (code == 2) fprintf(stderr, "usage: see the head of ch94_simulation.c\n");
  return code;
}
