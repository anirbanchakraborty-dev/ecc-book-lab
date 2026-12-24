/* The simulated link of "Sequential and Threshold Decoding". ch85_simulation.py compiles and runs it.
 *
 *     ch85_simulation G1 G2 M K FRAMES CROSSOVER V0 V1 V2 LIMIT SEED
 *
 * It sends FRAMES random messages of K bits through the feedforward encoder with memory M and
 * hexadecimal generators G1 and G2, each followed by M zero bits, and flips every sent bit with
 * probability CROSSOVER. The stack algorithm decodes each received word with the whole branch
 * values V0, V1 and V2 for zero, one and two disagreements. Of two paths with equal values the one
 * that entered the stack last goes first, and the branch for 0 enters after the branch for 1.
 *
 * One step takes the best path off the stack and extends it. A word that needs more than LIMIT
 * steps is given up, and it is counted apart from a word that ends on a wrong message.
 *
 * It prints the flipped bits, the words given up, the words decoded wrongly, the wrong message bits
 * in those, the steps over all words (LIMIT for a word given up), and then for each threshold of the
 * list below the number of words that needed more steps than the threshold.
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_TICKS 1024

static const int threshold[] = {300, 400, 600, 1000, 1500, 2000, 3000, 5000, 7000, 10000,
                                15000, 20000, 30000, 50000, 70000, 100000};
#define THRESHOLDS ((int)(sizeof threshold / sizeof threshold[0]))

static uint64_t word[4];

static uint64_t rotate(uint64_t x, int n) {
    return x << n | x >> (64 - n);
}

/* xoshiro256++ of Blackman and Vigna, seeded through splitmix64. */
static uint64_t draw(void) {
    uint64_t out = rotate(word[0] + word[3], 23) + word[0], t = word[1] << 17;
    word[2] ^= word[0];
    word[3] ^= word[1];
    word[1] ^= word[2];
    word[0] ^= word[3];
    word[2] ^= t;
    word[3] = rotate(word[3], 45);
    return out;
}

static void seed_with(uint64_t x) {
    for (int i = 0; i < 4; i++) {
        uint64_t z = x += 0x9e3779b97f4a7c15u;
        z = (z ^ z >> 30) * 0xbf58476d1ce4e5b9u;
        z = (z ^ z >> 27) * 0x94d049bb133111ebu;
        word[i] = z ^ z >> 31;
    }
}

static double uniform(void) {
    return (draw() >> 11) * 0x1p-53;
}

/* A path is a node of the tree: its value, the tick it has reached, the state there, and the node
   before it. The index of a node grows with the time at which it entered the stack. */
typedef struct {
    int value, before;
    uint32_t state;
    int16_t tick;
    int8_t bit;
} node;

static node *nodes;
static int *heap, filled;

static int ahead(int a, int b) {
    return nodes[a].value > nodes[b].value || (nodes[a].value == nodes[b].value && a > b);
}

static void push(int n) {
    int i = filled++;
    while (i && ahead(n, heap[(i - 1) / 2])) {
        heap[i] = heap[(i - 1) / 2];
        i = (i - 1) / 2;
    }
    heap[i] = n;
}

static int pop(void) {
    int top = heap[0], last = heap[--filled], i = 0;
    for (;;) {
        int c = 2 * i + 1;
        if (c >= filled)
            break;
        if (c + 1 < filled && ahead(heap[c + 1], heap[c]))
            c++;
        if (!ahead(heap[c], last))
            break;
        heap[i] = heap[c];
        i = c;
    }
    heap[i] = last;
    return top;
}

int main(int argc, char **argv) {
    if (argc != 12)
        return 2;
    uint64_t g1 = strtoull(argv[1], 0, 16), g2 = strtoull(argv[2], 0, 16);
    int m = atoi(argv[3]), k = atoi(argv[4]);
    long frames = atol(argv[5]);
    double crossover = atof(argv[6]);
    int v[3] = {atoi(argv[7]), atoi(argv[8]), atoi(argv[9])}, limit = atoi(argv[10]);
    seed_with(strtoull(argv[11], 0, 10));
    if (m > 31 || k + m > MAX_TICKS)
        return 2;
    nodes = malloc((2 * (size_t)limit + 4) * sizeof *nodes);
    heap = malloc((2 * (size_t)limit + 4) * sizeof *heap);
    if (!nodes || !heap)
        return 3;
    int8_t sent[MAX_TICKS], first[MAX_TICKS], second[MAX_TICKS];
    long flips = 0, gave_up = 0, wrong = 0, wrong_bits = 0, over[THRESHOLDS] = {0};
    long long steps = 0;
    for (long f = 0; f < frames; f++) {
        uint32_t state = 0;
        for (int t = 0; t < k + m; t++) {
            sent[t] = t < k ? (int8_t)(draw() >> 63) : 0;
            uint64_t window = (uint64_t)sent[t] << m | state;
            int e1 = uniform() < crossover, e2 = uniform() < crossover;
            first[t] = (int8_t)(__builtin_parityll(window & g1) ^ e1);
            second[t] = (int8_t)(__builtin_parityll(window & g2) ^ e2);
            flips += e1 + e2;
            state = (uint32_t)(window >> 1);
        }
        int used = 1, taken = 0, top;
        filled = 0;
        nodes[0] = (node){0, -1, 0, 0, 0};
        push(0);
        for (;;) {
            top = pop();
            int t = nodes[top].tick;
            if (t == k + m || taken == limit)
                break;
            taken++;
            for (int b = t < k; b >= 0; b--) {
                uint64_t window = (uint64_t)b << m | nodes[top].state;
                int d = (__builtin_parityll(window & g1) != first[t]) + (__builtin_parityll(window & g2) != second[t]);
                nodes[used] = (node){nodes[top].value + v[d], top, (uint32_t)(window >> 1), (int16_t)(t + 1), (int8_t)b};
                push(used++);
            }
        }
        steps += taken;
        if (nodes[top].tick < k + m) {
            gave_up++;
            for (int i = 0; i < THRESHOLDS; i++)
                over[i] += threshold[i] <= limit;
            continue;
        }
        for (int i = 0; i < THRESHOLDS; i++)
            over[i] += taken > threshold[i];
        int errors = 0;
        for (int n = top; n; n = nodes[n].before)
            errors += nodes[n].bit != sent[nodes[n].tick - 1];
        wrong += errors > 0;
        wrong_bits += errors;
    }
    printf("%ld %ld %ld %ld %lld", flips, gave_up, wrong, wrong_bits, steps);
    for (int i = 0; i < THRESHOLDS; i++)
        printf(" %ld", over[i]);
    printf("\n");
    free(nodes);
    free(heap);
    return 0;
}
