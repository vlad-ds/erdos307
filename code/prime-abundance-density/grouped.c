/* Group equal integer shifts. Each update uses a probability distribution
   whose cumulative upper tails are lower bounds for the true count. */
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const uint64_t scale = UINT64_C(1) << 60;
enum { DEPTH = 33 };

static void single(uint64_t *row, int end, int shift, unsigned p) {
    if (!shift)
        return;
    uint64_t inv = (uint64_t)((((__uint128_t)1) << 64) / p);
    int k = end;
    for (; k > shift; --k)
        row[k] += (uint64_t)(((__uint128_t)(row[k - shift] - row[k]) * inv) >> 64);
    for (; k > 0; --k)
        row[k] += (uint64_t)(((__uint128_t)(scale - row[k]) * inv) >> 64);
}

static uint64_t group(uint64_t *row, int end, int shift, const int *primes, int count) {
    if (!shift)
        return 0;
    uint64_t tail[DEPTH + 1] = {0}, weight[DEPTH] = {0};
    tail[0] = scale;
    for (int i = 0; i < count; i++)
        single(tail, DEPTH, 1, primes[i]);
    int depth = 0;
    while (depth < DEPTH - 1 && tail[depth + 1] > 64)
        ++depth;
    if (count <= depth + 1) {
        for (int i = 0; i < count; i++)
            single(row, end, shift, primes[i]);
        return 2 * (uint64_t)count;
    }
    for (int i = 0; i < depth; i++)
        weight[i] = tail[i] - tail[i + 1];
    weight[depth] = tail[depth];
    int k = end, span = depth * shift;
    for (; k > span; --k) {
        __uint128_t accum = (__uint128_t)weight[0] * row[k];
        for (int j = 1; j <= depth; j++)
            accum += (__uint128_t)weight[j] * row[k - j * shift];
        row[k] = (uint64_t)(accum >> 60);
    }
    for (; k > 0; --k) {
        __uint128_t accum = (__uint128_t)weight[0] * row[k];
        for (int j = 1; j <= depth; j++)
            accum += (__uint128_t)weight[j] * (k > j * shift ? row[k - j * shift] : scale);
        row[k] = (uint64_t)(accum >> 60);
    }
    return 1 + 2 * (uint64_t)count + tail[depth + 1];
}

static uint64_t build(uint64_t *row, int grid, const int *primes, int count, int round_up) {
    uint64_t error = 0;
    row[0] = scale;
    for (int i = 0; i < count;) {
        int j = i + 1, p = primes[i];
        int shift = (grid + (round_up ? p - 1 : 0)) / p;
        for (; j < count; j++) {
            p = primes[j];
            if ((grid + (round_up ? p - 1 : 0)) / p != shift)
                break;
        }
        error += group(row, grid + 1, shift, primes + i, j - i);
        i = j;
    }
    return error;
}

int main(int argc, char **argv) {
    if (argc != 4)
        return 2;
    int cutoff = atoi(argv[1]), grid = atoi(argv[2]), first = atoi(argv[3]);
    if (cutoff < 2 || cutoff > 20000000 || grid < 2 || grid > 60000000 || first < 1 || first > grid)
        return 2;
    unsigned char *mark = calloc((size_t)cutoff + 1, 1);
    int *primes = calloc((size_t)cutoff / 2 + 2, sizeof(*primes)), n = 0;
    uint64_t *lower = calloc((size_t)grid + 2, sizeof(*lower)),
             *upper = calloc((size_t)grid + 2, sizeof(*upper));
    if (!mark || !primes || !lower || !upper)
        return 1;
    for (int p = 2; p <= cutoff; p++)
        if (!mark[p]) {
            primes[n++] = p;
            if (p <= cutoff / p)
                for (int j = p * p; j <= cutoff; j += p)
                    mark[j] = 1;
        }
    uint64_t err_lo = build(lower, grid, primes, n, 0);
    uint64_t err_hi = build(upper, grid, primes, n, 1);
    printf("%d %d %d %d %" PRIu64 "\n", cutoff, grid, n, first, err_lo > err_hi ? err_lo : err_hi);
    for (int k = first; k <= grid + 1; k++)
        printf("%" PRIu64 " %" PRIu64 "\n", lower[k], upper[k]);
    free(mark);
    free(primes);
    free(lower);
    free(upper);
    return 0;
}
