/* Integer survival functions for sums of independent Bernoulli prime terms. */
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const uint64_t scale = UINT64_C(1) << 60;

static uint64_t round_increment(uint64_t difference, uint64_t inverse) {
    return (uint64_t)(((__uint128_t)difference * inverse) >> 64);
}

static void add_prime(uint64_t *row, int end, int shift, uint64_t inverse) {
    if (shift == 0)
        return;
    int k = end;
    for (; k > shift; --k)
        row[k] += round_increment(row[k - shift] - row[k], inverse);
    for (; k > 0; --k)
        row[k] += round_increment(scale - row[k], inverse);
}

int main(int argc, char **argv) {
    if (argc != 4)
        return 2;
    int cutoff = atoi(argv[1]), grid = atoi(argv[2]), first = atoi(argv[3]);
    if (cutoff < 2 || cutoff > 2000000 || grid < 2 || grid > 100000000 || first < 1 || first > grid)
        return 2;
    int end = grid + 1, count = 0;
    unsigned char *composite = calloc((size_t)cutoff + 1, 1);
    uint64_t *lower = calloc((size_t)end + 1, sizeof(*lower));
    uint64_t *upper = calloc((size_t)end + 1, sizeof(*upper));
    if (!composite || !lower || !upper)
        return 1;
    lower[0] = upper[0] = scale;
    for (int p = 2; p <= cutoff; ++p) {
        if (composite[p])
            continue;
        if (p <= cutoff / p)
            for (int j = p * p; j <= cutoff; j += p)
                composite[j] = 1;
        uint64_t inverse = (uint64_t)((((__uint128_t)1) << 64) / (unsigned)p);
        add_prime(lower, end, grid / p, inverse);
        add_prime(upper, end, (grid + p - 1) / p, inverse);
        ++count;
    }
    printf("%d %d %d %d\n", cutoff, grid, count, first);
    for (int k = first; k <= end; ++k)
        printf("%" PRIu64 " %" PRIu64 "\n", lower[k], upper[k]);
    free(lower);
    free(upper);
    free(composite);
    return 0;
}
