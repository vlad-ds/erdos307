/* Independent finite calculation. Round both the jumps and probabilities up.
   The Python checker adds the omitted small-prime mixture and infinite tail. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
enum { GRID = 12000000, CUTOFF = 2000000, END = 2400000 };
static const uint64_t unit = UINT64_C(1) << 56;
int main(void) {
    unsigned char *mark = calloc(CUTOFF + 1, 1);
    uint64_t *row = calloc(END + 1, sizeof(uint64_t));
    if (!row || !mark)
        return 1;
    row[0] = unit;
    for (int p = 2; p <= CUTOFF; p++)
        if (!mark[p]) {
            if (p <= CUTOFF / p)
                for (int j = p * p; j <= CUTOFF; j += p)
                    mark[j] = 1;
            if (p <= 61)
                continue;
            int shift = (GRID + p - 1) / p;
            int k = END;
            for (; k > shift; k--)
                row[k] += (row[k - shift] - row[k] + p - 1) / p;
            for (; k > 0; k--)
                row[k] += (unit - row[k] + p - 1) / p;
        }
    /* Write a platform-independent little-endian array. */
    for (int k = 0; k <= END; k++)
        for (int b = 0; b < 8; b++)
            putchar((int)((row[k] >> (8 * b)) & 255));
    return ferror(stdout) ? 1 : 0;
}
