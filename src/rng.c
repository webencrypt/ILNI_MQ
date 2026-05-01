#include "rng.h"
#include <stdio.h>
#include <stdlib.h>

void randombytes(uint8_t *out, size_t outlen) {
    FILE *f = fopen("/dev/urandom", "rb");
    if (!f) {
        fprintf(stderr, "FATAL: cannot open /dev/urandom\n");
        abort();
    }
    if (fread(out, 1, outlen, f) != outlen) {
        fprintf(stderr, "FATAL: short read from /dev/urandom\n");
        fclose(f);
        abort();
    }
    fclose(f);
}
