#include "poly.h"
#include "fips202.h"
#include <string.h>

void poly_mul(poly *r, const poly *a, const poly *b) {
    int32_t res[ILNI_D];
    memset(res, 0, sizeof(res));

    for (int i = 0; i < ILNI_D; i++) {
        int32_t ai = a->coeffs[i];
        if (ai == 0) continue;
        for (int j = 0; j < ILNI_D; j++) {
            int32_t val = ai * b->coeffs[j];
            int k = i + j;
            if (k < ILNI_D) {
                res[k] += val;
            } else {
                res[k - ILNI_D] -= val;
            }
        }
    }

    for (int i = 0; i < ILNI_D; i++) {
        int32_t v = res[i] % ILNI_Q;
        if (v < 0) v += ILNI_Q;
        r->coeffs[i] = (int16_t)v;
    }
}

void poly_add(poly *r, const poly *a, const poly *b) {
    for (int i = 0; i < ILNI_D; i++) {
        int32_t v = (int32_t)a->coeffs[i] + b->coeffs[i];
        v %= ILNI_Q;
        if (v < 0) v += ILNI_Q;
        r->coeffs[i] = (int16_t)v;
    }
}

void poly_sub(poly *r, const poly *a, const poly *b) {
    for (int i = 0; i < ILNI_D; i++) {
        int32_t v = (int32_t)a->coeffs[i] - b->coeffs[i];
        v %= ILNI_Q;
        if (v < 0) v += ILNI_Q;
        r->coeffs[i] = (int16_t)v;
    }
}

void poly_from_seed(poly *r, const uint8_t *seed, uint8_t domain_sep) {
    uint8_t input[ILNI_SEED_BYTES + 1];
    memcpy(input, seed, ILNI_SEED_BYTES);
    input[ILNI_SEED_BYTES] = domain_sep;

    uint8_t buf[ILNI_D * 2];
    shake256(buf, sizeof(buf), input, sizeof(input));

    for (int i = 0; i < ILNI_D; i++) {
        uint16_t val = (uint16_t)buf[2 * i] | ((uint16_t)buf[2 * i + 1] << 8);
        r->coeffs[i] = (int16_t)(val % ILNI_Q);
    }
}

void poly_sample_trinary(poly *r, const uint8_t *seed, uint8_t domain_sep, int hw) {
    uint8_t input[ILNI_SEED_BYTES + 1];
    memcpy(input, seed, ILNI_SEED_BYTES);
    input[ILNI_SEED_BYTES] = domain_sep;

    int buflen = ILNI_D * 4;
    uint8_t buf[ILNI_D * 4];
    shake256(buf, buflen, input, sizeof(input));

    memset(r->coeffs, 0, sizeof(r->coeffs));

    uint8_t used[ILNI_D];
    memset(used, 0, sizeof(used));

    int placed = 0, ptr = 0;
    while (placed < hw && placed < ILNI_D) {
        if (ptr + 2 >= buflen) break;
        int pos = (((int)buf[ptr] | ((int)buf[ptr + 1] << 8)) & 0x7FFF) % ILNI_D;
        int sign_bit = buf[ptr + 2] & 1;
        ptr += 3;
        if (used[pos]) continue;
        used[pos] = 1;
        r->coeffs[pos] = sign_bit ? 1 : (int16_t)(ILNI_Q - 1);
        placed++;
    }
}
