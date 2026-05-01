#ifndef POLY_H
#define POLY_H

#include <stdint.h>
#include "params.h"

typedef struct {
    int16_t coeffs[ILNI_D];
} poly;

void poly_mul(poly *r, const poly *a, const poly *b);
void poly_add(poly *r, const poly *a, const poly *b);
void poly_sub(poly *r, const poly *a, const poly *b);

void poly_from_seed(poly *r, const uint8_t *seed, uint8_t domain_sep);
void poly_sample_trinary(poly *r, const uint8_t *seed, uint8_t domain_sep, int hw);

#endif
