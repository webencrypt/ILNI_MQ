#ifndef GF16_H
#define GF16_H
#include <stdint.h>

extern const uint8_t GF16_MUL[16][16];
extern const uint8_t GF16_INV[16];

static inline uint8_t gf16_add(uint8_t a, uint8_t b) { return a ^ b; }
static inline uint8_t gf16_mul(uint8_t a, uint8_t b) { return GF16_MUL[a][b]; }
#endif
