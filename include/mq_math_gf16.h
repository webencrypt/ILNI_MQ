#ifndef MQ_MATH_GF16_H
#define MQ_MATH_GF16_H

#include <stdint.h>
#include "params.h"

uint8_t mul_R(uint8_t x, uint8_t y);

void expand_mat_R(uint8_t *M, int rows, int cols, const uint8_t *seed);
void mat_vec_mul_R_ext(uint8_t *out, const uint8_t *M, const uint8_t *v, int rows, int cols);

void eval_P_MQ(uint8_t *out, const uint8_t *P_MQ, const uint8_t *x, int num_eqs, int num_vars);

void generate_pk_polynomials(uint8_t *P_MQ,
                             const uint8_t *seed_Fc, const uint8_t *seed_Q,
                             const uint8_t *seed_S, const uint8_t *seed_T);

int gf16_solve(uint8_t *x, const uint8_t *M, const uint8_t *y, int n);
int gf16_mat_inv(uint8_t *out, const uint8_t *in, int n);

int invert_mat_R(uint8_t *out_R, const uint8_t *in_R, int dim);
int is_invertible_R(const uint8_t *mat, int dim);
int solve_linear_R(uint8_t *x, const uint8_t *A, const uint8_t *b, int dim);

void expand_affine_R(uint8_t *mat, uint8_t *vec, int dim, const uint8_t *seed);

void build_uov_linear_system(uint8_t *L, uint8_t *rhs,
                             const uint8_t *yc, const uint8_t *vin,
                             const uint8_t *fc_buf);

void expand_fc(uint8_t *fc_buf, const uint8_t *seed_Fc);

#endif
