#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "api.h"
#include "params.h"
#include "gf16.h"
#include "poly.h"
#include "rng.h"
#include "fips202.h"
#include "mq_math_gf16.h"

extern uint8_t iota_inv(const poly *p);
extern void eval_masking_component(uint8_t *out, const uint8_t *x, const uint8_t *seed);

static void hash_msg(uint8_t *y_target, const uint8_t *msg, size_t mlen) {
    shake256(y_target, ILNI_TOTAL_EQS, msg, mlen);
}

static void expand_lattice_keys(poly *h, poly e[ILNI_K], uint8_t pre_e[ILNI_K],
                                const uint8_t *seed_Lattice) {
    uint8_t h_dom = 0;
    for (;; h_dom++) {
        poly_from_seed(h, seed_Lattice, h_dom);
        int32_t h0 = h->coeffs[0] & 0xF;
        int32_t h1 = h->coeffs[1] & 0xF;
        int32_t hd = h->coeffs[ILNI_D - 1] & 0xF;
        int32_t det = h0 * h0 + h1 * hd;
        if (det & 1) break;
        if (h_dom == 254) break;
    }

    poly gamma_S;
    memset(gamma_S.coeffs, 0, sizeof(gamma_S.coeffs));
    gamma_S.coeffs[0] = 1;
    gamma_S.coeffs[1] = 1;

    for (int k = 0; k < ILNI_K; k++) {
        poly_sample_trinary(&e[k], seed_Lattice, (uint8_t)(h_dom + 1 + k), ILNI_HW_NTRU);
        poly prod;
        poly_mul(&prod, &gamma_S, &e[k]);
        pre_e[k] = iota_inv(&prod);
    }
}

int crypto_sign_keypair(uint8_t *pk, uint8_t *sk) {
    uint8_t seed_Q[16], seed_Lattice[16], seed_S[16], seed_T[16], seed_Fc[16];
    int dim_S = ILNI_TOTAL_EQS;

    randombytes(seed_Q, 16);
    randombytes(seed_Lattice, 16);
    randombytes(seed_Fc, 16);

    {
        uint8_t *S_mat = malloc(dim_S * dim_S);
        uint8_t *S_vec = malloc(dim_S);
        int found = 0;
        for (int att = 0; att < 200 && !found; att++) {
            randombytes(seed_S, 16);
            expand_affine_R(S_mat, S_vec, dim_S, seed_S);
            if (is_invertible_R(S_mat, dim_S)) found = 1;
        }
        free(S_mat); free(S_vec);
        if (!found) return -1;
    }

    {
        uint8_t *T_mat = malloc(ILNI_N * ILNI_N);
        uint8_t *T_vec = malloc(ILNI_N);
        int found = 0;
        for (int att = 0; att < 200 && !found; att++) {
            randombytes(seed_T, 16);
            expand_affine_R(T_mat, T_vec, ILNI_N, seed_T);
            if (is_invertible_R(T_mat, ILNI_N)) found = 1;
        }
        free(T_mat); free(T_vec);
        if (!found) return -1;
    }

    memcpy(sk,      seed_Q, 16);
    memcpy(sk + 16, seed_Lattice, 16);
    memcpy(sk + 32, seed_S, 16);
    memcpy(sk + 48, seed_T, 16);
    memcpy(sk + 64, seed_Fc, 16);

    poly h;
    poly e[ILNI_K];
    uint8_t pre_e[ILNI_K];
    expand_lattice_keys(&h, e, pre_e, seed_Lattice);

    uint8_t *S_full = malloc(dim_S * dim_S + dim_S);
    shake256(S_full, dim_S * dim_S + dim_S, seed_S, 16);
    uint8_t S_lattice[ILNI_TOTAL_EQS * ILNI_K];
    for (int r = 0; r < dim_S; r++)
        for (int c = 0; c < ILNI_K; c++)
            S_lattice[r * ILNI_K + c] = S_full[r * dim_S + (ILNI_M + c)];
    free(S_full);

    int pk_ptr = 0;
    memcpy(pk + pk_ptr, pre_e, ILNI_K);                         pk_ptr += ILNI_K;
    int16_t h_vals[3] = { h.coeffs[0], h.coeffs[1], h.coeffs[ILNI_D - 1] };
    memcpy(pk + pk_ptr, h_vals, ILNI_PK_H_BYTES);               pk_ptr += ILNI_PK_H_BYTES;
    memcpy(pk + pk_ptr, S_lattice, ILNI_TOTAL_EQS * ILNI_K);    pk_ptr += ILNI_TOTAL_EQS * ILNI_K;

    generate_pk_polynomials(pk + pk_ptr, seed_Fc, seed_Q, seed_S, seed_T);

    return 0;
}

int crypto_sign(uint8_t *sm, size_t *smlen,
                const uint8_t *m, size_t mlen,
                const uint8_t *sk) {
    const uint8_t *seed_Q       = sk;
    const uint8_t *seed_Lattice = sk + 16;
    const uint8_t *seed_S       = sk + 32;
    const uint8_t *seed_T       = sk + 48;
    const uint8_t *seed_Fc      = sk + 64;

    int dim_S = ILNI_TOTAL_EQS;
    int o = ILNI_M;

    uint8_t *S_mat = malloc(dim_S * dim_S);
    uint8_t *S_vec = malloc(dim_S);
    uint8_t *S_inv = malloc(dim_S * dim_S);
    expand_affine_R(S_mat, S_vec, dim_S, seed_S);
    invert_mat_R(S_inv, S_mat, dim_S);
    free(S_mat);

    uint8_t *T_mat = malloc(ILNI_N * ILNI_N);
    uint8_t *T_vec = malloc(ILNI_N);
    uint8_t *T_inv = malloc(ILNI_N * ILNI_N);
    expand_affine_R(T_mat, T_vec, ILNI_N, seed_T);
    invert_mat_R(T_inv, T_mat, ILNI_N);
    free(T_mat);

    uint8_t *fc_buf = malloc(ILNI_FC_TOTAL_BYTES);
    expand_fc(fc_buf, seed_Fc);

    poly h;
    poly e_arr[ILNI_K];
    uint8_t pre_e[ILNI_K];
    expand_lattice_keys(&h, e_arr, pre_e, seed_Lattice);

    int16_t h0 = h.coeffs[0];
    int16_t h1 = h.coeffs[1];
    int16_t hd = h.coeffs[ILNI_D - 1];

    uint8_t y_target[ILNI_TOTAL_EQS];
    hash_msg(y_target, m, mlen);

    uint8_t y_prime[ILNI_TOTAL_EQS];
    {
        uint8_t y_sub[ILNI_TOTAL_EQS];
        for (int i = 0; i < dim_S; i++) y_sub[i] = y_target[i] ^ S_vec[i];
        mat_vec_mul_R_ext(y_prime, S_inv, y_sub, dim_S, dim_S);
    }
    uint8_t *yc = y_prime;
    uint8_t *yn = y_prime + o;

    uint8_t sig_c[ILNI_N];
    uint8_t sig_zn[ILNI_K];
    int success = 0;

    for (int outer = 0; outer < ILNI_MAX_SIGN_ATTEMPTS && !success; outer++) {
        /* Deterministic vinegar: SHAKE256(sk || M || counter) */
        uint8_t vin[ILNI_V];
        {
            shake256incctx prfctx;
            shake256_inc_init(&prfctx);
            shake256_inc_absorb(&prfctx, sk, CRYPTO_SECRETKEYBYTES);
            shake256_inc_absorb(&prfctx, m, mlen);
            uint8_t ctr[2] = { (uint8_t)(outer & 0xFF), (uint8_t)(outer >> 8) };
            shake256_inc_absorb(&prfctx, ctr, 2);
            shake256_inc_finalize(&prfctx);
            shake256_inc_squeeze(vin, ILNI_V, &prfctx);
            shake256_inc_ctx_release(&prfctx);
        }

        uint8_t *L = malloc(o * o);
        uint8_t rhs_buf[ILNI_M];
        build_uov_linear_system(L, rhs_buf, yc, vin, fc_buf);

        uint8_t oil[ILNI_M];
        int solve_ok = solve_linear_R(oil, L, rhs_buf, o);
        free(L);
        if (!solve_ok) continue;

        uint8_t xc[ILNI_N];
        memcpy(xc, vin, ILNI_V);
        memcpy(xc + ILNI_V, oil, o);

        uint8_t q_noise[ILNI_K];
        eval_masking_component(q_noise, xc, seed_Q);

        int all_found = 1;
        for (int k = 0; k < ILNI_K; k++) {
            uint8_t target_byte = yn[k] ^ q_noise[k] ^ pre_e[k];
            uint8_t t0 = target_byte & 0xF;
            uint8_t t1 = target_byte >> 4;

            int found = 0;
            for (int c0 = 0; c0 < 16 && !found; c0++) {
                for (int c1 = 0; c1 < 16 && !found; c1++) {
                    int32_t P0 = (int32_t)h0 * c0 - (int32_t)hd * c1;
                    int32_t P1 = (int32_t)h1 * c0 + (int32_t)h0 * c1;
                    if ((P0 & 0xF) == t0 && (P1 & 0xF) == t1) {
                        sig_zn[k] = (uint8_t)(c0 | (c1 << 4));
                        found = 1;
                    }
                }
            }
            if (!found) { all_found = 0; break; }
        }
        if (!all_found) continue;

        {
            uint8_t xc_sub[ILNI_N];
            for (int i = 0; i < ILNI_N; i++) xc_sub[i] = xc[i] ^ T_vec[i];
            mat_vec_mul_R_ext(sig_c, T_inv, xc_sub, ILNI_N, ILNI_N);
        }
        success = 1;
    }

    free(S_vec); free(S_inv);
    free(T_vec); free(T_inv);
    free(fc_buf);

    if (!success) return -1;

    memcpy(sm, sig_c, ILNI_N);
    memcpy(sm + ILNI_N, sig_zn, ILNI_K);
    memcpy(sm + CRYPTO_BYTES, m, mlen);
    *smlen = CRYPTO_BYTES + mlen;
    return 0;
}

int crypto_sign_open(uint8_t *m, size_t *mlen,
                     const uint8_t *sm, size_t smlen,
                     const uint8_t *pk) {
    if (smlen < (size_t)CRYPTO_BYTES) return -1;

    const uint8_t *sig_c  = sm;
    const uint8_t *sig_zn = sm + ILNI_N;
    const uint8_t *msg    = sm + CRYPTO_BYTES;
    size_t msg_len = smlen - CRYPTO_BYTES;

    int pk_ptr = 0;
    const uint8_t *pk_pre_e      = pk + pk_ptr;  pk_ptr += ILNI_K;
    const int16_t *pk_h_vals     = (const int16_t *)(pk + pk_ptr);
                                                  pk_ptr += ILNI_PK_H_BYTES;
    const uint8_t *pk_S_lattice  = pk + pk_ptr;   pk_ptr += ILNI_TOTAL_EQS * ILNI_K;
    const uint8_t *pk_P_MQ       = pk + pk_ptr;

    int16_t h0 = pk_h_vals[0], h1 = pk_h_vals[1], hd = pk_h_vals[2];

    uint8_t y_target[ILNI_TOTAL_EQS];
    hash_msg(y_target, msg, msg_len);

    uint8_t y_eval_mq[ILNI_TOTAL_EQS];
    eval_P_MQ(y_eval_mq, pk_P_MQ, sig_c, ILNI_TOTAL_EQS, ILNI_N);

    uint8_t y_lattice[ILNI_K];
    for (int k = 0; k < ILNI_K; k++) {
        int16_t c0 = sig_zn[k] & 0xF;
        int16_t c1 = sig_zn[k] >> 4;
        int32_t P0 = (int32_t)h0 * c0 - (int32_t)hd * c1;
        int32_t P1 = (int32_t)h1 * c0 + (int32_t)h0 * c1;
        y_lattice[k] = (uint8_t)((P0 & 0xF) | ((P1 & 0xF) << 4));
    }

    uint8_t lattice_input[ILNI_K];
    for (int k = 0; k < ILNI_K; k++)
        lattice_input[k] = y_lattice[k] ^ pk_pre_e[k];

    uint8_t lattice_contrib[ILNI_TOTAL_EQS];
    mat_vec_mul_R_ext(lattice_contrib, pk_S_lattice, lattice_input, ILNI_TOTAL_EQS, ILNI_K);

    uint8_t y_eval[ILNI_TOTAL_EQS];
    for (int i = 0; i < ILNI_TOTAL_EQS; i++)
        y_eval[i] = y_eval_mq[i] ^ lattice_contrib[i];

    if (memcmp(y_eval, y_target, ILNI_TOTAL_EQS) != 0) return -1;

    memcpy(m, msg, msg_len);
    *mlen = msg_len;
    return 0;
}
