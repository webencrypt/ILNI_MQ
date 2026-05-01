#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "params.h"
#include "gf16.h"
#include "poly.h"
#include "fips202.h"
#include "api.h"
#include "rng.h"
#include "mq_math_gf16.h"

/* ================================================================
 * iota map / inverse
 * ================================================================ */

void iota_map(poly *p, uint8_t el) {
    memset(p->coeffs, 0, sizeof(p->coeffs));
    p->coeffs[0] = el & 0xF;
    p->coeffs[1] = (el >> 4) & 0xF;
}

uint8_t iota_inv(const poly *p) {
    int16_t c0 = p->coeffs[0] % ILNI_Q;
    int16_t c1 = p->coeffs[1] % ILNI_Q;
    if (c0 < 0) c0 += ILNI_Q;
    if (c1 < 0) c1 += ILNI_Q;
    return (uint8_t)((c0 & 0xF) | ((c1 & 0xF) << 4));
}

/* ================================================================
 * G_mask evaluation (identical algorithm to signing/verification)
 * ================================================================ */

void eval_masking_component(uint8_t *out, const uint8_t *x, const uint8_t *seed) {
    int num_coeffs = ILNI_K * ILNI_N * (ILNI_N + 1) / 2;
    uint8_t *coeffs = malloc(num_coeffs);
    shake256(coeffs, num_coeffs, seed, ILNI_SEED_BYTES);

    for (int k = 0; k < ILNI_K; k++) {
        uint8_t val = 0;
        int ptr = k * (ILNI_N * (ILNI_N + 1) / 2);
        for (int i = 0; i < ILNI_N; i++) {
            for (int j = i; j < ILNI_N; j++) {
                uint8_t c = coeffs[ptr++];
                if (c)
                    val ^= mul_R(c, mul_R(x[i], x[j]));
            }
        }
        out[k] = val;
    }
    free(coeffs);
}

/* ================================================================
 * Benchmark State (pre-expanded keys for fast iteration)
 * ================================================================ */

static uint8_t g_bench_S_lattice[ILNI_TOTAL_EQS * ILNI_K];

static struct {
    poly h;
    poly e[ILNI_K];
    uint8_t pre_e[ILNI_K];
    uint8_t seed_Q[ILNI_SEED_BYTES];

    uint8_t *S_inv;
    uint8_t *S_vec;
    uint8_t *T_inv;
    uint8_t *T_vec;
    uint8_t *fc_buf;
    uint8_t *P_MQ;

    int16_t h0, h1, hd;
    int ready;
} g_bench;

int bench_keygen(void) {
    if (g_bench.ready) return 0;

    uint8_t seed_Q[16], seed_Lattice[16], seed_S[16], seed_T[16], seed_Fc[16];
    int dim_S = ILNI_TOTAL_EQS;

    randombytes(seed_Q, 16);
    randombytes(seed_Lattice, 16);
    randombytes(seed_Fc, 16);

    uint8_t *S_mat = malloc(dim_S * dim_S);
    g_bench.S_inv = malloc(dim_S * dim_S);
    g_bench.S_vec = malloc(dim_S);
    for (int att = 0; att < 200; att++) {
        randombytes(seed_S, 16);
        expand_affine_R(S_mat, g_bench.S_vec, dim_S, seed_S);
        if (invert_mat_R(g_bench.S_inv, S_mat, dim_S)) break;
        if (att == 199) { free(S_mat); return -1; }
    }
    free(S_mat);

    uint8_t *T_mat = malloc(ILNI_N * ILNI_N);
    g_bench.T_inv = malloc(ILNI_N * ILNI_N);
    g_bench.T_vec = malloc(ILNI_N);
    for (int att = 0; att < 200; att++) {
        randombytes(seed_T, 16);
        expand_affine_R(T_mat, g_bench.T_vec, ILNI_N, seed_T);
        if (invert_mat_R(g_bench.T_inv, T_mat, ILNI_N)) break;
        if (att == 199) { free(T_mat); return -1; }
    }
    free(T_mat);

    memcpy(g_bench.seed_Q, seed_Q, 16);

    uint8_t h_dom = 0;
    for (;; h_dom++) {
        poly_from_seed(&g_bench.h, seed_Lattice, h_dom);
        int32_t _h0 = g_bench.h.coeffs[0] & 0xF;
        int32_t _h1 = g_bench.h.coeffs[1] & 0xF;
        int32_t _hd = g_bench.h.coeffs[ILNI_D - 1] & 0xF;
        if ((_h0 * _h0 + _h1 * _hd) & 1) break;
        if (h_dom == 254) break;
    }
    g_bench.h0 = g_bench.h.coeffs[0];
    g_bench.h1 = g_bench.h.coeffs[1];
    g_bench.hd = g_bench.h.coeffs[ILNI_D - 1];

    poly gamma_S;
    memset(gamma_S.coeffs, 0, sizeof(gamma_S.coeffs));
    gamma_S.coeffs[0] = 1;
    gamma_S.coeffs[1] = 1;

    for (int k = 0; k < ILNI_K; k++) {
        poly_sample_trinary(&g_bench.e[k], seed_Lattice, (uint8_t)(h_dom + 1 + k), ILNI_HW_NTRU);
        poly prod;
        poly_mul(&prod, &gamma_S, &g_bench.e[k]);
        g_bench.pre_e[k] = iota_inv(&prod);
    }

    g_bench.fc_buf = malloc(ILNI_FC_TOTAL_BYTES);
    expand_fc(g_bench.fc_buf, seed_Fc);

    g_bench.P_MQ = malloc(ILNI_PMQ_BYTES);
    generate_pk_polynomials(g_bench.P_MQ, seed_Fc, seed_Q, seed_S, seed_T);

    {
        uint8_t *S_full = malloc(dim_S * dim_S + dim_S);
        shake256(S_full, dim_S * dim_S + dim_S, seed_S, 16);
        for (int r = 0; r < dim_S; r++)
            for (int c = 0; c < ILNI_K; c++)
                g_bench_S_lattice[r * ILNI_K + c] = S_full[r * dim_S + (ILNI_M + c)];
        free(S_full);
    }

    g_bench.ready = 1;
    return 0;
}

int bench_sign(uint8_t *out_sig_c, uint8_t *out_sig_zn,
               uint8_t *out_msg_hash) {
    if (!g_bench.ready) return -1;

    int o = ILNI_M, total = ILNI_TOTAL_EQS;
    randombytes(out_msg_hash, total);

    uint8_t y_prime[ILNI_TOTAL_EQS];
    {
        uint8_t y_sub[ILNI_TOTAL_EQS];
        for (int i = 0; i < total; i++) y_sub[i] = out_msg_hash[i] ^ g_bench.S_vec[i];
        mat_vec_mul_R_ext(y_prime, g_bench.S_inv, y_sub, total, total);
    }
    uint8_t *yc = y_prime;
    uint8_t *yn = y_prime + o;

    for (int outer = 0; outer < ILNI_MAX_SIGN_ATTEMPTS; outer++) {
        uint8_t vin[ILNI_V];
        randombytes(vin, ILNI_V);

        uint8_t *L = malloc(o * o);
        uint8_t rhs[ILNI_M];
        build_uov_linear_system(L, rhs, yc, vin, g_bench.fc_buf);

        uint8_t oil[ILNI_M];
        int ok = solve_linear_R(oil, L, rhs, o);
        free(L);
        if (!ok) continue;

        uint8_t xc[ILNI_N];
        memcpy(xc, vin, ILNI_V);
        memcpy(xc + ILNI_V, oil, o);

        uint8_t q_noise[ILNI_K];
        eval_masking_component(q_noise, xc, g_bench.seed_Q);

        int all_found = 1;
        for (int k = 0; k < ILNI_K; k++) {
            uint8_t target = yn[k] ^ q_noise[k] ^ g_bench.pre_e[k];
            uint8_t t0 = target & 0xF;
            uint8_t t1 = target >> 4;

            int found = 0;
            for (int c0 = 0; c0 < 16 && !found; c0++) {
                for (int c1 = 0; c1 < 16 && !found; c1++) {
                    int32_t P0 = (int32_t)g_bench.h0 * c0 - (int32_t)g_bench.hd * c1;
                    int32_t P1 = (int32_t)g_bench.h1 * c0 + (int32_t)g_bench.h0 * c1;
                    if ((P0 & 0xF) == t0 && (P1 & 0xF) == t1) {
                        out_sig_zn[k] = (uint8_t)(c0 | (c1 << 4));
                        found = 1;
                    }
                }
            }
            if (!found) { all_found = 0; break; }
        }
        if (!all_found) continue;

        {
            uint8_t xc_sub[ILNI_N];
            for (int i = 0; i < ILNI_N; i++) xc_sub[i] = xc[i] ^ g_bench.T_vec[i];
            mat_vec_mul_R_ext(out_sig_c, g_bench.T_inv, xc_sub, ILNI_N, ILNI_N);
        }
        return 0;
    }
    return -1;
}

int bench_verify(const uint8_t *sig_c, const uint8_t *sig_zn,
                 const uint8_t *msg_hash) {
    if (!g_bench.ready) return -1;

    uint8_t y_eval_mq[ILNI_TOTAL_EQS];
    eval_P_MQ(y_eval_mq, g_bench.P_MQ, sig_c, ILNI_TOTAL_EQS, ILNI_N);

    uint8_t y_lattice[ILNI_K];
    for (int k = 0; k < ILNI_K; k++) {
        int16_t c0 = sig_zn[k] & 0xF;
        int16_t c1 = sig_zn[k] >> 4;
        int32_t P0 = (int32_t)g_bench.h0 * c0 - (int32_t)g_bench.hd * c1;
        int32_t P1 = (int32_t)g_bench.h1 * c0 + (int32_t)g_bench.h0 * c1;
        y_lattice[k] = (uint8_t)((P0 & 0xF) | ((P1 & 0xF) << 4));
    }

    uint8_t lattice_input[ILNI_K];
    for (int k = 0; k < ILNI_K; k++)
        lattice_input[k] = y_lattice[k] ^ g_bench.pre_e[k];

    uint8_t lattice_contrib[ILNI_TOTAL_EQS];
    mat_vec_mul_R_ext(lattice_contrib, g_bench_S_lattice, lattice_input,
                      ILNI_TOTAL_EQS, ILNI_K);

    uint8_t y_eval[ILNI_TOTAL_EQS];
    for (int i = 0; i < ILNI_TOTAL_EQS; i++)
        y_eval[i] = y_eval_mq[i] ^ lattice_contrib[i];

    return memcmp(y_eval, msg_hash, ILNI_TOTAL_EQS) == 0 ? 0 : -1;
}
