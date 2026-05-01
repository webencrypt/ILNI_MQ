#include "mq_math_gf16.h"
#include "gf16.h"
#include "fips202.h"
#include <stdlib.h>
#include <string.h>

#ifdef __AVX2__
#include <immintrin.h>

static __m256i GF16_AVX_TBL[16];
static int g_avx_ready = 0;

static void init_avx2_tables(void) {
    if (g_avx_ready) return;
    for (int a = 0; a < 16; a++) {
        uint8_t t[16] __attribute__((aligned(16)));
        for (int i = 0; i < 16; i++) t[i] = GF16_MUL[a][i];
        GF16_AVX_TBL[a] = _mm256_broadcastsi128_si256(_mm_load_si128((__m128i*)t));
    }
    g_avx_ready = 1;
}

static void row_mul_xor(uint8_t *dst, uint8_t c, const uint8_t *src, int len) {
    if (!c) return;
    __m256i tl = GF16_AVX_TBL[c & 0xF];
    __m256i th = GF16_AVX_TBL[c >> 4];
    __m256i m = _mm256_set1_epi8(0x0F);
    int i = 0;
    for (; i + 32 <= len; i += 32) {
        __m256i x = _mm256_loadu_si256((const __m256i*)(src + i));
        __m256i d = _mm256_loadu_si256((const __m256i*)(dst + i));
        __m256i xl = _mm256_and_si256(x, m);
        __m256i xh = _mm256_and_si256(_mm256_srli_epi16(x, 4), m);
        __m256i rl = _mm256_xor_si256(_mm256_shuffle_epi8(tl, xl), _mm256_shuffle_epi8(th, xh));
        __m256i rh = _mm256_xor_si256(_mm256_shuffle_epi8(tl, xh), _mm256_shuffle_epi8(th, xl));
        _mm256_storeu_si256((__m256i*)(dst + i),
            _mm256_xor_si256(d, _mm256_or_si256(rl, _mm256_slli_epi16(rh, 4))));
    }
    for (; i < len; i++) dst[i] ^= (GF16_MUL[c & 0xF][src[i] & 0xF] ^ GF16_MUL[c >> 4][src[i] >> 4])
        | ((GF16_MUL[c & 0xF][src[i] >> 4] ^ GF16_MUL[c >> 4][src[i] & 0xF]) << 4);
}

static void row_mul_set(uint8_t *dst, uint8_t c, const uint8_t *src, int len) {
    __m256i tl = GF16_AVX_TBL[c & 0xF];
    __m256i th = GF16_AVX_TBL[c >> 4];
    __m256i m = _mm256_set1_epi8(0x0F);
    int i = 0;
    for (; i + 32 <= len; i += 32) {
        __m256i x = _mm256_loadu_si256((const __m256i*)(src + i));
        __m256i xl = _mm256_and_si256(x, m);
        __m256i xh = _mm256_and_si256(_mm256_srli_epi16(x, 4), m);
        __m256i rl = _mm256_xor_si256(_mm256_shuffle_epi8(tl, xl), _mm256_shuffle_epi8(th, xh));
        __m256i rh = _mm256_xor_si256(_mm256_shuffle_epi8(tl, xh), _mm256_shuffle_epi8(th, xl));
        _mm256_storeu_si256((__m256i*)(dst + i),
            _mm256_or_si256(rl, _mm256_slli_epi16(rh, 4)));
    }
    for (; i < len; i++) dst[i] = (GF16_MUL[c & 0xF][src[i] & 0xF] ^ GF16_MUL[c >> 4][src[i] >> 4])
        | ((GF16_MUL[c & 0xF][src[i] >> 4] ^ GF16_MUL[c >> 4][src[i] & 0xF]) << 4);
}

#define PADDED32(n) (((n) + 31) & ~31)

#else

static void init_avx2_tables(void) {}
static void row_mul_xor(uint8_t *dst, uint8_t c, const uint8_t *src, int len) {
    if (!c) return;
    uint8_t a = c & 0xF, b = c >> 4;
    for (int i = 0; i < len; i++) {
        uint8_t p = src[i] & 0xF, q = src[i] >> 4;
        dst[i] ^= (GF16_MUL[a][p] ^ GF16_MUL[b][q]) | ((GF16_MUL[a][q] ^ GF16_MUL[b][p]) << 4);
    }
}
static void row_mul_set(uint8_t *dst, uint8_t c, const uint8_t *src, int len) {
    uint8_t a = c & 0xF, b = c >> 4;
    for (int i = 0; i < len; i++) {
        uint8_t p = src[i] & 0xF, q = src[i] >> 4;
        dst[i] = (GF16_MUL[a][p] ^ GF16_MUL[b][q]) | ((GF16_MUL[a][q] ^ GF16_MUL[b][p]) << 4);
    }
}

#define PADDED32(n) (n)

#endif

uint8_t mul_R(uint8_t x, uint8_t y) {
    uint8_t a = x & 0xF, b = x >> 4;
    uint8_t c = y & 0xF, d = y >> 4;
    uint8_t res_const = gf16_mul(a, c) ^ gf16_mul(b, d);
    uint8_t res_x     = gf16_mul(a, d) ^ gf16_mul(b, c);
    return res_const | (res_x << 4);
}

void expand_mat_R(uint8_t *M, int rows, int cols, const uint8_t *seed) {
    shake256(M, rows * cols, seed, ILNI_SEED_BYTES);
}

void expand_affine_R(uint8_t *mat, uint8_t *vec, int dim, const uint8_t *seed) {
    int total = dim * dim + dim;
    uint8_t *buf = malloc(total);
    shake256(buf, total, seed, ILNI_SEED_BYTES);
    memcpy(mat, buf, dim * dim);
    memcpy(vec, buf + dim * dim, dim);
    free(buf);
}

void mat_vec_mul_R_ext(uint8_t *out, const uint8_t *M, const uint8_t *v, int rows, int cols) {
    for (int r = 0; r < rows; r++) {
        uint8_t acc = 0;
        for (int c = 0; c < cols; c++) {
            acc ^= mul_R(M[r * cols + c], v[c]);
        }
        out[r] = acc;
    }
}

void eval_P_MQ(uint8_t *out, const uint8_t *P_MQ, const uint8_t *x, int num_eqs, int num_vars) {
    int terms_per_eq = num_vars * (num_vars + 1) / 2 + num_vars + 1;

    for (int k = 0; k < num_eqs; k++) {
        const uint8_t *p = P_MQ + k * terms_per_eq;
        int ptr = 0;
        uint8_t acc = 0;

        for (int i = 0; i < num_vars; i++) {
            for (int j = i; j < num_vars; j++) {
                uint8_t coeff = p[ptr++];
                if (coeff)
                    acc ^= mul_R(coeff, mul_R(x[i], x[j]));
            }
        }
        for (int i = 0; i < num_vars; i++) {
            uint8_t coeff = p[ptr++];
            if (coeff)
                acc ^= mul_R(coeff, x[i]);
        }
        acc ^= p[ptr];
        out[k] = acc;
    }
}

/* ================================================================
 * GF(16) Linear Algebra
 * ================================================================ */

int gf16_solve(uint8_t *x, const uint8_t *M_orig, const uint8_t *y, int n) {
    uint8_t *M = malloc(n * n);
    uint8_t *b = malloc(n);
    memcpy(M, M_orig, n * n);
    memcpy(b, y, n);
    memset(x, 0, n);

    for (int col = 0; col < n; col++) {
        int sel = -1;
        for (int r = col; r < n; r++) {
            if (M[r * n + col] != 0) { sel = r; break; }
        }
        if (sel == -1) { free(M); free(b); return 0; }

        if (sel != col) {
            for (int k = 0; k < n; k++) {
                uint8_t tmp = M[col * n + k]; M[col * n + k] = M[sel * n + k]; M[sel * n + k] = tmp;
            }
            uint8_t tmp = b[col]; b[col] = b[sel]; b[sel] = tmp;
        }

        uint8_t inv = GF16_INV[M[col * n + col]];
        for (int k = col; k < n; k++)
            M[col * n + k] = gf16_mul(M[col * n + k], inv);
        b[col] = gf16_mul(b[col], inv);

        for (int r = 0; r < n; r++) {
            if (r == col) continue;
            uint8_t factor = M[r * n + col];
            if (factor) {
                for (int k = col; k < n; k++)
                    M[r * n + k] ^= gf16_mul(M[col * n + k], factor);
                b[r] ^= gf16_mul(b[col], factor);
            }
        }
    }

    memcpy(x, b, n);
    free(M); free(b);
    return 1;
}

int gf16_mat_inv(uint8_t *out, const uint8_t *in, int n) {
    int w = 2 * n;
    uint8_t *aug = calloc(n * w, 1);

    for (int i = 0; i < n; i++) {
        memcpy(aug + i * w, in + i * n, n);
        aug[i * w + n + i] = 1;
    }

    for (int col = 0; col < n; col++) {
        int sel = -1;
        for (int r = col; r < n; r++) {
            if (aug[r * w + col] != 0) { sel = r; break; }
        }
        if (sel == -1) { free(aug); return 0; }

        if (sel != col) {
            for (int k = 0; k < w; k++) {
                uint8_t tmp = aug[col * w + k]; aug[col * w + k] = aug[sel * w + k]; aug[sel * w + k] = tmp;
            }
        }

        uint8_t inv = GF16_INV[aug[col * w + col]];
        for (int k = 0; k < w; k++)
            aug[col * w + k] = gf16_mul(aug[col * w + k], inv);

        for (int r = 0; r < n; r++) {
            if (r == col) continue;
            uint8_t factor = aug[r * w + col];
            if (factor) {
                for (int k = 0; k < w; k++)
                    aug[r * w + k] ^= gf16_mul(aug[col * w + k], factor);
            }
        }
    }

    for (int i = 0; i < n; i++)
        memcpy(out + i * n, aug + i * w + n, n);

    free(aug);
    return 1;
}

/* ================================================================
 * Ring R Arithmetic Helpers
 * ================================================================ */

static uint8_t inv_R(uint8_t x) {
    uint8_t a = x & 0xF, b = x >> 4;
    uint8_t norm = GF16_MUL[a][a] ^ GF16_MUL[b][b];
    if (!norm) return 0;
    uint8_t inv_norm = GF16_INV[norm];
    return GF16_MUL[a][inv_norm] | (GF16_MUL[b][inv_norm] << 4);
}

/*
 * Gauss-Jordan elimination directly over Ring R, avoiding the 2x Weil expansion.
 * O(dim^3) Ring R operations vs O((2*dim)^3) GF16 operations — roughly 2x faster.
 */
int invert_mat_R(uint8_t *out_R, const uint8_t *in_R, int dim) {
    init_avx2_tables();
    int w = 2 * dim;
    uint8_t *aug = calloc(dim * w, 1);

    for (int i = 0; i < dim; i++) {
        memcpy(aug + i * w, in_R + i * dim, dim);
        aug[i * w + dim + i] = 0x01;
    }

    for (int col = 0; col < dim; col++) {
        int sel = -1;
        for (int r = col; r < dim; r++) {
            uint8_t el = aug[r * w + col];
            if (el) {
                uint8_t a = el & 0xF, b = el >> 4;
                if ((GF16_MUL[a][a] ^ GF16_MUL[b][b]) != 0) { sel = r; break; }
            }
        }
        if (sel == -1) { free(aug); return 0; }

        if (sel != col) {
            for (int k = 0; k < w; k++) {
                uint8_t tmp = aug[col * w + k]; aug[col * w + k] = aug[sel * w + k]; aug[sel * w + k] = tmp;
            }
        }

        uint8_t inv = inv_R(aug[col * w + col]);
        row_mul_set(aug + col * w, inv, aug + col * w, w);

        for (int r = 0; r < dim; r++) {
            if (r == col) continue;
            uint8_t factor = aug[r * w + col];
            if (!factor) continue;
            row_mul_xor(aug + r * w, factor, aug + col * w, w);
        }
    }

    for (int i = 0; i < dim; i++)
        memcpy(out_R + i * dim, aug + i * w + dim, dim);

    free(aug);
    return 1;
}

/*
 * Lightweight invertibility check: forward elimination only on the bare n×n matrix.
 * ~6x cheaper than full Gauss-Jordan inversion (no augmented part, no back-substitution).
 */
int is_invertible_R(const uint8_t *mat, int dim) {
    uint8_t *M = malloc(dim * dim);
    memcpy(M, mat, dim * dim);

    for (int col = 0; col < dim; col++) {
        int sel = -1;
        for (int r = col; r < dim; r++) {
            uint8_t el = M[r * dim + col];
            if (el) {
                uint8_t a = el & 0xF, b = el >> 4;
                if ((GF16_MUL[a][a] ^ GF16_MUL[b][b]) != 0) { sel = r; break; }
            }
        }
        if (sel == -1) { free(M); return 0; }

        if (sel != col) {
            for (int k = col; k < dim; k++) {
                uint8_t tmp = M[col * dim + k]; M[col * dim + k] = M[sel * dim + k]; M[sel * dim + k] = tmp;
            }
        }

        uint8_t piv_inv = inv_R(M[col * dim + col]);
        for (int r = col + 1; r < dim; r++) {
            uint8_t factor = M[r * dim + col];
            if (!factor) continue;
            uint8_t f = mul_R(factor, piv_inv);
            for (int k = col + 1; k < dim; k++)
                M[r * dim + k] ^= mul_R(f, M[col * dim + k]);
            M[r * dim + col] = 0;
        }
    }

    free(M);
    return 1;
}

int solve_linear_R(uint8_t *x, const uint8_t *A, const uint8_t *b, int dim) {
    init_avx2_tables();
    uint8_t *M = malloc(dim * dim);
    uint8_t *rhs = malloc(dim);
    memcpy(M, A, dim * dim);
    memcpy(rhs, b, dim);
    memset(x, 0, dim);

    for (int col = 0; col < dim; col++) {
        int sel = -1;
        for (int r = col; r < dim; r++) {
            uint8_t el = M[r * dim + col];
            if (el) {
                uint8_t a = el & 0xF, bb = el >> 4;
                if ((GF16_MUL[a][a] ^ GF16_MUL[bb][bb]) != 0) { sel = r; break; }
            }
        }
        if (sel == -1) { free(M); free(rhs); return 0; }

        if (sel != col) {
            for (int k = 0; k < dim; k++) {
                uint8_t tmp = M[col * dim + k]; M[col * dim + k] = M[sel * dim + k]; M[sel * dim + k] = tmp;
            }
            uint8_t tmp = rhs[col]; rhs[col] = rhs[sel]; rhs[sel] = tmp;
        }

        uint8_t inv = inv_R(M[col * dim + col]);
        row_mul_set(M + col * dim + col, inv, M + col * dim + col, dim - col);
        rhs[col] = mul_R(inv, rhs[col]);

        for (int r = 0; r < dim; r++) {
            if (r == col) continue;
            uint8_t factor = M[r * dim + col];
            if (!factor) continue;
            row_mul_xor(M + r * dim + col, factor, M + col * dim + col, dim - col);
            rhs[r] ^= mul_R(factor, rhs[col]);
        }
    }

    memcpy(x, rhs, dim);
    free(M); free(rhs);
    return 1;
}

/* ================================================================
 * UOV Central Map Helpers
 * ================================================================ */

void expand_fc(uint8_t *fc_buf, const uint8_t *seed_Fc) {
    shake256(fc_buf, ILNI_FC_TOTAL_BYTES, seed_Fc, ILNI_SEED_BYTES);
}

void build_uov_linear_system(uint8_t *L, uint8_t *rhs,
                             const uint8_t *yc, const uint8_t *vin,
                             const uint8_t *fc_buf) {
    int n = ILNI_N, v = ILNI_V, o = ILNI_M;
    int fc_ptr = 0;

    for (int k = 0; k < o; k++) {
        uint8_t known = 0;
        memset(L + k * o, 0, o);

        for (int i = 0; i < v; i++) {
            for (int j = i; j < v; j++) {
                uint8_t c = fc_buf[fc_ptr++];
                if (c) known ^= mul_R(c, mul_R(vin[i], vin[j]));
            }
            for (int j = v; j < n; j++) {
                uint8_t c = fc_buf[fc_ptr++];
                if (c) L[k * o + (j - v)] ^= mul_R(c, vin[i]);
            }
        }

        for (int i = 0; i < n; i++) {
            uint8_t c = fc_buf[fc_ptr++];
            if (c) {
                if (i < v)  known ^= mul_R(c, vin[i]);
                else        L[k * o + (i - v)] ^= c;
            }
        }

        known ^= fc_buf[fc_ptr++];
        rhs[k] = yc[k] ^ known;
    }
}

/* ================================================================
 * P_MQ Generation (Compose S ∘ (Fc ∥ Gmask) ∘ T)
 * ================================================================ */

/*
 * Compose Q(Ty+t): rewrite quadratic polynomial Q(x) under affine substitution x = Ty + t.
 *
 * O(n^3) matrix-multiplication decomposition:
 *   Step 1: C = A_upper * T
 *   Step 2: B = T^T * C
 *   Extract: out[r][r] = B[r][r], out[r][s] = B[r][s] ^ B[s][r] for r<s
 */
/*
 * Compose Q(Ty+t) with padded row stride for AVX2 alignment.
 * T_mat rows have 'stride' bytes (≥ n, multiple of 32 for AVX2).
 */
static void compose_poly_affine(uint8_t *out_poly, const uint8_t *in_poly,
                                const uint8_t *T_mat, const uint8_t *T_vec,
                                int n, int stride) {
    int quad_size = n * (n + 1) / 2;
    int terms = quad_size + n + 1;
    memset(out_poly, 0, terms);

    uint8_t *C = calloc(n * stride, 1);
    uint8_t *V = calloc(n, 1);
    uint8_t const_val = 0;

    int ptr = 0;
    for (int i = 0; i < n; i++) {
        for (int j = i; j < n; j++) {
            uint8_t a = in_poly[ptr++];
            if (!a) continue;
            row_mul_xor(C + i * stride, a, T_mat + j * stride, stride);
            if (i != j) {
                V[i] ^= mul_R(a, T_vec[j]);
                V[j] ^= mul_R(a, T_vec[i]);
            }
            const_val ^= mul_R(a, mul_R(T_vec[i], T_vec[j]));
        }
    }

    for (int i = 0; i < n; i++) {
        uint8_t l = in_poly[ptr++];
        V[i] ^= l;
        if (l) const_val ^= mul_R(l, T_vec[i]);
    }
    const_val ^= in_poly[ptr];

    uint8_t *B = calloc(n * stride, 1);
    for (int i = 0; i < n; i++) {
        for (int r = 0; r < n; r++) {
            uint8_t t_ir = T_mat[i * stride + r];
            if (!t_ir) continue;
            row_mul_xor(B + r * stride, t_ir, C + i * stride, stride);
        }
    }

    int out_ptr = 0;
    for (int r = 0; r < n; r++) {
        out_poly[out_ptr++] = B[r * stride + r];
        for (int s = r + 1; s < n; s++)
            out_poly[out_ptr++] = B[r * stride + s] ^ B[s * stride + r];
    }

    for (int r = 0; r < n; r++) {
        uint8_t val = 0;
        for (int i = 0; i < n; i++)
            val ^= mul_R(T_mat[i * stride + r], V[i]);
        out_poly[quad_size + r] = val;
    }

    out_poly[terms - 1] = const_val;

    free(C); free(V); free(B);
}

void generate_pk_polynomials(uint8_t *P_MQ,
                             const uint8_t *seed_Fc, const uint8_t *seed_Q,
                             const uint8_t *seed_S, const uint8_t *seed_T) {
    int n = ILNI_N, v = ILNI_V, o = ILNI_M, k_noise = ILNI_K;
    int total_eqs = o + k_noise;
    int terms = ILNI_TERMS_PER_EQ;

    uint8_t *C_sys = calloc(total_eqs, terms);

    int fc_bytes = o * (1 + n + v * (v + 1) / 2 + v * o);
    uint8_t *fc_raw = malloc(fc_bytes);
    shake256(fc_raw, fc_bytes, seed_Fc, ILNI_SEED_BYTES);

    int ptr = 0;
    for (int k = 0; k < o; k++) {
        uint8_t *poly_out = C_sys + k * terms;
        int t_ptr = 0;
        for (int i = 0; i < n; i++) {
            for (int j = i; j < n; j++) {
                if (i < v && j < v)          poly_out[t_ptr] = fc_raw[ptr++];
                else if (i < v && j >= v)    poly_out[t_ptr] = fc_raw[ptr++];
                else                         poly_out[t_ptr] = 0;
                t_ptr++;
            }
        }
        for (int i = 0; i < n; i++) poly_out[t_ptr++] = fc_raw[ptr++];
        poly_out[t_ptr++] = fc_raw[ptr++];
    }
    free(fc_raw);

    int g_bytes = k_noise * (n * (n + 1) / 2);
    uint8_t *g_buf = malloc(g_bytes);
    shake256(g_buf, g_bytes, seed_Q, ILNI_SEED_BYTES);

    ptr = 0;
    for (int k = 0; k < k_noise; k++) {
        uint8_t *poly_out = C_sys + (o + k) * terms;
        int t_ptr = 0;
        for (int i = 0; i < n; i++)
            for (int j = i; j < n; j++)
                poly_out[t_ptr++] = g_buf[ptr++];
    }
    free(g_buf);

    init_avx2_tables();

    uint8_t *T_raw = malloc(n * n);
    uint8_t *T_vec = malloc(n);
    expand_affine_R(T_raw, T_vec, n, seed_T);

    int stride = PADDED32(n);
    uint8_t *T_mat = calloc(n * stride, 1);
    for (int i = 0; i < n; i++)
        memcpy(T_mat + i * stride, T_raw + i * n, n);
    free(T_raw);

    uint8_t *S_mat = malloc(total_eqs * total_eqs);
    uint8_t *S_vec = malloc(total_eqs);
    expand_affine_R(S_mat, S_vec, total_eqs, seed_S);

    uint8_t *C_prime = calloc(total_eqs, terms);
    for (int i = 0; i < total_eqs; i++)
        compose_poly_affine(C_prime + i * terms, C_sys + i * terms, T_mat, T_vec, n, stride);

    memset(P_MQ, 0, total_eqs * terms);
    for (int i = 0; i < total_eqs; i++) {
        P_MQ[i * terms + terms - 1] ^= S_vec[i];
        for (int j = 0; j < total_eqs; j++) {
            uint8_t S_ij = S_mat[i * total_eqs + j];
            if (S_ij)
                row_mul_xor(P_MQ + i * terms, S_ij, C_prime + j * terms, terms);
        }
    }

    free(C_sys); free(C_prime);
    free(T_mat); free(T_vec);
    free(S_mat); free(S_vec);
}
