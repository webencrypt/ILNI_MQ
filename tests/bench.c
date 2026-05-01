#include <stdio.h>
#include <time.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "params.h"
#include "api.h"

int bench_keygen(void);
int bench_sign(uint8_t *out_sig_c, uint8_t *out_sig_zn, uint8_t *out_msg_hash);
int bench_verify(const uint8_t *sig_c, const uint8_t *sig_zn, const uint8_t *msg_hash);

int main(void) {
    printf("==================================================\n");
    printf("   ILNI-MQ-GF16 API Test & Benchmark\n");
    printf("==================================================\n");
    printf("   Params: n=%d, m=%d, v=%d, k=%d\n", ILNI_N, ILNI_M, ILNI_V, ILNI_K);
    printf("   PK: %d bytes, SK: %d bytes, Sig: %d bytes\n",
           CRYPTO_PUBLICKEYBYTES, CRYPTO_SECRETKEYBYTES, CRYPTO_BYTES);

    printf("\n[1] Testing NIST API correctness...\n");
    uint8_t *pk = malloc(CRYPTO_PUBLICKEYBYTES);
    uint8_t *sk = malloc(CRYPTO_SECRETKEYBYTES);

    if (crypto_sign_keypair(pk, sk) != 0) {
        printf("    FAIL: crypto_sign_keypair failed!\n");
        return 1;
    }
    printf("    OK: KeyPair generated.\n");

    uint8_t msg[] = "Hello, ILNI-MQ Asiacrypt!";
    size_t msglen = sizeof(msg) - 1;
    uint8_t *sm = malloc(CRYPTO_BYTES + msglen);
    size_t smlen;

    if (crypto_sign(sm, &smlen, msg, msglen, sk) != 0) {
        printf("    FAIL: crypto_sign failed!\n");
        return 1;
    }
    printf("    OK: Signature generated (smlen = %zu, sig = %d bytes).\n",
           smlen, CRYPTO_BYTES);

    uint8_t *m_out = malloc(msglen + CRYPTO_BYTES);
    size_t m_out_len;
    if (crypto_sign_open(m_out, &m_out_len, sm, smlen, pk) != 0) {
        printf("    FAIL: crypto_sign_open rejected valid signature!\n");
        free(pk); free(sk); free(sm); free(m_out);
        return 1;
    }
    if (m_out_len != msglen || memcmp(m_out, msg, msglen) != 0) {
        printf("    FAIL: recovered message mismatch!\n");
        free(pk); free(sk); free(sm); free(m_out);
        return 1;
    }
    printf("    OK: Signature verified, message matches.\n");

    sm[2] ^= 0xFF;
    if (crypto_sign_open(m_out, &m_out_len, sm, smlen, pk) == 0) {
        printf("    FAIL: accepted tampered signature!\n");
        free(pk); free(sk); free(sm); free(m_out);
        return 1;
    }
    printf("    OK: Tampered signature correctly rejected.\n");

    free(pk); free(sk); free(sm); free(m_out);

    printf("\n[2] Benchmarking KeyGen (NIST API, 10 iterations)...\n");
    {
        double best = 1e9;
        for (int i = 0; i < 10; i++) {
            uint8_t *bpk = malloc(CRYPTO_PUBLICKEYBYTES);
            uint8_t *bsk = malloc(CRYPTO_SECRETKEYBYTES);
            clock_t t0 = clock();
            crypto_sign_keypair(bpk, bsk);
            double ms = (double)(clock() - t0) / CLOCKS_PER_SEC * 1000.0;
            if (ms < best) best = ms;
            free(bpk); free(bsk);
        }
        printf("    Best KeyGen Time: %.3f ms\n", best);
    }

    printf("\n[3] Initializing benchmark state...\n");
    clock_t start = clock();
    if (bench_keygen() != 0) {
        printf("    FAIL: bench_keygen\n");
        return 1;
    }
    double t_kg = (double)(clock() - start) / CLOCKS_PER_SEC * 1000.0;
    printf("    bench_keygen (incl. inversion for sign/verify): %.3f ms\n", t_kg);

    uint8_t b_sig_c[ILNI_N], b_sig_zn[ILNI_K], b_msg_hash[ILNI_TOTAL_EQS];

    int iter_sign = 100;
    printf("\n[4] Benchmarking Sign (%d iterations)...\n", iter_sign);
    int sign_ok = 0;
    start = clock();
    for (int i = 0; i < iter_sign; i++) {
        if (bench_sign(b_sig_c, b_sig_zn, b_msg_hash) == 0) sign_ok++;
    }
    double t_sign = (double)(clock() - start) / CLOCKS_PER_SEC * 1000.0 / iter_sign;
    printf("    Avg Sign Time:   %.3f ms  (%d/%d succeeded)\n", t_sign, sign_ok, iter_sign);

    int iter_ver = 1000;
    printf("\n[5] Benchmarking Verify (%d iterations, using last valid signature)...\n", iter_ver);
    if (sign_ok == 0) {
        printf("    SKIP: no valid signature for verify benchmark.\n");
    } else {
        int verify_ok = 0;
        start = clock();
        for (int i = 0; i < iter_ver; i++) {
            if (bench_verify(b_sig_c, b_sig_zn, b_msg_hash) == 0) verify_ok++;
        }
        double t_ver = (double)(clock() - start) / CLOCKS_PER_SEC * 1000.0 / iter_ver;
        printf("    Avg Verify Time: %.3f ms  (%d/%d passed)\n", t_ver, verify_ok, iter_ver);
    }

    printf("==================================================\n");
    printf("Done.\n");
    return 0;
}
