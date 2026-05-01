#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "api.h"

#define CHI_SQ_THRESHOLD 25.0

int main(void) {
    printf("==================================================\n");
    printf("   ILNI-MQ-GF16 Distribution Test\n");
    printf("==================================================\n");

    int num_sigs = 10000;
    printf("[1] Generating %d signatures via real NIST API...\n", num_sigs);

    uint8_t *pk = malloc(CRYPTO_PUBLICKEYBYTES);
    uint8_t *sk = malloc(CRYPTO_SECRETKEYBYTES);

    if (crypto_sign_keypair(pk, sk) != 0) {
        printf("Keypair generation failed!\n");
        return 1;
    }
    printf("    KeyPair generated.\n");

    uint32_t counts[16] = {0};
    uint8_t msg[32] = {0};
    size_t msglen = 32;
    size_t smlen_max = CRYPTO_BYTES + msglen;
    uint8_t *sm = malloc(smlen_max);
    size_t smlen;

    int signed_ok = 0;
    for (int i = 0; i < num_sigs; i++) {
        msg[0] = i & 0xFF;
        msg[1] = (i >> 8) & 0xFF;
        msg[2] = (i >> 16) & 0xFF;

        if (crypto_sign(sm, &smlen, msg, msglen, sk) != 0) continue;
        signed_ok++;

        for (int j = 0; j < CRYPTO_BYTES; j++) {
            uint8_t byte = sm[j];
            counts[byte & 0xF]++;
            counts[(byte >> 4) & 0xF]++;
        }

        if ((i + 1) % 1000 == 0)
            printf("    Progress: %d / %d  (ok: %d)\n", i + 1, num_sigs, signed_ok);
    }

    free(pk); free(sk); free(sm);

    if (signed_ok < 10) {
        printf("    Too few successful signatures (%d). Cannot run test.\n", signed_ok);
        return 1;
    }

    int total_nibbles = signed_ok * CRYPTO_BYTES * 2;
    double expected = (double)total_nibbles / 16.0;

    printf("\n[2] Distribution Analysis (%d signatures)\n", signed_ok);
    printf("    Total GF(16) symbols: %d\n", total_nibbles);
    printf("    Expected per symbol:  %.1f\n", expected);

    printf("\n    Symbol | Count   | Dev^2/Exp\n");
    printf("    -------|---------|----------\n");

    double chi_sq = 0.0;
    for (int i = 0; i < 16; i++) {
        double dev = counts[i] - expected;
        double d2e = (dev * dev) / expected;
        chi_sq += d2e;
        printf("      %2X   | %7u | %.4f\n", i, counts[i], d2e);
    }

    printf("\n    Chi-Square Statistic: %.4f\n", chi_sq);
    if (chi_sq < CHI_SQ_THRESHOLD)
        printf("    PASS: Distribution is uniform (p > 0.05)\n");
    else
        printf("    FAIL: Distribution is biased!\n");

    printf("==================================================\n");
    return 0;
}
