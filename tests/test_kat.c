#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include "api.h"
#include "fips202.h"

int main(void) {
    printf("======================================\n");
    printf("  ILNI-MQ-GF16 KAT Validation\n");
    printf("======================================\n");

    printf("\n[1] Hash consistency check...\n");
    {
        const uint8_t msg[] = "KAT_TEST_MSG";
        int target_dim = 6;
        uint8_t out[6];
        shake256(out, target_dim, msg, sizeof(msg) - 1);
        printf("    SHAKE256(%s) = ", msg);
        for (int i = 0; i < target_dim; i++) printf("%02x", out[i]);
        printf("\n");
    }

    printf("\n[2] Full KeyGen -> Sign -> Verify cycle...\n");
    uint8_t *pk = malloc(CRYPTO_PUBLICKEYBYTES);
    uint8_t *sk = malloc(CRYPTO_SECRETKEYBYTES);

    if (crypto_sign_keypair(pk, sk) != 0) {
        printf("    FAIL: KeyGen\n"); return 1;
    }
    printf("    OK: KeyGen\n");

    const char *messages[] = {
        "Test message 1",
        "Another test",
        "",
        "ILNI-MQ Asiacrypt submission KAT vector"
    };

    for (int t = 0; t < 4; t++) {
        const uint8_t *msg = (const uint8_t *)messages[t];
        size_t mlen = strlen(messages[t]);

        uint8_t *sm = malloc(CRYPTO_BYTES + mlen);
        size_t smlen;

        if (crypto_sign(sm, &smlen, msg, mlen, sk) != 0) {
            printf("    FAIL: Sign msg[%d]\n", t);
            free(sm);
            continue;
        }

        uint8_t *m_out = malloc(mlen + CRYPTO_BYTES);
        size_t m_out_len;
        int verify_ok = crypto_sign_open(m_out, &m_out_len, sm, smlen, pk);

        if (verify_ok == 0 && m_out_len == mlen && memcmp(m_out, msg, mlen) == 0)
            printf("    OK: msg[%d] \"%s\" (sig=%zu bytes)\n", t, messages[t], smlen - mlen);
        else
            printf("    FAIL: msg[%d] verify=%d mlen_match=%d\n", t, verify_ok, m_out_len == mlen);

        sm[1] ^= 0x01;
        if (crypto_sign_open(m_out, &m_out_len, sm, smlen, pk) == 0)
            printf("    FAIL: msg[%d] accepted tampered sig!\n", t);
        else
            printf("    OK: msg[%d] tampered sig rejected.\n", t);

        free(sm);
        free(m_out);
    }

    free(pk); free(sk);
    printf("======================================\n");
    return 0;
}
