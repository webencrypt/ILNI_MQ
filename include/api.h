#ifndef API_H
#define API_H

#include <stddef.h>
#include <stdint.h>
#include "params.h"

#define CRYPTO_SECRETKEYBYTES  (ILNI_SEED_BYTES * 5)
#define CRYPTO_PUBLICKEYBYTES  (ILNI_K + ILNI_PK_H_BYTES \
                                + ILNI_TOTAL_EQS * ILNI_K + ILNI_PMQ_BYTES)
#define CRYPTO_BYTES           ILNI_SIG_BYTES

int crypto_sign_keypair(uint8_t *pk, uint8_t *sk);

int crypto_sign(uint8_t *sm, size_t *smlen,
                const uint8_t *m, size_t mlen,
                const uint8_t *sk);

int crypto_sign_open(uint8_t *m, size_t *mlen,
                     const uint8_t *sm, size_t smlen,
                     const uint8_t *pk);

#endif
