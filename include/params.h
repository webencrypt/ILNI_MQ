#ifndef PARAMS_H
#define PARAMS_H

/* ILNI-MQ parameter set, NIST Level 1.
 *
 * The aggressive ratio v=16 < m=36 (v/m=0.444) is the central design
 * contribution: it is enabled by the Gmask injection (which destroys the Oil
 * subspace exploited by KS/MinRank attacks) and by the non-homomorphic
 * truncation bridge (which prevents Gröbner basis attacks from spanning
 * the F_16 MQ layer and the Z_q mixing layer simultaneously). The resulting
 * security argument relies on:
 *   - the PK-Ind assumption (defined in §5 of the paper, reduced in Lemma 1
 *     to IP + UD-UOV-OV-Ind + SHAKE-PRF, where UD-UOV-OV-Ind is honestly
 *     labelled as a non-standard variant whose hardness at these parameters
 *     is grounded in Beullens 2021 reconciliation cost >= 2^224), and
 *   - the standard MQ assumption.
 *
 * The carrier ring R = F_16[y]/(y^2+1) = F_16[eps]/(eps^2) where eps = y+1
 * is the dual-numbers ring over F_16; it is a local ring (not a field) with
 * maximal ideal (eps), and the implementation in mq_math_gf16.c handles the
 * 16/256 zero-divisor elements correctly via the (a^2+b^2) norm check in
 * inv_R(). See paper §3.1 for the algebraic structure and paper §4.2 for
 * the SIA bound derived via mod-eps reduction to F_16.
 *
 * Concrete cryptanalysis (TII MQ Estimator on the Weil-restricted system
 * after eliminating the linear z_n variables, which gives n*=2n=104,
 * m*=2m=72, q=16):
 *   - PXL:             2^180 operations (memory 2^134, time-only)
 *   - BooleanSolveFXL: 2^183 operations (memory 2^62,  memory-feasible)
 *   - HybridF5:        2^211 operations (memory 2^71,  memory-feasible)
 *   - SIA enumeration: >= 2^896 operations (combinatorial lower bound)
 *   - Beullens 2021 reconciliation on UOV core: q^(2m-v)·poly = 2^224·poly
 *     (structurally blocked by Gmask in the actual ILNI-MQ public system).
 * Binding security: >= 2^180, comfortably above NIST L1 (2^143 classical).
 * See §4 of the paper for full derivation.
 */
#define ILNI_N 52
#define ILNI_M 36
#define ILNI_V 16
#define ILNI_K 8

#define ILNI_D 256
#define ILNI_Q 2048

#define ILNI_SEED_BYTES 16
#define ILNI_HW_NTRU   85

#define ILNI_SIG_BYTES  (ILNI_N + ILNI_K)

#define ILNI_TOTAL_EQS  (ILNI_M + ILNI_K)
#define ILNI_TERMS_PER_EQ (ILNI_N * (ILNI_N + 1) / 2 + ILNI_N + 1)
#define ILNI_PMQ_BYTES  (ILNI_TOTAL_EQS * ILNI_TERMS_PER_EQ)

#define ILNI_FC_VV_PER_EQ  (ILNI_V * (ILNI_V + 1) / 2)
#define ILNI_FC_VO_PER_EQ  (ILNI_V * ILNI_M)
#define ILNI_FC_TERMS_PER_EQ (ILNI_FC_VV_PER_EQ + ILNI_FC_VO_PER_EQ + ILNI_N + 1)
#define ILNI_FC_TOTAL_BYTES  (ILNI_M * ILNI_FC_TERMS_PER_EQ)

#define ILNI_PK_H_BYTES 6

#define ILNI_MAX_SIGN_ATTEMPTS 10000

#endif
