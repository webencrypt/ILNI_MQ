# ILNI-MQ: Compact Post-Quantum Signatures via a Non-Homomorphic Truncation Bridge

Reference implementation of the **ILNI-MQ** signature scheme, targeting NIST Level 1 (128-bit quantum security).

---

## Overview

ILNI-MQ is a deterministic post-quantum signature scheme that resolves the
structural `v ≥ 2m` constraint of UOV-family schemes by combining two
orthogonal mechanisms on top of a textbook UOV core:

1. **Dense quadratic mask `Gmask`** — eliminates the Oil subspace exploited
   by Kipnis–Shamir, MinRank, and Beullens-2021 attacks; allows safe
   operation at the highly aggressive ratio `v < m`.
2. **Non-Homomorphic Truncation Bridge** — built from a public uniformly
   sampled polynomial `h ∈ ℤ_q[z]/(z^d+1)` and an O(1) lossy bitwise
   truncation map; enables signing without Gaussian sampling and prevents
   unified Gröbner attacks across the `F_16` MQ layer and the `Z_q`
   mixing layer.

> **Design contribution.** The highly aggressive `v = 16 < m = 36`
> (`v/m = 0.444`) parameter set is the central novelty of the scheme.
> Standard UOV would not even be defined as KS-attackable in this regime
> (KS requires `v ≥ 2m`), and the natural underdetermined-UOV attack
> (Beullens 2021 reconciliation) gives `≥ q^(2m-v) = 16^56 = 2^224`
> operations against the UOV core alone. The `Gmask` injection
> additionally destroys the Oil subspace that all subspace-recovery
> attacks target, so the dominant attack on the full ILNI-MQ public
> system is the Direct Algebraic Attack at `≥ 2^180` operations (TII PXL
> on the Weil-restricted post-elimination system `(n* = 104, m* = 72,
> q = 16)`). **No lattice-hardness assumption is invoked.**

> **Public-key compression as a direct consequence.** Because the
> contribution lifts the textbook UOV `v ≥ 2m` ratio constraint, the
> public key automatically shrinks. Compared to UOV-Ipks (the standard,
> unstructured UOV at NIST L1), ILNI-MQ shrinks both the public key
> (`4.4×`: 278 KB → 62 KB) **and** the signature (`2.1×`: 128 B → 60 B)
> simultaneously, by lifting the single ratio constraint that produces
> both costs. We deliberately do not benchmark against structurally
> compressed UOV variants (MAYO, QR-UOV); composing those with `Gmask`
> would require fresh cryptanalysis and is left to follow-up work.

The EUF-CMA security proof (in the ROM) is built around a new,
scheme-tailored **Public-Key Indistinguishability (PK-Ind)** assumption
that captures the cryptographic core of the design. To ground PK-Ind
in pre-existing cryptanalysis, we **rigorously reduce** it in `Lemma 1`
to:
- **IP** (Isomorphism of Polynomials, Patarin 1996; 25 years of cryptanalysis)
- **UD-UOV-OV-Ind** — *honestly labelled* as a non-standard variant,
  whose hardness is grounded in concrete cryptanalysis at our specific
  parameters: Beullens 2021 reconciliation gives `≥ q^(2m-v) · poly =
  16^56 · poly = 2^224 · poly` operations on
  `(v, m, q) = (16, 36, 16)`. The classical KS attack does not apply
  (it requires `v ≥ 2m`). We do *not* claim UD-UOV-OV-Ind as a standard
  asymptotic primitive; it is a precise label for a family of concrete
  cryptanalytic problems studied since Kipnis 1999.
- **SHAKE256-PRF** assumption

so that any future cryptanalytic advance on these primitives
automatically transports into a tight upper bound on PK-Ind. The MQ
assumption is invoked separately for the EUF-CMA reduction. The
previously-postulated `φ_h-PRP` assumption is downgraded to a
statistical heuristic on the marginal output uniformity of `φ_h`, which
is empirically validated by a Pearson Chi-Square test (`χ² = 20.04`,
`p > 0.05`, `1.2 × 10^6` samples).

**Key Properties (NIST Level 1, measured on Intel Core i7 / WSL2):**
- Deterministic signature size: **60 Bytes** (smallest at L1)
- Public key: 63,330 Bytes (~61.8 KB) | Secret key: 80 Bytes
- KeyGen: ~0.81 ms | Sign: ~103 µs | Verify: ~102 µs (AVX2)

---

## Parameters

| Parameter | Value | Description |
| :--- | :--- | :--- |
| Base field | GF(16) | $\mathbb{F}_2[x]/(x^4+x+1)$ |
| Ring R | $\mathbb{F}_{16}[y]/(y^2+1) = \mathbb{F}_{16}[\varepsilon]/(\varepsilon^2)$ | dual numbers over $\mathbb{F}_{16}$; local ring with maximal ideal $(\varepsilon)$ where $\varepsilon = y+1$; 1 byte per element |
| Ring S | $\mathbb{Z}_{2048}[z]/(z^{256}+1)$ | Public algebraic carrier, $d=256, q=2048$ (no RLWE assumption) |
| n (total MQ vars in R) | **52** | $n = v + m$ |
| m (oil) | **36** | UOV equations |
| v (vinegar) | **16** | $v \ll m$ ($v/m = 0.444$) — enabled by `Gmask` (paper §4) |
| k (mask) | 8 | Mask equations |
| sig | **60 B** | $n + k$ |

---

## Build and Test

### Requirements
- C compiler with C99 support (GCC or Clang recommended)
- CMake >= 3.10
- (Optional) AVX2-capable CPU for best performance

### Build
```bash
mkdir -p build && cd build
cmake ..
make
```

### Run Tests
```bash
# Performance benchmark
./build/bench

# Known Answer Tests
./build/test_kat

# Signature distribution (Chi-square test)
./build/test_dist
```

---

## Repository Structure

```
ILNI_MQ_C/
├── src/                    # C implementation
│   ├── ilni.c              # Core KeyGen / Sign / Verify
│   ├── sign.c              # NIST-style API wrapper
│   ├── gf16.c              # GF(16) and Ring R arithmetic
│   ├── mq_math_gf16.c     # MQ polynomial operations
│   ├── poly.c              # RLWE polynomial arithmetic
│   ├── fips202.c           # SHAKE256 (FIPS 202)
│   └── rng.c               # Deterministic RNG
├── include/                # Headers
│   ├── params.h            # System parameters
│   ├── api.h               # Public API
│   └── ...
├── tests/                  # Test programs
│   ├── bench.c             # Benchmarking
│   ├── test_kat.c          # Known Answer Tests
│   └── test_dist.c         # Statistical validation
├── python_ref/             # Python reference implementation
│   ├── ilni_mq/            # Core library
│   ├── test_gf16_full.py   # Full-cycle correctness test
│   └── generate_kat.py     # KAT vector generation
├── scripts/                # Security analysis scripts
│   ├── exp_oil_check.py            # Oil subspace elimination check
│   ├── exp_rank_check.py           # Rank attack resistance check
│   ├── exp_f4_regularity.sage      # F4 degree-of-regularity (SageMath)
│   ├── exp_f4_regularity.py        # F4 sympy fallback (smallest only)
│   ├── exp_f4_regularity_msolve.sh # msolve cross-validation
│   ├── calc_mq_complexity.py       # MQ attack complexity estimation
│   └── plot_diagrams.py            # Paper figure generation
└── CMakeLists.txt
```

---

## Python Reference Implementation

The `python_ref/` directory provides a readable Python implementation for verification purposes.

```bash
pip install numpy galois
python3 python_ref/test_gf16_full.py
```

---

## Security Analysis Scripts

```bash
# Oil subspace elimination verification
python3 scripts/exp_oil_check.py

# Rank attack resistance
python3 scripts/exp_rank_check.py

# F4/F5 degree-of-regularity validation (three independent solvers)
sage scripts/exp_f4_regularity.sage          # SageMath libsingular F4 / slimgb (PRIMARY)
bash scripts/exp_f4_regularity_msolve.sh     # msolve F4 (optional, set $MSOLVE_BIN)
python3 scripts/exp_f4_regularity.py         # pure-Python sympy fallback (smallest only)
```

The three F4/F5 scripts independently validate the *semi-regularity heuristic*
on toy ILNI-MQ public systems on which the TII MQ Estimator's `≥ 2^180` DAA
bound ultimately relies. The SageMath script is the recommended entry point and
runs in well under five minutes on a stock laptop; cross-solver agreement
between SageMath and msolve closes the loophole that any single GB engine
might silently apply a non-comparable strategy.

Reproduced empirical degrees of regularity (SageMath 10.3, GF(16)):

| toy `(n, m, k)` | eqs | vars | `d_reg` predict (BFS) | `d_reg` empirical (Sage F4) |
| --- | ---: | ---: | ---: | ---: |
| (4, 2, 1)       | 3   | 4    | 4   | 4 |
| (5, 3, 1)       | 4   | 5    | 5   | 4 |
| (6, 3, 1)       | 4   | 6    | 5   | 5 |
| (8, 4, 1)       | 5   | 8    | 6   | 6 |
| (10, 5, 2)      | 7   | 10   | 8   | 8 |

Across all toy sizes, the empirical `d_reg` tracks the Bardet–Faugère–Salvy
prediction within `±1`, providing direct evidence that the public mixing
layer of ILNI-MQ does *not* violate the semi-regular heuristic.

> **No lattice security script.** ILNI-MQ does **not** invoke any
> lattice-hardness assumption (RLWE / NTRU / SIS); the cyclotomic ring
> `S = Z_q[z]/(z^d+1)` is used purely as a deterministic public algebraic
> carrier for the truncation bridge, and the polynomial `h ∈ S` is sampled
> uniformly from a public seed and fully published as part of `pk`.
> Consequently the repository ships **no** `lattice_estimate.sage`-style
> script: the binding security bound is the Direct Algebraic Attack
> (`≥ 2^180` operations) on the full ILNI-MQ public system; see
> Appendix A of the paper for the formal argument.

---

## Direct Comparison vs Textbook UOV (the right baseline for our contribution)

This is the comparison that isolates the contribution of this paper:
ILNI-MQ improves on the textbook UOV at the same NIST L1 security
target by lifting the `v ≥ 2m` ratio constraint, simultaneously
shrinking both the public key and the signature.

| Scheme | (v, m) | pk (B) | Sig (B) |
| :--- | :--- | ---: | ---: |
| UOV-Ipks (NIST L1) | v = 4m (160, 40) | 278,800 | 128 |
| **ILNI-MQ (Ours)** | **v ≪ m (16, 36)** | **63,330** (4.4× smaller) | **60** (2.1× smaller) |

## Broader PQC Performance Comparison (NIST Level 1)

| Scheme | Core | pk (B) | sk (B) | Sig (B) | Sign (ms) | Verify (ms) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| Dilithium2 (ML-DSA) | Lattice | 1,312 | 2,528 | 2,420 | 0.041 | 0.015 |
| SPHINCS+-128f | Hash | 32 | 64 | 17,088 | 4.570 | 0.375 |
| MAYO-1 | MQ (whipped) | 1,168 | 24 | 321 | 0.114 | 0.046 |
| UOV-Ipks | MQ (textbook) | 278,800 | 240,000 | 128 | 0.150 | 0.080 |
| **ILNI-MQ (Ours)** | **MQ (v<m + Mask + Bridge)** | **63,330** | **80** | **60** | **0.103** | **0.102** |

We deliberately keep the public key uncompressed (no whipping, no
quotient-ring structure) so that the security argument anchors directly
in 25 years of textbook-UOV cryptanalysis. Composing `Gmask` with
MAYO-style whipping or QR-UOV-style quotient-ring compression is
left to follow-up work.

---

## License

This software is provided for academic research and review purposes.
