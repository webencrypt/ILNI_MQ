#!/usr/bin/env sage
# -*- coding: utf-8 -*-
"""
ILNI-MQ Section 4 -- Empirical degree-of-regularity validation (SageMath)
=========================================================================

Reviewers of an MQ scheme rightly demand that the F4/F5 cost estimate
produced by an automated tool such as the TII MQ-Estimator is not an
artefact of an inapplicable heuristic. The standard heuristic is
*semi-regularity* of the public quadratic system: under it, the degree
of regularity d_reg can be read off the Hilbert series.

This script generates *toy ILNI-MQ public systems* that preserve the
Dual-Component Central Map structure (UOV core + dense Gmask + linear
mixing layer), runs SageMath's libsingular Groebner basis solver, and
reports the empirical d_reg. We then compare against the closed-form
semi-regular d_reg from Bardet-Faugere-Salvy.

Empirical d_reg ~= semi-regular prediction => the TII estimator is
applicable to the parameter set in the paper.

Usage
-----
    sage scripts/exp_f4_regularity.sage

Tested with SageMath 10.3 on Linux (WSL2). Each toy instance is solved
in seconds; the smallest grid runs in well under 5 minutes total.
"""

import time

# ----------------------------------------------------------------------
# Section A. Parameter sets to sweep
# ----------------------------------------------------------------------
# Each tuple is (n, m, k) -- toy ILNI-MQ instance shape over GF(16):
#   n quadratic variables, m UOV equations, k mask equations.
# We do NOT Weil-restrict here: the full Weil-restricted system at the
# paper's parameters has n^*=104 vars and m^*=72 eqs, well outside the
# tractable F4 regime; the toy sweep validates the heuristic on systems
# whose shape (m, n, k structure) matches ILNI-MQ in miniature.
TOY_PARAMS = [
    (4, 2, 1),
    (5, 3, 1),
    (6, 3, 1),
    (8, 4, 1),
    (10, 5, 2),
]
TRIALS_PER_PARAM = 2
PER_INSTANCE_TIME_BUDGET_S = 90.0

q_field = 16
F = GF(q_field, 'a')


# ----------------------------------------------------------------------
# Section B. Semi-regular d_reg via Hilbert series (Bardet-Faugere-Salvy)
# ----------------------------------------------------------------------
def semi_regular_dreg(n_vars, m_eqs):
    """Smallest D s.t. coeff_D of (1-z^2)^m / (1-z)^n is non-positive.

    For under-determined systems (m <= n) we cap by the Thomae-Wolf
    upper bound m+1 which is the worst case in the underdetermined regime.
    """
    Rz = PowerSeriesRing(QQ, 'z', default_prec=4 * (n_vars + m_eqs) + 8)
    z = Rz.gen()
    series = ((1 - z**2)**m_eqs) / ((1 - z)**n_vars)
    coeffs = list(series)
    for d, c in enumerate(coeffs):
        if c <= 0:
            return d
    return min(m_eqs + 1, n_vars)


# ----------------------------------------------------------------------
# Section C. Generate one toy ILNI-MQ public system
# ----------------------------------------------------------------------
def random_uov_central_map(n_vars, m_oil, ring):
    """UOV central map: oil-oil block strictly zero."""
    v = n_vars - m_oil
    polys = []
    var_list = ring.gens()
    vinegar = var_list[:v]
    oil = var_list[v:]
    for _ in range(m_oil):
        p = ring.zero()
        for i in range(v):
            for j in range(i, v):
                p += F.random_element() * vinegar[i] * vinegar[j]
        for i in range(v):
            for j in range(m_oil):
                p += F.random_element() * vinegar[i] * oil[j]
        for i in range(n_vars):
            p += F.random_element() * var_list[i]
        p += F.random_element()
        polys.append(p)
    return polys


def random_dense_quadratic(n_vars, k_eqs, ring):
    """k dense quadratic forms (the Gmask analogue, no oil-oil zero block)."""
    polys = []
    var_list = ring.gens()
    for _ in range(k_eqs):
        p = ring.zero()
        for i in range(n_vars):
            for j in range(i, n_vars):
                p += F.random_element() * var_list[i] * var_list[j]
        for i in range(n_vars):
            p += F.random_element() * var_list[i]
        p += F.random_element()
        polys.append(p)
    return polys


def build_ilni_mq_public_system(n, m, k):
    """Builds a toy ILNI-MQ public system of m+k quadratic equations in n
    variables over GF(16), wrapped by a uniformly random invertible
    mixing matrix (the analogue of the secret affine S in the paper).

    Returns (PolynomialRing, equations, n, m+k).
    """
    R = PolynomialRing(F, n, 'x')
    Fc_polys = random_uov_central_map(n, m, R)
    Gmask_polys = random_dense_quadratic(n, k, R)

    S = random_matrix(F, m + k, m + k)
    while not S.is_invertible():
        S = random_matrix(F, m + k, m + k)

    central = Fc_polys + Gmask_polys
    public = []
    for row in S.rows():
        s = R.zero()
        for i in range(m + k):
            s = s + row[i] * central[i]
        public.append(s)
    return R, public, n, m + k


# ----------------------------------------------------------------------
# Section D. Empirical d_reg via libsingular Groebner basis
# ----------------------------------------------------------------------
def empirical_dreg(R, equations, time_budget_s):
    """Run libsingular's Groebner basis solver and read the maximum
    total degree of any polynomial in the resulting Groebner basis as
    the empirical degree of regularity.

    Returns (d_reg, elapsed_s, note). On timeout/failure d_reg is None.
    """
    I = R.ideal(equations)
    t0 = time.time()
    try:
        # Use the default libsingular F4-style algorithm (slimgb).
        # No deg_bound: we want the actual GB.
        gb = I.groebner_basis()
    except Exception as exc:
        return None, time.time() - t0, f"GB error: {exc!r}"
    elapsed = time.time() - t0
    if elapsed > time_budget_s:
        return None, elapsed, f"over budget ({elapsed:.1f}s > {time_budget_s}s)"
    if len(gb) == 0:
        return None, elapsed, "empty GB"
    d_reg = max(g.total_degree() for g in gb)
    return d_reg, elapsed, f"|GB|={len(gb)}"


# ----------------------------------------------------------------------
# Section E. Main sweep
# ----------------------------------------------------------------------
def main():
    print("=" * 78)
    print("  ILNI-MQ F4/F5 degree-of-regularity validation (SageMath 10.3)")
    print("=" * 78)
    print(f"  Field: GF({q_field}); Trials per param: {TRIALS_PER_PARAM};"
          f" Per-instance time budget: {PER_INSTANCE_TIME_BUDGET_S:.0f}s")
    print(f"  Toy parameter sweep: {TOY_PARAMS}")
    print()

    header = (
        f"{'(n, m, k)':>11} | {'eqs':>4} | {'vars':>4} |"
        f" {'d_reg(predict)':>14} | {'d_reg(empirical)':>22} | note"
    )
    print(header)
    print("-" * len(header))

    for (n, m, k) in TOY_PARAMS:
        empirical = []
        last_note = ""
        for trial in range(TRIALS_PER_PARAM):
            set_random_seed(0xCAFE + trial * 37 + n * 100 + m * 10 + k)
            R, eqs, total_n, total_m = build_ilni_mq_public_system(n, m, k)
            d_reg_emp, elapsed, note = empirical_dreg(
                R, eqs, PER_INSTANCE_TIME_BUDGET_S
            )
            if d_reg_emp is not None:
                empirical.append(d_reg_emp)
            last_note = f"{note} ({elapsed:.1f}s)"

        d_reg_pred = semi_regular_dreg(total_n, total_m)
        if empirical:
            d_reg_str = f"{min(empirical)}-{max(empirical)} (avg {sum(empirical)/len(empirical):.1f})"
        else:
            d_reg_str = "FAIL"
        print(
            f"{str((n, m, k)):>11} | {total_m:>4} | {total_n:>4} |"
            f" {str(d_reg_pred):>14} | {d_reg_str:>22} | {last_note}"
        )

    print()
    print("Interpretation:")
    print("  If empirical d_reg matches the semi-regular prediction within")
    print("  +-1, the TII MQ Estimator's PXL/BooleanSolveFXL/HybridF5")
    print("  estimates of Section 4.1 of the paper are applicable to ILNI-MQ.")
    print("=" * 78)


if __name__ == "__main__":
    main()
