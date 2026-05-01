# ilni_mq/sampler.py
import secrets
import math
import bisect
import numpy as np
from .algebra import Polynomial

try:
    import galois
    GALOIS_AVAILABLE = True
except ImportError:
    GALOIS_AVAILABLE = False


def secure_sample(population, k):
    pop = list(population)
    for i in range(k):
        j = secrets.randbelow(len(pop) - i) + i
        pop[i], pop[j] = pop[j], pop[i]
    return pop[:k]


class DiscreteGaussianSampler:
    def __init__(self, sigma):
        self.sigma = sigma
        self.T = math.ceil(sigma * 12)
        scale = 1 << 64
        self.cdf = [0] * (self.T + 1)
        self.cdf[0] = scale
        for i in range(1, self.T + 1):
            prob = math.exp(-i ** 2 / (2 * sigma ** 2))
            self.cdf[i] = self.cdf[i - 1] + int(prob * scale)

    def sample(self):
        val = secrets.randbelow(self.cdf[self.T])
        abs_x = bisect.bisect_left(self.cdf, val)
        if abs_x == 0: return 0
        sign = secrets.randbelow(2)
        return abs_x if sign == 0 else -abs_x


def random_R_element_func(R_cls):
    """
    [GF(16) Upgrade]
    Sample random element from R = GF(16)[x]/(x^2+1).
    Coefficients are now in [0, 15].
    """
    return R_cls(secrets.randbelow(16), secrets.randbelow(16))


def random_R_vector_func(R_cls, dim):
    return [random_R_element_func(R_cls) for _ in range(dim)]


def sample_trinary_poly(d, q, mod_coeffs, hw):
    coeffs = np.zeros(d, dtype=np.int64)
    if d > 0:
        idx = secure_sample(range(d), min(hw, d))
        for i in idx: coeffs[i] = secrets.choice([-1, 1])
    return Polynomial(coeffs, mod_coeffs, q)


def poly_inv_mod2(f, mod_coeffs):
    """
    在 GF(2) 上求多项式逆。
    Lattice 部分仍然使用 trinary poly (系数 -1, 0, 1)，
    其模 2 操作仍然是在 GF(2) 上进行的 (NTRU 基础)。
    所以这里不需要改成 GF(16)，因为 NTRU 的多项式环是独立的。
    """
    if not GALOIS_AVAILABLE:
        raise RuntimeError("Galois library is required for poly inversion.")

    GF2 = galois.GF(2)
    try:
        f_coeffs_mod2 = (f.coeffs % 2).astype(int)
        mod_coeffs_mod2 = (np.array(mod_coeffs) % 2).astype(int)

        poly = galois.Poly(f_coeffs_mod2[::-1], field=GF2)
        mod = galois.Poly(mod_coeffs_mod2[::-1], field=GF2)

        gcd, inv, _ = galois.egcd(poly, mod)

        if gcd != galois.Poly.One(field=GF2):
            raise ValueError("GCD is not 1")

        inv_coeffs = np.array(inv.coeffs[::-1], dtype=np.int64)
        return Polynomial(inv_coeffs, mod_coeffs, 2)
    except Exception as e:
        raise ValueError("Not invertible mod 2")


def poly_inv_ntru(f, q, mod_coeffs, d):
    try:
        inv = poly_inv_mod2(f, mod_coeffs)
    except ValueError:
        raise ValueError("Base inversion failed")

    curr_mod = 2
    while curr_mod < q:
        next_mod = curr_mod * 2
        inv.coeff_modulus = next_mod
        f_lifted = Polynomial(f.coeffs, mod_coeffs, next_mod)
        prod = f_lifted * inv
        two = Polynomial([2], mod_coeffs, next_mod)
        correction = two - prod
        inv = inv * correction
        curr_mod = next_mod

    inv.coeff_modulus = q
    inv._reduce()
    return inv


def generate_invertible_trinary_poly(d, q, mod_coeffs, hw):
    if hw % 2 == 0: hw += 1
    for attempt in range(500):
        p = sample_trinary_poly(d, q, mod_coeffs, hw)
        try:
            poly_inv_ntru(p, q, mod_coeffs, d)
            return p
        except ValueError:
            continue
    raise RuntimeError(f"Failed to gen invertible poly after 500 attempts (HW={hw})")
