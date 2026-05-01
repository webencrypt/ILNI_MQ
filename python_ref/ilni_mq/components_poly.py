# ilni_mq/components_poly.py
import numpy as np
from .algebra import Polynomial, RingRElement
from .sampler import sample_trinary_poly


class NoiseLayer:
    """ 处理 Ring R 和 Polynomial S 之间的映射和噪声掩盖 """

    def __init__(self, d, q, mod_coeffs):
        self.d = d
        self.q = q
        self.mod_coeffs = mod_coeffs
        self.g1 = Polynomial([1], mod_coeffs, q)
        # 如果 d>0, g2=x, 否则 0
        self.g2 = Polynomial([0, 1] if d > 0 else [0], mod_coeffs, q)

    def iota(self, r_element):
        """ Map R element (a+bx) -> Polynomial a + bx """
        # r_element.const and coeff_x are 0-15 integers
        return (self.g1 * r_element.const) + (self.g2 * r_element.coeff_x)

    def iota_inv(self, poly):
        """ 
        Map Polynomial -> R element.
        [GF(16) Upgrade] Now Mod 16 instead of Mod 2.
        Take first 2 coeffs.
        """
        # Change modulus from 2 to 16
        p = Polynomial(poly.coeffs, self.mod_coeffs, 16) 
        c = np.pad(p.coeffs, (0, max(0, 2 - len(p.coeffs))))
        return RingRElement(c[0], c[1])

    def poly_norm(self, p):
        # Center lift and norm
        coeffs = p.coeffs.copy()
        # Center mod q: [0, q) -> [-q/2, q/2]
        coeffs = np.where(coeffs > self.q // 2, coeffs - self.q, coeffs)
        return np.linalg.norm(coeffs)
