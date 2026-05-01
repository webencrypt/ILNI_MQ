# ilni_mq/components.py
import numpy as np
# 1. 从 algebra 导入 GF16_field
from .algebra import GF16_field, solve_R_linear_system
from .sampler import random_R_element_func, random_R_vector_func


class AffineTransformR:
    def __init__(self, R_cls, dim, max_attempts=100):
        self.R_cls = R_cls
        self.dim = dim
        self.matrix_R = None
        self.vector_R = None
        self.matrix_R_inv = None

        for _ in range(max_attempts):
            M = [[random_R_element_func(R_cls) for _ in range(dim)] for _ in range(dim)]

            # Check invertibility via GF expansion (now GF16)
            dim_expanded = 2 * dim
            # 使用 GF16_field
            M_gf = GF16_field.Zeros((dim_expanded, dim_expanded))
            
            for r in range(dim):
                for c in range(dim):
                    el = M[r][c]
                    # element is a + bx, coeffs in GF(16)
                    # block [[a, b], [b, a]]
                    a, b = el.const, el.coeff_x
                    
                    rf, cf = 2 * r, 2 * c
                    M_gf[rf, cf] = a
                    M_gf[rf, cf + 1] = b
                    M_gf[rf + 1, cf] = b
                    M_gf[rf + 1, cf + 1] = a

            try:
                M_gf_inv = np.linalg.inv(M_gf)
                # Success
                self.matrix_R = M
                self.vector_R = random_R_vector_func(R_cls, dim)

                # Reconstruct Inv
                self.matrix_R_inv = [[None] * dim for _ in range(dim)]
                for r in range(dim):
                    for c in range(dim):
                        rf, cf = 2 * r, 2 * c
                        # Extract GF16 elements and wrap in RingRElement
                        # Note: np.linalg.inv returns GF16 array
                        c0 = int(M_gf_inv[rf, cf])
                        c1 = int(M_gf_inv[rf, cf + 1])
                        self.matrix_R_inv[r][c] = R_cls(c0, c1)
                return
            except np.linalg.LinAlgError:
                continue
        raise RuntimeError("Affine gen failed")

    def apply(self, x):
        y = list(self.vector_R)
        for r in range(self.dim):
            for c in range(self.dim):
                y[r] = y[r] + (self.matrix_R[r][c] * x[c])
        return y

    def apply_inv(self, y):
        y_mv = [y[i] - self.vector_R[i] for i in range(self.dim)]
        x = [self.R_cls.zero() for _ in range(self.dim)]
        for r in range(self.dim):
            for c in range(self.dim):
                x[r] = x[r] + (self.matrix_R_inv[r][c] * y_mv[c])
        return x


class UOVSystemR:
    def __init__(self, R_cls, n_vars, n_eqns, simple_uov=False):
        self.R_cls = R_cls
        self.n = n_vars
        self.m = n_eqns
        self.v = n_vars - n_eqns
        self.o = n_eqns

        self.C = [random_R_element_func(R_cls) for _ in range(self.m)]
        self.B = [[random_R_element_func(R_cls) for _ in range(self.v)] for _ in range(self.m)]
        self.E = [[random_R_element_func(R_cls) for _ in range(self.o)] for _ in range(self.m)]

        # --- 关键修改：支持生成 Simple UOV (A=0)，制造低秩漏洞 ---
        if simple_uov:
            # A 矩阵全为 0
            self.A = [[[R_cls.zero() for j in range(self.v)] for i in range(self.v)] for _ in range(self.m)]
        else:
            self.A = [[[random_R_element_func(R_cls) if j >= i else R_cls.zero()
                        for j in range(self.v)] for i in range(self.v)] for _ in range(self.m)]

        self.D = [[[random_R_element_func(R_cls) for _ in range(self.o)]
                   for _ in range(self.v)] for _ in range(self.m)]

    def evaluate(self, x):
        if len(x) != self.n: raise ValueError("Input dim mismatch")
        v_vars = x[:self.v]
        o_vars = x[self.v:]
        y = []
        for k in range(self.m):
            val = self.C[k]
            for i in range(self.v): val += self.B[k][i] * v_vars[i]
            for i in range(self.o): val += self.E[k][i] * o_vars[i]
            for i in range(self.v):
                for j in range(i, self.v):
                    if not self.A[k][i][j].is_zero():
                        val += self.A[k][i][j] * v_vars[i] * v_vars[j]
            for i in range(self.v):
                for j in range(self.o):
                    if not self.D[k][i][j].is_zero():
                        val += self.D[k][i][j] * v_vars[i] * o_vars[j]
            y.append(val)
        return y

    def solve_inverse(self, target_y):
        for _ in range(50):
            v_val = random_R_vector_func(self.R_cls, self.v)
            M = [[self.R_cls.zero() for _ in range(self.o)] for _ in range(self.m)]
            rhs = [self.R_cls.zero() for _ in range(self.m)]
            for k in range(self.m):
                val = self.C[k]
                for i in range(self.v): val += self.B[k][i] * v_val[i]
                for i in range(self.v):
                    for j in range(i, self.v):
                        val += self.A[k][i][j] * v_val[i] * v_val[j]
                rhs[k] = target_y[k] - val
                for j_o in range(self.o):
                    coeff = self.E[k][j_o]
                    for i_v in range(self.v):
                        coeff += self.D[k][i_v][j_o] * v_val[i_v]
                    M[k][j_o] = coeff
            o_val = solve_R_linear_system(self.R_cls, M, rhs)
            if o_val: return v_val + o_val
        raise RuntimeError("UOV solve failed")
