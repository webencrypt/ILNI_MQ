# ilni_mq/algebra.py
import numpy as np
from numpy.polynomial import polynomial as P_np

try:
    import galois
    GALOIS_AVAILABLE = True
    # ==========================================
    # 核心升级：切换到底层域 GF(16)
    # ==========================================
    # repr="int" 让打印更直观 (0-15)
    GF16_field = galois.GF(2**4, repr="int") 
except ImportError:
    GALOIS_AVAILABLE = False
    GF16_field = None


# ==========================================
# 1. 环 R = GF(16)[x]/(x^2+1) 及其运算
# ==========================================
# 元素结构：a + bx，其中 a, b ∈ GF(16)
# 总元素空间：16 * 16 = 256
# 字节大小：每个元素 8 bits (1 byte)

class RingRElement:
    """ 
    GF(16)[x]/(x^2+1) 元素 
    这是防御 KS 攻击的关键升级。
    """

    def __init__(self, a=0, b=0):
        # 确保存储的是 int (0-15)，但在运算时会转换为 GF16
        if isinstance(a, (int, np.integer)):
            self.const = int(a) % 16
        else: # Handle Galois element
            self.const = int(a)
            
        if isinstance(b, (int, np.integer)):
            self.coeff_x = int(b) % 16
        else:
            self.coeff_x = int(b)

    def _to_gf(self):
        """ 转换为 GF16 数组用于计算 """
        if not GALOIS_AVAILABLE: raise RuntimeError("Galois lib missing")
        return GF16_field([self.const, self.coeff_x])

    def __add__(self, other):
        # GF(16) 加法
        if not GALOIS_AVAILABLE: # Fallback (XOR only valid for GF(2^k) add)
            return RingRElement(self.const ^ other.const, self.coeff_x ^ other.coeff_x)
        
        # 使用 Galois 库进行域加法
        # 注意：GF(2^k) 加法等同于 XOR，所以其实不依赖库也可以，但为了严谨：
        return RingRElement(self.const ^ other.const, self.coeff_x ^ other.coeff_x)

    def __sub__(self, other): 
        return self.__add__(other) # Characteristic 2

    def __mul__(self, other):
        # (a+bx)(c+dx) = (ac+bd) + (ad+bc)x  (in R=F[x]/(x^2+1))
        # 这里的乘法必须是 GF(16) 乘法，不能简单用 &
        if not GALOIS_AVAILABLE: raise RuntimeError("Need galois for GF(16) mul")

        v1 = self._to_gf()
        v2 = other._to_gf()
        a, b = v1[0], v1[1]
        c, d = v2[0], v2[1]

        # 运算在 GF(16) 上进行
        res_const = a * c + b * d
        res_coeff_x = a * d + b * c

        return RingRElement(res_const, res_coeff_x)

    def is_zero(self): return self.const == 0 and self.coeff_x == 0

    @staticmethod
    def zero(): return RingRElement(0, 0)

    @staticmethod
    def one(): return RingRElement(1, 0)
    
    @staticmethod
    def x_term(): return RingRElement(0, 1)

    def to_vec(self): return [self.const, self.coeff_x] # Returns ints 0-15

    def __repr__(self):
        if self.is_zero(): return "0"
        return f"[{self.const},{self.coeff_x}]" 


# --- Numpy/Galois 向量化加速 ---

def r_vec_add(v1_gf, v2_gf):
    """ 
    v1_gf, v2_gf: shape (N, 2) of GF16 array
    """
    return v1_gf + v2_gf


def r_vec_mul(v1_gf, v2_gf):
    """ 
    向量化 R 乘法 (in GF16)
    v1, v2: shape (N, 2) type GF16
    """
    a, b = v1_gf[:, 0], v1_gf[:, 1]
    c, d = v2_gf[:, 0], v2_gf[:, 1]
    
    res_const = a * c + b * d
    res_coeff_x = a * d + b * c
    
    # Stack back to (N, 2)
    # np.stack may degrade GF16 to object or int, need careful handling
    # Galois lib doesn't support np.stack well directly sometimes
    res = GF16_field.Zeros((len(a), 2))
    res[:, 0] = res_const
    res[:, 1] = res_coeff_x
    return res


def r_affine_apply(M_raw, v_raw, x_raw):
    """ 
    计算 y = M*x + v (在环 R 上) 
    Inputs are expected to be converted to GF16 arrays already if possible,
    or we convert them here.
    
    Structure:
    x_raw: list of RingRElements or (N, 2) int array
    """
    # 1. Convert everything to GF16 (N, 2) representation
    # Flatten structure: (N, 2) where column 0 is const, col 1 is coeff_x
    
    # 假设输入已经是预处理好的 GF16 矩阵，为了性能
    # 如果是 Python 对象列表，这里会很慢
    pass # 实际逻辑会在 map.py 中处理，这里只提供基础运算
    return NotImplemented


# ==========================================
# 2. 多项式环 S = Zq[x]/(x^d+1) (Lattice 部分保持不变)
# ==========================================

class Polynomial:
    def __init__(self, coeffs, mod_poly_coeffs, coeff_modulus):
        self.coeffs = np.array(coeffs, dtype=np.int64)
        self.modulus_poly_coeffs = np.array(mod_poly_coeffs, dtype=np.int64)
        self.coeff_modulus = coeff_modulus
        self._reduce()

    def _reduce(self):
        # 1. Poly Modulus (x^d + 1)
        d = len(self.modulus_poly_coeffs) - 1
        if len(self.coeffs) > d:
            new_coeffs = np.zeros(d, dtype=np.int64)
            for i, val in enumerate(self.coeffs):
                sign = -1 if (i // d) % 2 else 1
                new_coeffs[i % d] += val * sign
            self.coeffs = new_coeffs

        # 2. Coeff Modulus
        if self.coeff_modulus:
            self.coeffs %= self.coeff_modulus

        # Trim
        self.coeffs = np.trim_zeros(self.coeffs, 'b')
        if len(self.coeffs) == 0: self.coeffs = np.array([0], dtype=np.int64)

    def __add__(self, other):
        l = max(len(self.coeffs), len(other.coeffs))
        c1 = np.pad(self.coeffs, (0, l - len(self.coeffs)))
        c2 = np.pad(other.coeffs, (0, l - len(other.coeffs)))
        return Polynomial(c1 + c2, self.modulus_poly_coeffs, self.coeff_modulus)

    def __sub__(self, other):
        l = max(len(self.coeffs), len(other.coeffs))
        c1 = np.pad(self.coeffs, (0, l - len(self.coeffs)))
        c2 = np.pad(other.coeffs, (0, l - len(other.coeffs)))
        return Polynomial(c1 - c2, self.modulus_poly_coeffs, self.coeff_modulus)

    def __mul__(self, other):
        if isinstance(other, Polynomial):
            raw = P_np.polymul(self.coeffs, other.coeffs)
            return Polynomial(raw, self.modulus_poly_coeffs, self.coeff_modulus)
        elif isinstance(other, (int, np.integer)):
            return Polynomial(self.coeffs * other, self.modulus_poly_coeffs, self.coeff_modulus)
        raise TypeError

    def is_zero(self):
        return len(self.coeffs) == 1 and self.coeffs[0] == 0


# ==========================================
# 3. 线性代数工具 (针对 R = GF(16)[x]/(x^2+1))
# ==========================================

def solve_R_linear_system(R_cls, matrix_A_R, vector_b_R):
    """ 
    求解 R 上的线性方程组 Ax=b。
    通过展开成 2n x 2n 的 GF(16) 线性方程组求解。
    """
    if not GALOIS_AVAILABLE: raise RuntimeError("Galois lib missing")
    n = len(vector_b_R)
    dim_big = 2 * n

    # 构建 GF(16) 矩阵 M (2n x 2n)
    # 元素 A = a + bx
    # 乘法 A * (u + vx) = (au + bv) + (av + bu)x
    # 对应 2x2 块: [[a, b], [b, a]]
    
    M_gf = GF16_field.Zeros((dim_big, dim_big))
    b_gf = GF16_field.Zeros(dim_big)

    # Fill b
    for i in range(n):
        v = vector_b_R[i]
        b_gf[2*i] = v.const
        b_gf[2*i+1] = v.coeff_x

    # Fill M
    for r in range(n):
        for c in range(n):
            el = matrix_A_R[r][c] # a + bx
            a = el.const
            b = el.coeff_x
            
            rf, cf = 2*r, 2*c
            # Block [[a, b], [b, a]]
            M_gf[rf, cf] = a
            M_gf[rf, cf+1] = b
            M_gf[rf+1, cf] = b
            M_gf[rf+1, cf+1] = a

    try:
        # Solve in GF(16)
        x_gf = np.linalg.solve(M_gf, b_gf)
        
        # Pack back to RingRElement
        res = []
        for i in range(n):
            # x_gf elements are GF(16) objects, convert to int for storage
            c0 = int(x_gf[2*i])
            c1 = int(x_gf[2*i+1])
            res.append(R_cls(c0, c1))
        return res
    except np.linalg.LinAlgError:
        return None
