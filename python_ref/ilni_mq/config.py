# ilni_mq/config.py
from copy import deepcopy

# ==========================================
# 1. 秩攻击抗性验证参数 (GF16 Debug Mode)
# ==========================================
RANK_TEST_CONFIG = {
    'd_poly': 64,
    'q_lattice': 2048,
    'n_vars': 12,          # n = 12
    'm_c_eqns': 4,         # m = 4 (o=4, v=8)
    'm_n_noise_eqns': 2,
    'hw_ntru': 21,
    'sigma_e': 1.0,
    'beta_err_bound': 50.0,
    'max_resample': 50,
    'gamma_R': None
}

# ==========================================
# 2. 128-bit 安全级参数 (ILNI-MQ-GF16)
# ==========================================
# 核心升级：基于 GF(16)
# -----------------------------
# - n=80, m=40 (v=40, o=40)
# - 签名尺寸: 80 * 1 Byte = 80 Bytes
# - KS 攻击: 安全 (GF(16) + v=40)
# - 秩攻击: 安全 (G_mask)
# -----------------------------
SECURE_128_CONFIG = {
    'd_poly': 512,
    'q_lattice': 4096,
    'n_vars': 80,          # n = 80
    'm_c_eqns': 40,        # m = 40 (o) -> v = 40
    'm_n_noise_eqns': 8,   # 噪声方程数
    'hw_ntru': 167,
    'sigma_e': 2.0,
    'beta_err_bound': 200.0,
    'max_resample': 200,
    'gamma_R': None
}

# ==========================================
# 3. 默认配置
# ==========================================
DEFAULT_CONFIG = SECURE_128_CONFIG


def get_setup_params(base_params=None):
    """初始化并返回完整的配置字典，支持传入自定义基础配置"""
    from .algebra import RingRElement

    if base_params is None:
        params = deepcopy(DEFAULT_CONFIG)
    else:
        params = deepcopy(base_params)

    # 初始化零因子 gamma = 1 + x (in GF16 Ring)
    # R = GF(16) + x*GF(16)
    # (1+x)^2 = 1 + x^2 = 1 + 1 = 0? (If x^2=1)
    # wait, algebra.py defines Ring as F[x]/(x^2+1).
    # In GF(16), char=2. So (1+x)^2 = 1 + x^2 = 1+1 = 0.
    # Yes, 1+x is still a zero divisor.
    params['R_cls'] = RingRElement
    params['gamma_R'] = RingRElement(1, 1)  # 1 + x

    # S环 (多项式环) 的模多项式 x^d + 1
    d = params['d_poly']
    params['S_POLY_MOD_COEFFS'] = [1] + [0] * (d - 1) + [1]

    return params
