# ilni_mq/__init__.py
from .scheme import ILNI_MQ
# 确保这里导出了 RANK_TEST_CONFIG 和 SECURE_128_CONFIG
from .config import DEFAULT_CONFIG, SECURE_128_CONFIG, RANK_TEST_CONFIG, get_setup_params