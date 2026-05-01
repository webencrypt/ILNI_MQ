# ilni_mq/utils.py
import hashlib


def hash_to_R_vector(R_cls, msg, dim):
    """
    [GF(16) Updated]
    Hash arbitrary message to a vector over R.
    Now consumes 1 Byte per R element (2 * 4 bits).
    """
    # Extend hash if needed using SHAKE256 for variable length
    # Or just chain SHA256. SHAKE is better for arbitrary length.
    
    total_bytes_needed = dim
    shake = hashlib.shake_256()
    shake.update(msg)
    random_bytes = shake.digest(total_bytes_needed)
    
    v = []
    for b in random_bytes:
        # Low nibble -> const (0-15)
        c0 = b & 0x0F
        # High nibble -> coeff_x (0-15)
        c1 = (b >> 4) & 0x0F
        v.append(R_cls(c0, c1))
        
    return v
