import sys
import numpy as np
import binascii
from ilni_mq.config import get_setup_params, SECURE_128_CONFIG
from ilni_mq.scheme import ILNI_MQ
from ilni_mq.utils import hash_to_R_vector
import secrets

def generate_kat_c_header():
    print("Generating KAT Vectors (Python -> C)...")
    
    # We use small parameters for KAT to keep header size manageable
    # But let's test the core operations: Lattice decoding & GF16 arithmetic
    config = SECURE_128_CONFIG.copy()
    config['n_vars'] = 12
    config['m_c_eqns'] = 4
    config['m_n_noise_eqns'] = 2
    config['d_poly'] = 64
    config['hw_ntru'] = 21
    config['q_lattice'] = 4096
    
    params = get_setup_params(config)
    ilni = ILNI_MQ(params)
    
    # 1. KeyGen
    pk, sk = ilni.keygen()
    
    # 2. Sign
    msg = b"KAT_TEST_MSG"
    sig = ilni.sign(sk, msg)
    if sig is None:
        print("Sign failed, run again.")
        return
        
    print(f"Sig len (in R elements): {len(sig)}")
    
    # Pack sig to bytes
    sig_bytes = bytearray()
    for el in sig:
        b = (el.const & 0xF) | ((el.coeff_x & 0xF) << 4)
        sig_bytes.append(b)
        
    print(f"Packed Sig (Hex): {sig_bytes.hex()}")

    # Output to a C header
    with open('kat_data.h', 'w') as f:
        f.write("#ifndef KAT_DATA_H\n#define KAT_DATA_H\n\n")
        f.write("#include <stdint.h>\n\n")
        
        # Write Message
        msg_hex = msg.hex()
        f.write(f'static const uint8_t kat_msg[] = "{msg.decode()}";\n')
        f.write(f'static const size_t kat_msg_len = {len(msg)};\n\n')
        
        # Write Sig
        f.write("static const uint8_t kat_sig[] = {\n    ")
        f.write(", ".join([f"0x{b:02x}" for b in sig_bytes]))
        f.write("\n};\n\n")
        
        # Write Target Hash
        target_dim = params['m_c_eqns'] + params['m_n_noise_eqns']
        y_target = hash_to_R_vector(params['R_cls'], msg, target_dim)
        y_target_bytes = bytearray()
        for el in y_target:
            y_target_bytes.append((el.const & 0xF) | ((el.coeff_x & 0xF) << 4))
        f.write("static const uint8_t kat_y_target[] = {\n    ")
        f.write(", ".join([f"0x{b:02x}" for b in y_target_bytes]))
        f.write("\n};\n\n")
        
        # We'd need to export the full PK/SK here eventually, 
        # but the matrices S/T are randomly generated via Python's internal random (not SHAKE yet in components).
        # To truly align Python and C, we need to ensure the Python code uses the same DRBG as C.
        
        f.write("#endif // KAT_DATA_H\n")
        
    print("kat_data.h generated.")

if __name__ == '__main__':
    generate_kat_c_header()
