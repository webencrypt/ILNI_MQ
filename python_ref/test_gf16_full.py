import time
from ilni_mq.scheme import ILNI_MQ
from ilni_mq.algebra import GF16_field
from ilni_mq.config import SECURE_128_CONFIG, get_setup_params

def test_full_cycle():
    print("="*60)
    print("  ILNI-MQ-GF16 Full Cycle Test")
    print("="*60)
    
    # Use standard 128-bit secure parameters
    params = get_setup_params(SECURE_128_CONFIG)
    
    if GF16_field is None:
        print("❌ Galois library not found! Cannot run GF(16) test.")
        return

    # 1. Init
    print("\n[1] Initializing Scheme...")
    ilni = ILNI_MQ(params)
    p = ilni.p
    print(f"    Params: n={p['n_vars']}, m={p['m_c_eqns']}, m_n={p['m_n_noise_eqns']}")

    # 2. KeyGen
    print("\n[2] Running KeyGen...")
    t0 = time.time()
    pk, sk = ilni.keygen()
    t1 = time.time()
    print(f"    ✅ KeyGen Success! Time: {t1-t0:.4f}s")
    
    # 3. Sign
    msg = b"Hello Debug"
    print(f"\n[3] Signing message: {msg}...")
    t0 = time.time()
    sig = ilni.sign(sk, msg)
    t1 = time.time()
    
    if sig is None:
        print("    ❌ Signing Failed (Resample limit reached)")
        return
        
    sig_len = len(sig) 
    print(f"    ✅ Sign Success! Time: {t1-t0:.4f}s")
    print(f"    Signature Length: {sig_len}")

    # 4. Verify
    print("\n[4] Verifying...")
    t0 = time.time()
    valid = ilni.verify(pk, msg, sig)
    t1 = time.time()
    
    if valid:
        print(f"    ✅ Verification PASSED! Time: {t1-t0:.4f}s")
    else:
        print(f"    ❌ Verification FAILED!")

if __name__ == "__main__":
    test_full_cycle()
