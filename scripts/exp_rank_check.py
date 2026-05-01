import numpy as np
import galois
from ilni_mq.scheme import ILNI_MQ
from ilni_mq.config import get_setup_params

def run_rank_experiment():
    print("="*60)
    print("  ILNI-MQ-GF16: Rank Attack Resistance Experiment")
    print("="*60)
    
    # Setup Toy Parameters
    # Use small params to be fast, but enough to show rank deficiency
    # n=12, m=6 (v=6, o=6).
    # Ideal Rank over GF(16): n = 12.
    # UOV Rank: ~ min(n, 2*o) ? Or just 'o' if central map is empty.
    # Central map usually has full rank over 'o' variables.
    # But as quadratic form matrices, the rank is bounded by the number of variables involved.
    
    config = {
        'd_poly': 64, 'q_lattice': 2048,
        'n_vars': 12, 'm_c_eqns': 6, 'm_n_noise_eqns': 2,
        'hw_ntru': 11, 'sigma_e': 1.0, 'beta_err_bound': 50.0,
        'max_resample': 50, 'gamma_R': None
    }
    
    params = get_setup_params(config)
    ilni = ILNI_MQ(params)
    GF16 = galois.GF(2**4)
    
    print(f"  Params: n={config['n_vars']}, m={config['m_c_eqns']} (GF16)")
    
    # 1. Clean UOV Rank
    print("\n[1] Testing Clean UOV (No G_mask)...")
    pk, _, pk_clean = ilni.keygen(return_clean_pk_for_analysis=True)
    
    # Extract matrices from public map
    # We need to linearize the quadratic forms to matrices
    # Q_k(x) = x^T M_k x
    # How to extract M_k?
    # Evaluate on basis vectors e_i.
    # But evaluating pk['Fc'] is complex.
    # Easier way: The scheme logic actually constructs matrices internally if we peek.
    # But let's act as attacker: we only have the evaluation oracle.
    # M_ij = Q(e_i + e_j) - Q(e_i) - Q(e_j)
    
    def extract_matrices(pk_in):
        pub_map = ilni.get_public_evaluation_map(pk_in)
        n = config['n_vars']
        m = config['m_c_eqns'] + config['m_n_noise_eqns']
        
        matrices = [] # List of n x n matrices
        
        # Basis vectors
        basis = []
        for i in range(n):
            vec = [params['R_cls'].zero()] * (n + config['m_n_noise_eqns'])
            vec[i] = params['R_cls'].one()
            basis.append(vec)
            
        zero_vec = [params['R_cls'].zero()] * (n + config['m_n_noise_eqns'])
        val_0 = pub_map(zero_vec) # Should be 0
        
        # Precompute Q(e_i)
        val_ei = []
        for i in range(n):
            val_ei.append(pub_map(basis[i]))
            
        # Reconstruct
        # Q(x) = sum M_ij x_i x_j
        # M_ii = Q(e_i)
        # M_ij + M_ji = Q(e_i + e_j) - Q(e_i) - Q(e_j)
        # In characteristic 2, + is -.
        # We assume symmetric M, so M_ij = M_ji.
        # But char 2 symmetric matrix has 0 diagonal? No.
        # x^T M x in char 2. x_i^2 = x_i in GF(2), but x_i^2 != x_i in GF(16).
        # Actually standard definition: M_ij is coeff of x_i x_j.
        # For i < j: M_ij = Q(e_i + e_j) + Q(e_i) + Q(e_j)
        # For i = j: M_ii = Q(e_i)
        
        # We need to separate output components.
        # y has m components. So we get m matrices.
        
        m_mats = [np.zeros((n, n), dtype=int) for _ in range(m)]
        
        for k in range(m):
            for i in range(n):
                # Diagonal
                # extract k-th component of val_ei[i]
                # val is Ring element. map to GF16?
                # The output of public_map is list of RingRElements.
                # Each RingRElement is a+bx.
                # Actually, attackers see 2m equations over GF(16)?
                # Or m equations over Ring R?
                # Algebraic attack works over the base field usually.
                # Let's just look at the 'const' part of the Ring Element for simplicity
                # This corresponds to projection to first component.
                
                v = val_ei[i][k].const 
                m_mats[k][i, i] = v
                
                for j in range(i+1, n):
                    vec_sum = [params['R_cls'].zero()] * (n + config['m_n_noise_eqns'])
                    vec_sum[i] = params['R_cls'].one()
                    vec_sum[j] = params['R_cls'].one()
                    
                    val_sum = pub_map(vec_sum)[k].const
                    val_i = val_ei[i][k].const
                    val_j = val_ei[j][k].const
                    
                    cross = val_sum ^ val_i ^ val_j
                    m_mats[k][i, j] = cross
                    # m_mats[k][j, i] = 0 # Upper triangular
                    
        return m_mats

    # Analyze Clean
    print("    Extracting matrices (Clean)...")
    mats_clean = extract_matrices(pk_clean)
    
    ranks_clean = []
    for M in mats_clean:
        # Convert to Galois field array
        M_gf = GF16(M)
        r = np.linalg.matrix_rank(M_gf)
        ranks_clean.append(r)
        
    avg_rank_clean = np.mean(ranks_clean)
    print(f"    Avg Rank (Clean): {avg_rank_clean:.2f} / {config['n_vars']}")
    
    # Analyze Protected
    print("\n[2] Testing ILNI-MQ (With G_mask)...")
    mats_prot = extract_matrices(pk)
    
    ranks_prot = []
    for M in mats_prot:
        M_gf = GF16(M)
        r = np.linalg.matrix_rank(M_gf)
        ranks_prot.append(r)
        
    avg_rank_prot = np.mean(ranks_prot)
    print(f"    Avg Rank (Protected): {avg_rank_prot:.2f} / {config['n_vars']}")
    
    # Conclusion
    diff = avg_rank_prot - avg_rank_clean
    print("\n[3] Conclusion")
    print(f"    Rank Increase: +{diff:.2f}")
    if diff > 1.0:
        print("    ✅ G_mask effectively increases rank!")
    else:
        print("    ❌ G_mask failed to increase rank.")

if __name__ == "__main__":
    run_rank_experiment()
