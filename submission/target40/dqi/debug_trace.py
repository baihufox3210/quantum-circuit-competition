"""Trace the EEA state machine to understand degree-2 quotient behavior."""
import numpy as np
from collections import Counter


def classical_eea_trace(n: int, degree: int = 12, seed: int = 7310):
    """Run the classical EEA and trace the state machine transitions."""
    import kickmix as km
    
    rng = np.random.default_rng(seed)
    gf = km.GF2Field(degree)
    q = (1 << degree) - 1
    
    # Generate random EEA pairs
    from verifiers.dqi.verify_submission_dqi import (
        FieldTables,
        ProblemSpecDQI,
        optimal_dqi_weights,
    )
    
    spec = ProblemSpecDQI.benchmark_instance()
    tables = FieldTables(gf)
    probabilities = optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
    rows = np.arange(1, spec.n + 1)[:, None]
    
    anomalous_cases = []
    normal_case_count = 0
    
    for batch in range(10):
        weights = rng.choice(len(probabilities), size=1024, p=probabilities)
        syndromes = np.zeros((len(weights), spec.n), dtype=np.int64)
        for idx, weight in enumerate(weights):
            if not weight:
                continue
            locations = rng.choice(spec.m, size=weight, replace=False)
            values = rng.integers(1, spec.q, size=weight)
            exponents = (tables.log[values][None, :] + rows * locations[None, :]) % tables.order
            syndromes[idx] = np.bitwise_xor.reduce(tables.antilog[exponents], axis=1)
        
        for syndrome_idx in range(len(weights)):
            syndrome = syndromes[syndrome_idx]
            if np.all(syndrome == 0):
                continue
            
            # Simulate the EEA state machine
            length = len(syndrome)
            # Polynomials: first = syndrome (padded), second = x^(length) 
            first = np.zeros(length + 1, dtype=np.int64)
            first[:length] = syndrome
            first[length] = 0  # degree = n-1 if non-zero
            
            second = np.zeros(length + 1, dtype=np.int64)
            second[length] = 1  # x^n, degree = n
            
            # Compute actual degrees
            deg_first = np.max(np.where(first, np.arange(length + 1), -1))
            deg_second = np.max(np.where(second, np.arange(length + 1), -1))
            
            # Track state
            state = 'step0'
            n_q_sim = 0
            n_a_sim = 1
            n_b_sim = 0
            n_A_sim = deg_first
            n_B_sim = deg_second
            
            step0_passes = 0
            step3_passes_needed = 0
            
            while deg_second >= length // 2:
                degree_drop = deg_first - deg_second
                if degree_drop > 1:
                    if anomalous_cases and len(anomalous_cases[-1]['syndrome_idx']) > 10:
                        pass
                    else:
                        anomalous_cases.append({
                            'syndrome_idx': syndrome_idx,
                            'degree_drop': degree_drop,
                            'n_A': deg_first,
                            'n_B': deg_second,
                            'n_a': n_a_sim,
                            'n_b': n_b_sim,
                        })
                    step3_passes_needed = degree_drop
                else:
                    normal_case_count += 1
                    step3_passes_needed = 1
                
                # Perform the division
                shifts = deg_first - deg_second
                lead_p = first[deg_first]
                lead_q_val = second[deg_second]
                
                # Quotient coefficient
                quotient_log = tables.log[lead_p] - tables.log[lead_q_val]
                
                # Subtract shifted quotient * divisor
                divisor = second[:length + 1 - shifts] if shifts <= length else np.zeros(0)
                if len(divisor) > 0:
                    product = tables.antilog[(quotient_log + tables.log[divisor]) % tables.order]
                    first[shifts:shifts + len(divisor)] ^= np.where(divisor, product, 0)
                
                # Update degrees
                deg_first_new = np.max(np.where(first, np.arange(length + 1), -1))
                if deg_first_new < 0:
                    deg_first_new = -1
                
                # Swap
                first, second = second, first.copy()
                deg_first, deg_second = deg_second, deg_first_new
                
                # Swap n_a/n_b
                n_a_sim, n_b_sim = n_b_sim, n_a_sim
            
            if len(anomalous_cases) > 100:
                break
        if len(anomalous_cases) > 100:
            break
    
    return anomalous_cases, normal_case_count


if __name__ == '__main__':
    anomalous, normal = classical_eea_trace(70)
    print(f"Normal cases: {normal}")
    print(f"Anomalous cases found: {len(anomalous)}")
    for case in anomalous[:10]:
        print(f"  Drop={case['degree_drop']}, n_A={case['n_A']}, n_B={case['n_B']}, n_a={case['n_a']}, n_b={case['n_b']}")
