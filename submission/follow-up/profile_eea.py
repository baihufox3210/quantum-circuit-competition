"""Profile nonlinear quotients in independently generated DQI syndromes."""

from collections import Counter
import json

import numpy as np
import kickmix as km

from verifiers.dqi.verify_submission_dqi import (
    FieldTables,
    ProblemSpecDQI,
    clopper_pearson_upper_bound,
    optimal_dqi_weights,
    repetition_overhead,
)

def count_exceptional_steps(samples, tables):
    """Count nonlinear quotient steps before reaching the decoding degree."""
    count, length = samples.shape
    first = np.zeros((count, length + 1), dtype=np.int64)
    first[:, length] = 1
    second = np.pad(samples, ((0, 0), (0, 1)))
    degrees_first = np.full(count, length)
    degrees_second = np.max(np.where(second, np.arange(length + 1), -1), axis=1)
    exceptional = np.zeros(count, dtype=np.int64)
    maximum_degree = np.zeros(count, dtype=np.int64)
    divisions = np.zeros(count, dtype=np.int64)
    while (active := np.flatnonzero(degrees_second >= length // 2)).size:
        degree = degrees_first[active] - degrees_second[active]
        exceptional[active] += degree > 1
        maximum_degree[active] = np.maximum(maximum_degree[active], degree)
        divisions[active] += 1
        remaining = active
        while remaining.size:
            shifts = degrees_first[remaining] - degrees_second[remaining]
            for shift in np.unique(shifts):
                subset = remaining[shifts == shift]
                lead_p = first[subset, degrees_first[subset]]
                lead_q = second[subset, degrees_second[subset]]
                quotient_log = tables.log[lead_p] - tables.log[lead_q]
                divisor = second[subset, :length + 1 - shift]
                product = tables.antilog[(quotient_log[:, None] + tables.log[divisor]) % tables.order]
                first[subset, shift:] ^= np.where(divisor, product, 0)
            degrees_first[remaining] = np.max(
                np.where(first[remaining], np.arange(length + 1), -1), axis=1)
            remaining = remaining[degrees_first[remaining] >= degrees_second[remaining]]
        first[active], second[active] = second[active], first[active].copy()
        degrees_first[active], degrees_second[active] = degrees_second[active], degrees_first[active].copy()
    return exceptional, maximum_degree, divisions

def main():
    spec = ProblemSpecDQI.benchmark_instance()
    rng = np.random.default_rng(7310)
    tables = FieldTables(km.GF2Field(spec.degree))
    probabilities = optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
    rows = np.arange(1, spec.n + 1)[:, None]
    histogram = Counter()
    max_degree_histogram = Counter()
    total_divisions = 0
    for _ in range(100):
        weights = rng.choice(len(probabilities), size=1024, p=probabilities)
        syndromes = np.zeros((len(weights), spec.n), dtype=np.int64)
        for index, weight in enumerate(weights):
            if not weight:
                continue
            locations = rng.choice(spec.m, size=weight, replace=False)
            values = rng.integers(1, spec.q, size=weight)
            exponents = (tables.log[values][None, :] + rows * locations[None, :]) % tables.order
            syndromes[index] = np.bitwise_xor.reduce(tables.antilog[exponents], axis=1)
        anomalous, max_degree, divisions = count_exceptional_steps(syndromes, tables)
        histogram.update(map(int, anomalous))
        max_degree_histogram.update(map(int, max_degree))
        total_divisions += int(divisions.sum())
    total = histogram.total()
    repetition_factors = {}
    for budget in (0, 1, 2):
        errors = sum(count for exceptions, count in histogram.items() if exceptions > budget)
        upper = clopper_pearson_upper_bound(errors, total, log2_delta=-128.0)
        repetition_factors[budget] = repetition_overhead(upper)
    print(json.dumps({
        'trials': total,
        'degree_drop_histogram': dict(sorted(histogram.items())),
        'max_quotient_degree_histogram': dict(sorted(max_degree_histogram.items())),
        'mean_quotients': total_divisions / total,
        'simulated_repetition_factors': repetition_factors,
    }, indent=2))

if __name__ == '__main__':
    main()
