"""Static InvSqrt rejection screen. This does not establish correctness or a score."""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import io
import json
import math
from pathlib import Path

import kickmix as km
import numpy as np
from verifiers.invsqrt import verify_submission_invsqrt as rules

SPEC = rules.ProblemSpecInvSqrt.for_n_p(10)


def unconditional_counts(lines):
    """Ignore every conditional instruction, even when the condition is always true."""
    counts = Counter()
    depth = 0
    for line in lines:
        tokens = line.split()
        if not tokens:
            continue
        op = tokens[0]
        if op == 'PUSH_CONDITION':
            depth += 1
        elif op == 'POP_CONDITION':
            depth -= 1
            if depth < 0:
                raise ValueError('Unmatched POP_CONDITION')
        elif not depth and 'if' not in tokens:
            if op in ('CCX', 'CCZ', 'CSWAP'):
                counts[op] += 1
            elif op == 'Z_POW':
                counts[rules.z_pow_class(Fraction(tokens[2]))] += 1
    if depth:
        raise ValueError('Unmatched PUSH_CONDITION')
    return counts


def bound(counts, qubits, target):
    # On x=max_x the available synthesis margin cannot exceed tol(max_x).
    # Even with perfect simulated phases, increasing the number of rotations
    # increases the total synthesis cost. Omit conditional rotations entirely.
    _, tol = rules.reference_values(SPEC, np.array([SPEC.max_x], dtype=np.uint64))
    rotations = counts['rotation']
    synthesis = 0.0
    if rotations:
        eps = math.pi * int(tol[0]) / (2**64 * rotations)
        synthesis = rotations * rules.rotation_t_count(eps)
    raw = sum(counts[g] for g in ('CCX', 'CCZ', 'CSWAP'))
    equivalent = raw + (counts['t'] + synthesis) / rules.T_PER_TOFFOLI
    return dict(qubits=qubits, unconditional=dict(counts), raw_floor=qubits * raw,
                score_floor=qubits * equivalent, target=target,
                minimum_equivalent_savings_at_fixed_width=max(0., equivalent - target / qubits),
                max_width_at_fixed_gate_floor=math.floor(target / equivalent) if equivalent else None)


def screen(path: Path, target: float):
    circuit = km.Circuit.from_file(str(path), format='kmb')
    rules.validate_registers(circuit, SPEC)
    text = io.BytesIO()
    circuit.to_file(text, format='kmx')
    counts = unconditional_counts(text.getvalue().decode().splitlines())
    stats = circuit.operation_statistics()
    if sum(counts[g] for g in ('CCX', 'CCZ', 'CSWAP')) > stats.num_toffoli_like:
        raise ValueError('KMX and KMB Toffoli counts disagree')
    return dict(file=path.name, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                static_toffoli_like=stats.num_toffoli_like,
                **bound(counts, circuit.num_qubits, target))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('circuits', type=Path, nargs='+')
    parser.add_argument('--target', type=float, default=49_000.)
    args = parser.parse_args()
    if not math.isfinite(args.target) or args.target <= 0:
        parser.error('target must be positive and finite')
    print(json.dumps([screen(path, args.target) for path in args.circuits], indent=2))
