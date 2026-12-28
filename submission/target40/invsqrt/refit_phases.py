"""Refit rotations in Atakan Aldemir's licensed InvSqrt circuit.

The feature model follows the zero-measurement branch. Native official
simulation is needed to validate any emitted candidate across measurements.
"""
from __future__ import annotations

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import kickmix as km
import numpy as np
from scipy.optimize import linprog

from verifiers.invsqrt.verify_submission_invsqrt import ProblemSpecInvSqrt, reference_values

ANGLE_UNIT = 2**-37


def _basis_word(values: np.ndarray) -> int:
    return int.from_bytes(np.packbits(values, bitorder='little').tobytes(), 'little')


def _as_vector(word: int, size: int) -> np.ndarray:
    raw = np.frombuffer(word.to_bytes((size + 7) // 8, 'little'), dtype=np.uint8)
    return np.unpackbits(raw, count=size, bitorder='little')


def trace(lines: list[str], width: int, xs: np.ndarray) -> tuple[np.ndarray, np.ndarray, list[int]]:
    """Propagate columns of basis states with fixed zero HMR outcomes."""
    size = len(xs)
    mask = (1 << size) - 1
    inputs = [_basis_word((xs >> bit) & 1) for bit in range(width)]
    wires = inputs + [0] * 14
    flags = {}
    condition_stack = [True]
    turns = np.zeros(size, dtype=np.uint64)
    half_turns = 0
    columns = []
    locations = []
    for index, line in enumerate(lines):
        left, separator, condition = line.partition(' if ')
        active = condition_stack[-1] and (not separator or flags.get(condition, False))
        op, *args = left.split()
        if op == 'PUSH_CONDITION':
            condition_stack.append(active)
        elif op == 'POP_CONDITION':
            condition_stack.pop()
        elif op == 'Z_POW':
            phase = Fraction(args[1])
            word = wires[int(args[0][1:])] if active else 0
            if phase % Fraction(1, 4):
                columns.append(_as_vector(word, size))
                locations.append(index)
            if word:
                turns += np.uint64(round(phase * 2**63) % 2**64) * _as_vector(word, size)
        elif active and op not in {'REGISTER', 'APPEND_TO_REGISTER'}:
            if op == 'BIT_INVERT':
                flags[args[0]] = not flags.get(args[0], False)
            elif op == 'HMR':
                wires[int(args[0][1:])] = 0
                flags[args[1]] = False
            else:
                indices = [int(arg[1:]) for arg in args]
                data = [wires[i] for i in indices]
                if op in {'X', 'CX', 'CCX'}:
                    delta = mask
                    for word in data[:-1]:
                        delta &= word
                    wires[indices[-1]] ^= delta
                elif op in {'SWAP', 'CSWAP'}:
                    delta = data[-1] ^ data[-2]
                    if op == 'CSWAP':
                        delta &= data[0]
                    for target in indices[-2:]:
                        wires[target] ^= delta
                elif op in {'NEG', 'Z', 'CZ', 'CCZ'}:
                    delta = mask
                    for word in data:
                        delta &= word
                    half_turns ^= delta
                else:
                    raise ValueError(f'Unexpected instruction {op}')
    assert wires[:width] == inputs and not any(wires[width:])
    turns += _as_vector(half_turns, size).astype(np.uint64) << np.uint64(63)
    return np.column_stack(columns), turns, locations


def fit(matrix: np.ndarray, error: np.ndarray, tolerance: np.ndarray) -> tuple[np.ndarray, float]:
    """Maximize worst-case absolute tolerance slack by constraint generation."""
    baseline = tolerance - abs(error)
    selected = np.unique(np.r_[np.argpartition(baseline, 2000)[:2000],
                               np.linspace(0, len(error) - 1, 2000, dtype=int)])
    count = matrix.shape[1]
    objective = np.r_[np.zeros(count), -1.]
    for _ in range(16):
        data = matrix[selected]
        upper = np.column_stack((data, np.ones(len(data))))
        lower = np.column_stack((-data.astype(float), np.ones(len(data))))
        result = linprog(objective, A_ub=np.vstack((upper, lower)),
                         b_ub=np.r_[tolerance[selected] - error[selected],
                                    tolerance[selected] + error[selected]] / ANGLE_UNIT,
                         bounds=[(None, None)] * count + [(0, None)], method='highs',
                         options={'primal_feasibility_tolerance': 1e-9})
        if not result.success:
            raise RuntimeError(result.message)
        delta = result.x[:-1]
        margin = np.empty_like(error)
        for start in range(0, len(margin), 65_536):
            span = slice(start, start + 65_536)
            margin[span] = tolerance[span] - abs(error[span] + ANGLE_UNIT * (matrix[span] @ delta))
        worst = float(margin.min())
        if worst / ANGLE_UNIT >= result.x[-1] - 1e-7:
            return ANGLE_UNIT * delta, worst
        selected = np.union1d(selected, np.argpartition(margin, 2000)[:2000])
    raise RuntimeError('Phase fit did not converge')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parent', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    circuit = km.Circuit.from_file(str(args.parent))
    with TemporaryDirectory(prefix='invsqrt-refit-') as work:
        kmx = Path(work) / 'parent.kmx'
        circuit.to_file(str(kmx), format='kmx')
        lines = kmx.read_text().splitlines()
    spec = ProblemSpecInvSqrt.for_n_p(10)
    xs = np.arange(1, spec.max_x + 1, dtype=np.uint64)
    features, phase, locations = trace(lines, spec.width, xs)
    target, tolerance = reference_values(spec, xs)
    tolerance = tolerance.astype(float) * 2**-64
    error = (phase - target).view(np.int64).astype(float) * 2**-64
    before = float(np.min(tolerance - abs(error)))
    assert before > 0
    delta, after = fit(features, error, tolerance)
    gain = .14 * len(locations) * circuit.num_qubits * math.log2(after / before)
    print(f'Absolute margin {before:.16g} → {after:.16g}, predicted cost decrease {gain:.9g}', flush=True)
    if gain > .1:
        for location, correction in zip(locations, delta):
            parts = lines[location].split()
            angle = (Fraction(parts[2]) + 2 * Fraction.from_float(float(correction))) % 2
            with localcontext() as context:
                context.prec = 180
                parts[2] = format(Decimal(angle.numerator) / Decimal(angle.denominator), 'f')
            lines[location] = ' '.join(parts)
        candidate = km.Circuit('\n'.join(lines) + '\n')
        candidate.to_file(str(args.output), format='kmb')


if __name__ == '__main__':
    main()
