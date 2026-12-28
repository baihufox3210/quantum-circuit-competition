"""Direct piecewise-quadratic approximation for the InvSqrt phase circuit.

Normalize the input by an even power of two and use its leading bits to select
a quadratic on a width-1/64 interval. Evaluate the polynomial with fixed-point
Horner arithmetic, restore the exponent, and apply the phase. The coefficient
fractional widths decrease with degree because the local argument is below 1/64.
"""

from __future__ import annotations

import argparse

import kickmix as km
import numpy as np
from numpy.polynomial import Chebyshev, Polynomial

from . import nr_reference_circuit as nr
from .nr_centered_circuit import _normalize


INTERVAL_BITS = 6
COEFFICIENT_FRACTION_BITS = (29, 22, 16)


def coefficient_table(
    fraction_bits: tuple[int, int, int] = COEFFICIENT_FRACTION_BITS,
) -> list[list[int]]:
    """Generate alternating-sign magnitudes for each interval in [1, 4)."""
    intervals_per_unit = 2**INTERVAL_BITS
    interval_width = 1 / intervals_per_unit
    table = []
    for interval in range(intervals_per_unit, 4 * intervals_per_unit):
        left = interval * interval_width
        poly = Chebyshev.interpolate(
            lambda delta: (left + delta) ** -0.5, 2, domain=[0, interval_width]
        ).convert(kind=Polynomial)
        table.append([
            round(abs(float(coefficient)) * 2**bits)
            for coefficient, bits in zip(poly.coef, fraction_bits)
        ])
    return table


def centered_coefficient_table(n_p: int, fraction_bits: tuple[int, int, int]) -> list[list[int]]:
    """Adjust each constant term to center the error after truncated Horner products."""
    table = coefficient_table(fraction_bits)
    mantissa_bits = 2 * n_p
    if mantissa_bits < INTERVAL_BITS:
        return table
    offset_bits = mantissa_bits - INTERVAL_BITS
    offsets = np.arange(1 << offset_bits, dtype=np.int64)

    def multiply_rows(operand: int | np.ndarray, scale_delta: int) -> np.ndarray:
        product = np.zeros_like(offsets)
        for bit in range(INTERVAL_BITS + 1, mantissa_bits + 1):
            shift = scale_delta - bit
            row = operand << shift if shift >= 0 else operand >> -shift
            product += ((offsets >> (mantissa_bits - bit)) & 1) * row
        return product

    for interval, coefficients in enumerate(table, start=1 << INTERVAL_BITS):
        c0, c1, c2 = coefficients
        inner = c1 - multiply_rows(c2, fraction_bits[1] - fraction_bits[2])
        approx = c0 - multiply_rows(inner, fraction_bits[0] - fraction_bits[1])
        mantissa = interval / (1 << INTERVAL_BITS) + offsets / (1 << mantissa_bits)
        exact = (1 << fraction_bits[0]) / np.sqrt(mantissa)
        error = approx - exact
        coefficients[0] -= round(float((error.min() + error.max()) / 2))
    return table


def _load_coefficients(
    builder: km.CircuitBuilder,
    x: km.array,
    registers: list[km.array],
    table: list[list[int]],
) -> None:
    """XOR the interval's coefficients into their registers."""
    address_width = INTERVAL_BITS + 2
    address = x[-address_width:]
    omitted = address_width - len(address)
    first = 1 << INTERVAL_BITS
    with builder.unary_iteration(address, range(first >> omitted, 4 * first >> omitted)) as cursor:
        for index, selected in cursor:
            for value, register in zip(table[(index << omitted) - first], registers):
                builder.gf2_iadd(value, target=register, control=selected)


def _horner(
    builder: km.CircuitBuilder,
    inverse: bool,
    x: km.array,
    coefficients: list[km.array],
    fraction_bits: tuple[int, int, int],
) -> None:
    """Evaluate c0 - delta (c1 - delta c2) with column-truncated products."""
    scratch = builder.alloc_qubits(len(coefficients[0]))
    steps = range(len(coefficients) - 1)
    for j in steps if inverse else reversed(steps):
        accumulator, operand = coefficients[j:j + 2]
        target_scale, source_scale = fraction_bits[j:j + 2]
        for bit in range(INTERVAL_BITS + 1, len(x) - 1):
            shift = target_scale - source_scale - bit
            terms = [
                (operand[i], i + shift)
                for i in range(max(0, -shift), min(len(operand), len(accumulator) - shift))
            ]
            if terms:
                nr._add_row(
                    builder, inverse, x[len(x) - 2 - bit], terms, accumulator, scratch,
                    subtract=True,
                )
    builder.free(scratch)


def build_circuit(n_p: int = 10, *, center_truncation: bool = False) -> km.Circuit:
    """Construct the InvSqrt phase circuit, tuned for the 22-bit competition input."""
    if n_p < 1:
        raise ValueError('n_p must be positive')
    builder = km.CircuitBuilder()
    x = builder.create_quantum_register(2 * n_p + 2, name='x')
    shift = builder.alloc_qubits(n_p.bit_length())
    use_centered_table = center_truncation and n_p == 10
    scales = (28, 22, 13) if use_centered_table else COEFFICIENT_FRACTION_BITS
    fraction_bits = scales[0] + n_p
    _normalize(builder, False, x, shift)

    if use_centered_table:
        table = centered_coefficient_table(n_p, scales)
    else:
        table = coefficient_table(scales)
    coefficients = [
        builder.alloc_qubits(max(column).bit_length())
        for column in zip(*table)
    ]
    with builder.mark('compute_inv_sqrt'):
        _load_coefficients(builder, x, coefficients, table)
        _horner(builder, False, x, coefficients, scales)

    high_bits = builder.alloc_qubits(n_p)
    result = coefficients[0] + high_bits
    builder.left_rotate(result, shift)
    nr._phase_by_bits(builder, result[:fraction_bits])
    builder.right_rotate(result, shift)
    builder.free(high_bits)

    with builder.mark('uncompute_inv_sqrt'):
        _horner(builder, True, x, coefficients, scales)
        _load_coefficients(builder, x, coefficients, table)

    for register in coefficients:
        builder.free(register)
    _normalize(builder, True, x, shift)
    builder.free(shift)
    return builder.finish_circuit()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    parser.add_argument('--n-p', type=int, default=10)
    parser.add_argument('--center-truncation', action='store_true',
                        help='Use centered fixed-point coefficients for the 22-bit benchmark.')
    args = parser.parse_args()
    circuit = build_circuit(args.n_p, center_truncation=args.center_truncation)
    circuit.to_file(args.output, format='kmb')
    print(f'{circuit.num_qubits} qubits, {circuit.operation_statistics().num_toffoli_like} Toffolis')


if __name__ == '__main__':
    main()
