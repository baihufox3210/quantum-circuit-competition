"""Centered fixed-point Newton correction for the InvSqrt phase circuit.

The normalized Newton correction is close to 2. Store only the low bits of
the quadratic product, then recover the small nonnegative residual
`r = 1 + 2^-12 - T(M T(y0²))`. The final product is
`2 y0 - 2^-12 y0 + T(y0 r)`. The first two terms are exact shifts.
The initial guess uses a quadratic on each eighth-wide interval of [1, 4).
"""

from __future__ import annotations

import argparse
from functools import partial

import kickmix as km
from numpy.polynomial import Chebyshev, Polynomial

from . import nr_reference_circuit as nr


OFFSET_BITS = 12
PRECISION = nr.Precision(delta_bits=13)


def coefficient_table(scale_bits: int) -> list[list[int]]:
    """Integer magnitudes for the alternating quadratic coefficients."""
    table = []
    for interval in range(8, 32):
        poly = Chebyshev.interpolate(
            lambda delta: (interval / 8 + delta) ** -0.5, 2, domain=[0, 1 / 8]
        ).convert(kind=Polynomial)
        table.append([round(abs(float(c)) * 2**scale_bits) for c in poly.coef])
    return table


def _load_coefficients(
    builder: km.CircuitBuilder, x: km.array, coefs: list[km.array], table: list[list[int]]
) -> None:
    address = x[-5:]
    omitted = 5 - len(address)
    with builder.unary_iteration(address, range(8 >> omitted, 32 >> omitted)) as intervals:
        for index, selected in intervals:
            for coef, reg in zip(table[(index << omitted) - 8], coefs):
                builder.gf2_iadd(coef, target=reg, control=selected)


def _horner(
    builder: km.CircuitBuilder,
    inverse: bool,
    prec: nr.Precision,
    x: km.array,
    coefs: list[km.array],
    scratch: km.array,
) -> None:
    steps = ((coefs[1], coefs[2]), (coefs[0], coefs[1]))
    for acc, mult in reversed(steps) if inverse else steps:
        for bit in range(4, min(prec.delta_bits, len(x) - 2, len(mult) - 1) + 1):
            terms = [(mult[j], j - bit) for j in range(bit, len(mult))]
            nr._add_row(builder, inverse, x[len(x) - 2 - bit], terms, acc, scratch, subtract=True)


def _centered_product(
    builder: km.CircuitBuilder,
    inverse: bool,
    prec: nr.Precision,
    x: km.array,
    square: km.array,
    residual: km.array,
    scratch: km.array,
) -> None:
    """Compute the quadratic product modulo the width of the residual register."""
    for i, control in enumerate(x):
        shift = prec.product_bits - len(square) + i - len(x) + 2
        terms = [
            (square[j], j + shift)
            for j in range(max(0, -shift), min(len(square), len(residual) - shift))
        ]
        if terms:
            nr._add_row(builder, inverse, control, terms, residual, scratch)


def _center(
    builder: km.CircuitBuilder, inverse: bool, prec: nr.Precision, residual: km.array
) -> None:
    """Reflect the modular product around the fixed residual offset."""
    constant = (1 << (prec.product_bits - OFFSET_BITS)) + 1
    if inverse:
        builder.isub(constant, target=residual)
        builder.x(residual)
    else:
        builder.x(residual)
        builder.iadd(constant, target=residual)


def _corrected_guess(
    builder: km.CircuitBuilder,
    inverse: bool,
    prec: nr.Precision,
    y0: km.array,
    residual: km.array,
    result: km.array,
    scratch: km.array,
) -> None:
    """Accumulate the two exact shifted copies and the small residual product."""
    def shift_guess() -> None:
        for shift, subtract in ((1, False), (-OFFSET_BITS, True)):
            low = prec.result_bits - len(y0) + shift
            operation = builder.isub if subtract != inverse else builder.iadd
            operation(y0, target=result[low:])

    if not inverse:
        shift_guess()
    for k, control in enumerate(reversed(list(y0)), start=1):
        shift = prec.result_bits - prec.product_bits - k
        terms = [(residual[j], j + shift) for j in range(max(0, -shift), len(residual))]
        if terms:
            nr._add_row(builder, inverse, control, terms, result, scratch)
    if inverse:
        shift_guess()


def _normalize(builder: km.CircuitBuilder, inverse: bool, x: km.array, shift: km.array) -> None:
    """Find the leading-zero pair count in binary, rotating away groups of zero pairs."""
    order = range(len(shift)) if inverse else reversed(range(len(shift)))
    for bit in order:
        group_width = 2 << bit
        if inverse:
            builder.right_rotate(x, group_width, control=shift[bit])
        builder.flip_if_equal(x[-group_width:], 0, target=shift[bit])
        if not inverse:
            builder.left_rotate(x, group_width, control=shift[bit])


def build_circuit(n_p: int = 10) -> km.Circuit:
    """Build the centered circuit with an input register of width `2 n_p + 2`."""
    if n_p < 1:
        raise ValueError('n_p must be positive')
    prec = PRECISION
    builder = km.CircuitBuilder()
    x = builder.create_quantum_register(2 * n_p + 2, name='x')
    shift = builder.alloc_qubits(n_p.bit_length())
    table = coefficient_table(prec.coef_bits)
    coefs = [
        builder.alloc_qubits(prec.coef_bits if j == 0 else max(column).bit_length())
        for j, column in enumerate(zip(*table))
    ]
    square = builder.alloc_qubits(prec.square_bits)
    residual = builder.alloc_qubits(prec.product_bits - OFFSET_BITS + 1)
    # Column truncation in the square can put the normalized result just above 2.
    # Preserve that carry through the exponent shift, where it can affect the phase.
    fraction_bits = prec.output_bits(n_p)
    y = builder.alloc_qubits(fraction_bits + 1)
    result = y[:prec.result_bits + 2]
    scratch = builder.alloc_qubits(max(len(square), len(result)))

    def denormalize(b: km.CircuitBuilder, inverse: bool) -> None:
        rotate = b.right_rotate if inverse else b.left_rotate
        rotate(y, shift)

    stages = (
        ('normalize', partial(_normalize, x=x, shift=shift)),
        ('load_coefficients', lambda b, _: _load_coefficients(b, x, coefs, table)),
        ('horner', partial(_horner, prec=prec, x=x, coefs=coefs, scratch=scratch)),
        ('square', partial(nr._square, y0=coefs[0], square=square, scratch=scratch)),
        ('multiply_m', partial(_centered_product, prec=prec, x=x, square=square, residual=residual, scratch=scratch)),
        ('center', partial(_center, prec=prec, residual=residual)),
        ('corrected_guess', partial(_corrected_guess, prec=prec, y0=coefs[0], residual=residual, result=result, scratch=scratch)),
        ('denormalize', denormalize),
    )
    for inverse in (False, True):
        if inverse:
            nr._phase_by_bits(builder, y[:fraction_bits])
        with builder.mark('uncompute_y1' if inverse else 'compute_y1'):
            for name, stage in reversed(stages) if inverse else stages:
                with builder.mark(name):
                    stage(builder, inverse)
    for register in (shift, *coefs, square, residual, y, scratch):
        builder.free(register)
    return builder.finish_circuit()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    parser.add_argument('--n-p', type=int, default=10)
    args = parser.parse_args()
    circuit = build_circuit(args.n_p)
    circuit.to_file(args.output, format='kmb')
    print(f'{circuit.num_qubits} qubits, {circuit.operation_statistics().num_toffoli_like} Toffolis')


if __name__ == '__main__':
    main()
