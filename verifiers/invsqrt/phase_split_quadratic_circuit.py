"""Piecewise quadratic InvSqrt phase with a separate correction phase.

Normalize the mantissa to [1, 2) and select coefficients using its leading
fractional bits and the exponent parity. Phase by the constant coefficient
and release its register before evaluating and phasing by the correction.
"""

from __future__ import annotations

import argparse
from fractions import Fraction

import kickmix as km
import numpy as np
from numpy.polynomial import Chebyshev, Polynomial

from .nr_centered_circuit import _normalize
from .nr_reference_circuit import _add_row
from ..zero_flag import prepare_zero_flag, release_zero_flag, zero_flag


EXPONENT_BITS = 10
MANTISSA_BITS = 21
INTERVAL_BITS = 8
SCALES = (28, 20, 9)
FRACTION_BITS = SCALES[0] + EXPONENT_BITS
RIPPLE_TAIL_BITS = 8


def _coefficient_table(scales: tuple[int, int, int] = SCALES) -> list[list[int]]:
    """Quantize each interpolant and center the error from truncated products."""
    interval_count = 1 << INTERVAL_BITS
    interval_width = 1 / interval_count
    offsets = np.arange(1 << (MANTISSA_BITS - INTERVAL_BITS), dtype=np.int64)

    def multiply_rows(operand: int | np.ndarray, scale_delta: int) -> np.ndarray:
        product = np.zeros_like(offsets)
        for bit in range(INTERVAL_BITS + 1, MANTISSA_BITS + 1):
            shift = scale_delta - bit
            row = operand << shift if shift >= 0 else operand >> -shift
            product += ((offsets >> (MANTISSA_BITS - bit)) & 1) * row
        return product

    table = []
    for parity in range(2):
        factor = 2 ** (-parity / 2)
        for index in range(interval_count):
            left = 1 + index * interval_width
            poly = Chebyshev.interpolate(
                lambda delta: factor * (left + delta) ** -0.5,
                2,
                domain=[0, interval_width],
            ).convert(kind=Polynomial)
            c0, c1, c2 = [
                round(abs(float(coefficient)) * 2**scale)
                for coefficient, scale in zip(poly.coef, scales)
            ]
            slope = c1 - multiply_rows(c2, scales[1] - scales[2])
            correction = multiply_rows(slope, scales[0] - scales[1])
            exact = 2**scales[0] * factor / np.sqrt(left + offsets / 2**MANTISSA_BITS)
            error = c0 - correction - exact
            c0 -= round(float((error.min() + error.max()) / 2))
            table.append([c0, c1, c2])
    return table


def _pack_coefficients(
    table: list[list[int]], widths: list[int], first: int, stop: int,
) -> list[int]:
    packed = []
    for coefficients in table:
        value = 0
        shift = 0
        for column in range(first, stop):
            value |= coefficients[column] << shift
            shift += widths[column]
        packed.append(value)
    return packed


def _phase(
    builder: km.CircuitBuilder,
    value: km.array,
    shift: km.array,
    *,
    negative: bool,
) -> None:
    """Apply the exponent shift only where the value can have nonzero bits."""
    padding = builder.alloc_qubits(EXPONENT_BITS)
    word = value + padding
    swaps = []
    for index, control in enumerate(shift):
        distance = 1 << index
        # A smaller shift can expand the support by at most distance - 1.
        # With shift[3] set, the lower bits represent at most 10 - 8.
        lower_shift_limit = min(distance - 1, EXPONENT_BITS - distance)
        stop = len(value) + lower_shift_limit
        for i in reversed(range(stop)):
            builder.cswap(control, word[i], word[i + distance])
        swaps.append((control, distance, stop))

    sign = -1 if negative else 1
    for i, qubit in enumerate(word[:FRACTION_BITS]):
        builder.z_pow(qubit, sign * Fraction(2) ** (i - FRACTION_BITS + 1))

    for control, distance, stop in reversed(swaps):
        for i in range(stop):
            builder.cswap(control, word[i], word[i + distance])
    builder.free(padding)


def _controlled_ripple_row(
    builder: km.CircuitBuilder,
    control: km.q,
    terms: list[tuple[km.q, int]],
    target: km.array,
    *,
    inverse: bool,
) -> None:
    """Use an in-place carry prefix followed by a small temporary-product adder.

    The prefix computes carries unconditionally and conditions the sum bits
    during their erasure. It uses the majority and unmajority steps from
    Cuccaro et al. (quant-ph/0410184).
    """
    low = terms[0][1]
    source = km.array([qubit for qubit, _ in terms])
    accumulator = target[low:]
    tail_width = min(RIPPLE_TAIL_BITS, len(accumulator) - 2)
    if tail_width < 4:
        tail_width = 0
    prefix_width = len(accumulator) - (tail_width or 1)
    needed_addends = prefix_width if tail_width else len(accumulator)
    padding = builder.alloc_qubits(max(0, needed_addends - len(source)))
    addends = source + padding
    first_carry = builder.alloc_qubits(1)
    if inverse:
        builder.x(accumulator)

    builder.init_and(addends[0], accumulator[0], first_carry[0])
    carries = first_carry + addends[1:prefix_width]
    for i in range(1, prefix_width):
        carry = carries[i - 1]
        builder.cx(addends[i], accumulator[i])
        builder.cx(addends[i], carry)
        builder.ccx(accumulator[i], carry, addends[i])

    if tail_width:
        products = builder.alloc_qubits(tail_width + 1)
        sentinel = builder.alloc_qubits(1)
        tail_addends = carries[-1:] + addends[prefix_width:]
        used_products = products[:len(tail_addends)]
        builder.init_and(control, tail_addends, used_products)
        # The low bit starts at 1 so that adding products[0] propagates
        # the incoming carry directly into the tail of the accumulator.
        builder.x(sentinel)
        builder.iadd(products, target=sentinel + accumulator[prefix_width:])
        builder.cx(products[0], sentinel[0])
        builder.x(sentinel)
        builder.del_and(control, tail_addends, used_products)
        builder.free(sentinel)
        builder.free(products)
    else:
        builder.cx(carries[-1], addends[-1])
        builder.ccx(control, addends[-1], accumulator[-1])
        builder.cx(carries[-1], addends[-1])

    for i in reversed(range(1, prefix_width)):
        carry = carries[i - 1]
        builder.ccx(accumulator[i], carry, addends[i])
        builder.cx(addends[i], carry)
        builder.cx(addends[i], accumulator[i])
        builder.cx(carry, addends[i])
        builder.ccx(control, addends[i], accumulator[i])
        builder.cx(carry, addends[i])

    builder.del_and(addends[0], accumulator[0], first_carry[0])
    builder.ccx(control, addends[0], accumulator[0])
    if inverse:
        builder.x(accumulator)
    builder.free(first_carry)
    builder.free(padding)


def _truncated_product(
    builder: km.CircuitBuilder,
    x: km.array,
    operand: km.array,
    target: km.array,
    scratch: km.array,
    *,
    scale_delta: int,
    inverse: bool,
    clean_target: bool,
    compact_carry: bool = False,
) -> None:
    """Add the correction into zero, or subtract the inner product in Horner form."""
    rows = []
    bound = 0
    operand_bound = (1 << len(operand)) - 1
    for bit in reversed(range(INTERVAL_BITS + 1, MANTISSA_BITS + 1)):
        shift = scale_delta - bit
        terms = [
            (operand[i], i + shift)
            for i in range(max(0, -shift), min(len(operand), len(target) - shift))
        ]
        if not terms:
            continue
        control = x[MANTISSA_BITS - bit]
        row_bound = operand_bound << shift if shift >= 0 else operand_bound >> -shift
        bound += row_bound
        width = bound.bit_length() if clean_target else len(target)
        rows.append((control, terms, width))

    order = reversed(range(len(rows))) if inverse else range(len(rows))
    for index in order:
        control, terms, width = rows[index]
        if clean_target and index == 0:
            sources = km.array([source for source, _ in terms])
            targets = km.array([target[i] for _, i in terms])
            operation = builder.del_and if inverse else builder.init_and
            operation(control, sources, targets)
        elif compact_carry:
            _controlled_ripple_row(builder, control, terms, target[:width], inverse=inverse)
        else:
            _add_row(
                builder, inverse, control, terms, target[:width], scratch,
                subtract=not clean_target,
            )


def _normalize_measured(builder: km.CircuitBuilder, inverse: bool,
                        x: km.array, shift: km.array) -> None:
    """Erase leading-zero flags with phase correction after undoing each rotation."""
    order = range(len(shift)) if inverse else reversed(range(len(shift)))
    for bit in order:
        width = 2 << bit
        if inverse:
            builder.right_rotate(x, width, control=shift[bit])
        leading = x[-width:]
        workspace = prepare_zero_flag(builder, leading)
        zero_flag(builder, leading, shift[bit], workspace, erase=inverse)
        release_zero_flag(builder, leading, workspace)
        if not inverse:
            builder.left_rotate(x, width, control=shift[bit])


def build_circuit(*, measured_normalization: bool = False,
                  curvature_bits: int = SCALES[2], compact_carry: bool = False) -> km.Circuit:
    """Construct the submitted circuit for the 22-bit benchmark."""
    builder = km.CircuitBuilder()
    x = builder.create_quantum_register(MANTISSA_BITS + 1, name='x')
    shift = builder.alloc_qubits(EXPONENT_BITS.bit_length())
    parity = builder.alloc_qubits(1)
    normalize = _normalize_measured if measured_normalization else _normalize
    normalize(builder, False, x, shift)

    # The radix-4 mantissa belongs to [1, 4). Align its leading bit by moving
    # the [1, 2) half up one place. The parity bit selects the 1/sqrt(2) factor.
    builder.cx(x[-1:], parity)
    builder.x(parity)
    builder.left_rotate(x, 1, control=parity[0])
    builder.x(parity)
    address = x[-INTERVAL_BITS - 1:-1] + parity

    scales = (*SCALES[:2], curvature_bits)
    table = _coefficient_table(scales)
    widths = [max(column).bit_length() for column in zip(*table)]
    # Bias the low part of c1 upward and the high part downward by one
    # unit of the split. The low part can absorb the full inner product.
    largest_c2 = max(row[2] for row in table)
    low_product_bound = sum(
        largest_c2 << shift if shift >= 0 else largest_c2 >> -shift
        for shift in (scales[1] - scales[2] - bit
                      for bit in range(INTERVAL_BITS + 1, MANTISSA_BITS + 1))
    )
    carry_position = low_product_bound.bit_length()
    for row in table:
        high, low = divmod(row[1], 1 << carry_position)
        row[1] = ((2 * high - 1) << carry_position) | low
    widths[1] += 1
    c0, c1, c2 = [builder.alloc_qubits(width) for width in widths]
    low_slope = c1[:carry_position + 1]
    slope_high = c1[carry_position + 1:]
    slope_carry = c1[carry_position]
    slope = c1[:carry_position] + slope_high
    packed = _pack_coefficients(table, widths, 0, 3)
    target = c0 + c1 + c2
    with builder.unary_iteration(address) as cursor:
        for index, selected in cursor:
            builder.gf2_iadd(packed[index], target=target, control=selected)

    _phase(builder, c0, shift, negative=False)
    builder.del_lookup(table=_pack_coefficients(table, widths, 0, 1), address=address, target=c0)
    builder.free(c0)

    def update_slope(inverse: bool) -> None:
        scratch = builder.alloc_qubits(len(low_slope))
        _truncated_product(
            builder, x, c2, low_slope, scratch,
            scale_delta=scales[1] - scales[2], inverse=inverse, clean_target=False,
        )
        builder.free(scratch)

    def update_correction(correction: km.array, inverse: bool) -> None:
        scratch = builder.alloc_qubits(0 if compact_carry else len(correction))
        _truncated_product(
            builder, x, slope, correction, scratch,
            scale_delta=SCALES[0] - SCALES[1], inverse=inverse, clean_target=True,
            compact_carry=compact_carry,
        )
        builder.free(scratch)

    update_slope(False)
    builder.iadd(1, target=slope_high, control=slope_carry)
    # The correction is below 2**(-INTERVAL_BITS-1) before scaling.
    correction = builder.alloc_qubits(SCALES[0] - INTERVAL_BITS - 1)
    update_correction(correction, False)
    _phase(builder, correction, shift, negative=True)
    update_correction(correction, True)
    builder.free(correction)
    builder.isub(1, target=slope_high, control=slope_carry)
    update_slope(True)
    builder.del_lookup(
        table=_pack_coefficients(table, widths, 1, 3), address=address, target=c1 + c2,
    )
    builder.free(c1)
    builder.free(c2)

    builder.x(parity)
    builder.right_rotate(x, 1, control=parity[0])
    builder.x(parity)
    builder.cx(x[-1:], parity)
    builder.free(parity)
    normalize(builder, True, x, shift)
    builder.free(shift)
    return builder.finish_circuit()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    parser.add_argument('--measured-normalization', action='store_true')
    parser.add_argument('--curvature-bits', type=int, choices=(8, 9), default=SCALES[2])
    parser.add_argument('--compact-carry', action='store_true')
    args = parser.parse_args()
    circuit = build_circuit(measured_normalization=args.measured_normalization,
                            curvature_bits=args.curvature_bits, compact_carry=args.compact_carry)
    circuit.to_file(args.output, format='kmb')
    print(f'{circuit.num_qubits} qubits, {circuit.operation_statistics().num_toffoli_like} Toffolis')


if __name__ == '__main__':
    main()
