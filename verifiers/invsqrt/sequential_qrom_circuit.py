"""InvSqrt phase with a shared curvature and accumulator register."""

from __future__ import annotations

import argparse

import kickmix as km
import numpy as np

from .nr_reference_circuit import _add_row
from .phase_split_quadratic_circuit import (
    EXPONENT_BITS,
    INTERVAL_BITS,
    MANTISSA_BITS,
    SCALES,
    _coefficient_table,
    _normalize,
    _normalize_measured,
    _phase,
    _truncated_product,
)


LINEAR_INTERVAL_BITS = 11


def _linear_table() -> list[list[int]]:
    """Fit a secant slope and center the constant after arithmetic truncation."""
    count = 1 << LINEAR_INTERVAL_BITS
    offsets = np.arange(1 << (MANTISSA_BITS - LINEAR_INTERVAL_BITS), dtype=np.int64)
    fractions = offsets / 2**MANTISSA_BITS
    constant_scale, slope_scale = SCALES[:2]
    table = []
    for parity in range(2):
        factor = 2 ** (-parity / 2)
        for index in range(count):
            left = 1 + index / count
            exact = factor * 2**constant_scale / np.sqrt(left + fractions)
            slope = round(
                count * factor * 2**slope_scale
                * (left**-0.5 - (left + 1 / count)**-0.5)
            )
            products = np.zeros_like(offsets)
            for bit in range(LINEAR_INTERVAL_BITS + 1, MANTISSA_BITS + 1):
                row = slope >> (bit - constant_scale + slope_scale)
                products += ((offsets >> (MANTISSA_BITS - bit)) & 1) * row
            constants = exact + products
            table.append([round(float((constants.max() + constants.min()) / 2)), slope])
    return table


def _load(
    builder: km.CircuitBuilder,
    address: km.array,
    *columns: tuple[list[int], km.array],
) -> None:
    with builder.unary_iteration(address) as cursor:
        for index, selected in cursor:
            for values, target in columns:
                builder.gf2_iadd(values[index], target=target, control=selected)


def _update_accumulator(
    builder: km.CircuitBuilder,
    x: km.array,
    slope: km.array,
    accumulator: km.array,
    *,
    interval_bits: int,
    inverse: bool,
) -> None:
    scratch = builder.alloc_qubits(len(accumulator))
    bits = range(interval_bits + 1, MANTISSA_BITS + 1)
    for bit in reversed(bits) if inverse else bits:
        dropped = bit - (SCALES[0] - SCALES[1])
        if dropped < len(slope):
            terms = list(zip(slope[dropped:], range(len(slope) - dropped)))
            _add_row(
                builder, inverse, x[MANTISSA_BITS - bit], terms,
                accumulator, scratch, subtract=True,
            )
    builder.free(scratch)


def build_circuit(
    *,
    measured_normalization: bool = False,
    curvature_bits: int = SCALES[2],
    linear_only: bool = False,
) -> km.Circuit:
    """Evaluate a centered interpolant with one shifted phase."""
    builder = km.CircuitBuilder()
    x = builder.create_quantum_register(MANTISSA_BITS + 1, name='x')
    shift = builder.alloc_qubits(EXPONENT_BITS.bit_length())
    parity = builder.alloc_qubits(1)
    normalize = _normalize_measured if measured_normalization else _normalize
    normalize(builder, False, x, shift)
    builder.cx(x[-1:], parity)
    builder.x(parity)
    builder.left_rotate(x, 1, control=parity[0])
    builder.x(parity)

    interval_bits = LINEAR_INTERVAL_BITS if linear_only else INTERVAL_BITS
    address = x[-interval_bits - 1:-1] + parity
    scales = (*SCALES[:2], curvature_bits)
    table = _linear_table() if linear_only else _coefficient_table(scales)
    constants = [row[0] for row in table]
    slopes = [row[1] for row in table]
    accumulator = builder.alloc_qubits(max(constants).bit_length())
    slope = builder.alloc_qubits(max(slopes).bit_length())

    if linear_only:
        _load(builder, address, (constants, accumulator), (slopes, slope))
    else:
        curvatures = [row[2] for row in table]
        curvature = accumulator[:max(curvatures).bit_length()]
        _load(builder, address, (slopes, slope), (curvatures, curvature))
        _update_slope(builder, x, curvature, slope, curvature_bits, inverse=False)
        builder.del_lookup(table=curvatures, address=address, target=curvature)
        _load(builder, address, (constants, accumulator))

    _update_accumulator(builder, x, slope, accumulator, interval_bits=interval_bits, inverse=False)
    _phase(builder, accumulator, shift, negative=False)
    _update_accumulator(builder, x, slope, accumulator, interval_bits=interval_bits, inverse=True)

    if linear_only:
        _load(builder, address, (constants, accumulator), (slopes, slope))
    else:
        builder.del_lookup(table=constants, address=address, target=accumulator)
        _load(builder, address, (curvatures, curvature))
        _update_slope(builder, x, curvature, slope, curvature_bits, inverse=True)
        builder.del_lookup(table=curvatures, address=address, target=curvature)
        builder.del_lookup(table=slopes, address=address, target=slope)
    builder.free(accumulator)
    builder.free(slope)

    builder.x(parity)
    builder.right_rotate(x, 1, control=parity[0])
    builder.x(parity)
    builder.cx(x[-1:], parity)
    builder.free(parity)
    normalize(builder, True, x, shift)
    builder.free(shift)
    return builder.finish_circuit()


def _update_slope(
    builder: km.CircuitBuilder,
    x: km.array,
    curvature: km.array,
    slope: km.array,
    curvature_bits: int,
    *,
    inverse: bool,
) -> None:
    # The inner product is tiny, but ordinary binary subtraction can borrow
    # through the full slope word.
    scratch = builder.alloc_qubits(len(slope))
    _truncated_product(
        builder, x, curvature, slope, scratch,
        scale_delta=SCALES[1] - curvature_bits, inverse=inverse, clean_target=False,
    )
    builder.free(scratch)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    parser.add_argument('--measured-normalization', action='store_true')
    parser.add_argument('--curvature-bits', type=int, choices=(8, 9), default=SCALES[2])
    parser.add_argument('--linear-only', action='store_true',
                        help='Use a denser piecewise-linear table.')
    args = parser.parse_args()
    circuit = build_circuit(measured_normalization=args.measured_normalization,
                            curvature_bits=args.curvature_bits, linear_only=args.linear_only)
    circuit.to_file(args.output, format='kmb')
    stats = circuit.operation_statistics()
    print(f'{circuit.num_qubits} qubits, {stats.num_toffoli_like} Toffolis')


if __name__ == '__main__':
    main()
