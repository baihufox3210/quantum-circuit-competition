"""Sequential QROM-based piecewise-linear InvSqrt phase circuit.

Instead of loading c0, c1, c2 in parallel registers as phase_split_quadratic_circuit.py does,
this circuit loads coefficients sequentially into a shared accumulator and temp register,
saving ~50-60 qubits. Uses linear interpolation (degree-1 Horner: c0 - delta*c1) with more
intervals (INTERVAL_BITS=10 for 1024 intervals, up from 8 for 256 in the quadratic version)
to maintain the required ~2^-24 relative precision.

Architecture (mirrors phase_split_quadratic_circuit with c2 dropped):
  1. Normalize x → {x_norm, shift}. x_norm / 2^(2n_p) ∈ [1, 4).
  2. Parity extraction: parity=0 when MSB=1 (original [2,4)), parity=1 when MSB=0 (original [1,2)).
     Rotate [1,2) half up by 1 → uniform [2,4) mantissa for addressing.
  3. Address = top INTERVAL_BITS fraction bits + parity bit.
  4. Load c0 → accumulator via QROM (unary iteration on address).
  5. Load c1 → temp register via same QROM scheme.
  6. Horner: accumulator -= truncated(c1 * delta), where delta is the low mantissa bits.
  7. Phase by accumulator + EXPONENT_BITS padding, with bitwise Z_POW after CSWAP shifts.
  8. Uncompute in reverse.

Eliminated vs phase_split_quadratic_circuit:
  - Separate c1 register (~23 qubits): replaced by shared temp.
  - Separate c2 register (~9 qubits): entirely removed (linear only).
  - Correction register (~19 qubits): eliminated (no second phase call).
  - Second _phase() call: eliminated.
  - Packed/unpacked coefficient split: simplified.

Key trade-off: 4× more intervals (1024 vs 256) to maintain precision with linear interpolation.
The QROM cost increases linearly in address width, but the qubit savings dominate.
"""

from __future__ import annotations

import argparse

import kickmix as km
import numpy as np
from fractions import Fraction
from numpy.polynomial import Chebyshev, Polynomial

from verifiers.invsqrt.verify_submission_invsqrt import ProblemSpecInvSqrt, reference_values
from verifiers.invsqrt.nr_centered_circuit import _normalize

# Competition instance: n_p = 10, width = 22.
EXPONENT_BITS = 10
MANTISSA_BITS = 21
INTERVAL_BITS = 10  # 1024 intervals (4× the quadratic circuit's 256).
SCALES = (28, 23)  # c0: 28 fractional bits, c1: 23 fractional bits.
FRACTION_BITS = SCALES[0] + EXPONENT_BITS  # 38 fractional bits for phase output.


def _coefficient_table(scales: tuple[int, int] = SCALES) -> list[list[int]]:
    """Generate centered linear coefficients for each interval × parity.

    Mirrors phase_split_quadratic_circuit._coefficient_table but with degree-1
    (linear) Chebyshev interpolants instead of degree-2 (quadratic).

    The mantissa after normalization and parity rotation is uniformly in [2, 4).
    The table has 2 * 2^INTERVAL_BITS entries indexed by the top INTERVAL_BITS
    fraction bits plus the parity bit.

    left = 1 + index/interval_count covers [1, 2), matching the fraction that
    remains after dividing the [2, 4) mantissa by 2.  The parity factor
    (1 or 1/sqrt(2)) is baked into the target function.

    Each c0 is centered to minimize the worst-case error from truncated
    fixed-point Horner evaluation.
    """
    interval_count = 1 << INTERVAL_BITS
    interval_width = 1 / interval_count
    offset_count = 1 << (MANTISSA_BITS - INTERVAL_BITS)
    offsets = np.arange(offset_count, dtype=np.int64)

    def multiply_rows(operand: int, scale_delta: int) -> np.ndarray:
        """Compute sum_{bit} bit_of_offset * (operand << (scale_delta - bit))."""
        product = np.zeros_like(offsets)
        for bit in range(INTERVAL_BITS + 1, MANTISSA_BITS + 1):
            shift = scale_delta - bit
            row = operand << shift if shift >= 0 else operand >> -shift
            product += ((offsets >> (MANTISSA_BITS - bit)) & 1) * row
        return product

    table = []
    for parity in range(2):
        factor = 2 ** (-parity / 2)  # 1 or 1/sqrt(2).
        for index in range(interval_count):
            left = 1 + index * interval_width
            # Linear Chebyshev interpolant on [left, left + interval_width].
            poly = Chebyshev.interpolate(
                lambda delta: factor * (left + delta) ** -0.5,
                1,
                domain=[0, interval_width],
            ).convert(kind=Polynomial)

            c0 = round(abs(float(poly.coef[0])) * 2**scales[0])
            c1 = round(abs(float(poly.coef[1])) * 2**scales[1])

            # Center c0 so that the error from truncated Horner is symmetric.
            correction = multiply_rows(c1, scales[0] - scales[1])
            exact = (2**scales[0] * factor
                     / np.sqrt(left + offsets / 2**MANTISSA_BITS))
            error = c0 - correction - exact
            c0 -= round(float((error.min() + error.max()) / 2))

            table.append([c0, c1])

    return table


def _pack_column(
    table: list[list[int]],
    widths: list[int],
    col: int,
) -> list[int]:
    """Extract a single coefficient column from the table."""
    result = []
    shift_before = sum(widths[:col])
    mask = (1 << widths[col]) - 1
    for row in table:
        result.append((row[col] & mask))
    return result


def _phase_shifted(
    builder: km.CircuitBuilder,
    value: km.array,
    shift: km.array,
    *,
    negative: bool,
) -> None:
    """Apply Z_POW per bit of `value` after applying exponent shift via CSWAPs.

    Mirrors _phase() from phase_split_quadratic_circuit.py. The shift register
    encodes the unary exponent shift in binary. We conditionally swap bits of
    `value` upward by distances 1, 2, 4, 8, apply Z_POW to the result, and swap back.
    """
    padding = builder.alloc_qubits(EXPONENT_BITS)
    word = value + padding
    swaps = []
    for index, control in enumerate(shift):
        distance = 1 << index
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


def _add_row(
    builder: km.CircuitBuilder,
    inverse: bool,
    control: km.q,
    terms: list[tuple[km.q, int]],
    target: km.array,
    scratch: km.array,
    *,
    subtract: bool = False,
) -> None:
    """Conditional addition: target ±= control * sum(2^index source).

    Mirrors nr_reference_circuit._add_row. ANDs control with each source into
    scratch (aligned by index), adds/subtracts the scratch slice to target,
    and uncomputes the ANDs by measurement (del_and).
    """
    sources = km.array([q for q, _ in terms])
    products = km.array([scratch[i] for _, i in terms])
    low = min(i for _, i in terms)
    builder.init_and(control, sources, products)
    if subtract != inverse:
        builder.isub(scratch[low:len(target)], target=target[low:])
    else:
        builder.iadd(scratch[low:len(target)], target=target[low:])
    builder.del_and(control, sources, products)


def _horner_linear(
    builder: km.CircuitBuilder,
    inverse: bool,
    x: km.array,
    c1: km.array,
    accumulator: km.array,
    scratch: km.array,
    *,
    scale_delta: int,
) -> None:
    """Compute accumulator -= sum_{bit} bit_of_delta * c1 (or += on inverse).

    For each bit of delta (the low MANTISSA_BITS - INTERVAL_BITS bits of
    the mantissa after the interval address), we conditionally add/subtract a
    shifted copy of c1. Column truncation drops bits that fall below the
    accumulator's LSB.

    The delta bits are x[0] through x[MANTISSA_BITS - INTERVAL_BITS - 1],
    i.e., the bits below the INTERVAL_BITS address and the always-1 MSB.
    """
    for bit in range(INTERVAL_BITS + 1, MANTISSA_BITS + 1):
        shift = scale_delta - bit
        terms = [
            (c1[i], i + shift)
            for i in range(max(0, -shift), min(len(c1), len(accumulator) - shift))
        ]
        if terms:
            control = x[MANTISSA_BITS - bit]
            _add_row(
                builder, inverse, control, terms, accumulator, scratch,
                subtract=True,
            )


def build_circuit() -> km.Circuit:
    """Construct the sequential QROM InvSqrt circuit (target: 36-50 qubits)."""
    builder = km.CircuitBuilder()
    x = builder.create_quantum_register(MANTISSA_BITS + 1, name='x')  # 22 qubits.
    shift = builder.alloc_qubits(EXPONENT_BITS.bit_length())  # 4 qubits.

    # --- 1. Normalize ---
    _normalize(builder, False, x, shift)

    # --- 2. Parity extraction and mantissa alignment ---
    # After normalization, x_norm / 2^(2 n_p) ∈ [1, 4). The top bit (x[-1])
    # is 1 when the original mantissa was in [2, 4); it's 0 when in [1, 2).
    # parity = NOT(x[-1]) = 1 for [1, 2) → we rotate up by 1.
    # The rotated mantissa is uniformly in [2, 4) for addressing.
    parity = builder.alloc_qubits(1)
    builder.cx(x[-1:], parity)
    builder.x(parity)
    builder.left_rotate(x, 1, control=parity[0])
    builder.x(parity)
    # address = INTERVAL_BITS fraction bits of the rotated [2,4) mantissa + parity.
    # The mantissa binary is 1x.xxxx...; the address uses the fractional x bits.
    address = x[-INTERVAL_BITS - 1:-1] + parity

    # --- 3. Coefficient table and register allocation ---
    table = _coefficient_table()
    widths = [max(column).bit_length() for column in zip(*table)]

    # Accumulator: holds c0, then the Horner result.
    accumulator = builder.alloc_qubits(widths[0])
    # Temp: holds c1 during Horner.
    temp = builder.alloc_qubits(widths[1])
    # Scratch: for _add_row temporary AND products, must span accumulator width.
    scratch = builder.alloc_qubits(widths[0])

    # Packed coefficients for QROM loading.
    packed_c0 = _pack_column(table, widths, 0)
    packed_c1 = _pack_column(table, widths, 1)

    # --- 4. Compute: load coefficients, evaluate Horner ---
    with builder.mark('compute_inv_sqrt'):
        # 4a. Load c0 into accumulator.
        with builder.unary_iteration(address) as cursor:
            for index, selected in cursor:
                builder.gf2_iadd(packed_c0[index], target=accumulator, control=selected)

        # 4b. Load c1 into temp.
        with builder.unary_iteration(address) as cursor:
            for index, selected in cursor:
                builder.gf2_iadd(packed_c1[index], target=temp, control=selected)

        # 4c. Horner: accumulator -= c1 * delta (truncated).
        _horner_linear(
            builder, False, x, temp, accumulator, scratch,
            scale_delta=SCALES[0] - SCALES[1],
        )

    # --- 5. Phase ---
    _phase_shifted(builder, accumulator, shift, negative=False)

    # --- 6. Uncompute ---
    with builder.mark('uncompute_inv_sqrt'):
        # 6a. Reverse Horner.
        _horner_linear(
            builder, True, x, temp, accumulator, scratch,
            scale_delta=SCALES[0] - SCALES[1],
        )

        # 6b. Unload c1 (XOR again = zero it).
        with builder.unary_iteration(address) as cursor:
            for index, selected in cursor:
                builder.gf2_iadd(packed_c1[index], target=temp, control=selected)
        builder.free(temp)

        # 6c. Unload c0.
        with builder.unary_iteration(address) as cursor:
            for index, selected in cursor:
                builder.gf2_iadd(packed_c0[index], target=accumulator, control=selected)
        builder.free(accumulator)

    builder.free(scratch)

    # --- 7. Undo parity rotation ---
    builder.x(parity)
    builder.right_rotate(x, 1, control=parity[0])
    builder.x(parity)
    builder.cx(x[-1:], parity)
    builder.free(parity)

    # --- 8. Unnormalize ---
    _normalize(builder, True, x, shift)
    builder.free(shift)

    return builder.finish_circuit()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', help='Path to write the .kmb circuit file.')
    args = parser.parse_args()
    circuit = build_circuit()
    circuit.to_file(args.output, format='kmb')
    stats = circuit.operation_statistics()
    print(f'{circuit.num_qubits} qubits, {stats.num_toffoli_like} Toffolis')


if __name__ == '__main__':
    main()
