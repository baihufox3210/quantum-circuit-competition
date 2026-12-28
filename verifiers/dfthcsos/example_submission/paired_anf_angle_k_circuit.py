"""Build full-XOR ANGLE oracles using paired terms in the algebraic normal form.

The mixed-product identity is described in wahyurahmaniar's QCC ANGLE
loader write-up. This implementation pairs low monomials directly and
calculates all pure correction terms from the table.
"""

from __future__ import annotations

import argparse
from collections.abc import Iterator
from contextlib import contextmanager, nullcontext
from pathlib import Path
import shutil

import kickmix as km
import numpy as np

from .angle_k_reference_circuit import (
    SELECTION_REGISTER,
    batch_deltas,
    load_angle_words,
    word_register,
    write_kmx_family,
)


def _mobius(values: np.ndarray, axis: int) -> None:
    """Convert truth values to Boolean polynomial coefficients, in place."""
    rows = np.swapaxes(values, axis, 0)
    indices = np.arange(len(rows))
    for bit in range((len(rows) - 1).bit_length()):
        selected = indices[(indices & (1 << bit)) != 0]
        rows[selected] ^= rows[selected ^ (1 << bit)]


def _dependent_columns(table: np.ndarray) -> list[tuple[int, list[int]]]:
    """Identify table columns that are XORs of earlier independent columns."""
    basis: dict[int, tuple[int, int]] = {}
    relations = []
    for index, packed in enumerate(np.packbits(table.T, axis=1)):
        value = int.from_bytes(packed.tobytes(), "little")
        sources = 0
        while value:
            pivot = value.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = (value, sources ^ (1 << index))
                break
            vector, indices = basis[pivot]
            value ^= vector
            sources ^= indices
        else:
            relations.append((index, [i for i in range(index) if sources & (1 << i)]))
    return relations


@contextmanager
def _monomial(builder: km.CircuitBuilder, address: km.array, mask: int) -> Iterator[km.q]:
    controls = [bit for i, bit in enumerate(address) if mask & (1 << i)]
    if len(controls) == 1:
        yield controls[0]
        return

    target = builder.alloc_qubits(1)

    def conjunction(erase: bool) -> None:
        work = builder.alloc_qubits(len(controls) - 2)
        steps = list(zip([controls[0], *work], controls[1:], [*work, target[0]]))
        for left, right, result in steps[:-1]:
            builder.init_and(left, right, result)
        finish = builder.del_and if erase else builder.init_and
        finish(*steps[-1])
        for left, right, result in reversed(steps[:-1]):
            builder.del_and(left, right, result)
        builder.free(work)

    conjunction(False)
    yield target[0]
    conjunction(True)
    builder.free(target)


@contextmanager
def _cached_monomials(
    builder: km.CircuitBuilder, address: km.array, stop: int,
) -> Iterator[dict[int, km.q]]:
    """Hold a prefix of monomials, computing each from an earlier one."""
    workspace = builder.alloc_qubits(stop - 1 - len(address))
    available = iter(workspace)
    monomials: dict[int, km.q] = {}
    steps = []
    for mask in range(1, stop):
        bit = mask & -mask
        rest = mask ^ bit
        if rest:
            result = next(available)
            left, right = monomials[bit], monomials[rest]
            builder.init_and(left, right, result)
            steps.append((left, right, result))
        else:
            result = address[bit.bit_length() - 1]
        monomials[mask] = result
    yield monomials
    for left, right, result in reversed(steps):
        builder.del_and(left, right, result)
    builder.free(workspace)


def build_paired_anf_circuit(
    delta: np.ndarray, brot: int, *, low_bits: int = 6, qubit_cap: int = 128,
    compress_outputs: bool = False,
) -> km.Circuit:
    """Return the full XOR oracle for one angle batch."""
    num_rows, batch_size = delta.shape
    address_bits = (num_rows - 1).bit_length()
    if not 1 <= low_bits < address_bits:
        raise ValueError("Split the address into two nonempty groups of bits.")
    high_bits = address_bits - low_bits
    low_size = 1 << low_bits
    # Valid high addresses are a contiguous prefix, closed under clearing bits.
    # Its Möbius transform therefore requires only the monomials in that prefix.
    # The polynomial extends the XOR operation to unused selection values.
    high_size = (num_rows + low_size - 1) // low_size
    width = batch_size * brot
    table = np.zeros((high_size * low_size, width), dtype=bool)
    table[:num_rows] = ((delta[:, :, None] >> np.arange(brot)) & 1).reshape(num_rows, width)
    relations = _dependent_columns(table) if compress_outputs else []
    for column, _ in relations:
        table[:, column] = False
    by_low = table.reshape(high_size, low_size, width)
    _mobius(by_low, axis=1)

    pure_high = by_low[:, 0].copy()
    pure_low = by_low[0].copy()
    pure_low[0] = False
    mixed = by_low ^ by_low[0]
    mixed[:, 0] = False
    mixed_anf = mixed.copy()
    _mobius(mixed_anf, axis=0)

    builder = km.CircuitBuilder()
    selection = builder.create_quantum_register(address_bits, SELECTION_REGISTER)
    registers = [builder.create_quantum_register(brot, word_register(j)) for j in range(batch_size)]
    target = km.array([qubit for register in registers for qubit in register])

    def change_output_basis(dependencies: list[tuple[int, list[int]]]) -> None:
        # The dependent columns receive the changes in the independent
        # columns. Conjugating by the CNOTs preserves the incoming words.
        for column, sources in dependencies:
            if sources:
                builder.cx(km.array([target[i] for i in sources]), target[column])

    change_output_basis(relations)
    lo, hi = selection[:low_bits], selection[low_bits:]

    def high_controls(column: np.ndarray) -> km.array:
        return km.array([high_monomials[int(mask)] for mask in np.flatnonzero(column) if mask])

    def toggle(controls: km.array, output: km.q) -> None:
        if len(controls):
            builder.cx(controls, output)

    def emit_pair(left_mask: int, right_mask: int) -> None:
        left_terms = mixed_anf[:, left_mask].copy()
        right_terms = mixed_anf[:, right_mask].copy() if right_mask else np.zeros_like(left_terms)
        pair_relations = _dependent_columns(
            np.concatenate((left_terms, right_terms))
        ) if compress_outputs else []
        for column, _ in pair_relations:
            left_terms[:, column] = right_terms[:, column] = False
        change_output_basis(pair_relations)
        if not right_mask:
            with low_monomial(left_mask) as low_control:
                for j in range(width):
                    controls = high_controls(left_terms[:, j])
                    if len(controls):
                        toggle(controls, mixing[0])
                        builder.ccx(mixing[0], low_control, target[j])
                        toggle(controls, mixing[0])
            change_output_basis(pair_relations)
            return
        high_correction = np.zeros_like(pure_high)
        low_correction = np.zeros(width, dtype=bool)
        with low_monomial(left_mask) as low_left, low_monomial(right_mask) as low_right:
            for j in range(width):
                left = high_controls(left_terms[:, j])
                right = high_controls(right_terms[:, j])
                if len(left) and len(right):
                    # The pure high and pure low products are loaded separately.
                    builder.cx(low_right, mixing[0])
                    builder.cx(low_left, mixing[1])
                    toggle(left, mixing[0])
                    toggle(right, mixing[1])
                    builder.ccx(mixing[0], mixing[1], target[j])
                    toggle(right, mixing[1])
                    toggle(left, mixing[0])
                    builder.cx(low_left, mixing[1])
                    builder.cx(low_right, mixing[0])
                    high_correction[:, j] = mixed[:, left_mask, j] & mixed[:, right_mask, j]
                    low_correction[j] = True
                elif len(left) or len(right):
                    controls, low_control = (left, low_left) if len(left) else (right, low_right)
                    toggle(controls, mixing[0])
                    builder.ccx(mixing[0], low_control, target[j])
                    toggle(controls, mixing[0])
        change_output_basis(pair_relations)
        for column, sources in pair_relations:
            if sources:
                high_correction[:, column] = np.bitwise_xor.reduce(high_correction[:, sources], axis=1)
                low_correction[column] = np.bitwise_xor.reduce(low_correction[sources])
        pure_high[:] ^= high_correction
        pure_low[left_mask | right_mask] ^= low_correction

    high_cache_size = high_size - 1 - high_bits
    low_cache_size = low_size - 1 - low_bits
    cache_low = address_bits + width + high_cache_size + low_cache_size + 2 <= qubit_cap
    low_cache = _cached_monomials(builder, lo, low_size) if cache_low else nullcontext(None)
    with low_cache as low_monomials:
        def low_monomial(mask: int):
            if low_monomials is not None:
                return nullcontext(low_monomials[mask])
            return _monomial(builder, lo, mask)

        with _cached_monomials(builder, hi, high_size) as high_monomials:
            # Pair the final nonzero mask with the zero mixed term.
            low_masks = list(range(1, low_size)) + [0]
            mixing = builder.alloc_qubits(2)
            for left_mask, right_mask in zip(low_masks[::2], low_masks[1::2]):
                emit_pair(left_mask, right_mask)
            builder.free(mixing)
            _mobius(pure_high, axis=0)
            for j in range(width):
                if pure_high[0, j]:
                    builder.x(target[j])
                toggle(high_controls(pure_high[:, j]), target[j])

        if low_monomials is not None:
            for mask, control in low_monomials.items():
                outputs = km.array([target[int(j)] for j in np.flatnonzero(pure_low[mask])])
                if len(outputs):
                    builder.cx(control, outputs)
        else:
            _mobius(pure_low, axis=0)
            with builder.unary_iteration(lo) as cursor:
                for value, match in cursor:
                    outputs = km.array([target[int(j)] for j in np.flatnonzero(pure_low[value])])
                    if len(outputs):
                        builder.cx(match, outputs)

    change_output_basis(relations)
    circuit = builder.finish_circuit()
    if circuit.num_qubits > qubit_cap:
        raise ValueError(f"Built circuit uses {circuit.num_qubits} qubits, above cap {qubit_cap}.")
    return circuit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("factorization", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--brot", type=int, default=10)
    parser.add_argument("--batch-size", type=int, default=5)
    parser.add_argument("--low-bits", type=int, default=6)
    parser.add_argument("--compress-outputs", action="store_true")
    args = parser.parse_args()
    words = load_angle_words(args.factorization)
    if not 1 <= args.brot <= 63 or np.any(words >= (1 << args.brot)):
        parser.error("angle words must fit within brot bits")
    circuits = [
        build_paired_anf_circuit(delta, args.brot, low_bits=args.low_bits,
                                 compress_outputs=args.compress_outputs)
        for delta in batch_deltas(words, args.batch_size)
    ]
    write_kmx_family(circuits, args.output, format="kmb")
    shutil.copyfile(args.factorization, args.output / "submission.npz")
    print(f"Wrote {len(circuits)} circuits, max {max(c.num_qubits for c in circuits)} qubits, "
          f"{sum(c.operation_statistics().num_toffoli_like for c in circuits)} Toffolis per pass.")


if __name__ == "__main__":
    main()
