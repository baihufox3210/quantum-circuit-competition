"""Build width-limited ANGLE_k XOR oracles using short prefix subtrees."""

from __future__ import annotations

import argparse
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


def build_compact_angle_circuit(delta: np.ndarray, brot: int, qubit_cap: int = 128, *,
                                measured_prefix: bool = False, gray_prefix: bool = False) -> km.Circuit:
    """Load delta[address] by traversing one low-address subtree at a time."""
    num_rows, batch_size = delta.shape
    address_bits = (num_rows - 1).bit_length()
    spare = qubit_cap - address_bits - batch_size * brot
    if address_bits < 1 or spare < 1:
        raise ValueError("The address, angle words and workspace must fit within the qubit cap.")
    # The prefix indicator stays live with one AND ancilla per suffix level.
    suffix_bits = min(spare - 1, address_bits - 1)
    prefix_bits = address_bits - suffix_bits

    builder = km.CircuitBuilder()
    selection = builder.create_quantum_register(address_bits, SELECTION_REGISTER)
    words = [builder.create_quantum_register(brot, word_register(j)) for j in range(batch_size)]
    target = km.array([q for word in words for q in word])
    prefix_match = builder.alloc_qubits(1)
    prefix_address = selection[suffix_bits:]
    bit_columns = (delta[:, :, None] >> np.arange(brot)) & 1
    row_targets = [
        km.array([target[int(i)] for i in np.flatnonzero(row)])
        for row in bit_columns.reshape(num_rows, -1)
    ]
    group_size = 1 << suffix_bits

    def prefix_and(prefix: int, operation, *, skip: int = 0) -> None:
        """Apply the final AND operation and release its clean workspace."""
        active_bits = [(i, q) for i, q in enumerate(prefix_address) if not (skip >> i) & 1]
        controls = [q for _, q in active_bits]
        zero_bits = km.array([q for i, q in active_bits if not (prefix >> i) & 1])
        builder.x(zero_bits)
        if len(controls) == 1:
            builder.cx(controls[0], prefix_match[0])
            builder.x(zero_bits)
            return
        chain = builder.alloc_qubits(len(controls) - 2) if len(controls) > 2 else ()
        left_controls = [controls[0], *chain]
        right_controls = controls[1:]
        for left, right, dest in zip(left_controls, right_controls, chain):
            builder.init_and(left, right, dest)
        operation(left_controls[-1], right_controls[-1], prefix_match[0])
        for step in reversed(range(len(chain))):
            builder.del_and(left_controls[step], right_controls[step], chain[step])
        if len(chain):
            builder.free(chain)
        builder.x(zero_bits)

    def visit(control, depth: int, start: int, end: int, work) -> None:
        if start >= num_rows:
            return
        if end - start == 1:
            if len(row_targets[start]):
                builder.cx(control, row_targets[start])
            return
        mid = (start + end) // 2
        bit = selection[depth - 1]
        ancilla = work[depth - 1]
        builder.x(bit)
        builder.init_and(control, bit, ancilla)
        builder.x(bit)
        visit(ancilla, depth - 1, start, mid, work)
        builder.cx(control, ancilla)
        visit(ancilla, depth - 1, mid, end, work)
        builder.del_and(control, bit, ancilla)

    def visit_subtree(match, start: int) -> None:
        work = builder.alloc_qubits(suffix_bits) if suffix_bits else ()
        visit(match, suffix_bits, start, start + group_size, work)
        if suffix_bits:
            builder.free(work)

    def visit_group(start: int) -> None:
        prefix = start // group_size
        if prefix_bits == 1:
            # With one prefix bit the prefix itself is the enable.
            match = prefix_address[0]
            if not prefix:
                builder.x(match)
        else:
            match = prefix_match[0]
            if measured_prefix:
                prefix_and(prefix, builder.init_and)
            else:
                builder.flip_if_equal(prefix_address, prefix, target=match)
        visit_subtree(match, start)
        if prefix_bits == 1:
            if not prefix:
                builder.x(match)
        else:
            if measured_prefix:
                prefix_and(prefix, builder.del_and)
            else:
                builder.flip_if_equal(prefix_address, prefix, target=match)

    if gray_prefix and prefix_bits > 1:
        # Adjacent Gray codes differ in one bit. XORing the two corresponding
        # match predicates is therefore one equality on all other prefix bits.
        previous = 0
        prefix_and(previous, builder.init_and)
        for step in range(1 << prefix_bits):
            prefix = step ^ (step >> 1)
            if step:
                prefix_and(prefix, builder.ccx, skip=prefix ^ previous)
            start = prefix * group_size
            if start < num_rows:
                visit_subtree(prefix_match[0], start)
            previous = prefix
        prefix_and(previous, builder.del_and)
    else:
        for start in range(0, num_rows, group_size):
            visit_group(start)

    builder.free(prefix_match)
    circuit = builder.finish_circuit()
    if circuit.num_qubits > qubit_cap:
        raise ValueError(f"Built circuit uses {circuit.num_qubits} qubits, above cap {qubit_cap}.")
    return circuit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("factorization", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--brot", type=int, default=12)
    parser.add_argument("--batch-size", type=int, default=9)
    prefix_modes = parser.add_mutually_exclusive_group()
    prefix_modes.add_argument("--measured-prefix", action="store_true",
                              help="Measurement-uncompute each prefix match after visiting its subtree.")
    prefix_modes.add_argument("--gray-prefix", action="store_true",
                              help="Reuse the match qubit across Gray-code prefix transitions.")
    args = parser.parse_args()
    words = load_angle_words(args.factorization)
    if not 1 <= args.brot <= 63 or np.any(words >= (1 << args.brot)):
        parser.error("angle words must fit within brot bits")
    circuits = [build_compact_angle_circuit(delta, args.brot, measured_prefix=args.measured_prefix,
                                            gray_prefix=args.gray_prefix)
                for delta in batch_deltas(words, args.batch_size)]
    paths = write_kmx_family(circuits, args.output, format="kmb")
    shutil.copyfile(args.factorization, args.output / "submission.npz")
    print(f"Wrote {len(paths)} circuits, max {max(c.num_qubits for c in circuits)} qubits, "
          f"{sum(c.operation_statistics().num_toffoli_like for c in circuits)} Toffolis per pass.")


if __name__ == "__main__":
    main()
