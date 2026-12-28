"""Check ANGLE circuits on arbitrary incoming angle words."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import kickmix as km
import numpy as np

from .example_submission.angle_k_reference_circuit import batch_deltas
from .scoreinfra.circuits import (
    InvalidCircuits,
    _check_state,
    load_circuits,
    recover_words_from_circuits,
    register_layout,
)


def validate_angle_xor(
    directory: Path, *, random_patterns: int = 16, seed: int = 20261228,
) -> dict[str, int | str]:
    """Exercise every address with zero, all-ones, unit and random target words."""
    if random_patterns < 0:
        raise ValueError("The number of random patterns must be nonnegative.")
    circuits = load_circuits(directory)
    layout = register_layout(circuits)
    with np.load(directory / "submission.npz", allow_pickle=False) as data:
        rank, bases, orbitals = data["U"].shape
    num_vectors = orbitals + rank * bases
    angle_words, _, _ = recover_words_from_circuits(
        circuits, num_vectors=num_vectors, num_angles=orbitals - 1,
        shots_per_address=4, seed=seed,
    )
    deltas = batch_deltas(angle_words, layout.batch_size)
    target = km.array([qubit for word in layout.words for qubit in word])
    bit_indices = np.arange(layout.brot)
    output_bits = (
        (deltas[:, :, :, None] >> bit_indices) & 1
    ).astype(bool).reshape(len(circuits), num_vectors, len(target)).transpose(0, 2, 1)
    input_patterns = len(target) + 2 + random_patterns
    rng = np.random.default_rng(seed)

    for first in range(0, input_patterns, 8):
        patterns = np.arange(first, min(first + 8, input_patterns))
        addresses = np.tile(np.arange(num_vectors), len(patterns))
        address_bits = ((addresses >> np.arange(len(layout.selection))[:, None]) & 1).astype(bool)
        initial = np.zeros((len(patterns), len(target), num_vectors), dtype=bool)
        initial[patterns == 1] = True
        basis_rows = np.flatnonzero((2 <= patterns) & (patterns < len(target) + 2))
        initial[basis_rows, patterns[basis_rows] - 2] = True
        random_rows = patterns >= len(target) + 2
        initial[random_rows] = rng.integers(
            0, 2, size=(int(random_rows.sum()), len(target), num_vectors), dtype=bool,
        )
        words_in = initial.transpose(1, 0, 2).reshape(len(target), -1)
        sim = km.Simulator(
            batch_size=len(addresses), seed=int(rng.integers(1 << 62)), debug_print=False,
        )
        for index, circuit in enumerate(circuits):
            sim.clear_for_shot()
            sim.write_across_shots(layout.selection, address_bits)
            sim.write_across_shots(target, words_in)
            sim.do(circuit)
            label = f"ANGLE_{index}"
            _check_state(sim, circuit, layout, address_bits, label)
            expected = words_in ^ np.tile(output_bits[index], len(patterns))
            different = np.any(sim.read_across_shots(target) != expected, axis=0)
            if different.any():
                shot = int(np.argmax(different))
                raise InvalidCircuits(
                    f"{label} failed XOR at address {addresses[shot]} "
                    f"with target pattern {patterns[shot // num_vectors]}"
                )
    return {
        "status": "PASS", "circuits": len(circuits), "addresses": num_vectors,
        "patterns_per_address": input_patterns,
        "verified_shots": len(circuits) * num_vectors * input_patterns,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--random-patterns", type=int, default=16)
    parser.add_argument("--seed", type=int, default=20261228)
    args = parser.parse_args()
    print(json.dumps(validate_angle_xor(
        args.directory, random_patterns=args.random_patterns, seed=args.seed,
    ), indent=2))


if __name__ == "__main__":
    main()
