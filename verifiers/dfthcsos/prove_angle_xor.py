"""Prove the ANGLE XOR contract for a directory containing submission.npz.

Run with `python -m verifiers.dfthcsos.prove_angle_xor DIRECTORY`. The reference
is the archived angle_words table, including zero padding in the final batch.
This checks the circuit action on valid addresses. Use the official verifier
separately for chemistry accuracy, resource limits and scoring.

Each qubit and the phase exponent are Boolean polynomials in the incoming
target bits and independent HMR outcomes. Each coefficient is a bitset over
all valid addresses. Square-free monomials form a basis of Boolean functions,
so equality of the sparse coefficients proves equality on *every* target and
branch. X-basis measurement contributes (-1)**(outcome * measured_value).
Even if two HMRs overwrite the same classical bit, they get fresh variables.

The accepted gate set is X, CX, CCX, HMR, R on clean wires, and NEG, Z, CZ,
CCZ with optional single-bit phase conditioning. Unsupported operations fail.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

import kickmix as km

from .scoreinfra.circuits import (
    InvalidCircuits,
    load_circuits,
    npy_bytes,
    register_layout,
    submission_sha256,
)
from .scoreinfra.reference import load_factorization

# Keys are bit masks of variables in a monomial. Key 0 is the constant term.
Polynomial = dict[int, int]


def _toggle(p: Polynomial, term: int, addresses: int) -> None:
    value = p.get(term, 0) ^ addresses
    if value:
        p[term] = value
    else:
        p.pop(term, None)


def _xor_into(p: Polynomial, other: Polynomial) -> None:
    for term, addresses in other.items():
        _toggle(p, term, addresses)


def _product(a: Polynomial, b: Polynomial) -> Polynomial:
    output: Polynomial = {}
    for x, rows_x in a.items():
        for y, rows_y in b.items():
            # Boolean variables satisfy x*x = x, so multiplication takes
            # the union of variable sets and intersects address supports.
            _toggle(output, x | y, rows_x & rows_y)
    return output


def _packed(bits: np.ndarray) -> int:
    return int.from_bytes(np.packbits(bits, bitorder="little").tobytes(), "little")


def _check_zero(p: Polynomial, label: str) -> None:
    if p:
        term, rows = next(iter(p.items()))
        address = (rows & -rows).bit_length() - 1
        raise InvalidCircuits(
            f"{label} at address {address} (nonzero Boolean coefficient {term:#x})"
        )


def _execute(circuit: km.Circuit, wires: dict[str, Polynomial], rows: int, width: int) -> int:
    """Propagate the canonical kickmix instructions, returning the HMR count."""
    one = {0: (1 << rows) - 1}
    phase: Polynomial = {}
    outcomes: dict[str, Polynomial] = {}
    phase_arity = {"NEG": 0, "Z": 1, "CZ": 2, "CCZ": 3}
    measured = 0
    count = 0
    for line in str(circuit).splitlines():
        op, *args = line.split()
        if op in ("APPEND_TO_REGISTER", "REGISTER"):
            continue  # The register layout was read directly from kickmix.
        count += 1
        if op == "CX" and len(args) == 2:
            _xor_into(wires[args[1]], wires[args[0]])
        elif op == "X" and len(args) == 1:
            _xor_into(wires[args[0]], one)
        elif op == "CCX" and len(args) == 3:
            _xor_into(wires[args[2]], _product(wires[args[0]], wires[args[1]]))
        elif op == "R" and len(args) == 1:
            _check_zero(wires[args[0]], f"reset on nonzero {args[0]}")
        elif op == "HMR" and len(args) == 2:
            q, bit = args
            outcomes[bit] = {1 << (width + measured): one[0]}
            measured += 1
            _xor_into(phase, _product(wires[q], outcomes[bit]))
            wires[q] = {}
        elif op in phase_arity:
            sign = one
            if len(args) >= 2 and args[-2] == "if":
                if args[-1] not in outcomes:
                    raise InvalidCircuits(f"condition has no prior HMR: {line}")
                sign = outcomes[args[-1]]
                args = args[:-2]
            if len(args) != phase_arity[op]:
                raise InvalidCircuits(f"unsupported phase instruction: {line}")
            for q in args:
                sign = _product(sign, wires[q])
            _xor_into(phase, sign)
        else:
            raise InvalidCircuits(f"unsupported instruction {count}: {line}")
    if count != len(circuit):
        raise InvalidCircuits(f"read {count} instructions, expected {len(circuit)}")
    _check_zero(phase, "uncorrected phase")
    return measured


def _validate_words(words: np.ndarray, brot: int) -> None:
    if words.ndim != 2 or not words.size or not np.issubdtype(words.dtype, np.integer):
        raise InvalidCircuits("expected a nonempty 2-D integer word table")
    if not 1 <= brot <= 63 or words.min() < 0 or int(words.max()) >= (1 << brot):
        raise InvalidCircuits(f"invalid word table or unsupported bit width {brot}")


def prove_slot(circuit: km.Circuit, delta: np.ndarray) -> int:
    """Prove one circuit implements z XOR delta[address]. Return its HMR count."""
    layout = register_layout([circuit])
    delta = np.asarray(delta)
    _validate_words(delta, layout.brot)
    rows, columns = delta.shape
    if columns != layout.batch_size or (rows - 1).bit_length() != len(layout.selection):
        raise InvalidCircuits("delta dimensions disagree with the circuit registers")

    wires: dict[str, Polynomial] = {f"q{i}": {} for i in range(circuit.num_qubits)}
    expected: dict[str, Polynomial] = {name: {} for name in wires}
    addresses = np.arange(rows)
    for i, q in enumerate(layout.selection):
        name = f"q{q.id}"
        _toggle(wires[name], 0, _packed((addresses >> i) & 1))
        expected[name] = wires[name].copy()
    for j, word in enumerate(layout.words):
        for i, q in enumerate(word):
            name = f"q{q.id}"
            wires[name] = {1 << (j * layout.brot + i): (1 << rows) - 1}
            expected[name] = wires[name].copy()
            _toggle(expected[name], 0, _packed((delta[:, j] >> i) & 1))

    measured = _execute(circuit, wires, rows, columns * layout.brot)
    for name, want in expected.items():
        _xor_into(wires[name], want)
        _check_zero(wires[name], f"incorrect final {name}")
    return measured


def prove_angle_xor(directory: Path) -> dict:
    """Prove each slot independently using the NPZ table as the specification."""
    directory = Path(directory)
    circuits = load_circuits(directory)
    layout = register_layout(circuits)
    src = directory / "submission.npz"
    rank, bases, orbitals = load_factorization(src)["U"].shape
    with np.load(src, allow_pickle=False) as archive:
        words = archive["angle_words"]
        edges = archive["tree_edges"]
    _validate_words(words, layout.brot)
    if words.shape != (orbitals + rank * bases, orbitals - 1):
        raise InvalidCircuits("angle_words shape disagrees with factorization")
    rows, angles = words.shape
    size = layout.batch_size
    if len(circuits) != (angles + size - 1) // size:
        raise InvalidCircuits("wrong number of circuits for the angle table")
    padded = np.pad(words, ((0, 0), (0, len(circuits) * size - angles)))
    previous = np.zeros((rows, size), dtype=words.dtype)
    counts = []
    for k, circuit in enumerate(circuits):
        current = padded[:, k * size:(k + 1) * size]
        try:
            counts.append(prove_slot(circuit, current ^ previous))
        except InvalidCircuits as error:
            raise InvalidCircuits(f"ANGLE_{k}: {error}") from error
        previous = current
    return {
        "status": "PASS",
        "method": "Boolean polynomials over all target bits and fresh HMR outcomes",
        "circuits": len(circuits),
        "addresses": rows,
        "target_bits_per_circuit": size * layout.brot,
        "hmr_per_circuit": counts,
        "submission_sha256": submission_sha256(circuits, src, edges),
        # The verifier's own hash does not cover the reference angle table.
        "angle_words_sha256": hashlib.sha256(npy_bytes(words)).hexdigest(),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    try:
        result = prove_angle_xor(args.directory)
    except (ValueError, KeyError, OSError) as error:
        print(json.dumps({"status": "FAIL", "error": str(error)}, indent=2))
        raise SystemExit(1) from error
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
