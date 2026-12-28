"""Move a fixed-word DFTHC factorization inside the verifier thresholds."""

from __future__ import annotations

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from verifiers.dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
from verifiers.dfthcsos.verify import evaluate_words, load_inputs, passes_accuracy


def refit(source: Path, destination: Path, bits: int) -> None:
    inputs = load_inputs(source)
    with np.load(source, allow_pickle=False) as archive:
        payload = dict(archive)
    weights = inputs.w.copy()
    offsets = inputs.W.copy()
    rank, bases, copies = weights.shape
    orbitals = inputs.num_orbitals
    edges = payload["tree_edges"]
    words = payload["angle_words"]
    vectors = reconstruct_u_vectors(words / (1 << (bits - 1)), edges)

    p, q = np.tril_indices(orbitals)
    diagonal = p == q
    scale = np.sqrt(np.where(diagonal, 1.0, 2.0))

    def project(rows: np.ndarray) -> np.ndarray:
        return (rows[..., p] * rows[..., q]) * scale

    two_body = project(vectors[orbitals:].reshape(rank, bases, orbitals))
    one_body = project(vectors[:orbitals])
    ref = inputs.ref
    shift = inputs.S[p, q]
    reference = ref["tei"][p[:, None], q[:, None], p[None, :], q[None, :]].astype(np.float64)
    reference += 0.5 * (shift[:, None] * diagonal[None, :] + diagonal[:, None] * shift[None, :])
    reference *= scale[:, None] * scale[None, :]
    h1_thc = ref["oei"] - 0.5 * np.einsum("prrq->pq", ref["tei"], dtype=np.float64)
    constant_h1 = h1_thc - 0.5 * ref["electrons"] * inputs.S + inputs.beta_1 * np.eye(orbitals)
    packed_h1 = constant_h1[p, q] * scale
    constant_gap = inputs.energy_upper - ref["ecore"] + ref["electrons"] * inputs.beta_1

    def evaluate_and_differentiate() -> tuple[np.ndarray, np.ndarray]:
        factors = (weights.transpose(0, 2, 1) @ two_body).reshape(rank * copies, -1)
        h1 = packed_h1 - offsets.ravel() @ factors
        h1_matrix = np.empty((orbitals, orbitals))
        h1_matrix[p, q] = h1 / scale
        h1_matrix[q, p] = h1 / scale
        eigenvalues, eigenvectors = np.linalg.eigh(h1_matrix)
        gap = constant_gap + (np.abs(eigenvalues) - eigenvalues).sum() + 0.5 * np.square(offsets).sum()
        _, assignment = linear_sum_assignment(-np.abs(vectors[:orbitals] @ eigenvectors))
        eigenprojectors = project(eigenvectors.T)
        residual_one = eigenvalues[assignment] @ one_body - h1
        residual_two = factors.T @ factors - reference
        values = np.array([np.linalg.norm(residual_one), np.linalg.norm(residual_two), gap])

        grad_one = ((one_body @ residual_one)[:, None] * eigenprojectors[assignment]).sum(axis=0)
        grad_one = (grad_one - residual_one) / values[0]
        grad_two = 2 * (factors @ residual_two) / values[1]
        grad_gap = (np.sign(eigenvalues) - 1) @ eigenprojectors

        weight_one = -(two_body @ grad_one)[..., None] * offsets[:, None, :]
        offset_one = -(factors @ grad_one).reshape(rank, copies)
        weight_two = two_body @ grad_two.reshape(rank, copies, -1).transpose(0, 2, 1)
        offset_two = np.zeros_like(offsets)
        weight_gap = -(two_body @ grad_gap)[..., None] * offsets[:, None, :]
        offset_gap = -(factors @ grad_gap).reshape(rank, copies) + offsets
        jacobian = np.stack([
            np.r_[weight_one.ravel(), offset_one.ravel()],
            np.r_[weight_two.ravel(), offset_two.ravel()],
            np.r_[weight_gap.ravel(), offset_gap.ravel()],
        ])
        return values, jacobian

    target = np.array([0.019999, 0.019999, 3.914900])
    for sweep in range(8):
        values, jacobian = evaluate_and_differentiate()
        print(f"Sweep {sweep}: {values}", flush=True)
        error = target - values
        if np.abs(error).max() < 1e-8:
            break
        # The three row-space multipliers give the minimum-norm linearized step.
        multipliers = np.linalg.solve(jacobian @ jacobian.T, error)
        update = jacobian.T @ multipliers
        weights += update[:weights.size].reshape(weights.shape)
        offsets += update[weights.size:].reshape(offsets.shape)

    payload["W"] = weights
    payload["H2_I"] = offsets + weights.sum(axis=1)
    updated = replace(inputs, w=weights, W=offsets)
    metrics = evaluate_words(updated, words, edges, bits)
    print(metrics, flush=True)
    if not passes_accuracy(metrics):
        raise ValueError("Refitted factorization failed the accuracy gates.")
    np.savez_compressed(destination, **payload)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--brot", type=int, default=7)
    args = parser.parse_args()
    if not 1 <= args.brot <= 63:
        parser.error("brot must be between 1 and 63.")
    refit(args.source, args.destination, args.brot)


if __name__ == "__main__":
    main()
