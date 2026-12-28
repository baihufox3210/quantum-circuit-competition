"""Refit lower-precision Givens words against the molecular integrals."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

from ..scoreinfra.dfthc_math import build_h1_prime, reconstruct_u_vectors, reconstruct_x
from ..verify import SubmissionInputs, evaluate_words, load_inputs, passes_accuracy


def encode_vectors(vectors: np.ndarray, edges: np.ndarray, brot: int) -> np.ndarray:
    """Invert the Givens tree by eliminating children in reverse order."""
    remaining = np.asarray(vectors, dtype=np.float64).copy()
    angles = np.empty((len(vectors), len(edges)))
    for i in reversed(range(len(edges))):
        parent, child = edges[i]
        left, right = remaining[:, parent], remaining[:, child]
        # Keep angles within a half turn. The final sign at the root only
        # changes the overall sign of the reconstructed vector.
        sign = np.where(left < 0, -1, 1)
        angles[:, i] = np.arctan2(sign * right, sign * left)
        remaining[:, parent] = sign * np.hypot(left, right)
    return np.rint(angles * (1 << (brot - 1)) / np.pi).astype(np.int64) % (1 << brot)


def improve_two_body_words(inputs: SubmissionInputs, words: np.ndarray, edges: np.ndarray,
                           brot: int, sweeps: int, target_error: float,
                           seed: int = 0) -> np.ndarray:
    """Screen single-word steps by their local effect on the two-body residual.

    Use weighted lower-triangular orbital pairs so the packed Frobenius norm
    equals the full tensor norm. Backpropagate through the Givens rotations,
    then accept a subset of the downhill integer steps only when the norm
    decreases after applying them together.
    """
    rank, bases, ensemble = inputs.w.shape
    size = 1 << brot
    step = np.pi / (size // 2)
    p, q = np.tril_indices(inputs.num_orbitals)
    diagonal = p == q
    scale = np.sqrt(np.where(diagonal, 1, 2)).astype(np.float32)
    shift = inputs.S[p, q]
    reference = inputs.ref["tei"][p[:, None], q[:, None], p[None, :], q[None, :]].copy()
    reference += 0.5 * (shift[:, None] * diagonal[None, :] + diagonal[:, None] * shift[None, :])
    reference *= scale[:, None] * scale[None, :]
    weights = inputs.w.astype(np.float32)

    def residual_at(candidate: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        vectors = reconstruct_u_vectors(candidate / (size // 2), edges).astype(np.float32)
        projectors = (vectors[:, p] * vectors[:, q] * scale).reshape(rank, bases, -1)
        factors = (weights.transpose(0, 2, 1) @ projectors).reshape(rank * ensemble, -1)
        return vectors, factors, factors.T @ factors - reference

    vectors, factors, residual = residual_at(words)
    best = float(np.linalg.norm(residual))
    print(f"Initial two-body residual {1e3 * best:.4f} mHa", flush=True)
    rng = np.random.default_rng(seed)
    pair_gradient = np.empty((len(vectors), inputs.num_orbitals, inputs.num_orbitals),
                             dtype=np.float32)
    orbital_diagonal = np.arange(inputs.num_orbitals)
    for sweep in range(sweeps):
        if best <= target_error:
            break
        factor_gradient = (factors @ residual).reshape(rank, ensemble, -1)
        projector_gradient = (weights @ factor_gradient).reshape(len(vectors), -1)
        pair_gradient[:, p, q] = projector_gradient * (scale * 0.5)
        pair_gradient[:, q, p] = pair_gradient[:, p, q]
        pair_gradient[:, orbital_diagonal, orbital_diagonal] *= 2
        gradient = 8 * (pair_gradient @ vectors[:, :, None]).squeeze(-1)
        weighted_factors = weights @ factors.reshape(rank, ensemble, -1)
        sensitivity = np.sum(weighted_factors**2, axis=-1).ravel()

        current = vectors.copy()
        derivative = np.empty_like(words, dtype=np.float32)
        curvature = np.empty_like(derivative)
        for i in reversed(range(len(edges))):
            parent, child = edges[i]
            cosine, sine = np.cos(words[:, i] * step), np.sin(words[:, i] * step)
            left, right = current[:, parent].copy(), current[:, child].copy()
            left_grad, right_grad = gradient[:, parent].copy(), gradient[:, child].copy()
            derivative[:, i] = -left_grad * right + right_grad * left
            curvature[:, i] = 4 * sensitivity * (left**2 + right**2)
            current[:, parent] = cosine * left + sine * right
            current[:, child] = -sine * left + cosine * right
            gradient[:, parent] = cosine * left_grad + sine * right_grad
            gradient[:, child] = -sine * left_grad + cosine * right_grad

        downhill = np.abs(derivative) > curvature * step
        direction = np.sign(derivative).astype(np.int64)
        for fraction in (1/8, 1/16, 1/32, 1/64, 1/128, 1/256):
            selected = (rng.random(words.shape) < fraction) & downhill
            candidate = (words - selected * direction) % size
            trial_vectors, trial_factors, trial_residual = residual_at(candidate)
            loss = float(np.linalg.norm(trial_residual))
            if loss < best:
                words = candidate
                vectors, factors, residual = trial_vectors, trial_factors, trial_residual
                best = loss
                print(f"Sweep {sweep + 1}: two-body residual {1e3 * best:.4f} mHa", flush=True)
                break
        else:
            break
    return words


def fit_one_body_words(inputs: SubmissionInputs, words: np.ndarray, edges: np.ndarray,
                       brot: int) -> np.ndarray:
    """Diagonalize the one-body operator induced by the fitted two-body words."""
    orbitals = reconstruct_u_vectors(words / (1 << (brot - 1)), edges)
    factors = reconstruct_x(orbitals.reshape(inputs.params["U"].shape), inputs.w)
    ref = inputs.ref
    h1_thc = ref["oei"] - 0.5 * np.einsum("prrq->pq", ref["tei"], dtype=np.float64)
    h1_prime = build_h1_prime(h1_thc, inputs.S, inputs.beta_1, ref["electrons"], inputs.W, factors)
    _, eigenvectors = np.linalg.eigh(h1_prime)
    return encode_vectors(eigenvectors.T, edges, brot)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--brot", type=int, default=11)
    parser.add_argument("--sweeps", type=int, default=80)
    parser.add_argument("--target-error", type=float, default=0.0198)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    if not 1 <= args.brot <= 63 or args.sweeps < 0 or args.target_error <= 0:
        parser.error("Invalid precision, sweep count or residual target.")
    inputs = load_inputs(args.source)
    with np.load(args.source, allow_pickle=False) as data:
        params = dict(data)
    edges = params["tree_edges"]
    vectors = params["U"].reshape(-1, inputs.num_orbitals)
    words = encode_vectors(vectors, edges, args.brot)
    words = improve_two_body_words(inputs, words, edges, args.brot, args.sweeps,
                                   args.target_error, args.seed)
    one_body = fit_one_body_words(inputs, words, edges, args.brot)
    params["angle_words"] = np.concatenate((one_body, words))
    metrics = evaluate_words(inputs, params["angle_words"], edges, args.brot)
    print(metrics, flush=True)
    if not passes_accuracy(metrics):
        parser.exit(1, "The refitted words failed the accuracy gates.\n")
    np.savez_compressed(args.output, **params)


if __name__ == "__main__":
    main()
