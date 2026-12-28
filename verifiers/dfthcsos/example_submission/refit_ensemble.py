"""Compress the DFTHC ensemble and reduce its LCU one-norm by column rotations."""

from __future__ import annotations

import argparse
from itertools import combinations

import numpy as np


def compress_in_orbital_space(weights: np.ndarray, identity: np.ndarray, vectors: np.ndarray,
                              columns: int, regularization: float) -> tuple[np.ndarray, np.ndarray]:
    """Retain columns that carry the most weight in the two-body factors.

    Singular vectors of the packed orbital-pair factors prioritize the
    portion of the ensemble that contributes to the two-body integrals.
    Regularize with the augmented coefficient Gram matrix to retain some
    sensitivity to the identity weights and poorly resolved orbital modes.
    """
    p, q = np.tril_indices(vectors.shape[-1])
    scale = np.sqrt(np.where(p == q, 1, 2))
    projectors = vectors[..., p] * vectors[..., q] * scale
    orbital_factors = weights.transpose(0, 2, 1) @ projectors
    augmented = np.concatenate((weights, identity[:, None, :]), axis=1)
    orbital_gram = orbital_factors @ orbital_factors.transpose(0, 2, 1)
    coefficient_gram = augmented.transpose(0, 2, 1) @ augmented
    _, basis = np.linalg.eigh(orbital_gram + regularization * coefficient_gram)
    retained = augmented @ basis[:, :, -columns:]
    return retained[:, :-1], retained[:, -1]


def best_pair_rotation(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Minimize the sum of squared column L1 norms at each independent rank.

    The objective repeats every pi/2. Each row contributes one potential sign
    change in that interval. Between consecutive breakpoints the two signed
    L1 norms are linear combinations of sine and cosine, so the objective is
    a single sinusoid in 2*theta. Check each interval's left endpoint and its
    interior minimum when present.
    """
    half_pi = np.pi / 2
    breakpoints = np.remainder(np.arctan2(y, x), half_pi)
    order = np.argsort(breakpoints, axis=1)
    breakpoints = np.take_along_axis(breakpoints, order, axis=1)
    starts = np.pad(breakpoints, ((0, 0), (1, 0)))
    ends = np.pad(breakpoints, ((0, 0), (0, 1)), constant_values=half_pi)

    # Signs just right of zero. Rows on an axis have already made their
    # initial sign change and contribute no later breakpoint.
    x_sign, y_sign = np.sign(x), np.sign(y)
    first_sign = np.where(x_sign != 0, x_sign, y_sign)
    second_sign = np.where(y_sign != 0, y_sign, -x_sign)
    off_axes = (x_sign != 0) & (y_sign != 0)
    first_flip = np.where(off_axes & (x_sign != y_sign), -2 * first_sign, 0)
    second_flip = np.where(off_axes & (x_sign == y_sign), -2 * second_sign, 0)

    def coefficients(values: np.ndarray, signs: np.ndarray, flips: np.ndarray) -> np.ndarray:
        initial = np.sum(values * signs, axis=1, keepdims=True)
        changes = np.take_along_axis(values * flips, order, axis=1)
        return np.cumsum(np.concatenate((initial, changes), axis=1), axis=1)

    first_cos = coefficients(x, first_sign, first_flip)
    first_sin = coefficients(y, first_sign, first_flip)
    second_cos = coefficients(y, second_sign, second_flip)
    second_sin = coefficients(-x, second_sign, second_flip)

    twice_minimum = np.arctan2(
        2 * (first_cos * first_sin + second_cos * second_sin),
        first_cos**2 + second_cos**2 - first_sin**2 - second_sin**2,
    ) + np.pi
    stationary = 0.5 * np.remainder(twice_minimum, 2 * np.pi)
    # An interval of zero length cannot contribute a new candidate.
    stationary = np.where((starts < stationary) & (stationary < ends), stationary, starts)

    def cost(angles: np.ndarray) -> np.ndarray:
        cosine, sine = np.cos(angles), np.sin(angles)
        return (first_cos * cosine + first_sin * sine)**2 + (
            second_cos * cosine + second_sin * sine)**2

    angles = np.where(cost(stationary) < cost(starts), stationary, starts)
    ranks = np.arange(x.shape[0])
    best = angles[ranks, np.argmin(cost(angles), axis=1)]
    cosine, sine = np.cos(best[:, None]), np.sin(best[:, None])
    first = x * cosine + y * sine
    second = y * cosine - x * sine
    # Keep the previous columns if accumulated rounding masked a tie.
    improved = (
        np.sum(np.abs(first), axis=1)**2 + np.sum(np.abs(second), axis=1)**2
        < np.sum(np.abs(x), axis=1)**2 + np.sum(np.abs(y), axis=1)**2
    )[:, None]
    return np.where(improved, first, x), np.where(improved, second, y)


def refit_ensemble(weights: np.ndarray, identity: np.ndarray, columns: int,
                   sweeps: int, seed: int = 0, *,
                   rotation_search: str = "exact") -> tuple[np.ndarray, np.ndarray]:
    """Truncate each augmented weight matrix, then reduce its column LCU cost.

    For each rank, the Gram matrix of the augmented rows determines the
    two-body term and the identity-dependent contractions. Truncating its
    SVD drops the smallest components. Rotating retained columns leaves
    their Gram matrix invariant and can lower the sum of squared L1 norms.
    """
    factors = np.concatenate((weights, identity[:, None, :]), axis=1).astype(np.float64)
    if not 1 <= columns <= min(factors.shape[-2:]) or sweeps < 0:
        raise ValueError("Invalid retained column count or number of sweeps.")
    if rotation_search not in ("exact", "grid"):
        raise ValueError("rotation_search must be 'exact' or 'grid'.")
    left, singular, _ = np.linalg.svd(factors, full_matrices=False)
    result = left[..., :columns] * singular[:, None, :columns]
    if columns == factors.shape[-1] and lcu_cost(factors) < lcu_cost(result):
        result = factors
    pairs = np.array(list(combinations(range(columns), 2)), dtype=np.int64).reshape(-1, 2)
    rng = np.random.default_rng(seed)
    # Include both small moves near the current basis and large coarse moves.
    candidates = np.pi * np.array([0, 1/256, -1/256, 1/128, -1/128, 1/64, -1/64,
                                    1/32, -1/32, 1/16, -1/16, 1/8, -1/8, 1/4])
    cosine, sine = np.cos(candidates), np.sin(candidates)
    ranks = np.arange(result.shape[0])
    for sweep in range(sweeps):
        for i, j in rng.permutation(pairs):
            x, y = result[..., i], result[..., j]
            if rotation_search == "exact":
                result[..., i], result[..., j] = best_pair_rotation(x, y)
                continue
            first = x[..., None] * cosine + y[..., None] * sine
            second = y[..., None] * cosine - x[..., None] * sine
            cost = np.sum(np.abs(first), axis=1)**2 + np.sum(np.abs(second), axis=1)**2
            best = np.argmin(cost, axis=1)
            result[..., i] = first[ranks, :, best]
            result[..., j] = second[ranks, :, best]
        print(f"Sweep {sweep + 1}: two-body LCU {lcu_cost(result):.9f}", flush=True)
    return result[:, :-1], result[:, -1]


def lcu_cost(factors: np.ndarray) -> float:
    """Return one quarter of the sum of squared augmented column L1 norms."""
    return float(np.sum(np.sum(np.abs(factors), axis=1)**2) / 4)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source")
    parser.add_argument("output")
    parser.add_argument("--columns", type=int, default=34)
    parser.add_argument("--sweeps", type=int, default=8)
    parser.add_argument("--rotation-search", choices=("exact", "grid"), default="exact")
    parser.add_argument("--orbital-regularization", type=float,
                        help="Compress in orbital space before optimizing column rotations.")
    parser.add_argument("--brot", type=int, default=12, help="Precision of the source angle words.")
    parser.add_argument(
        "--verify-improvement", action="store_true",
        help="Write output only if the verifier accepts its accuracy and Lambda decreases.",
    )
    args = parser.parse_args()
    with np.load(args.source, allow_pickle=False) as source:
        factorization = dict(source)
    if args.sweeps < 0:
        parser.error("The sweep count must be nonnegative.")
    if not 1 <= args.brot <= 63:
        parser.error("Precision must be between 1 and 63 bits.")
    if args.verify_improvement:
        from ..verify import evaluate_words, load_inputs, passes_accuracy

        words = factorization["angle_words"]
        edges = factorization["tree_edges"]
        baseline_metrics = evaluate_words(load_inputs(factorization), words, edges, args.brot)
    if args.orbital_regularization is not None:
        from ..scoreinfra.dfthc_math import reconstruct_u_vectors

        if not np.isfinite(args.orbital_regularization) or args.orbital_regularization < 0:
            parser.error("The orbital regularization must be finite and nonnegative.")
        if not 1 <= args.columns <= factorization["W"].shape[-1]:
            parser.error("Invalid retained column count.")
        vector_shape = factorization["U"].shape
        vector_words = factorization["angle_words"][vector_shape[-1]:]
        vectors = reconstruct_u_vectors(vector_words / (1 << (args.brot - 1)),
                                        factorization["tree_edges"]).reshape(vector_shape)
        factorization["W"], factorization["H2_I"] = compress_in_orbital_space(
            factorization["W"].astype(np.float64), factorization["H2_I"].astype(np.float64),
            vectors, args.columns, args.orbital_regularization)
    if args.orbital_regularization is None or args.sweeps:
        factorization["W"], factorization["H2_I"] = refit_ensemble(
            factorization["W"], factorization["H2_I"], args.columns, args.sweeps,
            rotation_search=args.rotation_search)
    if args.verify_improvement:
        metrics = evaluate_words(load_inputs(factorization), words, edges, args.brot)
        print(
            f"Lambda {baseline_metrics['Lambda']:.9f} -> {metrics['Lambda']:.9f}, "
            f"lambda_eff {baseline_metrics['lambda_eff']:.9f} -> {metrics['lambda_eff']:.9f}, "
            f"errors {1e3 * metrics['error_1']:.6f}, {1e3 * metrics['error_2']:.6f} mHa"
        )
        if not passes_accuracy(metrics) or not metrics["Lambda"] < baseline_metrics["Lambda"]:
            parser.exit(1, "Refit must pass the accuracy gates and reduce Lambda.\n")
    np.savez_compressed(args.output, **factorization)


if __name__ == "__main__":
    main()
