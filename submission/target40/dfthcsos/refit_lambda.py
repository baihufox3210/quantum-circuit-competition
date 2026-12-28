"""Lower the DFTHC Lambda (LCU one-norm) by refitting the C45 weight arrays.

Keeps the Givens angle words fixed and adjusts w (lowercase weights)
and W (offsets) to minimize Lambda subject to:
  error_1 <= 0.01999,  error_2 <= 0.01999,  E_gap > 3.9149,  Lambda > 49.0

Strategy: start from a feasible point (the c45-margin factorization, which
sat at error_1 = error_2 = 0.019999), compute the analytic gradient of
Lambda, and take steps into the null space of the active constraints.
When a constraint is violated, use a Newton correction to pull back.

Usage:
    OPENBLAS_NUM_THREADS=2 PYTHONPATH=kickmix:. ../.venv/bin/python \
        submission/target40/dfthcsos/refit_lambda.py \
        submission/strategy-round/dfthcsos/c45-margin.npz \
        /tmp/c45-reduced-lambda.npz --brot 7
"""

from __future__ import annotations

import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from verifiers.dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
from verifiers.dfthcsos.verify import evaluate_words, load_inputs, passes_accuracy


def refit(
    source: Path, destination: Path, brot: int,
    target_error: float = 0.01999,
    target_gap: float = 3.9149,
    max_iter: int = 100,
) -> None:
    """Minimize Lambda via gradient projection with constraint correction."""
    inputs = load_inputs(source)
    with np.load(source, allow_pickle=False) as archive:
        payload = dict(archive)
    weights = inputs.w.copy()
    offsets = inputs.W.copy()
    rank, bases, copies = weights.shape
    orbitals = inputs.num_orbitals
    edges = payload["tree_edges"]
    words = payload["angle_words"]
    vectors_all = reconstruct_u_vectors(words / (1 << (brot - 1)), edges)
    # two-body vectors: reshape to (R, B, N)
    u_b_rho = vectors_all[orbitals:].reshape(rank, bases, orbitals)
    one_body_vectors = vectors_all[:orbitals]

    p, q = np.tril_indices(orbitals)
    diagonal = p == q
    scale = np.sqrt(np.where(diagonal, 1.0, 2.0))

    def project(rows: np.ndarray) -> np.ndarray:
        return (rows[..., p] * rows[..., q]) * scale

    two_body_proj = project(u_b_rho)  # (R, B, M) where M = N*(N+1)/2
    one_body_proj = project(one_body_vectors)  # (N, M)

    ref = inputs.ref
    shift = inputs.S[p, q]
    reference = (ref["tei"][p[:, None], q[:, None], p[None, :], q[None, :]]
                 .astype(np.float64))
    reference += 0.5 * (shift[:, None] * diagonal[None, :]
                        + diagonal[:, None] * shift[None, :])
    reference *= scale[:, None] * scale[None, :]

    h1_thc = ref["oei"] - 0.5 * np.einsum("prrq->pq", ref["tei"], dtype=np.float64)
    constant_h1 = (h1_thc - 0.5 * ref["electrons"] * inputs.S
                   + inputs.beta_1 * np.eye(orbitals))
    packed_h1 = constant_h1[p, q] * scale
    constant_gap = (inputs.energy_upper - ref["ecore"]
                    + ref["electrons"] * inputs.beta_1)

    num_pairs = len(p)
    weight_size = weights.size  # R*B*C

    def compute_state():
        """Return all intermediate quantities from current weights and offsets."""
        # factors: (R*C, M) where factors[(rho,c), :] = sum_b w_rho_b_c * proj_rho_b
        factors = (weights.transpose(0, 2, 1) @ two_body_proj).reshape(rank * copies, num_pairs)
        h1 = packed_h1 - offsets.ravel() @ factors
        h1_matrix = np.empty((orbitals, orbitals))
        h1_matrix[p, q] = h1 / scale
        h1_matrix[q, p] = h1 / scale
        eigenvalues, eigenvectors = np.linalg.eigh(h1_matrix)
        # Gap
        gap = (constant_gap + (np.abs(eigenvalues) - eigenvalues).sum()
               + 0.5 * np.square(offsets).sum())
        # One-body error
        _, assignment = linear_sum_assignment(-np.abs(one_body_vectors @ eigenvectors))
        eigenprojectors = project(eigenvectors.T)
        residual_one = eigenvalues[assignment] @ one_body_proj - h1
        error_1 = float(np.linalg.norm(residual_one))
        # Two-body error
        residual_two = factors.T @ factors - reference
        error_2 = float(np.linalg.norm(residual_two))
        # Lambda
        lambda_h1 = float(np.sum(np.abs(eigenvalues)))
        lambda_h2 = float(0.25 * np.sum(np.square(
            np.linalg.norm(weights, ord=1, axis=1) + np.abs(offsets + weights.sum(axis=1))
        )))
        Lambda = lambda_h1 + lambda_h2

        # E_gap check
        E_SOS = float(ref["ecore"] - ref["electrons"] * inputs.beta_1
                       - (lambda_h1 - np.sum(eigenvalues))
                       - 0.5 * np.sum(offsets**2))
        E_gap = float(inputs.energy_upper - E_SOS)

        return (factors, h1, h1_matrix, eigenvalues, eigenvectors, assignment,
                eigenprojectors, residual_one, residual_two, error_1, error_2,
                gap, Lambda, lambda_h1, lambda_h2, E_gap)

    def compute_gradients():
        """Compute gradients of Lambda, error_1, error_2, gap w.r.t. flat [weights, offsets]."""
        (factors, h1, h1_matrix, eigenvalues, eigenvectors, assignment,
         eigenprojectors, residual_one, residual_two, error_1, error_2,
         gap, Lambda, lambda_h1, lambda_h2, _) = compute_state()

        # --- Gradient of error_1 ---
        # residual_one = eigvals[assign] @ one_body_proj - (packed_h1 - offsets @ factors)
        grad_res1 = ((one_body_proj @ residual_one)[:, None] * eigenprojectors[assignment]).sum(axis=0)
        grad_res1 = grad_res1 - residual_one  # d(residual_one)/d(packed_h1) = -I
        grad_e1 = grad_res1 / max(error_1, 1e-12)
        # d(h1)/d(offset_flat) = -factors^T, d(h1)/d(w_rho_b_c) = -offset_rho_c * proj_rho_b
        weight_e1 = np.zeros((rank, bases, copies))
        offset_e1 = np.zeros((rank, copies))
        for c in range(copies):
            offset_e1[:, c] = -(factors[rank * c:rank * (c + 1)] @ grad_e1)
            for rho in range(rank):
                weight_e1[rho, :, c] = -offsets[rho, c] * (two_body_proj[rho] @ grad_e1)

        # --- Gradient of error_2 ---
        # e2 = ||factors^T factors - reference||
        grad_e2 = 2 * (factors @ residual_two) / max(error_2, 1e-12)
        grad_e2_reshaped = grad_e2.reshape(rank, copies, num_pairs)
        weight_e2 = np.zeros((rank, bases, copies))
        offset_e2 = np.zeros((rank, copies))
        for c in range(copies):
            for rho in range(rank):
                weight_e2[rho, :, c] = two_body_proj[rho] @ grad_e2_reshaped[rho, c]

        # --- Gradient of gap ---
        # gap = constant_gap + sum_j(|eigval_j| - eigval_j) + 0.5*||offsets||^2
        grad_gap = (np.sign(eigenvalues) - 1) @ eigenprojectors  # d(gap-h1_component)/dh1
        weight_gap = np.zeros((rank, bases, copies))
        offset_gap = np.zeros((rank, copies))
        for c in range(copies):
            offset_gap[:, c] = -(factors[rank * c:rank * (c + 1)] @ grad_gap) + offsets[:, c]
            for rho in range(rank):
                weight_gap[rho, :, c] = -offsets[rho, c] * (two_body_proj[rho] @ grad_gap)

        # --- Gradient of Lambda ---
        # lambda_h1: sum_j |eigval_j|
        grad_h1_h1 = np.sign(eigenvalues) @ eigenprojectors
        weight_lambda_h1 = np.zeros((rank, bases, copies))
        offset_lambda_h1 = np.zeros((rank, copies))
        for c in range(copies):
            offset_lambda_h1[:, c] = -(factors[rank * c:rank * (c + 1)] @ grad_h1_h1)
            for rho in range(rank):
                weight_lambda_h1[rho, :, c] = -offsets[rho, c] * (two_body_proj[rho] @ grad_h1_h1)

        # lambda_h2: 0.25 * sum_rc (sum_b |w| + |W + sum_b w|)^2
        w_B = offsets + weights.sum(axis=1)  # (R, C)
        L = np.sum(np.abs(weights), axis=1) + np.abs(w_B)  # (R, C)
        grad_lambda_h2_weight = 0.5 * L[:, None, :] * (np.sign(weights) + np.sign(w_B)[:, None, :])
        grad_lambda_h2_offset = 0.5 * L * np.sign(w_B)

        grad_lambda_weight = weight_lambda_h1 + grad_lambda_h2_weight
        grad_lambda_offset = offset_lambda_h1 + grad_lambda_h2_offset

        # Pack into flat vectors
        grad_Lambda = np.r_[grad_lambda_weight.ravel(), grad_lambda_offset.ravel()]
        grad_e1_vec = np.r_[weight_e1.ravel(), offset_e1.ravel()]
        grad_e2_vec = np.r_[weight_e2.ravel(), offset_e2.ravel()]
        grad_gap_vec = np.r_[weight_gap.ravel(), offset_gap.ravel()]

        return (grad_Lambda, grad_e1_vec, grad_e2_vec, grad_gap_vec,
                error_1, error_2, gap, Lambda)

    x = np.r_[weights.ravel(), offsets.ravel()]

    # Initial metrics
    metrics = evaluate_words(inputs, words, edges, brot)
    print(f"Start: Lambda={metrics['Lambda']:.6f} "
          f"e1={1e3*metrics['error_1']:.4f}mHa e2={1e3*metrics['error_2']:.4f}mHa "
          f"gap={metrics['E_gap']:.8f} eff={metrics['lambda_eff']:.6f}",
          flush=True)

    step_scale = 1e-4
    for iteration in range(max_iter):
        (grad_Lambda, grad_e1, grad_e2, grad_gap,
         error_1, error_2, gap, Lambda) = compute_gradients()

        # Active constraints
        active = []
        if error_1 > target_error - 1e-8:
            active.append(grad_e1)
        if error_2 > target_error - 1e-8:
            active.append(grad_e2)
        if gap <= target_gap + 1e-8:
            active.append(grad_gap)

        if active:
            # Project Lambda gradient into null space of active constraints
            A = np.stack(active)  # (k, n)
            P = np.eye(len(x)) - A.T @ np.linalg.solve(A @ A.T + 1e-10 * np.eye(len(active)), A)
            direction = step_scale * (P @ grad_Lambda)
        else:
            direction = step_scale * grad_Lambda

        dir_norm = np.linalg.norm(direction)
        if dir_norm < 1e-14:
            print(f"  iter {iteration}: direction too small, stopping", flush=True)
            break

        direction /= dir_norm
        accumulation = np.zeros_like(x)

        # Line search: find max step that stays feasible and lowers Lambda
        best_Lambda = Lambda
        best_x = x.copy()
        found = False
        for alpha in np.logspace(-8, -2, 30) * step_scale:
            trial_x = x - alpha * direction
            trial_w = trial_x[:weight_size].reshape(rank, bases, copies)
            trial_off = trial_x[weight_size:].reshape(rank, copies)

            # Quick feasibility check
            trial_factors = (trial_w.transpose(0, 2, 1) @ two_body_proj).reshape(rank * copies, num_pairs)
            trial_h1 = packed_h1 - trial_off.ravel() @ trial_factors
            trial_h1_matrix = np.empty((orbitals, orbitals))
            trial_h1_matrix[p, q] = trial_h1 / scale
            trial_h1_matrix[q, p] = trial_h1 / scale
            trial_eigvals, trial_eigvecs = np.linalg.eigh(trial_h1_matrix)
            trial_gap = (constant_gap + (np.abs(trial_eigvals) - trial_eigvals).sum()
                         + 0.5 * np.square(trial_off).sum())
            if trial_gap <= 3.914898:
                continue
            _, trial_assign = linear_sum_assignment(-np.abs(one_body_vectors @ trial_eigvecs))
            trial_eigproj = project(trial_eigvecs.T)
            trial_res1 = trial_eigvals[trial_assign] @ one_body_proj - trial_h1
            trial_res2 = trial_factors.T @ trial_factors - reference
            t_e1 = float(np.linalg.norm(trial_res1))
            t_e2 = float(np.linalg.norm(trial_res2))
            if t_e1 > target_error or t_e2 > target_error:
                continue
            trial_lambda_h1 = float(np.sum(np.abs(trial_eigvals)))
            trial_lambda_h2 = float(0.25 * np.sum(np.square(
                np.linalg.norm(trial_w, ord=1, axis=1)
                + np.abs(trial_off + trial_w.sum(axis=1))
            )))
            trial_Lambda = trial_lambda_h1 + trial_lambda_h2
            if trial_Lambda < best_Lambda and trial_Lambda > 49.0:
                best_Lambda = trial_Lambda
                best_x = trial_x.copy()
                accumulation = alpha * direction
                found = True
                break

        if found:
            x = best_x
            weights = x[:weight_size].reshape(rank, bases, copies)
            offsets = x[weight_size:].reshape(rank, copies)
            print(f"  iter {iteration}: Lambda={best_Lambda:.6f} "
                  f"e1={1e3*t_e1:.4f}mHa e2={1e3*t_e2:.4f}mHa "
                  f"ΔLambda={Lambda - best_Lambda:.6f}",
                  flush=True)
        else:
            step_scale *= 0.5
            if step_scale < 1e-10:
                print(f"  iter {iteration}: step scale exhausted", flush=True)
                break

    # --- Write output ---
    payload["W"] = weights
    payload["H2_I"] = offsets + weights.sum(axis=1)
    updated_inputs = replace(inputs, w=weights, W=offsets)
    metrics = evaluate_words(updated_inputs, words, edges, brot)
    print(f"Final: Lambda={metrics['Lambda']:.6f} "
          f"e1={1e3*metrics['error_1']:.4f}mHa e2={1e3*metrics['error_2']:.4f}mHa "
          f"gap={metrics['E_gap']:.8f} eff={metrics['lambda_eff']:.6f}",
          flush=True)
    if not passes_accuracy(metrics):
        raise ValueError("Refitted factorization failed the accuracy gates.")
    destination.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(destination, **payload)
    print(f"Wrote {destination}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--brot", type=int, default=7)
    parser.add_argument("--target-error", type=float, default=0.01999)
    parser.add_argument("--target-gap", type=float, default=3.9149)
    parser.add_argument("--max-iter", type=int, default=100)
    args = parser.parse_args()
    if not 1 <= args.brot <= 63:
        parser.error("brot must be between 1 and 63.")
    if not args.source.is_file():
        parser.error(f"Source file {args.source} does not exist.")
    refit(args.source, args.output, args.brot,
          target_error=args.target_error, target_gap=args.target_gap,
          max_iter=args.max_iter)


if __name__ == "__main__":
    main()
