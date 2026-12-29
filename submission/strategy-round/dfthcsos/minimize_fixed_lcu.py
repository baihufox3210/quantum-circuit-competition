"""Reduce DF-THC normalization at fixed seven-bit C45 Givens words.

The input to this postprocessor is the local c45-margin.npz.  For native
identity offsets t and h = h1_prime, put a = E_upper - ecore + eta*beta_1.
Then

    lambda_eff² = E_gap * (2*sum(max(eig(h), 0)) - a + 2*chi)
    chi = lambda_h2 - ||t||² / 4 >= 0.

Orient each column so t is negative.  Nonnegative weights with column sum
<= -t attain chi=0 by the triangle inequality.  First impose this condition
while preserving each one-body contraction, then reduce the positive spectral
sum by adjusting only t.  The two-body fit is constant in the second phase.
Always re-evaluate the complete candidate with the verifier before saving.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from verifiers.dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
from verifiers.dfthcsos.verify import evaluate_words, load_inputs, passes_accuracy


def _make_nonnegative(inputs, projectors, w, m, p, q, scale):
    """Keep w @ m fixed while removing small negative coefficients.

    Reproject onto the nonnegative orthant and rescale each row after every
    residual-gradient step.  All two-body products use the packed symmetric
    orbital-pair basis with an isometric sqrt(2) off-diagonal scaling.
    """
    target = w @ m[..., None]
    if np.any(target <= 0) or np.any(m <= 0):
        raise ValueError("C45 positive contraction and nonzero offsets required")

    def repair(x):
        x = np.maximum(x, 0)
        return x * (target / (x @ m[..., None]))

    i, j = p[:, None], q[:, None]
    ref = inputs.ref["tei"][i, j, p, q].astype(np.float64)
    shift = inputs.S[p, q]
    diagonal = p == q
    ref += 0.5 * (shift[:, None] * diagonal + shift * diagonal[:, None])
    ref *= scale[:, None] * scale
    w = repair(w)
    for step in (0.2, 0.1, 0.2, 0.1, 0.2):
        factors = w.transpose(0, 2, 1) @ projectors
        flat = factors.reshape(-1, len(p))
        residual = flat.T @ flat - ref
        grad = projectors @ (flat @ residual).reshape(factors.shape).transpose(0, 2, 1)
        parallel = (grad @ m[..., None]) / np.sum(m**2, axis=1)[:, None, None]
        w = repair(w - step * (grad - parallel * m[:, None, :]))
    if np.any(w.sum(axis=1) > m):
        raise ValueError("Column sums exceed the offset magnitudes")
    return w


def _assignment_margin(overlap, assignment):
    """Return the score gap to the next best permutation via exchange cycles."""
    ordered = overlap[:, assignment]
    loss = ordered.diagonal()[:, None] - ordered
    np.fill_diagonal(loss, np.inf)
    for k in range(len(ordered)):
        loss = np.minimum(loss, loss[:, k, None] + loss[None, k, :])
    return loss.diagonal().min()


def _optimize_offsets(inputs, one, projectors, w, m, p, q, scale):
    n = len(one)
    ref = inputs.ref
    h0 = ref["oei"] - 0.5 * np.einsum("prrq->pq", ref["tei"], dtype=np.float64)
    h0 += inputs.beta_1 * np.eye(n) - 0.5 * ref["electrons"] * inputs.S
    constant = inputs.energy_upper - ref["ecore"] + ref["electrons"] * inputs.beta_1
    projected_one = one[:, p] * one[:, q] * scale
    factors = (w.transpose(0, 2, 1) @ projectors).reshape(-1, len(p))
    lower = w.sum(axis=1).ravel()
    # Trust region in the induced h1 change, with a small Euclidean penalty.
    metric = factors @ factors.T + 0.003 * np.eye(m.size)
    inv = np.linalg.inv(metric)
    gap_target, error_target = 3.91490005, 0.0199989

    def state(x):
        packed = h0[p, q] * scale + x @ factors
        h = np.empty_like(h0)
        h[p, q] = h[q, p] = packed / scale
        eig, vec = np.linalg.eigh(h)
        overlap = np.abs(one @ vec)
        _, assignment = linear_sum_assignment(-overlap)
        if _assignment_margin(overlap, assignment) < 0.001:
            return None
        proj = vec.T[:, p] * vec.T[:, q] * scale
        res = packed - eig[assignment] @ projected_one
        err = np.linalg.norm(res)
        gap = constant - 2 * eig[eig < 0].sum() + 0.5 * (x @ x)
        # Hellmann-Feynman derivatives where the assignment stays constant.
        jac = np.stack([
            proj[eig > 0].sum(axis=0),
            -2 * proj[eig < 0].sum(axis=0),
            (res - (res @ projected_one.T) @ proj[assignment]) / err,
        ]) @ factors.T
        jac[1] += x
        return eig[eig > 0].sum(), gap, err, jac

    def project(x):
        for _ in range(8):
            if np.any(x < lower):
                return None
            data = state(x)
            if data is None:
                return None
            positive, gap, err, jac = data
            if abs(gap_target - gap) < 1e-10 and err <= error_target:
                return x, positive, jac
            normal = inv @ jac[1:].T
            rhs = np.array([gap_target - gap, error_target - 1e-8 - err])
            x = x + normal @ np.linalg.solve(jac[1:] @ normal, rhs)
        return None

    current = project(m.ravel())
    if current is None:
        raise ValueError("Could not initialize the C45 constraint projection")
    radius = 0.0003
    for _ in range(40):
        x, positive, jac = current
        normal = inv @ jac[1:].T
        direction = -(inv @ jac[0])
        direction -= normal @ np.linalg.solve(jac[1:] @ normal, jac[1:] @ direction)
        step = radius / np.sqrt(direction @ metric @ direction)
        trial = project(x + step * direction)
        if trial is None or trial[1] >= positive:
            radius *= 0.5
            if radius < 1e-8:
                break
        else:
            current = trial
            radius *= 1.35
    return current[0].reshape(m.shape)


def minimize_lcu(source: Path, destination: Path) -> None:
    with np.load(source, allow_pickle=False) as archive:
        payload = dict(archive)
    inputs = load_inputs(payload)
    if inputs.w.shape != (9, 127, 45):
        raise ValueError("Expected the fixed 9 × 127 × 45 C45 input")
    words, edges = payload["angle_words"], payload["tree_edges"]
    baseline = evaluate_words(inputs, words, edges, 7)
    vectors = reconstruct_u_vectors(words / 64, edges)
    vectors /= np.linalg.norm(vectors, axis=1, keepdims=True)
    n = inputs.num_orbitals
    p, q = np.tril_indices(n)
    scale = np.sqrt(np.where(p == q, 1.0, 2.0))
    two = vectors[n:].reshape(*inputs.w.shape[:2], n)
    projectors = two[..., p] * two[..., q] * scale
    m = np.abs(inputs.W)
    w = inputs.w * -np.sign(inputs.W)[:, None, :]
    w = _make_nonnegative(inputs, projectors, w, m, p, q, scale)
    m = _optimize_offsets(inputs, vectors[:n], projectors, w, m, p, q, scale)
    payload["W"] = w
    payload["H2_I"] = w.sum(axis=1) - m
    metrics = evaluate_words(load_inputs(payload), words, edges, 7)
    print("Input", baseline, flush=True)
    print("Output", metrics, flush=True)
    if (not passes_accuracy(metrics) or metrics["error_1"] > 0.019999
            or metrics["error_2"] > 0.019999 or metrics["E_gap"] < 3.914900
            or metrics["lambda_eff"] >= baseline["lambda_eff"]):
        raise ValueError("No improvement with the required margins")
    np.savez_compressed(destination, **payload)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    minimize_lcu(args.source, args.destination)


if __name__ == "__main__":
    main()
