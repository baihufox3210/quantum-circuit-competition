"""Screen continuous DFTHC factors. No circuit build or verifier invocation."""
import argparse
import json
import time
from pathlib import Path

import numpy as np
import torch


def projection(u):
    p, q = np.tril_indices(u.shape[-1])
    return u[:, :, p] * u[:, :, q] * np.sqrt(np.where(p == q, 1., 2.))


def residual(u, w, target):
    factors = (w.swapaxes(1, 2) @ projection(u)).reshape(-1, len(target))
    return target - factors.T @ factors


def expand(u, w, target, columns, seed):
    """Match positive residual modes inside each group's orbital span."""
    extra = columns - w.shape[-1]
    if extra < 0:
        # Truncate in factor space, where the two-body residual is measured.
        f = w.swapaxes(1, 2) @ projection(u)
        _, vectors = np.linalg.eigh(f @ f.swapaxes(1, 2))
        return w @ vectors[:, :, -columns:]
    if extra == 0:
        return w
    r = residual(u, w, target)
    out = np.zeros((*w.shape[:2], columns))
    out[:, :, :w.shape[-1]] = w
    rng = np.random.default_rng(seed)
    for i in rng.permutation(len(w)):
        basis = projection(u[i:i+1])[0].T
        q, triangular = np.linalg.qr(basis)
        vals, vecs = np.linalg.eigh(q.T @ r @ q)
        z = vecs[:, -extra:] * np.sqrt(vals[-extra:].clip(min=0))
        weights = np.linalg.lstsq(triangular, z, rcond=1e-6)[0]
        out[i, :, -extra:] = weights
        f = basis @ weights
        r -= f @ f.T
    return out


def add_groups(u, w, target, groups, seed):
    """Select orbitals from the leading positive mode of the remaining error."""
    from scipy.sparse.linalg import eigsh

    n = u.shape[-1]
    p, q = np.tril_indices(n)
    rng = np.random.default_rng(seed)
    for _ in range(groups):
        error = residual(u, w, target)
        _, modes = eigsh(error, k=1, which="LA", v0=rng.normal(size=len(error)))
        matrix = np.zeros((n, n))
        matrix[p, q] = matrix[q, p] = modes[:, 0] / np.sqrt(np.where(p == q, 1., 2.))
        values, vectors = np.linalg.eigh(matrix)
        orbitals = vectors[:, np.argsort(abs(values))[-w.shape[1]:]].T[None, ...]
        weights = expand(orbitals, np.empty((1, w.shape[1], 0)), error, w.shape[2], seed)
        u = np.concatenate((u, orbitals))
        w = np.concatenate((w, weights))
    return u, w


def screen(source, target, args):
    rng = np.random.default_rng(args.seed)
    with np.load(source, allow_pickle=False) as data:
        u, w = data["U"].astype(float), data["W"].astype(float)
    r, b, c = args.shape
    if (u.shape[:2] != w.shape[:2] or u.shape[0] > r or u.shape[1] != b
            or not 1 <= c <= b <= u.shape[-1]):
        raise ValueError("Need seed R <= target R, matching B and 1 <= C <= B <= N")
    norm = np.linalg.norm(u, axis=2, keepdims=True)
    if np.any(norm == 0):
        raise ValueError("Seed contains a zero orbital")
    u, w = u / norm, w * norm**2
    if args.jitter:
        u += args.jitter * rng.normal(size=u.shape)
        u /= np.linalg.norm(u, axis=2, keepdims=True)
    w = expand(u, w, target, c, args.seed)
    if len(u) < r:
        u, w = add_groups(u, w, target, r-len(u), args.seed)
    device = args.device
    t = torch.as_tensor(target, device=device, dtype=torch.float32)
    p, q = torch.tril_indices(u.shape[2], u.shape[2], device=device)
    scale = torch.where(p == q, 1., 2.).sqrt()
    v, weights = [torch.tensor(a, device=device, dtype=t.dtype, requires_grad=True)
                  for a in (u, w)]
    opt = torch.optim.LBFGS([v, weights], history_size=40, max_iter=25,
                            line_search_fn="strong_wolfe", tolerance_change=0)

    def closure():
        opt.zero_grad()
        orbital = torch.nn.functional.normalize(v, dim=-1)
        proj = orbital[:, :, p] * orbital[:, :, q] * scale
        f = (weights.transpose(1, 2) @ proj).reshape(r*c, -1)
        loss = (f.T @ f - t).square().sum() * 1e6
        loss.backward()
        return loss

    started = time.monotonic()
    best = np.inf
    for step in range(args.blocks + 1):
        if step:
            if time.monotonic() - started >= args.seconds:
                break
            opt.step(closure)
            u = v.detach().cpu().double().numpy()
            u /= np.linalg.norm(u, axis=2, keepdims=True)
            w = weights.detach().cpu().double().numpy()
        error = float(np.linalg.norm(residual(u, w, target))) * 1000
        if not np.isfinite(error):
            raise FloatingPointError("Non-finite residual")
        if error < best:
            best = error
            np.savez(args.out / "best.npz", U=u, W=w)
        row = dict(block=step, e2_mHa=error, best_mHa=best,
                   lam2_min=float(.25 * (np.abs(w).sum(1)**2).sum()),
                   elapsed_s=time.monotonic()-started)
        with (args.out / "screen.jsonl").open("a") as stream:
            print(json.dumps(row), file=stream)
        print(json.dumps(row), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("problem", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--shape", type=int, nargs=3, default=(16, 63, 32))
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--jitter", type=float, default=0.)
    parser.add_argument("--blocks", type=int, default=12)
    parser.add_argument("--seconds", type=float, default=30.)
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out / "run.json").write_text(json.dumps(vars(args), default=str, indent=2))
    with np.load(args.problem, allow_pickle=False) as problem:
        screen(args.source, problem["T"].astype(float), args)
