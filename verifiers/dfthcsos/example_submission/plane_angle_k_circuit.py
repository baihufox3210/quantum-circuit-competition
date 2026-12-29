"""Compile C45 angle tables with 38 mixed products per six output directions.

The last high address has only three valid low addresses (0, 1, 2).
After subtracting the pure terms, there are 75 full slices and one slice
with only two specified rows. For six outputs the full slices span S in
GF(2)^(15*6). We enumerate the one-dimensional extensions of S and find a
basis of 38 pairs of rank-one matrices sharing output directions. We then
solve just the specified entries of the last slice. All products are
emitted by the shared-product compiler, including its exact remainder check.
"""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

import numpy as np

from .angle_k_reference_circuit import batch_deltas, load_angle_words, write_kmx_family
from .shared_product_angle_k_circuit import (
    _bits,
    _Echelon,
    _independent_columns,
    _nullspace,
    _outer,
    _times,
    build_shared_product_circuit,
    solve_block,
)


def _candidate_extensions(z: list[int]) -> tuple[dict[int, list[int]], list[int]]:
    """Rank the 2^15-1 extensions by an upper bound on usable pairs.

    The map A_v: g -> (<z_i, g x v>)_i tests membership in S. In the
    extension specified by t, A_v g may be 0 or t. Hence dim ker(A_v)
    grows by one iff t is in im(A_v). Only odd dimensions gain a pair.
    """
    candidates = np.arange(1 << len(z), dtype=np.uint16)
    parity = np.bitwise_count(candidates) & 1
    capacity = np.zeros(len(candidates), dtype=np.int16)
    matrices = {}
    for v in range(1, 64):
        rows = [_times(y, v, 15, 6) for y in z]
        matrices[v] = rows
        span = _Echelon()
        checks = []
        for i, row in enumerate(rows):
            rest, tag = span.reduce(row, 1 << i)
            if rest:
                span.add(rest, tag)
            else:
                checks.append(tag)
        dim = 15 - len(span)
        capacity += dim // 2
        if dim % 2:
            in_image = np.ones(len(candidates), dtype=bool)
            for c in checks:
                in_image &= parity[candidates & c] == 0
            capacity += in_image
    capacity[0] = 0
    order = np.flatnonzero(capacity >= 38)
    return matrices, order[np.argsort(-capacity[order], kind="stable")].tolist()


def _pair_cover(matrices, t, rng, attempts):
    pivot = (t & -t).bit_length() - 1
    planes = {}
    for v, rows in matrices.items():
        # Eliminate the common unknown bit multiplying t.
        constraints = [
            row ^ (rows[pivot] if t >> i & 1 else 0)
            for i, row in enumerate(rows)
            if i != pivot
        ]
        kernel = _nullspace(constraints, 15)
        if len(kernel) >= 2:
            planes[v] = kernel
    order = list(planes)
    for _ in range(attempts):
        rng.shuffle(order)
        span = _Echelon()
        chosen = []
        for v in order:
            trial = _Echelon()
            trial.rows = span.rows.copy()
            fresh = [g for g in planes[v] if trial.add(_outer(g, v, 6))]
            for j in range(0, len(fresh) - 1, 2):
                for g in fresh[j : j + 2]:
                    span.add(_outer(g, v, 6))
                chosen.append((v, fresh[j], fresh[j + 1]))
            if len(chosen) == 38:
                return chosen
    return None


def _six_columns(block: np.ndarray, rng, attempts):
    full = [_bits(x.ravel()) for x in block[:-1]]
    z = _nullspace(full, 90)
    if len(z) != 15:
        return None
    matrices, extensions = _candidate_extensions(z)
    for t in extensions[:16]:
        pairs = _pair_cover(matrices, t, rng, attempts)
        if pairs is None:
            continue
        basis, partial = _Echelon(), _Echelon()
        for i, (v, g1, g2) in enumerate(pairs):
            for j, g in enumerate((g1, g2)):
                vec = _outer(g, v, 6)
                tag = 1 << (2 * i + j)
                basis.add(vec, tag)
                partial.add(vec & ((1 << 12) - 1), tag)
        rest, last = partial.reduce(_bits(block[-1, :2].ravel()))
        if rest:
            continue
        coordinates = []
        for x in full:
            rest, tag = basis.reduce(x)
            if rest:
                raise AssertionError("full slice outside its extension")
            coordinates.append(tag)
        coordinates.append(last)
        bits = np.array(
            [[tag >> j & 1 for tag in coordinates] for j in range(76)], np.uint8
        )
        return [
            (bits[2 * i], bits[2 * i + 1], g1, g2, v)
            for i, (v, g1, g2) in enumerate(pairs)
        ]
    return None


def _low_rank_fives(t):
    """Find groups whose 75 full slices fit in at most 36 pairs."""
    columns = np.packbits(t[:-1].transpose(2, 1, 0), axis=2, bitorder="little")
    columns = [[int.from_bytes(row, "little") for row in col] for col in columns]

    def extend(start, todo, basis, prefix):
        for i in range(start, len(columns) - todo + 1):
            trial = _Echelon()
            trial.rows = basis.rows.copy()
            for x in columns[i]:
                trial.add(x)
            if todo > 1:
                yield from extend(i + 1, todo - 1, trial, (*prefix, i))
            elif len(trial) <= 72:
                yield (*prefix, i)

    yield from extend(0, 5, _Echelon(), ())


def _five_columns(block, rng, tries):
    products = solve_block(block[:-1], rng, tries)
    if len(products) > 36:
        return None
    partial = _Echelon()
    for i, (_, _, g1, g2, v) in enumerate(products):
        for j, g in enumerate((g1, g2)):
            partial.add(_outer(g, v, 5) & 1023, 1 << (2 * i + j))
    rest, last = partial.reduce(_bits(block[-1, :2].ravel()))
    if rest:
        return None
    return [
        (
            np.append(a, np.uint8((last >> (2 * i)) & 1)),
            np.append(b, np.uint8((last >> (2 * i + 1)) & 1)),
            g1,
            g2,
            v,
        )
        for i, (a, b, g1, g2, v) in enumerate(products)
    ]


def plane_decomposition(F, valid, *, seed, tries, block_size=6):
    if F.shape[:2] != (77, 16) or not np.array_equal(
        valid.ravel(), np.arange(77 * 16) < 1219
    ):
        raise ValueError("the partial-slice solver requires 1,219 rows")
    mixed = (F ^ F[:, :1] ^ F[:1, :] ^ F[:1, :1])[1:, 1:]
    basis, directions = _independent_columns(mixed.reshape(-1, F.shape[-1]))
    t = mixed[:, :, basis]
    rng = np.random.default_rng(seed)
    solved = {}
    if len(basis) not in (23, 24, 30):
        raise ValueError(f"expected C45 mixed rank 23, 24 or 30, got {len(basis)}")
    for tail in _low_rank_fives(t) if len(basis) == 23 else [()]:
        if tail:
            solved[tail] = _five_columns(t[:, :, tail], rng, tries)
            if solved[tail] is None:
                continue
        order = [i for i in range(len(basis)) if i not in tail]
        for attempt in range(128):
            if attempt:
                rng.shuffle(order)
            result = []
            blocks = [tuple(sorted(order[i : i + 6])) for i in range(0, len(order), 6)]
            if tail:
                blocks.append(tail)
            for key in blocks:
                if key not in solved:
                    solved[key] = _six_columns(t[:, :, key], rng, tries)
                if solved[key] is None:
                    break
                for a, b, g1, g2, v in solved[key]:
                    out = np.bitwise_xor.reduce(
                        [directions[k] for j, k in enumerate(key) if v >> j & 1]
                    )
                    result.append((a, b, g1, g2, out))
            else:
                return result
    raise RuntimeError("no full partition found, try a different seed")


def build_plane_circuit(delta: np.ndarray, brot: int = 7, *, seed: int = 0):
    return build_shared_product_circuit(
        delta, brot, decompose_fn=plane_decomposition, seed=seed
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("factorization", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    words = load_angle_words(args.factorization)
    circuits = []
    for k, delta in enumerate(batch_deltas(words, 5)):
        c = build_plane_circuit(delta, seed=args.seed + k)
        print(k, c.operation_statistics().num_toffoli_like, c.num_qubits, flush=True)
        circuits.append(c)
    write_kmx_family(circuits, args.output, format="kmb", overwrite=False)
    shutil.copyfile(args.factorization, args.output / "submission.npz")
    print(
        "Toffolis per pass:",
        sum(c.operation_statistics().num_toffoli_like for c in circuits),
    )


if __name__ == "__main__":
    main()
