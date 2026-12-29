"""Build full-XOR ANGLE oracles from shared products of cached linear forms.

Address bits split into a low group (4 bits) and a high group. Both groups
get a cache of all their monomials, so any function of the high bits, and
any function of the low bits, is a CNOT parity of cached qubits. One Toffoli
computes a product (A(h) + b(l)) (B(h) + a(l)) into one output qubit; CNOT
conjugation of the other outputs in a vector v fans the product out to all of
them at no Toffoli cost. The pure high part A B and the pure low part a b are
absorbed by the final CNOTs from the caches, so each Toffoli supplies the
mixed term (A (x) a + B (x) b) (x) v.

Write the mixed part of the table as a tensor T on (high values, low values,
outputs). Contracting the high side, T is described by the subspace S of
15 x w matrices spanned by its high slices. A set of Toffolis with low pairs
P_i = span(a_i, b_i) and output vectors v_i implements T exactly when the
planes P_i (x) v_i span a space that contains S; the high functions A_i, B_i
then follow by linear algebra. Outputs are split into blocks of about six
functionals. In each block a random subspace Z of the annihilator of S with
codimension 13 is chosen; every v in the block then has a plane of low
functions inside W = Z^perp, and a greedy choice of these planes spans W.

This is our own construction from the algebraic normal form of the table. It
reuses the monomial cache of ``paired_anf_angle_k_circuit``; the pairing of a
mixed product with free pure corrections follows wahyurahmaniar's QCC ANGLE
loader write-up, as credited there.
"""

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
from .paired_anf_angle_k_circuit import _cached_monomials, _mobius

LOW_BITS = 4


# ---------------------------------------------------------------- GF(2) tools
def _nullspace(rows: list[int], n: int) -> list[int]:
    """Basis of {y : <r, y> = 0 for all r} in F_2^n."""
    pivots: dict[int, int] = {}
    for r in rows:
        for c, pr in pivots.items():
            if r >> c & 1:
                r ^= pr
        if r:
            c = r.bit_length() - 1
            for c2 in pivots:
                if pivots[c2] >> c & 1:
                    pivots[c2] ^= r
            pivots[c] = r
    basis = []
    for f in range(n):
        if f in pivots:
            continue
        y = 1 << f
        for c, r in pivots.items():
            if r >> f & 1:
                y |= 1 << c
        basis.append(y)
    return basis


class _Echelon:
    """Incremental row echelon form with a tag recording each combination."""

    def __init__(self) -> None:
        self.rows: dict[int, tuple[int, int]] = {}

    def reduce(self, v: int, tag: int = 0) -> tuple[int, int]:
        while v:
            p = v.bit_length() - 1
            if p not in self.rows:
                break
            r, t = self.rows[p]
            v ^= r
            tag ^= t
        return v, tag

    def add(self, v: int, tag: int = 0) -> bool:
        v, tag = self.reduce(v, tag)
        if v:
            self.rows[v.bit_length() - 1] = (v, tag)
        return bool(v)

    def __len__(self) -> int:
        return len(self.rows)


def _bits(values) -> int:
    out = 0
    for i, x in enumerate(values):
        if x:
            out |= 1 << i
    return out


# ------------------------------------------------------------ decomposition
def _outer(gamma: int, v: int, o: int) -> int:
    out = 0
    while gamma:
        low = gamma & -gamma
        out |= v << ((low.bit_length() - 1) * o)
        gamma ^= low
    return out


def _times(y: int, v: int, num_low: int, o: int) -> int:
    """Matrix Y (num_low x o, row-major bits) times vector v."""
    mask = (1 << o) - 1
    return _bits((((y >> (l * o)) & mask) & v).bit_count() & 1 for l in range(num_low))


def solve_block(X: np.ndarray, rng: np.random.Generator, tries: int = 8, codim: int = 13):
    """Cover one output block. X has shape (high, low, o).

    Returns terms (A, B, gamma1, gamma2, c): A, B are 0/1 arrays over the
    high values, gamma1/gamma2 bit masks over the low values, c a bit mask
    over the block's functionals; the block tensor equals the sum of
    (A (x) gamma1 + B (x) gamma2) (x) c.
    """
    num_high, num_low, o = X.shape
    n = num_low * o
    slices = [_bits(X[h].reshape(-1)) for h in range(num_high)]
    if not any(slices):
        return []
    perp = _nullspace(slices, n)
    best = None
    for _ in range(tries):
        c = min(codim, len(perp))
        # A random c-dimensional subspace Z of S^perp.
        Z = _Echelon()
        while len(Z) < c:
            combo = 0
            for i in np.flatnonzero(rng.integers(0, 2, len(perp))):
                combo ^= perp[i]
            Z.add(combo)
        zrows = [r for r, _ in Z.rows.values()]
        target = n - c
        planes: dict[int, list[int]] = {}
        for v in range(1, 1 << o):
            planes[v] = _nullspace([_times(y, v, num_low, o) for y in zrows], num_low)
        span = _Echelon()
        chosen: list[tuple[int, int, int]] = []  # (v, gamma1, gamma2 or 0)
        order = list(planes)
        for single in (False, True):
            progress = True
            while progress and len(span) < target:
                progress = False
                rng.shuffle(order)
                for v in order:
                    trial = _Echelon()
                    trial.rows = dict(span.rows)
                    fresh = [g for g in planes[v] if trial.add(_outer(g, v, o))]
                    usable = len(fresh) if single else len(fresh) - len(fresh) % 2
                    for i in range(0, usable, 2):
                        pair = fresh[i:i + 2]
                        for g in pair:
                            span.add(_outer(g, v, o))
                        chosen.append((v, pair[0], pair[1] if len(pair) > 1 else 0))
                        progress = True
                    if len(span) >= target:
                        break
        if len(span) < target:
            continue
        if best is None or len(chosen) < len(best):
            best = chosen
    if best is None:
        raise RuntimeError("block cover failed")
    # Solve each high slice in the chosen basis.
    basis = _Echelon()
    for i, (v, g1, g2) in enumerate(best):
        basis.add(_outer(g1, v, o), 1 << (2 * i))
        if g2:
            basis.add(_outer(g2, v, o), 1 << (2 * i + 1))
    A = np.zeros((len(best), num_high), np.uint8)
    B = np.zeros((len(best), num_high), np.uint8)
    for h, t in enumerate(slices):
        rest, tag = basis.reduce(t)
        if rest:
            raise RuntimeError("slice outside the cover")
        for i in range(len(best)):
            A[i, h] = tag >> (2 * i) & 1
            B[i, h] = tag >> (2 * i + 1) & 1
    return [(A[i], B[i], g1, g2, v) for i, (v, g1, g2) in enumerate(best)]


def _independent_columns(F: np.ndarray) -> tuple[list[int], np.ndarray]:
    """Columns forming a basis, and D with F = F[:, basis] D over GF(2)."""
    rows = [_bits(col) for col in F.T]
    ech = _Echelon()
    basis: list[int] = []
    D = np.zeros((0, F.shape[1]), np.uint8)
    coeff: list[int] = []
    for j, r in enumerate(rows):
        rest, tag = ech.reduce(r, 0)
        if rest:
            ech.add(r, 1 << len(basis))
            basis.append(j)
            coeff.append(1 << (len(basis) - 1))
        else:
            coeff.append(tag)
    D = np.array([[coeff[j] >> i & 1 for j in range(F.shape[1])] for i in range(len(basis))], np.uint8)
    return basis, D


def decompose(F: np.ndarray, valid: np.ndarray, *, block_size: int, seed: int, tries: int):
    """Return the product list for a table F of shape (high, 16, width)."""
    num_high, num_low_all, width = F.shape
    flat = F.reshape(-1, width)[valid.reshape(-1)]
    basis, D = _independent_columns(flat)
    Find = F[:, :, basis]
    T = (Find ^ Find[:, :1] ^ Find[:1, :] ^ Find[:1, :1])[1:, 1:]  # (H-1, 15, w)
    # Outputs whose mixed parts are combinations of others need no products.
    basis2, D2 = _independent_columns(T.reshape(-1, T.shape[2]))
    D = (D2.astype(int) @ D) % 2
    T = T[:, :, basis2]
    w = len(basis2)
    ranks = [len(_Echelon_from(T[:, :, j])) for j in range(w)]
    low_rank = [j for j in range(w) if ranks[j] < 15]
    generic = [j for j in range(w) if ranks[j] >= 15]
    best = None
    sizes = range(max(1, len(generic) // 8), len(generic) // 5 + 2) if block_size <= 0 else \
        [max(1, round(len(generic) / block_size))]
    for count in sizes:
        rng = np.random.default_rng(seed)
        blocks = [[j] for j in low_rank]
        for b in range(count):
            blocks.append(generic[b * len(generic) // count:(b + 1) * len(generic) // count])
        products = []
        for block in blocks:
            if not block:
                continue
            for A, B, g1, g2, c in solve_block(T[:, :, block], rng, tries):
                v = np.zeros(w, np.int64)
                for i, j in enumerate(block):
                    if c >> i & 1:
                        v[j] = 1
                products.append((A, B, g1, g2, (v @ D) % 2))
        if best is None or len(products) < len(best):
            best = products
    return best


def _Echelon_from(M: np.ndarray) -> _Echelon:
    e = _Echelon()
    for row in M:
        e.add(_bits(row))
    return e


# ------------------------------------------------------------------ circuit
def _anf(values: np.ndarray) -> np.ndarray:
    out = np.array(values, dtype=bool).copy()
    _mobius(out, axis=0)
    return out


def build_shared_product_circuit(
    delta: np.ndarray, brot: int, *, block_size: int = 0, seed: int = 0, tries: int = 8,
    qubit_cap: int = 128, decompose_fn=decompose,
) -> km.Circuit:
    num_rows, batch_size = delta.shape
    address_bits = (num_rows - 1).bit_length()
    low_size = 1 << LOW_BITS
    high_size = (num_rows + low_size - 1) // low_size
    width = batch_size * brot
    F = np.zeros((high_size * low_size, width), np.uint8)
    F[:num_rows] = ((delta[:, :, None] >> np.arange(brot)) & 1).reshape(num_rows, width)
    valid = np.zeros(high_size * low_size, bool)
    valid[:num_rows] = True
    F = F.reshape(high_size, low_size, width)
    valid = valid.reshape(high_size, low_size)
    # Unused addresses take the values that make their mixed terms vanish.
    filler = F[:, :1] ^ F[:1, :] ^ F[:1, :1]
    F[~valid] = filler[~valid]

    products = decompose_fn(F, valid, block_size=block_size, seed=seed, tries=tries)

    # Exact accumulation of the products; the remainder must be separable.
    E = np.zeros_like(F)
    terms = []
    for A, B, g1, g2, v in products:
        Ah = np.concatenate(([0], A)).astype(np.uint8)
        Bh = np.concatenate(([0], B)).astype(np.uint8)
        a1 = np.array([0] + [g1 >> l & 1 for l in range(low_size - 1)], np.uint8)
        a2 = np.array([0] + [g2 >> l & 1 for l in range(low_size - 1)], np.uint8)
        left = Ah[:, None] ^ a2[None, :]
        right = Bh[:, None] ^ a1[None, :]
        E ^= (left & right)[:, :, None] * v[None, None, :].astype(np.uint8)
        terms.append((Ah, a2, Bh, a1, v))
    R = F ^ E
    sep = R[:, :1] ^ R[:1, :] ^ R[:1, :1]
    if np.any((R ^ sep)[valid]):
        raise AssertionError("remainder is not separable")
    pure_high = _anf(R[:, 0])                      # (high_size, width)
    pure_low = _anf(R[0] ^ R[0, :1])               # (16, width), constant 0

    builder = km.CircuitBuilder()
    selection = builder.create_quantum_register(address_bits, SELECTION_REGISTER)
    registers = [builder.create_quantum_register(brot, word_register(j)) for j in range(batch_size)]
    target = km.array([q for register in registers for q in register])
    lo, hi = selection[:LOW_BITS], selection[LOW_BITS:]

    with _cached_monomials(builder, lo, low_size) as low_mon, \
            _cached_monomials(builder, hi, high_size) as high_mon:
        mixing = builder.alloc_qubits(2)

        def load(qubit, high_values, low_values, sign=None):
            ha = _anf(high_values)
            la = _anf(low_values)
            controls = [high_mon[m] for m in np.flatnonzero(ha) if m] + \
                       [low_mon[m] for m in np.flatnonzero(la) if m]
            if len(controls):
                builder.cx(km.array(controls), qubit)
            if ha[0] ^ la[0]:
                builder.x(qubit)

        for Ah, a2, Bh, a1, v in terms:
            outs = [target[int(j)] for j in np.flatnonzero(v)]
            load(mixing[0], Ah, a2)
            load(mixing[1], Bh, a1)
            head, rest = outs[0], km.array(outs[1:])
            if len(outs) > 1:
                builder.cx(head, rest)
            builder.ccx(mixing[0], mixing[1], head)
            if len(outs) > 1:
                builder.cx(head, rest)
            load(mixing[0], Ah, a2)
            load(mixing[1], Bh, a1)
        builder.free(mixing)

        for j in range(width):
            if pure_high[0, j]:
                builder.x(target[j])
        for m in range(1, high_size):
            outs = [target[int(j)] for j in np.flatnonzero(pure_high[m])]
            if outs:
                builder.cx(high_mon[m], km.array(outs))
        for m in range(1, low_size):
            outs = [target[int(j)] for j in np.flatnonzero(pure_low[m])]
            if outs:
                builder.cx(low_mon[m], km.array(outs))

    circuit = builder.finish_circuit()
    if circuit.num_qubits > qubit_cap:
        raise ValueError(f"Built circuit uses {circuit.num_qubits} qubits, above cap {qubit_cap}.")
    return circuit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("factorization", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--brot", type=int, default=7)
    parser.add_argument("--batch-size", type=int, default=5)
    parser.add_argument("--block-size", type=int, default=0,
                        help="target functionals per block; 0 tries several block counts")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--tries", type=int, default=8)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    words = load_angle_words(args.factorization)
    circuits = []
    for k, delta in enumerate(batch_deltas(words, args.batch_size)):
        c = build_shared_product_circuit(delta, args.brot, block_size=args.block_size,
                                         seed=args.seed + k, tries=args.tries)
        print(k, c.operation_statistics().num_toffoli_like, c.num_qubits, flush=True)
        circuits.append(c)
    write_kmx_family(circuits, args.output, format="kmb", overwrite=args.overwrite)
    shutil.copyfile(args.factorization, args.output / "submission.npz")
    print(f"Wrote {len(circuits)} circuits, max {max(c.num_qubits for c in circuits)} qubits, "
          f"{sum(c.operation_statistics().num_toffoli_like for c in circuits)} Toffolis per pass.")


if __name__ == "__main__":
    main()
