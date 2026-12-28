"""Full-XOR ANGLE_k oracles with cached high and low monomials and paired products.

The address is split into ``low_bits`` low bits and the remaining high bits.
Every non-trivial monomial of both groups is computed once into workspace
(one AND each) and cleared at the end by measurement, so it costs no further
Toffolis. With both caches live:

* terms that depend only on the high bits or only on the low bits are
  CNOT fan-outs from cached monomials into the word registers (no Toffolis);
* each mixed term is produced by one Toffoli on two XOR-combined controls,
  ``(a.lo + x.hi) * (a'.lo + y.hi)``, whose mixed part ``a (x) y + a' (x) x``
  covers two low-feature slices of one output direction at once. The pure
  parts of the product, ``(a.lo)(a'.lo)`` and ``(x.hi)(y.hi)``, are folded
  into the free fan-outs.

The output direction of each Toffoli is any GF(2) combination of word bits,
applied by conjugating one target bit with CNOTs, so the cost of a pair of
low features is the GF(2) rank of their joint high-by-output slice. The low
feature basis and its pairing are chosen by a seeded local search.

The paired mixed-product identity is the one described in wahyurahmaniar's
QCC ANGLE loader write-up (credited in ``paired_anf_angle_k_circuit.py``);
this module is an independent implementation with both monomial caches.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass, field
import json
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

QUBIT_CAP = 128


# ---------------------------------------------------------------------------
# GF(2) helpers on Python ints (bit i = column i)
# ---------------------------------------------------------------------------


def _pack(bits: np.ndarray) -> list[int]:
    """Rows of a 0/1 matrix as Python ints."""
    weights = [1 << i for i in range(bits.shape[1])]
    return [sum(w for w, b in zip(weights, row) if b) for row in bits.tolist()]


def _rank(rows) -> int:
    basis: dict[int, int] = {}
    for value in rows:
        while value:
            pivot = value.bit_length() - 1
            if pivot in basis:
                value ^= basis[pivot]
            else:
                basis[pivot] = value
                break
    return len(basis)


def _row_basis(rows: list[int]) -> list[int]:
    """Fully reduced basis (one pivot per vector) of the span of ``rows``."""
    basis: dict[int, int] = {}
    for value in rows:
        for pivot, vector in basis.items():
            if value >> pivot & 1:
                value ^= vector
        if value:
            pivot = value.bit_length() - 1
            for other in list(basis):
                if basis[other] >> pivot & 1:
                    basis[other] ^= value
            basis[pivot] = value
    return [basis[p] for p in sorted(basis)]


def _coordinates(value: int, basis: list[int]) -> int:
    """Bit k set iff basis[k] is in the expansion of ``value`` (basis fully reduced)."""
    coords = 0
    for k, vector in enumerate(basis):
        pivot = vector.bit_length() - 1
        if value >> pivot & 1:
            coords |= 1 << k
            value ^= vector
    if value:
        raise ValueError("value is outside the span")
    return coords


def _invert(matrix: list[int], n: int) -> list[int]:
    """Inverse of an invertible n x n GF(2) matrix given as row ints."""
    rows = [(matrix[i], 1 << i) for i in range(n)]
    for col in range(n):
        pivot = next(i for i in range(col, n) if rows[i][0] >> col & 1)
        rows[col], rows[pivot] = rows[pivot], rows[col]
        for i in range(n):
            if i != col and rows[i][0] >> col & 1:
                rows[i] = (rows[i][0] ^ rows[col][0], rows[i][1] ^ rows[col][1])
    return [rows[i][1] for i in range(n)]


def _mobius_rows(values: np.ndarray) -> np.ndarray:
    """Truth table (axis 0 over a prefix-closed index set) to ANF coefficients."""
    size = 1 << max(0, (len(values) - 1).bit_length())
    table = np.zeros((size, *values.shape[1:]), dtype=bool)
    table[: len(values)] = values
    indices = np.arange(size)
    for bit in range(size.bit_length() - 1):
        selected = indices[(indices >> bit) & 1 == 1]
        table[selected] ^= table[selected ^ (1 << bit)]
    return table[: len(values)]


def _dependent_columns(table: np.ndarray) -> list[tuple[int, list[int]]]:
    """Columns that are XORs of earlier independent columns, with their sources."""
    basis: dict[int, tuple[int, int]] = {}
    relations = []
    for index, column in enumerate(table.T):
        value = int("".join("1" if b else "0" for b in column[::-1]) or "0", 2)
        sources = 0
        while value:
            pivot = value.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = (value, sources ^ (1 << index))
                break
            vector, indices = basis[pivot]
            value ^= vector
            sources ^= indices
        else:
            relations.append((index, [i for i in range(index) if sources >> i & 1]))
    return relations


# ---------------------------------------------------------------------------
# Plan: decomposition of one oracle
# ---------------------------------------------------------------------------


@dataclass
class Product:
    """One Toffoli: (lo1.lo + hi1.hi) * (lo2.lo + hi2.hi) into output ``out``."""

    lo1: int
    hi1: int
    lo2: int
    hi2: int
    out: int  # bitmask over independent columns


@dataclass
class Plan:
    low_bits: int
    high_size: int
    columns: list[int]  # independent target columns, in order
    relations: list[tuple[int, list[int]]]
    products: list[Product] = field(default_factory=list)
    pure_high: np.ndarray | None = None  # (high_size, len(columns)) ANF coefficients
    pure_low: np.ndarray | None = None  # (low_size, len(columns)) ANF coefficients, row 0 unused

    @property
    def toffolis(self) -> int:
        cached_high = sum(1 for h in range(1, self.high_size) if h & (h - 1))
        cached_low = sum(1 for l in range(1, 1 << self.low_bits) if l & (l - 1))
        return cached_high + cached_low + len(self.products)


def _monomial_tables(size: int) -> np.ndarray:
    """(size, size) bool: [mask, value] = monomial ``mask`` evaluated at ``value``."""
    masks = np.arange(size)[:, None]
    values = np.arange(size)[None, :]
    return (values & masks) == masks


def _pair_cost(slice_rows: list[list[int]], a: int, b: int | None) -> int:
    rows = list(slice_rows[a])
    if b is not None:
        rows += slice_rows[b]
    return _rank(rows)


def _combine(slices: list[list[int]], vector: int) -> list[int]:
    out = None
    for i, rows in enumerate(slices):
        if vector >> i & 1:
            out = list(rows) if out is None else [x ^ y for x, y in zip(out, rows)]
    return out if out is not None else [0] * len(slices[0])


def plan_oracle(
    delta: np.ndarray,
    brot: int,
    *,
    low_bits: int = 4,
    search_steps: int = 3000,
    seed: int = 0,
) -> Plan:
    num_rows, batch_size = delta.shape
    address_bits = (num_rows - 1).bit_length()
    low_size = 1 << low_bits
    high_size = (num_rows + low_size - 1) // low_size
    width = batch_size * brot
    bits = ((delta[:, :, None] >> np.arange(brot)) & 1).reshape(num_rows, width).astype(bool)

    relations = _dependent_columns(bits)
    dependent = {c for c, _ in relations}
    columns = [c for c in range(width) if c not in dependent]
    table = np.zeros((high_size * low_size, len(columns)), dtype=bool)
    table[:num_rows] = bits[:, columns]
    table = table.reshape(high_size, low_size, len(columns))

    # ANF over the high index (prefix-closed set 0..high_size-1) per low value.
    coeff_high = _mobius_rows(table)  # [H, lo, col]
    # Don't-care rows (last high value, low values beyond the valid range):
    # their high-ANF entries only affect H = high_size - 1. Choose them so
    # that the last high monomial carries as few low monomials as possible.
    last_valid = num_rows - (high_size - 1) * low_size
    last = high_size - 1
    for low in range(last_valid, low_size):
        acc = np.zeros(len(columns), dtype=bool)
        for sub in range(low):
            if sub & low == sub:
                acc ^= coeff_high[last, sub]
        coeff_high[last, low] = acc
    coeff = np.swapaxes(_mobius_rows(np.swapaxes(coeff_high, 0, 1)), 0, 1)  # [H, L, col]

    pure_high = coeff[:, 0, :].copy()
    pure_low = coeff[0, :, :].copy()
    pure_low[0] = False
    mixed = coeff[1:, 1:, :]  # [H-1, L-1, col]
    n_low = low_size - 1
    slices = [_pack(mixed[:, l, :]) for l in range(n_low)]  # rows over H

    # Local search over the low feature basis and its pairing.
    rng = np.random.default_rng(seed)
    basis = [1 << i for i in range(n_low)]  # vectors over low monomials 1..n_low
    # In basis coordinates, slice of basis vector i is sum_L inv[L][i] * slices[L].
    def slice_of(vector_index_coords: list[int]) -> list[list[int]]:
        inv = _invert(basis, n_low)
        out = []
        for i in range(n_low):
            combo = 0
            for L in range(n_low):
                if inv[L] >> i & 1:
                    combo |= 1 << L
            out.append(_combine(slices, combo))
        return out

    def total(order: list[int], feature_slices: list[list[int]]) -> tuple[int, list[int]]:
        costs = []
        tail = 3 if n_low % 2 and n_low >= 3 else (1 if n_low % 2 else 0)
        for p in range(0, n_low - tail, 2):
            costs.append(_pair_cost(feature_slices, order[p], order[p + 1]))
        if tail == 3:
            costs.append(len(_triple_products(feature_slices, order[-3:], lambda i: 1 << i)))
        elif tail == 1:
            costs.append(_pair_cost(feature_slices, order[-1], None))
        return sum(costs), costs

    feature_slices = slice_of(basis)
    order = list(range(n_low))
    best_cost, _ = total(order, feature_slices)
    best = (list(basis), list(order), best_cost)
    current_cost = best_cost
    for step in range(search_steps):
        trial_basis = list(basis)
        trial_order = list(order)
        move = rng.integers(3)
        if move == 0:
            i, j = rng.choice(n_low, size=2, replace=False)
            trial_basis[i] ^= trial_basis[j]
        elif move == 1:
            i, j = rng.choice(n_low, size=2, replace=False)
            trial_order[i], trial_order[j] = trial_order[j], trial_order[i]
        else:
            i, j = rng.choice(n_low, size=2, replace=False)
            trial_basis[i] ^= trial_basis[j]
            k, m = rng.choice(n_low, size=2, replace=False)
            trial_order[k], trial_order[m] = trial_order[m], trial_order[k]
        saved = basis
        basis = trial_basis
        trial_slices = slice_of(basis)
        cost, _ = total(trial_order, trial_slices)
        if cost <= current_cost or rng.random() < 0.02:
            order, feature_slices, current_cost = trial_order, trial_slices, cost
            if cost < best[2]:
                best = (list(basis), list(order), cost)
        else:
            basis = saved
    basis, order, _ = best
    feature_slices = slice_of(basis)

    # Emit products. Features: basis[i] over low monomials (bit L-1 -> mask L).
    def low_vector(i: int) -> int:
        return basis[i] << 1  # bit L for low monomial L

    products: list[Product] = []
    tail = 3 if n_low % 2 and n_low >= 3 else (1 if n_low % 2 else 0)
    groups = [(order[p], order[p + 1]) for p in range(0, n_low - tail, 2)]
    if tail == 1:
        groups.append((order[-1], None))
    for first, second in groups:
        rows = list(feature_slices[first]) + (list(feature_slices[second]) if second is not None else [])
        out_basis = _row_basis(rows)
        nh = len(slices[0])
        coords = [_coordinates(row, out_basis) for row in rows]
        for k, out in enumerate(out_basis):
            # hi vector paired with `first` (y) and with `second` (x)
            y = sum(1 << (h + 1) for h in range(nh) if coords[h] >> k & 1)
            if second is None:
                products.append(Product(low_vector(first), 0, 0, y, out))
            else:
                x = sum(1 << (h + 1) for h in range(nh) if coords[nh + h] >> k & 1)
                # (a.lo + x.hi)(a'.lo + y.hi): mixed = a (x) y + a' (x) x
                products.append(Product(low_vector(first), x, low_vector(second), y, out))
    if tail == 3:
        products.extend(_triple_products(feature_slices, order[-3:], low_vector))

    plan = Plan(low_bits=low_bits, high_size=high_size, columns=columns, relations=relations,
                products=products, pure_high=pure_high, pure_low=pure_low)
    _fold_pure_terms(plan)
    _check_plan(plan, table, num_rows)
    return plan


def _emit_parts(out: int, parts: list[tuple[int, int]]) -> list[Product]:
    """Products that add sum(lo (x) hi for (lo, hi) in parts) in direction ``out``."""
    parts = [(lo, hi) for lo, hi in parts if hi]
    if not parts:
        return []
    if len(parts) == 1:
        (u, hu), = parts
        return [Product(u, 0, 0, hu, out)]
    (u, hu), (v, hv) = parts
    # (u.lo + hv.hi)(v.lo + hu.hi) has mixed part u (x) hu + v (x) hv.
    return [Product(u, hv, v, hu, out)]


def _triple_products(feature_slices, triple, low_vector) -> list[Product]:
    """Three low features with shared outputs: 1.5 products per full output.

    For two output directions k1, k2 that both need all three features
    (s, a, b), one product in direction c1 + c2 clears s for k1 and b for k2;
    each output then has two features left, one product each.
    """
    s_i, a_i, b_i = triple
    nh = len(feature_slices[s_i])
    rows = list(feature_slices[s_i]) + list(feature_slices[a_i]) + list(feature_slices[b_i])
    out_basis = _row_basis(rows)
    coords = [_coordinates(row, out_basis) for row in rows]
    s, a, b = low_vector(s_i), low_vector(a_i), low_vector(b_i)
    full, products = [], []
    for k, out in enumerate(out_basis):
        hs, ha, hb = (sum(1 << (h + 1) for h in range(nh) if coords[block * nh + h] >> k & 1)
                      for block in range(3))
        if hs and ha and hb:
            full.append((out, hs, ha, hb))
        else:
            products += _emit_parts(out, [(s, hs), (a, ha), (b, hb)])
    for first, second in zip(full[0::2], full[1::2]):
        c1, s1, a1, b1 = first
        c2, s2, a2, b2 = second
        products.append(Product(s, b2, b, s1, c1 ^ c2))  # s (x) s1 + b (x) b2 on c1 and c2
        products += _emit_parts(c1, [(a, a1), (b, b1 ^ b2)])
        products += _emit_parts(c2, [(s, s1 ^ s2), (a, a2)])
    if len(full) % 2:
        c, hs, ha, hb = full[-1]
        products += _emit_parts(c, [(s, hs), (a, ha)])
        products += _emit_parts(c, [(b, hb)])
    return products


def _fold_pure_terms(plan: Plan) -> None:
    """Add the pure-low and pure-high parts of every product to the fan-outs."""
    low_size = 1 << plan.low_bits
    lo_tables = _monomial_tables(low_size)  # [mask, value]
    hi_tables = _monomial_tables(1 << max(0, (plan.high_size - 1).bit_length()))[: plan.high_size, : plan.high_size]
    ncol = len(plan.columns)
    lo_extra = np.zeros((low_size, ncol), dtype=bool)
    hi_extra = np.zeros((plan.high_size, ncol), dtype=bool)
    for p in plan.products:
        out = np.array([(p.out >> c) & 1 for c in range(ncol)], dtype=bool)
        f_lo1 = np.bitwise_xor.reduce(lo_tables[[m for m in range(low_size) if p.lo1 >> m & 1]], axis=0) if p.lo1 else np.zeros(low_size, bool)
        f_lo2 = np.bitwise_xor.reduce(lo_tables[[m for m in range(low_size) if p.lo2 >> m & 1]], axis=0) if p.lo2 else np.zeros(low_size, bool)
        f_hi1 = np.bitwise_xor.reduce(hi_tables[[m for m in range(plan.high_size) if p.hi1 >> m & 1]], axis=0) if p.hi1 else np.zeros(plan.high_size, bool)
        f_hi2 = np.bitwise_xor.reduce(hi_tables[[m for m in range(plan.high_size) if p.hi2 >> m & 1]], axis=0) if p.hi2 else np.zeros(plan.high_size, bool)
        lo_anf = _mobius_rows(f_lo1 & f_lo2)
        hi_anf = _mobius_rows(f_hi1 & f_hi2)
        lo_extra ^= lo_anf[:, None] & out[None, :]
        hi_extra ^= hi_anf[:, None] & out[None, :]
    # The constant (mask 0) of a pure-low product is a global constant.
    hi_extra[0] ^= lo_extra[0]
    lo_extra[0] = False
    plan.pure_low = plan.pure_low ^ lo_extra
    plan.pure_high = plan.pure_high ^ hi_extra


def _check_plan(plan: Plan, table: np.ndarray, num_rows: int) -> None:
    """Classically evaluate the plan on every valid address."""
    low_size = 1 << plan.low_bits
    lo_tables = _monomial_tables(low_size)
    hsz = plan.high_size
    hi_tables = _monomial_tables(1 << max(0, (hsz - 1).bit_length()))[:hsz, :hsz]
    ncol = len(plan.columns)
    result = np.zeros((hsz, low_size, ncol), dtype=bool)
    # pure parts
    result ^= (hi_tables.T.astype(np.uint8) @ plan.pure_high.astype(np.uint8) % 2).astype(bool)[:, None, :]
    result ^= (lo_tables.T.astype(np.uint8) @ plan.pure_low.astype(np.uint8) % 2).astype(bool)[None, :, :]

    def evaluate(lo_vec, hi_vec):
        f_lo = np.zeros(low_size, bool)
        for m in range(low_size):
            if lo_vec >> m & 1:
                f_lo ^= lo_tables[m]
        f_hi = np.zeros(hsz, bool)
        for m in range(hsz):
            if hi_vec >> m & 1:
                f_hi ^= hi_tables[m]
        return f_hi[:, None] ^ f_lo[None, :]

    for p in plan.products:
        out = np.array([(p.out >> c) & 1 for c in range(ncol)], dtype=bool)
        value = evaluate(p.lo1, p.hi1) & evaluate(p.lo2, p.hi2)
        result ^= value[:, :, None] & out[None, None, :]
    flat = result.reshape(-1, ncol)[:num_rows]
    expected = table.reshape(-1, ncol)[:num_rows]
    if not np.array_equal(flat, expected):
        raise AssertionError("plan does not reproduce the table")


# ---------------------------------------------------------------------------
# Circuit
# ---------------------------------------------------------------------------


def build_circuit(plan: Plan, num_rows: int, batch_size: int, brot: int) -> km.Circuit:
    address_bits = (num_rows - 1).bit_length()
    low_size = 1 << plan.low_bits
    builder = km.CircuitBuilder()
    selection = builder.create_quantum_register(address_bits, SELECTION_REGISTER)
    registers = [builder.create_quantum_register(brot, word_register(j)) for j in range(batch_size)]
    target = km.array([q for register in registers for q in register])
    lo_bits = selection[: plan.low_bits]
    hi_bits = selection[plan.low_bits:]

    def conjugate_dependent() -> None:
        for column, sources in plan.relations:
            if sources:
                builder.cx(km.array([target[s] for s in sources]), target[column])

    conjugate_dependent()

    # Caches.
    hi_wire: dict[int, km.q] = {}
    lo_wire: dict[int, km.q] = {}
    steps: list[tuple[km.q, km.q, km.q]] = []
    for bit in range(len(hi_bits)):
        hi_wire[1 << bit] = hi_bits[bit]
    for bit in range(plan.low_bits):
        lo_wire[1 << bit] = lo_bits[bit]
    hi_masks = [h for h in range(1, plan.high_size) if h & (h - 1)]
    lo_masks = [l for l in range(1, low_size) if l & (l - 1)]
    cache = builder.alloc_qubits(len(hi_masks) + len(lo_masks))
    pool = iter(cache)
    for mask in hi_masks:
        low = mask & -mask
        wire = next(pool)
        builder.init_and(hi_wire[low], hi_wire[mask ^ low], wire)
        steps.append((hi_wire[low], hi_wire[mask ^ low], wire))
        hi_wire[mask] = wire
    for mask in lo_masks:
        low = mask & -mask
        wire = next(pool)
        builder.init_and(lo_wire[low], lo_wire[mask ^ low], wire)
        steps.append((lo_wire[low], lo_wire[mask ^ low], wire))
        lo_wire[mask] = wire

    mixing = builder.alloc_qubits(2)

    def sources(lo_vec: int, hi_vec: int) -> list[km.q]:
        wires = [lo_wire[m] for m in range(1, low_size) if lo_vec >> m & 1]
        wires += [hi_wire[m] for m in range(1, plan.high_size) if hi_vec >> m & 1]
        return wires

    def accumulate(wires: list[km.q], into: km.q) -> None:
        if wires:
            builder.cx(km.array(wires), into)

    columns = plan.columns
    for p in plan.products:
        if p.lo1 & 1 or p.lo2 & 1 or p.hi1 & 1 or p.hi2 & 1:
            raise AssertionError("constant terms are not expected in product controls")
        out_cols = [columns[c] for c in range(len(columns)) if p.out >> c & 1]
        pivot, rest = out_cols[0], out_cols[1:]
        w1, w2 = sources(p.lo1, p.hi1), sources(p.lo2, p.hi2)
        accumulate(w1, mixing[0])
        accumulate(w2, mixing[1])
        for q in rest:
            builder.cx(target[pivot], target[q])
        builder.ccx(mixing[0], mixing[1], target[pivot])
        for q in rest:
            builder.cx(target[pivot], target[q])
        accumulate(w2, mixing[1])
        accumulate(w1, mixing[0])
    builder.free(mixing)

    # Pure fan-outs.
    for c, column in enumerate(columns):
        if plan.pure_high[0, c]:
            builder.x(target[column])
    for mask in range(1, plan.high_size):
        outs = [columns[c] for c in range(len(columns)) if plan.pure_high[mask, c]]
        if outs:
            builder.cx(hi_wire[mask], km.array([target[o] for o in outs]))
    for mask in range(1, low_size):
        outs = [columns[c] for c in range(len(columns)) if plan.pure_low[mask, c]]
        if outs:
            builder.cx(lo_wire[mask], km.array([target[o] for o in outs]))

    for left, right, result in reversed(steps):
        builder.del_and(left, right, result)
    builder.free(cache)
    conjugate_dependent()
    circuit = builder.finish_circuit()
    if circuit.num_qubits > QUBIT_CAP:
        raise ValueError(f"circuit uses {circuit.num_qubits} qubits, above the cap {QUBIT_CAP}")
    return circuit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("factorization", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--brot", type=int, default=7)
    parser.add_argument("--batch-size", type=int, default=5)
    parser.add_argument("--low-bits", type=int, default=4)
    parser.add_argument("--search-steps", type=int, default=3000)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    words = load_angle_words(args.factorization)
    if np.any(words >= (1 << args.brot)):
        parser.error("angle words must fit within brot bits")
    deltas = batch_deltas(words, args.batch_size)
    circuits, report = [], []
    for k, delta in enumerate(deltas):
        plan = plan_oracle(delta, args.brot, low_bits=args.low_bits,
                           search_steps=args.search_steps, seed=args.seed + k)
        circuit = build_circuit(plan, len(delta), args.batch_size, args.brot)
        toffolis = int(circuit.operation_statistics().num_toffoli_like)
        report.append({"k": k, "toffolis": toffolis, "planned": plan.toffolis,
                       "products": len(plan.products), "qubits": int(circuit.num_qubits)})
        print(json.dumps(report[-1]), flush=True)
        circuits.append(circuit)
    write_kmx_family(circuits, args.output, format="kmb", overwrite=True)
    shutil.copyfile(args.factorization, args.output / "submission.npz")
    print(json.dumps({"circuits": len(circuits),
                      "toffolis_per_pass": sum(r["toffolis"] for r in report),
                      "max_qubits": max(r["qubits"] for r in report)}))


if __name__ == "__main__":
    main()
