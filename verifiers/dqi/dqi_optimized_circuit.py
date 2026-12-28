"""Build the DQI decoder using quadratic-tower inversion for GF(2^12).

Run with `python -m verifiers.dqi.dqi_optimized_circuit submission/candidates/dqi.kmb`.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from functools import lru_cache, reduce
from operator import xor
from pathlib import Path

import kickmix as km

from .dqi_reference_circuit import ProosAndZalkaDecoder, build_reference_circuit


@lru_cache(maxsize=32)
def _xor_map_indices(columns: tuple[int, ...], target_width: int) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """Compile the ordered CNOT indices for a recurring linear map."""
    pairs = [(i, j) for i, column in enumerate(columns)
             for j in range(target_width) if column >> j & 1]
    if not pairs:
        return (), ()
    controls, targets = zip(*pairs)
    return controls, targets


def _xor_map(builder: km.CircuitBuilder, source: km.array, target: km.array,
             columns: tuple[int, ...]) -> None:
    control_indices, target_indices = _xor_map_indices(columns, len(target))
    if control_indices:
        controls, targets = tuple(source), tuple(target)
        builder.cx(km.array([controls[i] for i in control_indices]),
                   km.array([targets[j] for j in target_indices]))


@dataclass(frozen=True)
class InverseWork:
    a: km.array
    b: km.array
    norm: km.array
    norm_inverse: km.array
    chain: km.array | InverseWork
    output: tuple[km.array, km.array] | None


class QuadraticTowerInverse:
    """Inversion in a quadratic field extension with t² + t + k = 0."""

    def __init__(self, field: km.GF2Field, *, nested: bool = False):
        half = self.half = field.degree // 2
        subfield_size = 1 << half
        field_size = 1 << field.degree
        self.subfield = subfield = km.GF2Field(half)
        self.norm_tower = QuadraticTowerInverse(subfield) if nested and half == 6 else None
        modulus = int(subfield.modulus)

        # Embed the polynomial basis of the library's six-bit field.
        def polynomial(x: int) -> int:
            return reduce(xor, (field.pow(x, i) for i in range(half + 1) if modulus >> i & 1), 0)

        root = next(x for x in range(2, field_size) if polynomial(x) == 0)
        basis = tuple(field.pow(root, i) for i in range(half))
        embedding = [reduce(xor, (b for i, b in enumerate(basis) if x >> i & 1), 0)
                     for x in range(subfield_size)]
        outside = next(x for x in range(2, field_size) if field.pow(x, subfield_size) != x)
        t = field.div(outside, field.pow(outside, subfield_size) ^ outside)
        t_basis = tuple(field.mul(t, b) for b in basis)
        self.to_standard = basis + t_basis
        coordinates = {a ^ field.mul(t, b): ia | (ib << half)
                       for ia, a in enumerate(embedding) for ib, b in enumerate(embedding)}
        self.from_standard = tuple(coordinates[1 << i] for i in range(field.degree))

        k = coordinates[field.square(t) ^ t]
        self.square = tuple(subfield.square(1 << i) for i in range(half))
        self.scaled_square = tuple(subfield.mul(k, s) for s in self.square)

    def _change_norm(self, builder: km.CircuitBuilder, a: km.array,
                     b: km.array, norm: km.array) -> None:
        _xor_map(builder, a, norm, self.square)
        _xor_map(builder, b, norm, self.scaled_square)

    def _init_product(self, builder: km.CircuitBuilder, lhs: km.array,
                      rhs: km.array) -> km.array:
        return builder.init_gf2_mul(lhs, rhs, field=self.subfield)

    def _init_output(self, builder: km.CircuitBuilder, a: km.array, b: km.array,
                     norm_inverse: km.array, target: km.array) -> tuple[km.array, km.array] | None:
        inverse_a = self._init_product(builder, a, norm_inverse)
        inverse_b = self._init_product(builder, b, norm_inverse)
        _xor_map(builder, inverse_a + inverse_b, target, self.to_standard)
        return inverse_a, inverse_b

    def _del_output(self, builder: km.CircuitBuilder, target: km.array,
                    work: InverseWork) -> km.array:
        assert work.output is not None
        inverse_a, inverse_b = work.output
        _xor_map(builder, inverse_a + inverse_b, target, self.to_standard)
        builder.del_gf2_mul(work.b, work.norm_inverse, target=inverse_b, field=self.subfield)
        builder.del_gf2_mul(work.a, work.norm_inverse, target=inverse_a, field=self.subfield)
        return inverse_a + inverse_b

    def init(self, builder: km.CircuitBuilder, value: km.array, target: km.array) -> InverseWork:
        """XOR the inverse into a clean target and retain its uncomputation state."""
        a, b = builder.alloc_qubits(self.half), builder.alloc_qubits(self.half)
        _xor_map(builder, value, a + b, self.from_standard)

        # Norm(a + bt) = (a + bt)(a + b + bt) = a² + ab + kb².
        norm = self._init_product(builder, a, b)
        self._change_norm(builder, a, b, norm)
        # The library maps zero to zero, preserving the inverse convention
        # used by both the quotient calculation and the Forney phase.
        if self.norm_tower is None:
            norm_inverse, chain = builder.init_gf2_inverse_with_scaffold(norm, field=self.subfield)
        else:
            norm_inverse = builder.alloc_qubits(self.half)
            chain = self.norm_tower.init(builder, norm, norm_inverse)
        builder.cx(b, a)
        output = self._init_output(builder, a, b, norm_inverse, target)
        return InverseWork(a, b, norm, norm_inverse, chain, output)

    def delete(self, builder: km.CircuitBuilder, value: km.array, target: km.array,
               work: InverseWork) -> None:
        """Clear the inverse and its retained work registers."""
        a, b, norm = work.a, work.b, work.norm
        output = self._del_output(builder, target, work)
        builder.cx(b, a)
        if self.norm_tower is None:
            builder.del_gf2_inverse_with_scaffold(
                norm, target=work.norm_inverse, scaffold=work.chain, field=self.subfield)
            chain = work.chain
        else:
            self.norm_tower.delete(builder, norm, work.norm_inverse, work.chain)
            chain = km.array([])
        self._change_norm(builder, a, b, norm)
        builder.del_gf2_mul(a, b, target=norm, field=self.subfield)
        _xor_map(builder, value, a + b, self.from_standard)
        builder.free(a + b + norm + work.norm_inverse + chain + output)


class OptimizedDecoder(ProosAndZalkaDecoder):
    """Keep the reversible EEA and Chien search, and use tower-field inversion."""

    def __init__(self, n_syndromes: int, field: km.GF2Field):
        super().__init__(n_syndromes, field)
        self.tower = QuadraticTowerInverse(field) if field.degree == 12 else None

    def _init_inverse(self, builder: km.CircuitBuilder, value: km.array, target: km.array):
        if self.tower is None:
            return super()._init_inverse(builder, value, target)
        return self.tower.init(builder, value, target)

    def _del_inverse(self, builder: km.CircuitBuilder, value: km.array,
                      target: km.array, scaffold) -> None:
        if self.tower is None:
            super()._del_inverse(builder, value, target, scaffold)
        else:
            self.tower.delete(builder, value, target, scaffold)

    def _accumulate_quotient(self, builder: km.CircuitBuilder, numerator: km.array,
                             denominator: km.array, target: km.array, control) -> None:
        if self.tower is None:
            super()._accumulate_quotient(builder, numerator, denominator, target, control)
            return

        inverse = builder.alloc_qubits(self.field.degree)
        work = self._init_inverse(builder, denominator, inverse)
        ratio = builder.init_gf2_mul(numerator, inverse, field=self.field)
        builder.gf2_iadd(ratio, target=target, field=self.field, control=control)
        builder.del_gf2_mul(numerator, inverse, target=ratio, field=self.field)
        builder.free(ratio)
        self._del_inverse(builder, denominator, inverse, work)
        builder.free(inverse)


def main(decoder_type: type[OptimizedDecoder] = OptimizedDecoder) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--m', type=int, default=4095)
    parser.add_argument('--n', type=int, default=70)
    parser.add_argument('--degree', type=int, default=12)
    parser.add_argument('--format', choices=('kmb', 'kmx'), default='kmb')
    args = parser.parse_args()

    circuit = build_reference_circuit(args.m, args.n, args.degree, decoder_type=decoder_type)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    circuit.to_file(str(args.output), format=args.format)
    count = circuit.operation_statistics().num_toffoli_like
    print(f'Wrote {args.output}: {count:,} Toffolis, {circuit.num_qubits:,} qubits.')


if __name__ == '__main__':
    main()
