"""Use evaluation/interpolation products in the existing DQI decoder."""

from __future__ import annotations

from functools import reduce
from operator import xor

import kickmix as km

from .dqi_nested_tower_circuit import NestedTowerDecoder
from .dqi_optimized_circuit import QuadraticTowerInverse, _xor_map, main


class ThreeBitProduct:
    """Multiply binary quadratics using evaluations at 0, 1, ∞ and a GF(4) root."""

    def __init__(self, field: km.GF2Field):
        aux_field = km.GF2Field(2)
        evaluation_basis = [aux_field.pow(2, i) for i in range(5)]
        reduced_basis = [field.pow(2, i) for i in range(5)]
        interpolation = {}
        for polynomial in range(32):
            support = [i for i in range(5) if polynomial >> i & 1]
            evaluation = reduce(xor, (evaluation_basis[i] for i in support), 0)
            signature = ((polynomial & 1) | ((polynomial >> 4) << 1)
                         | ((len(support) % 2) << 2) | (evaluation << 3))
            interpolation[signature] = reduce(xor, (reduced_basis[i] for i in support), 0)

        # GF(4) Karatsuba gives (p0 ^ p1, p0 ^ p2) in its polynomial basis.
        at_zero, at_infinity, at_one, low, high = (interpolation[1 << i] for i in range(5))
        self.terms = (
            (0b001, at_zero),
            (0b100, at_infinity),
            (0b111, at_one),
            (0b101, low ^ high),
            (0b110, low),
            (0b011, high),
        )

    def accumulate(self, builder: km.CircuitBuilder, lhs: km.array, rhs: km.array,
                   target: km.array) -> None:
        left, right, term = builder.alloc_qubits(3)
        for mask, weight in self.terms:
            indices = [i for i in range(3) if mask >> i & 1]
            if len(indices) == 1:
                a, b = lhs[indices[0]], rhs[indices[0]]
            else:
                a, b = left, right
                builder.cx(km.array([lhs[i] for i in indices]), a)
                builder.cx(km.array([rhs[i] for i in indices]), b)
            builder.init_and(a, b, term)
            builder.cx(term, km.array([target[i] for i in range(3) if weight >> i & 1]))
            builder.del_and(a, b, term)
            if len(indices) != 1:
                builder.cx(km.array([rhs[i] for i in indices]), b)
                builder.cx(km.array([lhs[i] for i in indices]), a)
        builder.free(km.array([left, right, term]))


class EvaluationTowerProduct:
    """Multiply in a tower with finite interpolation points and a point at infinity."""

    def __init__(self, field: km.GF2Field, subdegree: int):
        subfield = self.subfield = km.GF2Field(subdegree)
        self.width = field.degree
        extension = self.width // subdegree
        subsize = 1 << subdegree
        mask = subsize - 1
        modulus = int(subfield.modulus)
        root = next(x for x in range(2, 1 << self.width)
                    if reduce(xor, (field.pow(x, i) for i in range(subdegree + 1)
                                    if modulus >> i & 1), 0) == 0)
        basis = tuple(field.pow(root, i) for i in range(subdegree))
        embedding = [
            reduce(xor, (b for i, b in enumerate(basis) if x >> i & 1), 0)
            for x in range(subsize)
        ]
        t = int(field.primitive_element)
        tower_basis = [
            field.mul(field.pow(t, j), b) for j in range(extension) for b in basis
        ]
        coordinates = {
            reduce(xor, (b for i, b in enumerate(tower_basis) if x >> i & 1), 0): x
            for x in range(1 << self.width)
        }
        coordinate_columns = [coordinates[1 << i] for i in range(self.width)]

        # Finite points interpolate the remainder. The highest coefficient,
        # obtained at infinity, multiplies the polynomial vanishing there.
        finite_points = embedding[:2 * extension - 2]
        self.evaluations = []
        infinity_weight = 1
        for x, point in enumerate(finite_points):
            powers = [subfield.pow(x, j) if j else 1 for j in range(extension)]
            evaluation = tuple(
                reduce(xor, (subfield.mul((column >> (subdegree * j)) & mask, power)
                             for j, power in enumerate(powers)), 0)
                for column in coordinate_columns
            )
            numerator = denominator = 1
            for other in finite_points:
                if other != point:
                    numerator = field.mul(numerator, t ^ other)
                    denominator = field.mul(denominator, point ^ other)
            weight = field.div(numerator, denominator)
            interpolation = tuple(field.mul(b, weight) for b in basis)
            self.evaluations.append((evaluation, interpolation))
            infinity_weight = field.mul(infinity_weight, t ^ point)

        highest_shift = subdegree * (extension - 1)
        self.evaluations.append((
            tuple(column >> highest_shift for column in coordinate_columns),
            tuple(field.mul(b, infinity_weight) for b in basis),
        ))
        self.three_bit_product = ThreeBitProduct(subfield) if subdegree == 3 else None

    def accumulate(self, builder: km.CircuitBuilder, lhs: km.array, rhs: km.array,
                   target: km.array, control=True) -> None:
        if control is False:
            return
        gated = lhs
        if control is not True:
            gated = builder.alloc_qubits(self.width)
            builder.init_and(control, lhs, gated)

        size = self.subfield.degree
        left = builder.alloc_qubits(size)
        right = builder.alloc_qubits(size)
        product = builder.alloc_qubits(size)
        for evaluation, interpolation in self.evaluations:
            _xor_map(builder, gated, left, evaluation)
            _xor_map(builder, rhs, right, evaluation)
            if self.three_bit_product is None:
                builder.init_gf2_mul(left, right, target=product, field=self.subfield)
            else:
                self.three_bit_product.accumulate(builder, left, right, product)
            _xor_map(builder, product, target, interpolation)
            builder.del_gf2_mul(left, right, target=product, field=self.subfield)
            _xor_map(builder, rhs, right, evaluation)
            _xor_map(builder, gated, left, evaluation)

        builder.free(left + right + product)
        if control is not True:
            builder.del_and(control, lhs, gated)
            builder.free(gated)


class EvaluationTowerInverse(QuadraticTowerInverse):
    """Keep the quadratic norm inversion and change its product circuits."""

    def __init__(self, field: km.GF2Field):
        super().__init__(field)
        if self.half == 6:
            self.product = EvaluationTowerProduct(self.subfield, 2)
            self.norm_tower = EvaluationTowerInverse(self.subfield)
        else:
            self.product = ThreeBitProduct(self.subfield)

    def _init_product(self, builder: km.CircuitBuilder, lhs: km.array,
                      rhs: km.array) -> km.array:
        target = builder.alloc_qubits(self.half)
        self.product.accumulate(builder, lhs, rhs, target)
        return target


class EvaluationTowerDecoder(NestedTowerDecoder):
    """Use rank-42 GF(4096) products in both EEA passes."""

    def __init__(self, n_syndromes: int, field: km.GF2Field):
        super().__init__(n_syndromes, field)
        if self.cubic is not None:
            self.cubic = EvaluationTowerProduct(field, 3)
            self.tower = EvaluationTowerInverse(field)


if __name__ == "__main__":
    main(EvaluationTowerDecoder)
