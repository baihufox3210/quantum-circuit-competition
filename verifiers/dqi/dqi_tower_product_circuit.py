"""DQI decoder with tower-field inversion and controlled multiplication."""

from __future__ import annotations

from functools import reduce
from operator import xor

import kickmix as km

from .dqi_optimized_circuit import OptimizedDecoder, _xor_map, main


class CubicTowerProduct:
    """Multiply over GF(16)[t] using five evaluations over GF(16)."""

    def __init__(self, field: km.GF2Field):
        self.subfield = subfield = km.GF2Field(4)
        modulus = int(subfield.modulus)
        root = next(x for x in range(2, 1 << 12)
                    if reduce(xor, (field.pow(x, i) for i in range(5) if modulus >> i & 1), 0) == 0)
        basis = [field.pow(root, i) for i in range(4)]
        embedding = [reduce(xor, (b for i, b in enumerate(basis) if x >> i & 1), 0)
                     for x in range(16)]
        t = next(x for x in range(2, 1 << 12) if field.pow(x, 16) != x)
        t_squared = field.square(t)
        coordinates = {
            a ^ field.mul(t, b) ^ field.mul(t_squared, c): ia | (ib << 4) | (ic << 8)
            for ia, a in enumerate(embedding) for ib, b in enumerate(embedding)
            for ic, c in enumerate(embedding)
        }
        coordinate_columns = [coordinates[1 << i] for i in range(12)]

        # A product of two quadratics has degree at most four. The four
        # finite evaluations determine its cubic remainder modulo the
        # polynomial vanishing at all finite points. The evaluation at
        # infinity supplies the leading coefficient of the quotient.
        points = (0, 1, 2, 3)
        finite_points = [embedding[x] for x in points]
        input_maps = []
        output_maps = []
        infinity_weight = 1
        for i, (x, point) in enumerate(zip(points, finite_points)):
            x_squared = subfield.square(x)
            input_maps.append(tuple(
                (column & 15) ^ subfield.mul((column >> 4) & 15, x)
                ^ subfield.mul(column >> 8, x_squared) for column in coordinate_columns
            ))

            numerator = denominator = 1
            for j, other in enumerate(finite_points):
                if i != j:
                    numerator = field.mul(numerator, t ^ other)
                    denominator = field.mul(denominator, point ^ other)
            weight = field.div(numerator, denominator)
            output_maps.append(tuple(field.mul(b, weight) for b in basis))
            infinity_weight = field.mul(infinity_weight, t ^ point)

        input_maps.append(tuple(column >> 8 for column in coordinate_columns))
        output_maps.append(tuple(field.mul(b, infinity_weight) for b in basis))
        self.evaluations = tuple(zip(input_maps, output_maps))

    def accumulate(self, builder: km.CircuitBuilder, lhs: km.array,
                   rhs: km.array, target: km.array, control) -> None:
        """XOR lhs × rhs into target conditional on control."""
        gated_lhs = builder.alloc_qubits(12)
        builder.init_and(control, lhs, gated_lhs)
        lhs_point, rhs_point = builder.alloc_qubits(4), builder.alloc_qubits(4)
        product = builder.alloc_qubits(4)
        for evaluation, interpolation in self.evaluations:
            _xor_map(builder, gated_lhs, lhs_point, evaluation)
            _xor_map(builder, rhs, rhs_point, evaluation)
            builder.init_gf2_mul(lhs_point, rhs_point, target=product, field=self.subfield)
            _xor_map(builder, product, target, interpolation)
            builder.del_gf2_mul(lhs_point, rhs_point, target=product, field=self.subfield)
            _xor_map(builder, rhs, rhs_point, evaluation)
            _xor_map(builder, gated_lhs, lhs_point, evaluation)

        builder.del_and(control, lhs, gated_lhs)
        builder.free(gated_lhs + lhs_point + rhs_point + product)


class TowerProductDecoder(OptimizedDecoder):
    def __init__(self, n_syndromes: int, field: km.GF2Field):
        super().__init__(n_syndromes, field)
        self.cubic = CubicTowerProduct(field) if field.degree == 12 else None

    def _accumulate_product(self, builder: km.CircuitBuilder, lhs: km.array,
                            rhs: km.array, target: km.array, control) -> None:
        if self.cubic is None:
            super()._accumulate_product(builder, lhs, rhs, target, control)
        else:
            self.cubic.accumulate(builder, lhs, rhs, target, control)


if __name__ == '__main__':
    main(TowerProductDecoder)
