"""DQI circuit with GF(4096) inversion through GF(64) and GF(8)."""

from __future__ import annotations

import kickmix as km

from .dqi_optimized_circuit import QuadraticTowerInverse
from .dqi_tower_product_circuit import TowerProductDecoder, main


class NestedTowerDecoder(TowerProductDecoder):
    """Use nested inverses and reuse the low-cost tower product for EEA quotients."""

    def __init__(self, n_syndromes: int, field: km.GF2Field):
        super().__init__(n_syndromes, field)
        if self.tower is not None:
            self.tower = QuadraticTowerInverse(field, nested=True)

    def _accumulate_quotient(
        self, builder: km.CircuitBuilder, numerator: km.array,
        denominator: km.array, target: km.array, control,
    ) -> None:
        if self.cubic is None:
            super()._accumulate_quotient(builder, numerator, denominator, target, control)
            return

        inverse = builder.alloc_qubits(self.field.degree)
        work = self._init_inverse(builder, denominator, inverse)
        self.cubic.accumulate(builder, numerator, inverse, target, control)
        self._del_inverse(builder, denominator, inverse, work)
        builder.free(inverse)


if __name__ == '__main__':
    main(NestedTowerDecoder)
