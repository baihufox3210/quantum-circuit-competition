"""Release each tower inverse product immediately and erase the output by phase correction."""

from __future__ import annotations

import kickmix as km

from .dqi_evaluation_tower_circuit import EvaluationTowerDecoder, EvaluationTowerInverse
from .dqi_optimized_circuit import InverseWork, _xor_map, main


class StreamedInverse(EvaluationTowerInverse):
    """Write the two inverse terms one at a time and retain only their factors."""

    def __init__(self, field: km.GF2Field):
        super().__init__(field)
        if self.half == 6:
            self.norm_tower = StreamedInverse(self.subfield)

    def _output_terms(self, a: km.array, b: km.array):
        return ((a, self.to_standard[:self.half]), (b, self.to_standard[self.half:]))

    def _init_output(self, builder: km.CircuitBuilder, a: km.array, b: km.array,
                     norm_inverse: km.array, target: km.array) -> None:
        for part, columns in self._output_terms(a, b):
            product = self._init_product(builder, part, norm_inverse)
            _xor_map(builder, product, target, columns)
            builder.del_gf2_mul(part, norm_inverse, target=product, field=self.subfield)
            builder.free(product)

    def _del_output(self, builder: km.CircuitBuilder, target: km.array,
                    work: InverseWork) -> km.array:
        mask = builder.alloc_bits(len(target))
        builder.hmr(target, mask)
        factor_mask = builder.alloc_bits(self.half)
        # Pull the measured mask back through the field-basis map. The
        # resulting product phases cancel the phase from each measurement.
        for part, columns in self._output_terms(work.a, work.b):
            builder.bit_store(factor_mask, False)
            for i, column in enumerate(columns):
                controls = km.array([bit for j, bit in enumerate(mask) if column >> j & 1])
                builder.cx(controls, factor_mask[i])
            builder.gf2_phase_by_product(
                part, work.norm_inverse, mask=factor_mask, field=self.subfield)
        builder.free(factor_mask + mask)
        return km.array([])


class StreamedInverseDecoder(EvaluationTowerDecoder):
    """Use the lower-workspace inverse inside the existing product-tower decoder."""

    def __init__(self, n_syndromes: int, field: km.GF2Field):
        super().__init__(n_syndromes, field)
        if self.tower is not None:
            self.tower = StreamedInverse(field)


if __name__ == "__main__":
    main(StreamedInverseDecoder)
