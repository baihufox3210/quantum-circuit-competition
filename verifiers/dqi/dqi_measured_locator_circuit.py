"""Use measurement-based uncomputation for the Forney locator test."""

import kickmix as km

from ..zero_flag import prepare_zero_flag, release_zero_flag, zero_flag
from .dqi_optimized_circuit import main
from .dqi_streamed_inverse_circuit import StreamedInverseDecoder


class MeasuredLocatorDecoder(StreamedInverseDecoder):
    def _forney_phase(self, builder: km.CircuitBuilder, sigma: km.array, sigma_prime: km.array,
                      omega: km.array, sigma_prime_inv: km.array, located: km.array,
                      is_sigma_zero: km.q, mask: km.array) -> None:
        inverse_chain = self._init_inverse(builder, sigma_prime, sigma_prime_inv)

        workspace = prepare_zero_flag(builder, sigma)
        zero_flag(builder, sigma, is_sigma_zero, workspace)
        builder.init_and(is_sigma_zero, omega, located)
        builder.gf2_phase_by_product(located, sigma_prime_inv, mask=mask, field=self.field)
        builder.del_and(is_sigma_zero, omega, located)
        zero_flag(builder, sigma, is_sigma_zero, workspace, erase=True)
        release_zero_flag(builder, sigma, workspace)

        self._del_inverse(builder, sigma_prime, sigma_prime_inv, inverse_chain)


if __name__ == '__main__':
    main(MeasuredLocatorDecoder)
