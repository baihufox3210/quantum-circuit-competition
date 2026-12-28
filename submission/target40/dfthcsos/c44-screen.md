# C44 fixed-angle refit screen

Input was the credited C45 precision-margin artifact from the strategy round. The screen kept all seven-bit angle words and the Givens tree fixed. Each group dropped one joint orbital and identity mode using a Householder reflection. The optimizer used a whitened orbital projector metric and analytic gradients for both residuals and the SOS gap.

| Candidate | One-body error (mHa) | Two-body error (mHa) | SOS gap (Ha) |
| --- | ---: | ---: | ---: |
| C44 initialization | 20.0492 | 21.3469 | 3.91441678 |
| Joint fit | 19.9826 | 21.2399 | 3.91527428 |
| Two-body-only pass | 25.7684 | 20.6252 | 4.26007504 |
| Two-body pass followed by joint repair | 19.9853 | 20.9186 | 3.91525977 |

None met the two-body threshold of 20 mHa. Exact C45 column rotations lowered the two-body normalization from 268.544629258 to 268.543646151. At fixed circuit cost and gap that would lower the overall cost by about 531 points on a 304.2M baseline.
