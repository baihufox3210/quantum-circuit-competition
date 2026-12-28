# InvSqrt screening

The retained public circuit by Atakan Aldemir uses 36 qubits and passed
200,540,928 official shots at a cost of 58,535.56817160382. Its license,
attribution and full verifier receipt are under
`submission/strategy-round/invsqrt/public/`.

- Re-fitting the existing 33 phase coefficients on every legal input
  increased the minimum absolute phase margin from
  `2.42048758423638e-12` to `2.420487785880538e-12` turns on the
  fixed zero-measurement branch. The predicted cost reduction is
  `0.0000199894931`, so the script emits no candidate. A separate screen
  could not eliminate any of the 12 smallest rotations while holding
  the phase features fixed.
- Exact symbolic dead-gate removal reduced the static Toffoli-like count
  from 1,531 to 1,506. The removed Toffoli-like gates had unreachable
  classical guards. All 3,133,452 inputs passed one native shot each.
  The measured cost of 58,535.668256310724 does not improve the incumbent.
- Restricting local Toffoli factoring to common-target gates with legal
  commutations and a shared control found no candidates. Sampling every
  legal input with random measurement patterns produced no further
  Toffoli deletion candidates.

Run the phase fit from the data directory.

```sh
~/.local/bin/qvcc-run env PYTHONPATH=kickmix:. ../.venv/bin/python \
  submission/target40/invsqrt/refit_phases.py \
  submission/strategy-round/invsqrt/public/invsqrt.kmb /tmp/invsqrt-refit.kmb
```
