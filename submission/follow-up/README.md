# Follow-up circuit optimization

Kaggle submission 60585658 uses the preceding `agent-round/submission.zip`
with a local estimate of 2.3994. Kaggle submission 60586134 uses
`divsteps/submission.zip`, with a local estimate between 3.8895 and 3.9006.

## Circuit changes

The local DQI circuit (`dqi.kmb`) erases the Chien/Forney zero predicate by
measurement. It runs the inverse before building the predicate, which keeps
the extra conjunction workspace out of inverse construction. Across 102,400
shots the verifier reported zero errors and 3,752,081.94 average Toffolis,
down from 3,805,303.93, at 1,896 qubits.

For InvSqrt, the original coefficient lookup already used measurement-based
uncomputation. The follow-up also erases the normalization flags by measurement.
That change alone reduces the gate count from 2,212 to 2,200 Toffolis.
The packaged variant also reduces the curvature coefficient from nine to
eight fractional bits. It passes 200,540,928 shots with 2,188 Toffolis and
109 qubits. Its worst phase error is 92.34% of the allowed tolerance.

The DFTHCSOS verifier already accepts seven 10-bit angle circuits for the
30-column factorization. For a hypothetical 65×31×30 factorization at the same
precision and 11 angles per batch, the verifier's cost model gives 510
temporary qubits and 706 total qubits, versus 543 and 741 at B=60. Direct
projector pruning followed by least-squares weight redistribution reached a
two-body residual of 2.766 Ha at B=31. The accuracy gate is 0.020 Ha.

## EEA experiment

Run the classical profile from the data directory.

```sh
PYTHONPATH=kickmix:. ../.venv/bin/python submission/follow-up/profile_eea.py
```

This counts nonlinear quotients in the ordinary polynomial EEA, through the
first remainder below degree 35. Independent samples drawn from the public
benchmark distribution yielded 101,662 with none, 736 with one and two with
two. Treating each sample over the allowed budget as an error gives repetition
factors of 2.0403 for zero allowed and 1.2014 for one allowed. This profile does
not simulate the reversible circuit.

For a circuit comparison, we rebuilt the MIT-licensed fixed-schedule divsteps
decoder by María Pérez Schmit. The source is pinned to
[23cbf3b](https://github.com/MaricelPS/verifiable-quantum-compilation/tree/23cbf3b0ce340474866a2cd66faa0ca5ec6c8639/dqi).
Its [license](LICENSE-dqi-divsteps.txt) accompanies the artifact. The rebuild
produced the upstream circuit hash and passed a local 102,400-shot verifier
run with seven value errors and zero phase errors. It uses 1,811 qubits and
966,683.94 average Toffolis. Its score cost is 3.86748×10¹², or 6.32× below the
competition reference cost. A second full verifier run with an independent
salt passed with four value errors, zero phase errors and cost 3.83455×10¹².

## Rebuild

```sh
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dqi.dqi_measured_locator_circuit submission/follow-up/dqi.kmb
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.invsqrt.phase_split_quadratic_circuit submission/follow-up/invsqrt-narrow.kmb --measured-normalization --curvature-bits 8
git clone https://github.com/MaricelPS/verifiable-quantum-compilation.git /tmp/dqi-divsteps-reference
git -C /tmp/dqi-divsteps-reference checkout 23cbf3b0ce340474866a2cd66faa0ca5ec6c8639
COMP_DIR="$PWD" ../.venv/bin/python /tmp/dqi-divsteps-reference/dqi/decoder.py submission/follow-up/dqi-divsteps-mit.kmb
../.venv/bin/python submission/package_candidates.py --candidates submission/follow-up/verified-candidates --output-dir submission/follow-up/verified
../.venv/bin/python submission/package_candidates.py --candidates submission/follow-up/divsteps-candidates --output-dir submission/follow-up/divsteps
```

The local score estimate is 2.4194 for the in-house follow-up. The two full
DQI runs put the divsteps comparison between 3.8895 and 3.9006.
