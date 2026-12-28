# Quantum circuit competition

The three optimized circuits are in `candidates/`. The Kaggle upload archive is `optimized/submission.zip`. Run these commands from the data directory to rebuild the candidates and package them.

```sh
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.invsqrt.nr_centered_circuit submission/candidates/invsqrt.kmb
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dqi.dqi_optimized_circuit submission/candidates/dqi.kmb
OPENBLAS_NUM_THREADS=1 ../.venv/bin/python -m verifiers.dfthcsos.example_submission.refit_ensemble sample_submission/dfthcsos/submission.npz /tmp/dfthcsos-refit.npz --columns 34 --sweeps 8 --rotation-search grid
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dfthcsos.example_submission.compact_angle_k_circuit /tmp/dfthcsos-refit.npz submission/candidates/dfthcsos
../.venv/bin/python submission/package_candidates.py
```

Verify with the bundled scoring tools.

```sh
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.invsqrt.verify_submission_invsqrt submission/candidates/invsqrt.kmb --batch-size 4088 --max-workers 4
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dqi.verify_submission_dqi submission/candidates/dqi.kmb --seed 571 --max-workers 3
OPENBLAS_NUM_THREADS=3 PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dfthcsos.verify submission/candidates/dfthcsos
```

## Second optimization round

The new candidates are in `next/`. The corresponding archive is `next-optimized/submission.zip`.

```sh
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.invsqrt.piecewise_quadratic_circuit submission/next/invsqrt.kmb
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dqi.dqi_tower_product_circuit submission/next/dqi.kmb
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dfthcsos.example_submission.compact_angle_k_circuit submission/candidates/dfthcsos/submission.npz submission/next/dfthcsos --gray-prefix
../.venv/bin/python submission/package_candidates.py --candidates submission/next --output-dir submission/next-optimized
```

The same verifier commands above apply with `submission/next/` in the input paths.

## 100× research round

The checked archive is `research-optimized/submission.zip`. It pairs the centered InvSqrt circuit and nested-tower DQI circuit with the previous Gray-prefix DFTHCSOS circuit.

```sh
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.invsqrt.piecewise_quadratic_circuit submission/research/invsqrt-centered.kmb --center-truncation
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.invsqrt.verify_submission_invsqrt submission/research/invsqrt-centered.kmb --batch-size 4088 --max-workers 4
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dqi.dqi_nested_tower_circuit submission/research/dqi-nested.kmb
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dqi.verify_submission_dqi submission/research/dqi-nested.kmb --seed 571 --max-workers 3
../.venv/bin/python submission/package_candidates.py --candidates submission/research/candidates --output-dir submission/research-optimized
```

The estimated leaderboard score is 1.99084. The 100× target requires the product of the three reference-to-candidate cost ratios to reach 1,000,000. The current product is about 7.89.

Claude suggested evaluating inversion-free Berlekamp–Massey and batched Forney inversion for DQI, and lower-degree phase-first evaluation with measurement-based QROM uncomputation for InvSqrt. Estimates from that discussion are hypotheses. The DFTHCSOS verifier scores the effective normalization, total Toffolis and persistent qubits. It has no tunable phase-estimation budget. Rounding the current angle table directly to 11 bits failed the one- and two-body limits with errors of 76.91 and 30.40 mHa.

## Exact DFTHCSOS column refit

The selected refit starts with 20 grid-search sweeps on the previously verified 34-column factorization and then runs 20 exact breakpoint sweeps. The combined archive is `refit-optimized/submission.zip`.

```sh
OPENBLAS_NUM_THREADS=1 ../.venv/bin/python -m verifiers.dfthcsos.example_submission.refit_ensemble submission/next/dfthcsos/submission.npz /tmp/refit-grid.npz --columns 34 --sweeps 20 --rotation-search grid
OPENBLAS_NUM_THREADS=1 ../.venv/bin/python -m verifiers.dfthcsos.example_submission.refit_ensemble /tmp/refit-grid.npz /tmp/refit-hybrid.npz --columns 34 --sweeps 20 --rotation-search exact
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dfthcsos.example_submission.compact_angle_k_circuit /tmp/refit-hybrid.npz submission/research/dfthcsos-hybrid --gray-prefix
OPENBLAS_NUM_THREADS=2 PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dfthcsos.verify submission/research/dfthcsos-hybrid
../.venv/bin/python submission/package_candidates.py --candidates submission/research/refit-candidates --output-dir submission/refit-optimized
```

## Parallel algorithm optimization

The combined archive is `agent-round/submission.zip`. The round uses a
split-phase InvSqrt Horner evaluation with deferred borrow propagation, a
DQI decoder with evaluation/interpolation tower-field products and a
lower-workspace inverse, and a 30-column chemistry factorization refitted
at 10-bit angle precision.
Each chemistry circuit loads 11 angles, so the family has seven circuits.

Rebuild the candidates from the data directory.

```sh
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.invsqrt.phase_split_quadratic_circuit submission/research/invsqrt-deferred-borrow.kmb
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dqi.dqi_streamed_inverse_circuit submission/research/dqi-streamed-workspace.kmb
OPENBLAS_NUM_THREADS=2 ../.venv/bin/python -m verifiers.dfthcsos.example_submission.refit_ensemble sample_submission/dfthcsos/submission.npz /tmp/physical30-unrotated.npz --columns 30 --sweeps 0 --orbital-regularization .01
OPENBLAS_NUM_THREADS=1 ../.venv/bin/python -m verifiers.dfthcsos.example_submission.refit_ensemble /tmp/physical30-unrotated.npz /tmp/physical30.npz --columns 30 --sweeps 25
OPENBLAS_NUM_THREADS=2 PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dfthcsos.example_submission.refit_angle_words /tmp/physical30.npz /tmp/physical30-10.npz --brot 10 --sweeps 100
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dfthcsos.example_submission.compact_angle_k_circuit /tmp/physical30-10.npz submission/research/dfthcsos-physical30-10 --brot 10 --batch-size 11 --gray-prefix
```

Run the bundled verifiers and package the candidates.

```sh
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.invsqrt.verify_submission_invsqrt submission/agent-round/candidates/invsqrt.kmb --batch-size 4088 --max-workers 7
PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dqi.verify_submission_dqi submission/agent-round/candidates/dqi.kmb --seed 571 --batch-size 4096 --max-workers 4
OPENBLAS_NUM_THREADS=2 PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dfthcsos.verify submission/agent-round/candidates/dfthcsos
../.venv/bin/python submission/package_candidates.py --candidates submission/agent-round/candidates --output-dir submission/agent-round
```

| Benchmark | Previous cost | New cost | Reduction | Verifier shots |
| --- | ---: | ---: | ---: | ---: |
| InvSqrt | 414,997.58 | 292,731.12 | 29.46% | 200,540,928 |
| DQI | 17,499,062,363,336.91 | 16,295,689,619,167.86 | 6.88% | 102,400 |
| DFTHCSOS | 2,965,341,917.27 | 2,584,545,661.60 | 12.84% | 254,464 |

The geometric mean of the three sample-to-candidate cost ratios rises from
1.9924 to 2.3994. The previous costs refer to the refit archive above.

## Loader round

The DFTHCSOS loaders are rebuilt with both monomial caches and shared-output products. Chemistry cost falls from
304,200,395.29 to 277,135,897.93, and the combined estimate rises from 31.1152–31.2394 to 32.0967–32.2249 with the
public-comparison InvSqrt and DQI circuits unchanged. Commands and verifier outputs are in
[loader-round/README.md](loader-round/README.md).

## Hybrid round

Loader 0 is replaced by the public Apache-2.0 loader from family `f705b0f6df67` (243 instead of 305 Toffolis),
the only public loader that also satisfies the full XOR contract. Chemistry cost falls to 274,782,463.38 and the
combined estimate rises to 32.1881–32.3166. Details, credits and commands are in
[hybrid-round/README.md](hybrid-round/README.md).
