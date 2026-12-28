# DFTHCSOS batch size and Lambda refit

The verified C45 hybrid scores **286,283,925.79** with batch size 5, 405
total qubits and 4,331 ANGLE Toffolis per pass. Its verifier and arbitrary
incoming-word XOR results are in `../hybrid-chem/`. The strategy-round C45
score was about 304.2M.

For the same factorization and 7-bit angles, the verifier's state preparation
uses 287 temporary qubits. That workspace dominates the 128-qubit ANGLE
circuits, so each word removed from the persistent registers saves seven
total qubits. At the original `lambda_eff` of 46.862496, the break-even
counts versus the verified hybrid are:

| Batch | Circuits | Total qubits | Maximum ANGLE Toffolis/pass to beat hybrid |
| --- | ---: | ---: | ---: |
| 3 | 25 | 391 | 4,601 |
| 4 | 19 | 398 | 4,463 |
| 5 | 15 | 405 | 4,330 |

A 210M score at batch 3 would require no more than 2,519 ANGLE Toffolis per
pass at the same normalization. With a four-bit low address group, the
static estimates are 327.40M at batch 3, 316.06M at batch 4 and 289.40M at
batch 5. At six low bits, batches 3 and 4 passed the official and XOR
checks at 714.50M and 714.31M, respectively.

Run from `data/`. The builder defaults to batches 3 and 4, compressed
outputs, 7-bit angles and a four-bit low address group. Use `--only-report`
to construct the circuit families in memory and print static costs without
writing circuit files. Use the official verifier and XOR checker for results
on a written candidate.

```sh
qvcc-run env PYTHONPATH=kickmix:. ../.venv/bin/python \
  submission/target40/build_dft_optimized.py \
  --output-base ../.qvcc-scratch/target40-chem-review
qvcc-run env PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dfthcsos.verify \
  ../.qvcc-scratch/target40-chem-review/batch3
qvcc-run env PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dfthcsos.validate_angle_xor \
  ../.qvcc-scratch/target40-chem-review/batch3
```

## Lambda

At the same gap and circuit cost, lowering Lambda from 282.436 to 200
would reduce `lambda_eff` by about 16%. The C44 screen did not pass the
20 mHa two-body limit. The existing exact C45 column-rotation screen
reduced the two-body normalization by about 0.000983.

The exact column refit keeps the angle words and Givens tree fixed.
`--verify-improvement` requires the refit to pass the official error and
normalization gates and reduce Lambda before saving it. Existing ANGLE
families can then be verified against the new factorization.
One sweep reduced Lambda from 282.436330519 to 282.435726037 and passed
the official verifier at 286,283,617.30 with the hybrid ANGLE family.

```sh
qvcc-run env PYTHONPATH=kickmix:. ../.venv/bin/python \
  -m verifiers.dfthcsos.example_submission.refit_ensemble \
  submission/target40/hybrid-chem/submission.npz \
  ../.qvcc-scratch/target40-chem-review/c45-refit.npz \
  --columns 45 --sweeps 1 --brot 7 --verify-improvement
qvcc-run env PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dfthcsos.verify \
  ../.qvcc-scratch/target40-chem-review/c45-refit.npz submission/target40/hybrid-chem
```
