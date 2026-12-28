# Toward a score of 40

The [verified archive](optimized/submission.zip) has a local score estimate
of **31.6369–31.7632** across the two previously verified DQI seeds.
Kaggle submission **60601969** uses this archive.

The chemistry compiler now retains all low-address Boolean monomials when
the high and low caches fit together. It reuses the low monomials across
mixed products and emits the remaining low-only terms as CNOTs. Smaller
workspace budgets use the existing per-pair computation. The chemistry
lookups use 128 qubits at peak, and the block encoding still uses 405
total qubits. Lookup cost per pass falls from 4,803 to 4,413 Toffolis.
The bundled verifier passes and reports a cost of 289,396,532.78.
The arbitrary-target XOR check passes 969,105 shots.

- [Chemistry verification](chemistry-low-cache/verify.json)
- [Arbitrary-target XOR verification](chemistry-low-cache/verify-xor.json)
- [C44 warm-start screen](dfthcsos/c44-screen.md)
- [DQI gate-removal screen](dqi/README.md)
- [InvSqrt phase refit and gate-removal screen](invsqrt/README.md)

Rebuild the chemistry circuit family from the repository root. The local
`qvcc-run` wrapper caps CPU and memory usage on this workstation.

```sh
export PYTHONPATH=kickmix:.
qvcc-run ../.venv/bin/python -m verifiers.dfthcsos.example_submission.paired_anf_angle_k_circuit submission/strategy-round/dfthcsos/c45-margin.npz submission/target40/chemistry-low-cache --brot 7 --batch-size 5 --low-bits 4 --compress-outputs
qvcc-run ../.venv/bin/python -m verifiers.dfthcsos.verify submission/target40/chemistry-low-cache
qvcc-run ../.venv/bin/python -m verifiers.dfthcsos.validate_angle_xor submission/target40/chemistry-low-cache
qvcc-run ../.venv/bin/python submission/package_candidates.py --candidates submission/target40/candidates --output-dir submission/target40/optimized
```
