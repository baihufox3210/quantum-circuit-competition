# Strategy round

The comparison baseline is Kaggle submission 60586134, which scored **3.89667**.
The bundled verifiers determine local costs. The combined score estimate uses the
geometric mean of sample-to-candidate cost ratios.

## Selected methods

- **InvSqrt.** The local split-phase Horner implementation uses a compact
  controlled carry circuit for inner row additions. This reduces workspace
  while preserving the fixed-point function of the previous narrow circuit.
- **DQI.** The 889-qubit QV2 m4 candidate is a byte-identical rebuild of Matt
  Liston's Apache-2.0 compiler, based on Syed Asad Ali's decoder. It stores
  continued-fraction state in the syndrome bank. The local cutoff experiments
  increased gate counts, so the published cutoff is retained.
  [Pinned source and reproduction](dqi/README.md)
- **DFTHCSOS.** The new local loader splits the address into high and low bits
  and pairs mixed terms in the Boolean polynomial. It loads only independent
  output functions globally and within each pair. Applying the CNOT basis
  changes on both sides of the lookup preserves arbitrary incoming words. The
  7-bit input factorization is credited to Kydyrbek Kozykorpesh and its
  weights have a local precision-margin refit. The original angle words are
  preserved. [Factorization and reproducible refit](dfthcsos/C45_INPUT.md)

The loader's mixed-product identity comes from the published
[paired ANGLE loader write-up](https://github.com/wahyurahmaniar/Verifiable-Quantum-Circuit-Compilation/tree/b3a4ce70a669aa859218a68ee8231cabde85e36c/chemistry).
The local implementation uses independent output-column reduction and checks
the full XOR contract on every valid address and multiple incoming words.

## Rebuild and test

Run from the competition data directory after obtaining the inputs listed above.
Limit verifier workers and serialize full runs on a shared workstation.

```sh
export PYTHONPATH=kickmix:.
export OPENBLAS_NUM_THREADS=1
../.venv/bin/python -m verifiers.invsqrt.phase_split_quadratic_circuit submission/strategy-round/invsqrt/invsqrt.kmb --measured-normalization --curvature-bits 8 --compact-carry
../.venv/bin/python -m verifiers.invsqrt.verify_submission_invsqrt submission/strategy-round/invsqrt/invsqrt.kmb --batch-size 4088 --max-workers 2
../.venv/bin/python -m verifiers.dfthcsos.example_submission.paired_anf_angle_k_circuit submission/strategy-round/dfthcsos/c45-margin.npz submission/strategy-round/dfthcsos/c45-final --brot 7 --batch-size 5 --low-bits 4 --compress-outputs
../.venv/bin/python -m verifiers.dfthcsos.verify submission/strategy-round/dfthcsos/c45-final --salt strategy-round
../.venv/bin/python -m verifiers.dfthcsos.validate_angle_xor submission/strategy-round/dfthcsos/c45-final
```

The competition score weights DQI qubits quadratically, which explains the
larger benefit of switching to an in-place decoder. For published strategy
context, see the [December 26 frontier and cost ledger](https://github.com/Acceleratorer/quantum-circuit-compilation-clean).

## Verified local portfolio

| Task | Cost | Verification |
| --- | ---: | --- |
| InvSqrt | 259,318.52 | 92 qubits and 200,540,928 shots |
| DQI | 313,736,323,949–317,508,715,032 | 889 qubits, two runs of 102,400 shots with zero and three value errors, no phase errors |
| DFTHCSOS | 304,200,395.29 | 405 total qubits, 78,016 verifier shots and 969,105 arbitrary-target XOR checks |

The local estimate for [the portfolio](optimized/submission.zip) is
18.9453–19.0209 across the two DQI seeds. The chemistry compiler also passed
on the team's previous 10-bit factorization, dropping its cost from
2.585 billion to 2.136 billion while keeping the original angle words.

The [public InvSqrt comparison](public-comparison/submission.zip) uses
Atakan Aldemir's 36-qubit compiled circuit with its [provenance record](invsqrt/public/NOTICE).
It passed all 200,540,928 shots at cost 58,535.57. Its worst phase error was
99.874% of the allowed tolerance. With the same DQI and chemistry circuits,
the local combined estimate is 31.1152–31.2394.

Kaggle submission **60601185** uses this exact archive. Git LFS stores the ZIP,
which contains the verified InvSqrt, DQI and DFTHCSOS binaries. The archive's
SHA-256 is `2a1c7f49fd4b7aaaf35e7a6fab6711a9ac5fdbfd36d9233c11e526fe8216a7f7`.
