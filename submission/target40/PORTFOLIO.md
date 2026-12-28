# Target-40 portfolio, step 1

This step collects public circuits that meet the paper's contracts. It is not yet the 40-point research work.

## Parts

| Task | Circuit | Source | License |
| --- | --- | --- | --- |
| InvSqrt | `530d96b0a8bf` (36 qubits) | Atakan Aldemir, [QCC: One Square, Two XOR Networks](https://www.kaggle.com/code/atakanaldemir/qcc-one-square-two-xor-networks) | Apache-2.0 |
| DQI | `8c4128187f6f` (900 qubits) | Areeb Ali, [QAI Hidden Costs of Quantum Circuits](https://www.kaggle.com/code/areebbb/qai-hidden-costs-of-quantum-circuits-33-98249), from Atakan Aldemir's 900-qubit line and the public Reed–Solomon decoder lineage (maoxin123, Mingkang Yan and others); distributed in [manwithacat/vqcc-apache-public-picks](https://www.kaggle.com/datasets/manwithacat/vqcc-apache-public-picks) | Apache-2.0 |
| DFTHCSOS | `hybrid-chem/` | Slots 1–14 and `submission.npz` come from our paired-ANF low-cache loader on the credited C45 refit. Slot 0 is Borrun's `angle_k_0.kmb` from [C22: How Eight Rows Saved a Toffoli Gate](https://www.kaggle.com/code/borrun/c22-33-9915-how-eight-rows-saved-a-toffoli-gate) (family `d40310fb0c99`). | Apache-2.0 |

## Contract check on the public chemistry family

Equation (72) of the competition paper defines `Angle_k: |a>|z> -> |a>|z XOR Delta_k(a)>` for arbitrary `z`. The official verifier tests only the chained input, where `z` holds batch `k-1`.

In public family `d40310fb0c99` (243.16M), only slot 0 meets the contract on arbitrary incoming words. Slots 1–14 fail at `z = 0`. The two families load identical angle words, so their slots are interchangeable. The hybrid takes only slot 0 from the public family.

`../.qvcc-scratch/target40-pub/tools/slot_xor.py` produces the per-slot check.

## Hybrid chemistry verification

- Official verifier: PASS, cost 286,283,925.79, 15,084 Toffolis, 405 qubits, 4,331 angle Toffolis per pass.
- `validate_angle_xor`: PASS, 969,105 checks on arbitrary incoming words.
