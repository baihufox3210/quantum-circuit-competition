# target40-clean

Local score estimate: 31.843 (default seed), 31.970 (seed 571). Local package with no unlicensed files and no binary-only DQI circuit. Not uploaded, not committed. The exp-f229 loaders are not used.

| Part | Cost | Origin |
| --- | ---: | --- |
| InvSqrt | 58,535.568 | Compiled circuit by Atakan Aldemir, Apache-2.0 (licenses/NOTICE.invsqrt) |
| DQI QV2 m4 | 317,508,715,032.39 (default seed), 313,736,323,949 (seed 571) | Rebuilt from source: Matt Liston's compiler on Syed Asad Ali's v12 decoder, Apache-2.0 (licenses/NOTICE.dqi-qv2, CREDITS.dqi-qv2.md; rebuild steps in ../strategy-round/dqi/README.md) |
| Chemistry | 283,816,615.37 | Slots 1–14: our compiler, `paired_anf_angle_k_circuit.py --low-basis`. Slot 0: Borrun, [C22: How Eight Rows Saved a Toffoli Gate](https://www.kaggle.com/code/borrun/c22-33-9915-how-eight-rows-saved-a-toffoli-gate), Apache-2.0. |

The chemistry angle words are Kydyrbek Kozykorpesh's Apache-2.0 factorization with an earlier one credited to
goodpjw2008; the weights are refitted here (../strategy-round/dfthcsos/C45_INPUT.md). The mixed-product identity comes
from wahyurahmaniar's write-up. licenses/NOTICE.public-circuits applies to the public chemistry inputs and names
Syed Asad Ali first, as its terms require.

`own-loader/angle_k_0.kmb` is our own slot 0. Swapping it in gives chemistry cost 286,929,222.36 (verify/basis-*.json).

Checks: the official chemistry verifier and the arbitrary-target XOR check passed for both chemistry variants. InvSqrt and
DQI use earlier receipts, matched by SHA-256; DQI has full runs on two seeds. Hashes and the score estimate are in manifest.json.

Rebuild from `data/`:

    qvcc-run env PYTHONPATH=kickmix:. ../.venv/bin/python -m verifiers.dfthcsos.example_submission.paired_anf_angle_k_circuit \
      submission/strategy-round/dfthcsos/c45-margin.npz OUTPUT --brot 7 --batch-size 5 --low-bits 4 --compress-outputs --low-basis
