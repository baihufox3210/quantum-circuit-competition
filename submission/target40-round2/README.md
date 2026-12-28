# target40-round2 (local package only; not uploaded, not committed)

`optimized/submission.zip` SHA-256 8a1ab1911dcf10048cb06dd7afcf56b611dc59ba6dce8c9b95f9c5f20a6908ae.
All member hashes are in SHA256SUMS. Verifier outputs are in verify/.
Score = cbrt(2076774.23/inv * 24439463583672.93/dqi * 3355599588.32/chem) = 33.1517 (local).

| Part | Cost | Verification |
| --- | ---: | --- |
| InvSqrt | 58535.568 | full run, earlier receipt; SHA-256 matches (not re-run) |
| DQI (QV2 m4) | 317508715032.39 | official verifier, default seed, earlier receipt; SHA-256 matches (not re-run) |
| Chemistry (f229) | 251511662.47 | run here: official verifier PASS, arbitrary-target XOR PASS |

## Sources and licences

**InvSqrt** `530d96b0a8bf...`: Atakan Aldemir, notebook "QCC: One Square, Two XOR Networks" v3,
https://www.kaggle.com/code/atakanaldemir/qcc-one-square-two-xor-networks, via
manwithacat/vqcc-apache-public-circuits v354. Apache-2.0. licenses/NOTICE.invsqrt.

**DQI** `3c03fa53dd86...`: QV2 m4 compiler by Matt Liston on Syed Asad Ali's v12 decoder, rebuilt locally
(see ../strategy-round/dqi/README.md), https://www.kaggle.com/datasets/mliston/vqcc-milestone-generators-32-30740.
Apache-2.0. licenses/NOTICE.dqi-qv2, CREDITS.dqi-qv2.md.

**Chemistry** (15 loaders + submission.npz, 405 qubits, 3415 Toffoli/pass): all 16 files rebuilt here and
byte-identical to the hashes in exp-f229/manifest.json.
- Scripts and compiled full-XOR loaders: Acceleratorer, experiments/exp-f229 (chain f204-f207, f227-f229),
  https://github.com/Acceleratorer/quantum-circuit-compilation-clean commit bea7741062990884cca83106f4b3bff8be2d9554.
  **LICENCE UNCLEAR: the repository has no top-level licence** (GitHub reports none; src/dqi has its own, which
  does not cover these experiments). The loaders are not found by hash in the Apache public-circuit manifest.
  Ask the author before uploading or claiming prize eligibility.
- Upstream inputs (Apache-2.0, from manwithacat/vqcc-apache-public-circuits): loader words by maoxin123
  (family 8ab213a7a8ea, notebook qcc-33-632-3-220-ccx-chemistry-loader v5); factorization by Moran Zavdi
  (family 7a7c8759f5ae, notebook vqcc-33-66603-public-lb-carry-reuse-explained v10).
  licenses/NOTICE.public-circuits.

Replay: Python 3.12, kickmix 1.0.0, restore exp-f175 chemistry members from the public-circuits dataset, then run
build.py for exp-f204, f205, f206, f207, f227, f228, f229 in order (done here offline under bwrap).

## Not included

- C45 swap (our c45-margin.npz): angle words identical, verifier PASS, XOR PASS, but cost 251513828.20 is higher
  than 251511662.47, so upstream's npz is kept.
- M15 DQI: verified locally at 304,626,614,249.26 (see candidates-m15/SOURCE.md). Packaged with the same InvSqrt and chemistry in optimized-m15/submission.zip, estimated score 33.6126. The verifier's report-only reaction depth was skipped for memory reasons.

Apache-2.0 text: licenses/Apache-2.0.txt.
